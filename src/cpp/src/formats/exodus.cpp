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
#ifdef MESHIOPLUSPLUS_HAS_NETCDF

// External includes
#include <netcdf.h>

// System includes
#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <limits>
#include <filesystem>
#include <map>
#include <memory>
#include <numeric>
#include <set>
#include <string>
#include <string_view>
#include <system_error>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

// Project includes
#include "../detail/block_sink.hpp"
#include "../detail/library_lock.hpp"
#include "../detail/merge_by_global_id.hpp"
#include "../detail/nemesis_name.hpp"
#include "../detail/netcdf_util.hpp"
#include "meshioplusplus/formats/exodus.hpp"
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/cell_edges.hpp"
#include "meshioplusplus/detail/cell_faces.hpp"
#include "meshioplusplus/detail/cell_index.hpp"
#include "meshioplusplus/detail/cell_adjacency.hpp"
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/detail/node_order.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/detail/provenance.hpp"
#include "meshioplusplus/detail/subset.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/parallel.hpp"
#include "meshioplusplus/region.hpp"
#include "meshioplusplus/types.hpp"
#include "../detail/polyhedron_groups.hpp"
#include "../detail/region_tree.hpp"
#include "../detail/typed_view.hpp"
#include "../detail/dtype_table.hpp"
#include "../detail/ghost_names.hpp"
#include "../detail/string_field.hpp"
#include "../detail/text_cursor.hpp"

namespace meshioplusplus {

namespace {

// The shared netCDF helpers (detail/netcdf_util.hpp), with Exodus's own messages.
void check(int status, const char* pWhat, bool writing = false) {
    detail::nc::check(status, pWhat, writing, "Exodus/netCDF");
}

const std::unordered_map<std::string, std::string>& exodus_to_meshio() {
    static const std::unordered_map<std::string, std::string> m = {
        {"SPHERE", "vertex"},      {"BEAM", "line"},        {"BEAM2", "line"},
        {"BEAM3", "line3"},        {"BAR2", "line"},        {"SHELL", "quad"},
        {"SHELL4", "quad"},        {"SHELL8", "quad8"},     {"SHELL9", "quad9"},
        {"QUAD", "quad"},          {"QUAD4", "quad"},       {"QUAD5", "quad5"},
        {"QUAD8", "quad8"},        {"QUAD9", "quad9"},      {"TRI", "triangle"},
        {"TRIANGLE", "triangle"},  {"TRI3", "triangle"},    {"TRI6", "triangle6"},
        {"TRI7", "triangle7"},     {"HEX", "hexahedron"},   {"HEXAHEDRON", "hexahedron"},
        {"HEX8", "hexahedron"},    {"HEX9", "hexahedron9"}, {"HEX20", "hexahedron20"},
        {"HEX27", "hexahedron27"}, {"TETRA", "tetra"},      {"TETRA4", "tetra"},
        {"TET4", "tetra"},         {"TETRA8", "tetra8"},    {"TETRA10", "tetra10"},
        {"TETRA14", "tetra14"},    {"PYRAMID", "pyramid"},  {"WEDGE", "wedge"},
        {"PYRAMID5", "pyramid"},   {"WEDGE6", "wedge"},     {"PYRAMID13", "pyramid13"},
        {"WEDGE15", "wedge15"},    {"WEDGE18", "wedge18"}};
    return m;
}

/// The mesh cell type of an element block: its `elem_type`, an exact name of the table when
/// the node count agrees, else the family the name's letters give with that count -- "HEX" of
/// 27 nodes is a hexahedron27, "SHELL" of 3 a triangle -- as SEACAS's own tools decide. Empty
/// when there is no such type. Twin of `_cell_type_of`.
std::string exo_cell_type(const std::string& rElemType, std::size_t NumNodes) {
    const auto nodes_of = [](const std::string& rType) {
        return cell_type_num_nodes(cell_type_from_name(rType));
    };
    const auto it = exodus_to_meshio().find(rElemType);
    if (it != exodus_to_meshio().end() &&
        static_cast<std::size_t>(std::max(0, nodes_of(it->second))) == NumNodes)
        return it->second;
    using Types = std::vector<const char*>;
    static const Types vertex = {"vertex"}, line = {"line", "line3", "line4"};
    static const Types triangle = {"triangle", "triangle6", "triangle7"};
    static const Types quad = {"quad", "quad5", "quad8", "quad9"};
    static const Types shell = {"quad", "quad8", "quad9", "triangle", "triangle6"};
    static const Types tetra = {"tetra", "tetra8", "tetra10", "tetra14"};
    static const Types hexahedron = {"hexahedron", "hexahedron9", "hexahedron20", "hexahedron27"};
    static const Types wedge = {"wedge", "wedge15", "wedge18"};
    static const Types pyramid = {"pyramid", "pyramid13", "pyramid14"};
    static const std::unordered_map<std::string, const Types*> families = {
        {"SPHERE", &vertex},
        {"CIRCLE", &vertex},
        {"POINT", &vertex},
        {"BEAM", &line},
        {"BAR", &line},
        {"TRUSS", &line},
        {"ROD", &line},
        {"EDGE", &line},
        {"TRI", &triangle},
        {"TRIANGLE", &triangle},
        {"TRISHELL", &triangle},
        {"QUAD", &quad},
        {"SHELL", &shell},
        {"TET", &tetra},
        {"TETRA", &tetra},
        {"HEX", &hexahedron},
        {"HEXAHEDRON", &hexahedron},
        {"WEDGE", &wedge},
        {"PYRAMID", &pyramid},
        {"PYRA", &pyramid}};
    const auto family = families.find(rElemType.substr(0, rElemType.find_first_of("0123456789")));
    if (family != families.end())
        for (const char* type : *family->second)
            if (static_cast<std::size_t>(nodes_of(type)) == NumNodes)
                return type;
    return "";
}

// The Python reverse map is last-wins over dict order.
const std::unordered_map<std::string, std::string>& meshio_to_exodus() {
    static const std::unordered_map<std::string, std::string> m = {
        {"vertex", "SPHERE"},       {"line", "BAR2"},          {"line3", "BEAM3"},
        {"quad", "QUAD4"},          {"quad5", "QUAD5"},        {"quad8", "QUAD8"},
        {"quad9", "QUAD9"},         {"triangle", "TRI3"},      {"triangle6", "TRI6"},
        {"triangle7", "TRI7"},      {"hexahedron", "HEX8"},    {"hexahedron9", "HEX9"},
        {"hexahedron20", "HEX20"},  {"hexahedron27", "HEX27"}, {"tetra", "TETRA"},
        {"tetra4", "TET4"},         {"tetra8", "TETRA8"},      {"tetra10", "TETRA10"},
        {"tetra14", "TETRA14"},     {"pyramid", "PYRAMID"},    {"wedge", "WEDGE"},
        {"pyramid13", "PYRAMID13"}, {"wedge15", "WEDGE15"},    {"wedge18", "WEDGE18"}};
    return m;
}

/// `out[r][c] = in[r][perm[c]]` for an (n, k) integer array; @p rIn unchanged
/// when @p rPerm does not match its width.
NDArray exo_gather_columns(const NDArray& rIn, const std::vector<int>& rPerm) {
    const std::size_t k = detail::cols(rIn);
    if (rPerm.size() != k || k == 0)
        return rIn;
    NDArray out(rIn.Dtype(), rIn.Shape());
    const std::size_t n = rIn.Size() / k;
    detail::dispatch_dtype(rIn.Dtype(), [&]<class T>() {
        const T* src = rIn.As<T>();
        T* dst = out.As<T>();
        for (std::size_t r = 0; r < n; ++r)
            for (std::size_t c = 0; c < k; ++c)
                dst[r * k + c] = src[r * k + static_cast<std::size_t>(rPerm[c])];
    });
    return out;
}

using detail::nc::nc_type_of;

[[maybe_unused]] DType dtype_of(nc_type t) {
    return detail::nc::dtype_of(t, "Exodus");
}

NDArray read_var(int ncid, int varid, const std::vector<std::size_t>& rStart,
                 const std::vector<std::size_t>& rCount) {
    return detail::nc::read_var(ncid, varid, rStart, rCount, "Exodus/netCDF", "Exodus");
}

std::vector<std::size_t> var_dims(int ncid, int varid) {
    return detail::nc::var_dims(ncid, varid, "Exodus/netCDF");
}

std::vector<std::string> read_names(int ncid, int varid) {
    return detail::nc::read_names(ncid, varid, "Exodus/netCDF");
}

std::string read_att_text(int ncid, int varid, const char* pName) {
    return detail::nc::read_att_text(ncid, varid, pName, "Exodus/netCDF");
}

std::vector<std::int64_t> read_ints(int ncid, int varid) {
    return detail::nc::read_ints(ncid, varid, "Exodus/netCDF");
}

// The numeric suffix of a variable name, e.g. "connect12" -> 12, "connect" -> 1.
int exo_suffix(const std::string& rKey, std::size_t Prefix) {
    return rKey.size() > Prefix ? static_cast<int>(detail::strtoll_token(rKey.c_str() + Prefix))
                                : 1;
}

// The file's `time_whole` values, or empty when it records none.
//
// Read in its own pass rather than inside the main variable loop: the step must
// be resolved (and an out-of-range request rejected) *before* any data array is
// sliced, and netCDF gives no ordering guarantee that would put `time_whole`
// ahead of `vals_nod_var1`.
// The start offset for a data variable's time dimension.
//
// `time_whole` and a `vals_*` variable can legitimately disagree on length (a
// writer that crashed mid-step leaves a short data array), so the step resolved
// against `time_whole` is re-checked against the variable actually being
// sliced. Naming the variable matters: "step 4 of 3" is far easier to act on
// when it says which array came up short.
std::size_t exo_step_offset(std::size_t Step, std::size_t Available, const std::string& rKey) {
    if (Step >= Available)
        throw ReadError("Exodus: time step " + std::to_string(Step) + " is out of range for '" +
                        rKey + "', which has " + std::to_string(Available) +
                        (Available == 1 ? " step" : " steps"));
    return Step;
}

/// A number map (`node_num_map`/`elem_num_map`) as an Int64 array, or empty when the file has
/// none, when its length is not `Count` or when it is the identity `1..Count` -- what a file
/// without the map means anyway, so such a file reads as it always did.
NDArray exo_number_map(const std::vector<std::int64_t>& rMap, std::size_t Count) {
    if (rMap.size() != Count || Count == 0)
        return {};
    bool identity = true;
    for (std::size_t i = 0; i < Count && identity; ++i)
        identity = rMap[i] == static_cast<std::int64_t>(i + 1);
    if (identity)
        return {};
    NDArray out(DType::Int64, {Count});
    std::copy(rMap.begin(), rMap.end(), out.As<std::int64_t>());
    return out;
}

std::vector<double> exo_time_values(int ncid) {
    int varid = 0;
    if (nc_inq_varid(ncid, "time_whole", &varid) != NC_NOERR)
        return {};
    std::vector<std::size_t> dims = var_dims(ncid, varid);
    const std::size_t n = dims.empty() ? 0 : dims[0];
    if (dims.size() > 1)
        throw ReadError("Exodus: time_whole has more than one dimension");
    std::vector<double> out(n, 0.0);
    if (n > 0)
        check(nc_get_var_double(ncid, varid, out.data()), "time_whole");
    return out;
}

}  // namespace

int exo_face_index(const std::string& rCellType, int ExodusSide) {
    if (ExodusSide < 1)
        return -1;
    const int s = ExodusSide - 1;  // 0-based Exodus side number

    // Exodus side->node lists are from the Exodus II spec's side-set numbering
    // tables; the meshio++ rows are detail/cell_faces.cpp. Each entry is the
    // meshio++ facet index whose corner-node SET equals that Exodus side's.
    //
    // tetra: Exodus S1={1,2,4} S2={2,3,4} S3={1,4,3} S4={1,3,2}
    //        meshio++ 0={0,1,3} 1={1,2,3} 2={2,0,3} 3={0,2,1}
    static const int tetra[4] = {0, 1, 2, 3};
    // hexahedron: Exodus S1={1,2,6,5} S2={2,3,7,6} S3={3,4,8,7}
    //                    S4={4,1,5,8} S5={1,4,3,2} S6={5,6,7,8}
    //             meshio++ 0={0,4,7,3} 1={1,2,6,5} 2={0,1,5,4}
    //                      3={3,7,6,2} 4={0,3,2,1} 5={4,5,6,7}
    static const int hexa[6] = {2, 1, 3, 0, 4, 5};
    // wedge: Exodus S1={1,2,5,4} S2={2,3,6,5} S3={1,4,6,3} S4={1,3,2} S5={4,5,6}
    //        meshio++ 0={0,2,1} 1={3,4,5} 2={0,1,4,3} 3={1,2,5,4} 4={2,0,3,5}
    static const int wedge[5] = {2, 3, 4, 0, 1};
    // pyramid: Exodus S1={1,2,5} S2={2,3,5} S3={3,4,5} S4={4,1,5} S5={1,4,3,2}
    //          meshio++ 0={0,3,2,1} 1={0,1,4} 2={1,2,4} 3={2,3,4} 4={3,0,4}
    static const int pyramid[5] = {1, 2, 3, 4, 0};
    // 2-D elements: Exodus numbers the edges 1-2, 2-3, ... in the same order
    // detail/cell_edges.hpp walks them, so the mapping is the identity.
    static const int tri[3] = {0, 1, 2};
    static const int quad[4] = {0, 1, 2, 3};

    const int* table = nullptr;
    int count = 0;
    // Higher-order variants share their linear base's facet ordering.
    if (rCellType == "tetra" || rCellType == "tetra4" || rCellType == "tetra10" ||
        rCellType == "tetra14") {
        table = tetra;
        count = 4;
    } else if (rCellType == "hexahedron" || rCellType == "hexahedron20" ||
               rCellType == "hexahedron27") {
        table = hexa;
        count = 6;
    } else if (rCellType == "wedge" || rCellType == "wedge15" || rCellType == "wedge18") {
        table = wedge;
        count = 5;
    } else if (rCellType == "pyramid" || rCellType == "pyramid13" || rCellType == "pyramid14") {
        table = pyramid;
        count = 5;
    } else if (rCellType == "triangle" || rCellType == "triangle6" || rCellType == "triangle7") {
        table = tri;
        count = 3;
    } else if (rCellType == "quad" || rCellType == "quad8" || rCellType == "quad9") {
        table = quad;
        count = 4;
    }
    if (!table || s >= count)
        return -1;
    return table[s];
}

namespace {

// categorize() from _exodus.py: recombine <name>X/Y/Z triplets and
// <name>_R/_Z doubles.
struct Categorized {
    std::vector<std::pair<std::string, int>> mSingle;
    std::vector<std::array<int, 2>> mDoubleIdx;
    std::vector<std::string> mDoubleName;
    std::vector<std::array<int, 3>> mTripleIdx;
    std::vector<std::string> mTripleName;
};

int index_of(const std::vector<std::string>& rNames, const std::string& s) {
    auto it = std::find(rNames.begin(), rNames.end(), s);
    return it == rNames.end() ? -1 : static_cast<int>(it - rNames.begin());
}

Categorized categorize(const std::vector<std::string>& rNames) {
    Categorized out;
    std::vector<std::uint8_t> accounted(rNames.size(), 0);
    for (std::size_t k = 0; k < rNames.size(); ++k) {
        if (accounted[k])
            continue;
        const std::string& name = rNames[k];
        if (!name.empty() && name.back() == 'X') {
            int ix = static_cast<int>(k);
            int iy = index_of(rNames, name.substr(0, name.size() - 1) + "Y");
            int iz = index_of(rNames, name.substr(0, name.size() - 1) + "Z");
            // NB: Python checks truthiness, so index 0 counts as "not found".
            if (iy > 0 && iz > 0) {
                out.mTripleIdx.push_back({ix, iy, iz});
                out.mTripleName.push_back(name.substr(0, name.size() - 1));
                accounted[static_cast<std::size_t>(ix)] = accounted[static_cast<std::size_t>(iy)] =
                    accounted[static_cast<std::size_t>(iz)] = true;
            } else {
                out.mSingle.emplace_back(name, ix);
                accounted[static_cast<std::size_t>(ix)] = true;
            }
        } else if (name.size() >= 2 && name.compare(name.size() - 2, 2, "_R") == 0) {
            int ir = static_cast<int>(k);
            int iz = index_of(rNames, name.substr(0, name.size() - 2) + "_Z");
            if (iz > 0) {
                out.mDoubleIdx.push_back({ir, iz});
                out.mDoubleName.push_back(name.substr(0, name.size() - 2));
                accounted[static_cast<std::size_t>(ir)] = accounted[static_cast<std::size_t>(iz)] =
                    true;
            } else {
                out.mSingle.emplace_back(name, ir);
                accounted[static_cast<std::size_t>(ir)] = true;
            }
        } else {
            out.mSingle.emplace_back(name, static_cast<int>(k));
            accounted[k] = true;
        }
    }
    for (bool a : accounted)
        if (!a)
            throw ReadError("Exodus: inconsistent point data names");
    return out;
}

// Build an Int64 NDArray of shape (n,) or (n, 2) from a flat vector.
NDArray exo_entries(const std::vector<std::int64_t>& rValues, std::size_t Stride) {
    const std::size_t n = Stride == 0 ? 0 : rValues.size() / Stride;
    NDArray out = Stride == 1 ? NDArray::Uninit(DType::Int64, {n})
                              : NDArray::Uninit(DType::Int64, {n, Stride});
    for (std::size_t k = 0; k < rValues.size(); ++k)
        out.As<std::int64_t>()[k] = rValues[k];
    return out;
}

// The name for set/block index `k`, or a stable synthetic one.
//
// `eb_names`/`ns_names`/`ss_names` are optional, and SEACAS writes them blank
// for unnamed groups -- but a group with no name is still a group, and dropping
// it would lose the only handle a consumer has on it. `"<Prefix> <id>"` keys off
// the id rather than the index so it stays meaningful.
std::string exo_group_name(const std::vector<std::string>& rNames,
                           const std::vector<std::int64_t>& rIds, std::size_t Index,
                           const char* pPrefix) {
    if (Index < rNames.size() && !rNames[Index].empty())
        return rNames[Index];
    const std::int64_t id =
        Index < rIds.size() ? rIds[Index] : static_cast<std::int64_t>(Index) + 1;
    return std::string(pPrefix) + " " + std::to_string(id);
}

// --- assemblies (Exodus 8) -----------------------------------------------------

struct ExoRawAssembly {
    std::string mName;
    std::int64_t mId = 0;
    int mType = 1;
    std::vector<std::int64_t> mMembers;  // the members' file ids
};

std::int64_t exo_att_int(int Ncid, int Varid, const char* pName) {
    long long v = 0;
    if (nc_get_att_longlong(Ncid, Varid, pName, &v) != NC_NOERR)
        return 0;
    return static_cast<std::int64_t>(v);
}

std::string exo_att_text(int Ncid, int Varid, const char* pName) {
    std::size_t len = 0;
    if (nc_inq_attlen(Ncid, Varid, pName, &len) != NC_NOERR || len == 0)
        return {};
    std::string out(len, '\0');
    if (nc_get_att_text(Ncid, Varid, pName, out.data()) != NC_NOERR)
        return {};
    return out.substr(0, out.find('\0'));
}

/// Member ids to the names of the regions the reader makes of them (an assembly's
/// own name for a nested one); an id the file does not define is dropped with a
/// warning. Twin of `_resolve_assemblies`.
std::vector<ExodusAssembly> exo_resolve_assemblies(const std::vector<ExoRawAssembly>& rRaw,
                                                   const std::vector<std::string>& rEbNames,
                                                   const std::vector<std::int64_t>& rEbIds,
                                                   const std::vector<std::string>& rNsNames,
                                                   const std::vector<std::int64_t>& rNsIds,
                                                   const std::vector<std::string>& rSsNames,
                                                   const std::vector<std::int64_t>& rSsIds) {
    std::vector<ExodusAssembly> out;
    std::size_t dropped = 0;
    for (const ExoRawAssembly& raw : rRaw) {
        ExodusAssembly a;
        a.mName = raw.mName.empty() ? "Assembly " + std::to_string(raw.mId) : raw.mName;
        a.mId = raw.mId;
        a.mType = raw.mType;
        for (const std::int64_t id : raw.mMembers) {
            const auto find = [&](const std::vector<std::int64_t>& rIds,
                                  const std::vector<std::string>& rNames, const char* pPrefix) {
                for (std::size_t k = 0; k < rIds.size(); ++k)
                    if (rIds[k] == id)
                        return exo_group_name(rNames, rIds, k, pPrefix);
                return std::string();
            };
            std::string name;
            if (raw.mType == 1)
                name = find(rEbIds, rEbNames, "Block");
            else if (raw.mType == 2)
                name = find(rNsIds, rNsNames, "Nodeset");
            else if (raw.mType == 3)
                name = find(rSsIds, rSsNames, "Sideset");
            else if (raw.mType == 16)
                for (const ExoRawAssembly& other : rRaw)
                    if (other.mId == id)
                        name = other.mName.empty() ? "Assembly " + std::to_string(other.mId)
                                                   : other.mName;
            if (name.empty())
                ++dropped;
            else
                a.mMembers.push_back(name);
        }
        out.push_back(std::move(a));
    }
    if (dropped)
        log::warn("Exodus: {} assembly member(s) name an entity the file does not define; dropped",
                  dropped);
    std::sort(out.begin(), out.end(),
              [](const ExodusAssembly& rA, const ExodusAssembly& rB) { return rA.mId < rB.mId; });
    return out;
}

// Turn Exodus's element blocks, node sets and side sets into named regions.
//
// Runs after the cell blocks are in the mesh, because Cell/Side entries are
// GLOBAL block-major cell indices and those only exist once the blocks are
// ordered. The bases come from detail::block_bases -- the single owner of that
// numbering -- rather than being re-derived here.
/**
 * @brief The inverse of `exo_add_regions`' element-block half: one name per
 *        cell block, taken from the `Cell` region that covers exactly it.
 *
 * The read side gives every `connect{k}` a `Cell` region whose entries are the
 * contiguous global range `[bases[k], bases[k+1])`, named from `eb_names`. So a
 * region matching that range exactly is that block's name, and writing it back
 * to `eb_names` is what makes a block name survive a round trip instead of
 * being replaced by the synthetic `"Block N"` the reader falls back to. A block
 * with no such region gets an empty name, which is exactly what SEACAS itself
 * writes when it has none.
 */
template <class M>
std::vector<std::string> exo_block_names_from_regions(const M& rMesh,
                                                      const std::vector<std::string>& rSkip = {}) {
    std::vector<std::string> names(rMesh.NumCellBlocks());
    if (rMesh.NumRegions() == 0)
        return names;
    const std::vector<std::int64_t> bases = detail::block_bases(rMesh);
    for (std::size_t i = 0; i < rMesh.NumRegions(); ++i) {
        const Region& r = rMesh.Region(i);
        // An assembly's region (roadmap 8.5) does not name a block.
        if (r.mKind != RegionKind::Cell ||
            std::find(rSkip.begin(), rSkip.end(), r.mName) != rSkip.end())
            continue;
        for (std::size_t k = 0; k + 1 < bases.size(); ++k) {
            const std::size_t n = static_cast<std::size_t>(bases[k + 1] - bases[k]);
            if (!names[k].empty() || r.NumEntries() != n || n == 0)
                continue;
            // Entries are canonical (sorted, de-duplicated), so "covers exactly
            // this block" is a first/last check rather than a set comparison.
            const std::int64_t* e = r.Entries();
            if (e[0] == bases[k] && e[n - 1] == bases[k + 1] - 1)
                names[k] = r.mName;
        }
    }
    return names;
}

/// Each assembly's `/` path (roadmap 8.5): its name below the first assembly listing it as
/// a member, up to an assembly no other lists. A cycle stops at the assembly met twice.
/// Twin of `_assembly_paths`.
std::vector<std::string> exo_assembly_paths(const std::vector<ExodusAssembly>& rAssemblies) {
    std::unordered_map<std::string, std::string> parent;
    for (const ExodusAssembly& a : rAssemblies)
        if (a.mType == 16)
            for (const std::string& m : a.mMembers)
                if (m != a.mName)
                    parent.emplace(m, a.mName);
    std::vector<std::string> out;
    for (const ExodusAssembly& a : rAssemblies) {
        std::vector<std::string> chain{a.mName};
        for (auto it = parent.find(a.mName); it != parent.end(); it = parent.find(it->second)) {
            if (std::find(chain.begin(), chain.end(), it->second) != chain.end())
                break;
            chain.push_back(it->second);
        }
        std::reverse(chain.begin(), chain.end());
        out.push_back(detail::join_region_path(chain, chain.size()));
    }
    return out;
}

/// The assemblies the `Cell` regions describe, for a mesh that brings none of its own
/// (another format's groups): a region that is several whole blocks, or one and is named
/// by a `/` path or has regions below it, is an assembly of those blocks. One made up of the
/// regions right below it is an assembly of assemblies; any other keeps its full path as its name,
/// which the reader takes for the same path. The deepest region over a block no plain one names
/// stays that block's name. Twin of
/// `_assemblies_from_regions`.
template <class M>
std::vector<ExodusAssembly> exo_assemblies_from_regions(const M& rMesh) {
    std::map<std::string, std::vector<const Region*>> named;
    for (std::size_t i = 0; i < rMesh.NumRegions(); ++i)
        named[rMesh.Region(i).mName].push_back(&rMesh.Region(i));
    const std::vector<std::int64_t> bases = detail::block_bases(rMesh);
    // The blocks a region is made of; empty when it holds part of one.
    const auto blocks_of = [&](const Region& rR) {
        std::vector<std::size_t> out;
        const std::int64_t* e = rR.Entries();
        const std::size_t n = rR.NumEntries();
        for (std::size_t i = 0; i < n;) {
            const auto next = std::upper_bound(bases.begin(), bases.end(), e[i]);
            if (next == bases.begin() || next == bases.end() || *(next - 1) != e[i])
                return std::vector<std::size_t>{};
            const std::size_t size = static_cast<std::size_t>(*next - e[i]);
            if (i + size > n || e[i + size - 1] != *next - 1)
                return std::vector<std::size_t>{};
            out.push_back(static_cast<std::size_t>(next - bases.begin()) - 1);
            i += size;
        }
        return out;
    };
    std::map<std::string, std::vector<std::size_t>> found;  // path -> blocks
    std::vector<char> has_name(rMesh.NumCellBlocks(), 0);
    for (const auto& [name, regions] : named) {
        if (regions.size() != 1 || regions[0]->mKind != RegionKind::Cell)
            continue;
        const std::vector<std::size_t> blocks = blocks_of(*regions[0]);
        if (blocks.empty())
            continue;
        const auto segments = detail::split_region_path(name);
        const auto below = named.lower_bound(name + "/");
        if (blocks.size() > 1 || segments.size() > 1 ||
            (below != named.end() && below->first.starts_with(name + "/"))) {
            if (detail::join_region_path(segments, segments.size()) == name)
                found.emplace(name, blocks);
        } else {
            has_name[blocks[0]] = 1;
        }
    }
    for (std::size_t k = 0; k < has_name.size(); ++k) {
        auto best = found.end();
        std::size_t depth = 0;
        for (auto it = found.begin(); !has_name[k] && it != found.end(); ++it) {
            const std::size_t d = detail::split_region_path(it->first).size();
            if (it->second.size() == 1 && it->second[0] == k && d > depth) {
                best = it;
                depth = d;
            }
        }
        if (best != found.end())
            found.erase(best);
    }
    if (found.empty())
        return {};

    std::map<std::string, int> leaves;
    std::map<std::string, std::vector<std::string>> below;
    for (const auto& [path, blocks] : found) {
        ++leaves[detail::leaf_region_name(path)];
        below[detail::parent_region_path(path)].push_back(path);
    }
    std::set<std::string> linked;  // named by its leaf, a member of the one above
    std::vector<ExodusAssembly> out;
    std::vector<const std::vector<std::size_t>*> block_sets;
    for (const auto& [path, blocks] : found) {  // a parent before what is below it
        ExodusAssembly a;
        a.mName = linked.count(path) != 0 ? detail::leaf_region_name(path) : path;
        a.mId = static_cast<std::int64_t>(out.size()) + 1;
        a.mType = 1;
        // A chain of leaves gives the path back only from a root down.
        const bool whole_path = linked.count(path) != 0 || path.find('/') == std::string::npos;
        std::set<std::size_t> covered;
        bool unique = whole_path;
        for (const std::string& child : below[path]) {
            unique = unique && leaves[detail::leaf_region_name(child)] == 1;
            covered.insert(found[child].begin(), found[child].end());
        }
        if (unique && covered == std::set<std::size_t>(blocks.begin(), blocks.end())) {
            a.mType = 16;
            for (const std::string& child : below[path]) {
                linked.insert(child);
                a.mMembers.push_back(detail::leaf_region_name(child));
            }
        }
        out.push_back(std::move(a));
        block_sets.push_back(&blocks);
    }
    const std::vector<std::string> block_names =
        exo_block_names_from_regions(rMesh, exo_assembly_paths(out));
    for (std::size_t i = 0; i < out.size(); ++i)
        if (out[i].mType == 1)
            for (const std::size_t k : *block_sets[i])
                out[i].mMembers.push_back(block_names[k].empty() ? "Block " + std::to_string(k)
                                                                 : block_names[k]);
    return out;
}

/// The assemblies as regions named by their path (roadmap 8.5): the union of the member
/// blocks' cells, sets' points or sides, a nested assembly's members included. An
/// assembly with no member, or with members of more than one kind, is an empty node of
/// the region tree (`meshio:tree`). Twin of `_add_assembly_regions`.
void exo_add_assembly_regions(Mesh& rMesh, const std::vector<ExodusAssembly>& rAssemblies) {
    if (rAssemblies.empty())
        return;
    const std::vector<std::string> paths = exo_assembly_paths(rAssemblies);
    // The region kind of each member type: 1 element block, 2 node set, 3 side set.
    static constexpr RegionKind kind_of_type[] = {RegionKind::Point, RegionKind::Cell,
                                                  RegionKind::Point, RegionKind::Side};
    // mKind: 0 none yet, else the member type, -1 mixed
    struct Gathered {
        int mKind = 0;
        std::vector<std::int64_t> mEntries;
    };
    auto region_of = [&](const std::string& rName, RegionKind Kind) -> const Region* {
        for (std::size_t r = 0; r < rMesh.NumRegions(); ++r)
            if (rMesh.Region(r).mName == rName && rMesh.Region(r).mKind == Kind)
                return &rMesh.Region(r);
        return nullptr;
    };
    std::function<void(const ExodusAssembly&, Gathered&, int)> gather =
        [&](const ExodusAssembly& rA, Gathered& rOut, int Depth) {
            if (Depth > static_cast<int>(rAssemblies.size()))
                return;  // a cycle
            for (const std::string& m : rA.mMembers) {
                if (rA.mType == 16) {
                    for (const ExodusAssembly& child : rAssemblies)
                        if (child.mName == m && &child != &rA)
                            gather(child, rOut, Depth + 1);
                    continue;
                }
                const int kind = rA.mType;
                const Region* r =
                    kind >= 1 && kind <= 3 ? region_of(m, kind_of_type[kind]) : nullptr;
                if (!r)
                    continue;
                rOut.mKind = rOut.mKind == 0 || rOut.mKind == kind ? kind : -1;
                rOut.mEntries.insert(rOut.mEntries.end(), r->Entries(),
                                     r->Entries() + r->NumEntries() * r->Stride());
            }
        };
    std::vector<std::string> empty;
    std::vector<Region> regions;
    for (std::size_t k = 0; k < rAssemblies.size(); ++k) {
        Gathered g;
        gather(rAssemblies[k], g, 0);
        if (g.mKind <= 0 || g.mEntries.empty()) {
            empty.push_back(paths[k]);
            continue;
        }
        const RegionKind kind = kind_of_type[g.mKind];
        if (region_of(paths[k], kind))
            continue;  // a block or set already has the name
        const std::vector<std::int64_t>& e = g.mEntries;
        const std::size_t stride = kind == RegionKind::Side ? 2 : 1;
        NDArray entries = stride == 2 ? NDArray(DType::Int64, {e.size() / 2, 2})
                                      : NDArray(DType::Int64, {e.size()});
        std::copy(e.begin(), e.end(), entries.As<std::int64_t>());  // AddRegion canonicalizes
        regions.emplace_back(paths[k], kind, std::move(entries));
    }
    // An empty node is implied when a region or another empty node is below it.
    auto holds = [](const std::string& rName, const std::string& rPath) {
        return rName == rPath ||
               (rName.size() > rPath.size() && rName.compare(0, rPath.size(), rPath) == 0 &&
                rName[rPath.size()] == '/');
    };
    std::vector<std::string> tree;
    for (const std::string& path : empty) {
        bool implied = false;
        for (std::size_t r = 0; r < rMesh.NumRegions() && !implied; ++r)
            implied = holds(rMesh.Region(r).mName, path);
        for (const Region& r : regions)
            implied = implied || holds(r.mName, path);
        for (const std::string& other : empty)
            implied = implied || (other != path && holds(other, path));
        if (!implied)
            tree.push_back(path);
    }
    for (Region& r : regions)
        rMesh.AddRegion(std::move(r));
    detail::set_region_tree_nodes(rMesh, tree);
}

/// Which file elements the mesh blocks hold. A block of polyhedra becomes one mesh block per
/// node count, so its elements' numbers, values and attributes no longer run in mesh order.
struct ExoElementOrder {
    /// Per mesh block, its elements' positions in the file's block; empty: all, in order.
    std::vector<std::vector<std::size_t>> mBlockCells;
    std::vector<std::size_t> mFileBase;     // per mesh block, the file block's first element
    std::map<int, std::size_t> mFileCells;  // elements of each file block
    std::vector<std::int64_t> mCellOfElem;  // file element -> mesh cell; empty: the identity

    void Resolve(const Mesh& rMesh, const std::vector<int>& rBlockKeys) {
        const std::vector<std::int64_t> bases = detail::block_bases(rMesh);
        bool moved = false;
        for (std::size_t b = 0; b < rBlockKeys.size(); ++b) {
            const bool same = b > 0 && rBlockKeys[b] == rBlockKeys[b - 1];
            mFileBase.push_back(same ? mFileBase.back() : static_cast<std::size_t>(bases[b]));
            moved = moved || !mBlockCells[b].empty();
            mFileCells[rBlockKeys[b]] += rMesh.Cells(b).NumCells();
        }
        if (!moved)
            return;
        mCellOfElem.resize(static_cast<std::size_t>(bases.back()));
        for (std::size_t b = 0; b < rBlockKeys.size(); ++b)
            for (std::size_t r = 0; r < rMesh.Cells(b).NumCells(); ++r)
                mCellOfElem[mFileBase[b] + Row(b, r)] = bases[b] + static_cast<std::int64_t>(r);
    }
    /// The position in its file block of cell @p R of mesh block @p B.
    std::size_t Row(std::size_t B, std::size_t R) const {
        return mBlockCells[B].empty() ? R : mBlockCells[B][R];
    }
    std::int64_t Cell(std::int64_t Element) const {
        return mCellOfElem.empty() ? Element : mCellOfElem[static_cast<std::size_t>(Element)];
    }
};

void exo_add_regions(Mesh& rMesh, const std::vector<std::string>& rBlockTypes,
                     const std::vector<int>& rBlockKeys, const ExoElementOrder& rOrder,
                     const std::vector<std::string>& rEbNames,
                     const std::vector<std::int64_t>& rEbIds,
                     const std::vector<std::string>& rNsNames,
                     const std::vector<std::int64_t>& rNsIds,
                     const std::map<int, std::vector<std::int64_t>>& rNodeSets,
                     const std::vector<std::string>& rSsNames,
                     const std::vector<std::int64_t>& rSsIds,
                     const std::map<int, std::vector<std::int64_t>>& rSideElems,
                     const std::map<int, std::vector<std::int64_t>>& rSideSides) {
    const std::vector<std::int64_t> bases = detail::block_bases(rMesh);
    const std::int64_t total_cells = bases.empty() ? 0 : bases.back();

    // --- element blocks -> Cell regions -----------------------------------
    // One per connect{k}, whatever number of mesh blocks it became. The name and
    // tag come from per-block arrays at the file's own block number (a block
    // without elements has no connect{k}), which is what keeps two blocks of the
    // SAME element type distinguishable -- exactly the case a materials
    // assignment depends on.
    for (std::size_t b = 0, last = 0; b < rBlockTypes.size() && b + 1 < bases.size(); b = last) {
        for (last = b + 1; last < rBlockKeys.size() && rBlockKeys[last] == rBlockKeys[b];)
            ++last;
        std::vector<std::int64_t> entries;
        entries.reserve(static_cast<std::size_t>(bases[last] - bases[b]));
        for (std::int64_t g = bases[b]; g < bases[last]; ++g)
            entries.push_back(g);
        const std::size_t k = static_cast<std::size_t>(std::max(rBlockKeys[b], 1) - 1);
        const std::int64_t tag = k < rEbIds.size() ? rEbIds[k] : -1;
        const auto td = topological_dimension().find(rBlockTypes[b]);
        const int dim = td == topological_dimension().end() ? -1 : td->second;
        rMesh.AddRegion(Region(exo_group_name(rEbNames, rEbIds, k, "Block"), RegionKind::Cell, dim,
                               tag, exo_entries(entries, 1)));
    }

    // --- node sets -> Point regions ---------------------------------------
    const std::size_t npts = rMesh.NumPoints();
    std::size_t ns_index = 0;
    for (const auto& [k, nodes] : rNodeSets) {
        (void)k;
        std::vector<std::int64_t> entries;
        entries.reserve(nodes.size());
        for (std::int64_t id : nodes) {
            const std::int64_t p = id - 1;  // Exodus is 1-based
            if (p >= 0 && static_cast<std::size_t>(p) < npts)
                entries.push_back(p);
        }
        const std::int64_t tag = ns_index < rNsIds.size() ? rNsIds[ns_index] : -1;
        rMesh.AddRegion(Region(exo_group_name(rNsNames, rNsIds, ns_index, "Nodeset"),
                               RegionKind::Point, -1, tag, exo_entries(entries, 1)));
        ++ns_index;
    }

    // --- side sets -> Side regions ----------------------------------------
    // (global cell, local facet) pairs. Exodus numbers an element's sides its
    // own way, so the facet goes through exo_face_index; an unmappable pair is
    // skipped rather than stored pointing at the wrong face.
    std::size_t ss_index = 0;
    for (const auto& [k, elems] : rSideElems) {
        auto sit = rSideSides.find(k);
        const std::vector<std::int64_t> empty;
        const std::vector<std::int64_t>& sides = sit == rSideSides.end() ? empty : sit->second;
        std::vector<std::int64_t> pairs;
        pairs.reserve(elems.size() * 2);
        for (std::size_t i = 0; i < elems.size() && i < sides.size(); ++i) {
            const std::int64_t element = elems[i] - 1;  // Exodus is 1-based
            if (element < 0 || element >= total_cells)
                continue;
            const std::int64_t g = rOrder.Cell(element);
            const auto [b, row] = detail::global_to_block_row(bases, g);
            (void)row;
            if (b == static_cast<std::size_t>(-1) || b >= rBlockTypes.size())
                continue;
            const int facet = exo_face_index(rBlockTypes[b], static_cast<int>(sides[i]));
            if (facet < 0)
                continue;
            pairs.push_back(g);
            pairs.push_back(facet);
        }
        const std::int64_t tag = ss_index < rSsIds.size() ? rSsIds[ss_index] : -1;
        rMesh.AddRegion(Region(exo_group_name(rSsNames, rSsIds, ss_index, "Sideset"),
                               RegionKind::Side, -1, tag, exo_entries(pairs, 2)));
        ++ss_index;
    }
}

// Turn Exodus per-element attributes into `cell_data` under
// `kExodusAttributePrefix`.
//
// `attrib{k}` is `(num_el_in_blk{k}, num_att_in_blk{k})` -- one column per
// attribute, one row per element -- while cell_data is the other way round: one
// array per *name*, holding one sub-array per cell block. So the columns are
// transposed out here, and a block that does not carry a given attribute is
// filled with NaN. That fill is not just padding: it is the signal `write_exodus`
// reads back to leave the attribute out of that block again, which is what makes
// a mixed file round-trip.
//
// Values are always Float64 (Exodus attributes are floating point by definition,
// and NaN needs somewhere to live) regardless of the on-disk type.
void exo_add_attributes(Mesh& rMesh, const std::vector<int>& rBlockKeys,
                        const ExoElementOrder& rOrder, const std::map<int, NDArray>& rAttribs,
                        const std::map<int, std::vector<std::string>>& rNames) {
    const std::size_t nblocks = rBlockKeys.size();
    if (nblocks == 0 || rAttribs.empty())
        return;

    // name -> block position -> that block's column. `std::map` keeps the
    // cell_data insertion order deterministic across runs and backends.
    std::map<std::string, std::map<std::size_t, std::vector<double>>> by_name;
    for (std::size_t b = 0; b < nblocks; ++b) {
        auto ait = rAttribs.find(rBlockKeys[b]);
        if (ait == rAttribs.end())
            continue;
        const NDArray& att = ait->second;
        const std::size_t rows = att.Shape().empty() ? 0 : att.Shape()[0];
        const std::size_t cols = att.Shape().size() >= 2 ? att.Shape()[1] : 1;
        auto nit = rNames.find(rBlockKeys[b]);
        const detail::DoubleView att_v(att);
        for (std::size_t c = 0; c < cols; ++c) {
            std::string name;
            if (nit != rNames.end() && c < nit->second.size())
                name = nit->second[c];
            // An unnamed attribute is still an attribute -- SEACAS writes
            // `attrib_name{k}` blank often enough. Naming it by its 1-based
            // column is what lets two blocks agree on which one is "the first".
            if (name.empty())
                name = "attribute" + std::to_string(c + 1);
            std::vector<double> vals(rows, 0.0);
            parallel_for_bw(rows, [&](std::size_t r) { vals[r] = att_v[r * cols + c]; });
            by_name[std::string(kExodusAttributePrefix) + name].emplace(b, std::move(vals));
        }
    }

    for (auto& kv : by_name) {
        std::vector<NDArray> per_block;
        per_block.reserve(nblocks);
        for (std::size_t b = 0; b < nblocks; ++b) {
            const std::size_t n = rMesh.Cells(b).NumCells();
            NDArray arr(DType::Float64, {n});
            auto it = kv.second.find(b);
            for (std::size_t r = 0; r < n; ++r) {
                const std::size_t row = rOrder.Row(b, r);
                arr.As<double>()[r] = (it != kv.second.end() && row < it->second.size())
                                          ? it->second[row]
                                          : std::numeric_limits<double>::quiet_NaN();
            }
            per_block.push_back(std::move(arr));
        }
        rMesh.AddCellData(kv.first, std::move(per_block));
    }
}

/// What the variable names of an array's components end in: Exodus holds scalars
/// only, and names a vector's `<name>X`, `<name>Y`, `<name>Z`.
std::string exo_component_suffix(const std::vector<std::size_t>& rTrailing, std::size_t Component) {
    if (rTrailing.size() == 1 && rTrailing[0] == 3)
        return std::string(1, "XYZ"[Component]);
    if (std::all_of(rTrailing.begin(), rTrailing.end(), [](std::size_t d) { return d == 1; }))
        return {};
    return "_" + std::to_string(Component + 1);
}

/// The attribute of a name variable saying which variables are the components of
/// one array: for each, its first variable (0-based), its number of trailing
/// dimensions, and those.
constexpr const char* kExoShapes = "meshio_shapes";
/// The global attribute of a file whose coordinates have the points' own
/// dimension and type.
constexpr const char* kExoExactPoints = "meshio_exact_points";

/// Scalar columns side by side, of the first one's type.
NDArray column_stack(const std::vector<const NDArray*>& rCols) {
    const std::size_t n = rCols[0]->Shape().empty() ? 0 : rCols[0]->Shape()[0];
    const std::size_t m = rCols.size();
    NDArray out(rCols[0]->Dtype(), {n, m});
    for (const NDArray* col : rCols)
        if (col->Size() != n)
            throw ReadError("Exodus: the components of a vector have different lengths");
    detail::dispatch_dtype(out.Dtype(), [&]<class T>() {
        T* dst = out.As<T>();
        for (std::size_t c = 0; c < m; ++c) {
            if (rCols[c]->Dtype() == out.Dtype()) {
                const T* src = rCols[c]->As<T>();
                parallel_for_bw(n, [&](std::size_t i) { dst[(i * m) + c] = src[i]; });
            } else {
                const detail::DoubleView src(*rCols[c]);
                parallel_for_bw(n,
                                [&](std::size_t i) { dst[(i * m) + c] = static_cast<T>(src[i]); });
            }
        }
    });
    return out;
}

/// An array meshio++ wrote as several variables.
struct ExoArray {
    std::size_t mFirst = 0;
    std::size_t mCount = 0;
    std::vector<std::size_t> mTrailing;
    std::string mName;
};

/// The arrays `meshio_shapes` describes, or none when the attribute does not fit
/// the names (a tool rewrote them).
std::vector<ExoArray> exo_read_shapes(int Ncid, int Var, const std::vector<std::string>& rNames) {
    std::size_t len = 0;
    if (nc_inq_attlen(Ncid, Var, kExoShapes, &len) != NC_NOERR || len > (rNames.size() + 1) * 64)
        return {};
    std::vector<long long> v(len);
    if (nc_get_att_longlong(Ncid, Var, kExoShapes, v.data()) != NC_NOERR)
        return {};
    std::vector<ExoArray> out;
    std::size_t next = 0;
    for (std::size_t at = 0; at < len;) {
        if (at + 2 > len || v[at] < static_cast<long long>(next) ||
            v[at] >= static_cast<long long>(rNames.size()) || v[at + 1] < 1 ||
            v[at + 1] > static_cast<long long>(len - at - 2))
            return {};
        ExoArray a;
        a.mFirst = static_cast<std::size_t>(v[at]);
        a.mCount = 1;
        const auto ndim = static_cast<std::size_t>(v[at + 1]);
        for (std::size_t d = 0; d < ndim; ++d) {
            const long long extent = v[at + 2 + d];
            if (extent < 1 || extent > static_cast<long long>(rNames.size() / a.mCount))
                return {};
            a.mTrailing.push_back(static_cast<std::size_t>(extent));
            a.mCount *= a.mTrailing.back();
        }
        if (a.mCount > rNames.size() - a.mFirst)
            return {};
        // Every name is the array's and the component's suffix, or this is not our file any more.
        const std::string& first = rNames[a.mFirst];
        const std::string suffix = exo_component_suffix(a.mTrailing, 0);
        if (!first.ends_with(suffix))
            return {};
        a.mName = first.substr(0, first.size() - suffix.size());
        for (std::size_t c = 0; c < a.mCount; ++c)
            if (rNames[a.mFirst + c] != a.mName + exo_component_suffix(a.mTrailing, c))
                return {};
        next = a.mFirst + a.mCount;
        at += 2 + ndim;
        out.push_back(std::move(a));
    }
    return out;
}

/// Variables `First`... put back together as `(rows, trailing...)`.
NDArray exo_join_components(const std::vector<const NDArray*>& rCols,
                            const std::vector<std::size_t>& rTrailing) {
    NDArray out = column_stack(rCols);
    std::vector<std::size_t> shape{out.Shape()[0]};
    shape.insert(shape.end(), rTrailing.begin(), rTrailing.end());
    out.Reshape(shape);
    return out;
}

}  // namespace

namespace {

/// The members of the Nemesis family @p rPath names, in piece order, or nothing
/// when it names a plain file. A member is `<base>.<N>.<p>` with `<base>` an
/// Exodus name (`.e`, `.exo`, `.ex2`, `.g`, `.gen`), `N` the piece count and `p`
/// the 0-based piece, zero-padded or not; a missing @p rPath whose members exist
/// beside it names the family too. Twin of `nemesis_family` in `_files.py`.
std::vector<std::string> exo_nemesis_family(const std::string& rPath) {
    namespace fs = std::filesystem;
    const fs::path path(rPath);
    std::string base;
    std::string_view matched_base;
    std::string_view matched_count;
    std::string_view matched_piece;
    const std::string name = path.filename().string();
    std::error_code ec;
    const bool matched =
        detail::parse_nemesis_member(name, matched_base, matched_count, matched_piece);
    if (matched) {
        base = std::string(matched_base);
    } else if (!fs::exists(path, ec)) {
        base = name;
    } else {
        return {};
    }
    // Every `<base>.<N>.<p>` beside it, by N.
    std::map<long long, std::map<long long, std::string>> by_count;
    const fs::path dir = path.parent_path().empty() ? fs::path(".") : path.parent_path();
    for (const auto& entry : fs::directory_iterator(dir, ec)) {
        const std::string other = entry.path().filename().string();
        std::string_view o_base;
        std::string_view o_count;
        std::string_view o_piece;
        if (!detail::parse_nemesis_member(other, o_base, o_count, o_piece) || o_base != base)
            continue;
        if (o_count.size() > 9 || o_piece.size() > 9)
            continue;
        by_count[std::stoll(std::string(o_count))][std::stoll(std::string(o_piece))] =
            entry.path().string();
    }
    if (by_count.empty())
        return {};
    // The piece count the path names, or the only one there is.
    long long count = by_count.begin()->first;
    if (matched)
        count = std::stoll(std::string(matched_count));
    else if (by_count.size() > 1)
        throw ReadError("Exodus: '" + rPath + "' names several Nemesis families (" +
                        std::to_string(by_count.size()) + " piece counts); read one member");
    const auto& members = by_count[count];
    std::vector<std::string> out;
    for (long long p = 0; p < count; ++p) {
        const auto it = members.find(p);
        if (it == members.end())
            throw ReadError("Exodus: Nemesis family '" + base + "' has no member for piece " +
                            std::to_string(p) + " of " + std::to_string(count));
        out.push_back(it->second);
    }
    return out;
}

Mesh exo_read_one(const std::string& rPath, ExodusInfo& rInfo, const ReadOptions& rOptions);

}  // namespace

Mesh read_exodus(const std::string& rPath, ExodusInfo& rInfo, const ReadOptions& rOptions) {
    detail::LibraryLock lock;
    const std::vector<std::string> family = exo_nemesis_family(rPath);
    if (family.empty())
        return exo_read_one(rPath, rInfo, rOptions);
    // A Nemesis family: every member (or the one `piece` names) read alone and
    // merged by the number maps, which are the global ids.
    ReadOptions child = rOptions;
    child.mPiece = 0;
    child.mPieceSet = false;
    if (rOptions.mPieceSet)
        return exo_read_one(family[rOptions.ResolvePiece(family.size())], rInfo, child);
    std::vector<Mesh> pieces;
    pieces.reserve(family.size());
    for (std::size_t p = 0; p < family.size(); ++p) {
        ExodusInfo other;
        pieces.push_back(exo_read_one(family[p], p == 0 ? rInfo : other, child));
    }
    return detail::merge_by_global_id(pieces, "Exodus");
}

namespace {

Mesh exo_read_one(const std::string& rPath, ExodusInfo& rInfo, const ReadOptions& rOptions) {
    detail::LibraryLock lock;
    const int ncid = detail::nc::open_read(rPath, "Exodus/netCDF");
    struct Closer {
        int mId;
        ~Closer() { nc_close(mId); }
    } closer{ncid};

    int nvars = 0;
    check(nc_inq_nvars(ncid, &nvars), "inq_nvars");

    Mesh mesh;
    NDArray points_xyz;  // for coordx/y/z assembly
    std::size_t num_nodes = 0;
    {
        int dimid = 0;
        if (nc_inq_dimid(ncid, "num_nodes", &dimid) == NC_NOERR)
            check(nc_inq_dimlen(ncid, dimid, &num_nodes), "num_nodes");
    }
    bool have_coord = false;
    int exact_points = 0;  // our own files: the points' dimension and type are the variables'
    if (nc_get_att_int(ncid, NC_GLOBAL, kExoExactPoints, &exact_points) != NC_NOERR)
        exact_points = 0;
    std::map<int, NDArray> axes;  // coordx, coordy, coordz of such a file
    std::vector<ExoArray> point_arrays, cell_arrays;
    points_xyz = NDArray(DType::Float64, {num_nodes, 3});

    std::vector<std::string> point_data_names, cell_data_names, global_names;
    std::array<std::vector<std::string>, 2> set_var_names;  // node sets, side sets
    std::map<std::array<int, 3>, NDArray> set_var_values;   // (kind, variable, set) -> values
    std::vector<double> global_values;         // the selected step's `vals_glo_var` row
    std::map<int, NDArray> pd;                 // idx -> values (selected step)
    std::map<int, std::map<int, NDArray>> cd;  // idx -> block -> values
    struct Block {
        std::string mType;
        NDArray mData;
        // Ragged blocks: kind 1 is a polygon block (flat nodes and row offsets), kind 2 a
        // polyhedron group (faces' nodes, face offsets per cell). A pending NSIDED (3) or NFACED
        // (4) placeholder is resolved once its counts and face blocks have been met.
        int mKind = 0;
        std::vector<std::int64_t> mFlat, mRowOffsets, mFaceOffsets;
        std::vector<std::size_t>
            mCells;  // the file block's elements it holds; empty: all, in order
    };
    std::vector<std::pair<int, Block>> blocks;  // connect{k} in numeric order
    std::map<int, std::vector<std::int64_t>> ragged_counts, ragged_faces, face_counts, face_nodes;

    // Region raw material, collected here and turned into regions after the
    // cell blocks are in the mesh -- a Cell/Side region needs global block-major
    // indices, which only exist once the blocks are ordered and added.
    std::vector<std::string> eb_names, ns_names, ss_names;
    std::vector<std::int64_t> eb_ids, ns_ids, ss_ids;
    std::vector<ExoRawAssembly> raw_assemblies;
    std::vector<std::int64_t> node_num_map, elem_num_map;  // global ids, 1-based
    std::map<int, std::vector<std::int64_t>> node_sets;    // set k -> node ids (1-based)
    std::map<int, std::vector<std::int64_t>> side_elems;   // set k -> element ids (1-based)
    std::map<int, std::vector<std::int64_t>> side_sides;   // set k -> Exodus side numbers

    // Per-element attributes, keyed by the same block number `connect{k}` uses.
    // Kept raw here and turned into cell_data once the blocks are ordered, since
    // a cell_data array is per *mesh block position*, not per file block id.
    std::map<int, NDArray> attribs;                        // block k -> (n_el, n_att)
    std::map<int, std::vector<std::string>> attrib_names;  // block k -> per-column names

    // Resolve the requested time step up front, so an out-of-range request
    // fails before any heavy array is decoded rather than midway through.
    const std::vector<double> time_values = exo_time_values(ncid);
    const std::size_t step = rOptions.ResolveTimeStep(time_values.size());

    for (int varid = 0; varid < nvars; ++varid) {
        char namebuf[NC_MAX_NAME + 1] = {0};
        check(nc_inq_varname(ncid, varid, namebuf), "inq_varname");
        std::string key(namebuf);
        std::vector<std::size_t> dims = var_dims(ncid, varid);

        if (key == "info_records") {
            // Provenance strings. NDArray has no string dtype, so these ride the
            // ExodusInfo side channel (MedInfo's pattern) rather than the mesh.
            // Reading them used to throw, which made every file SEACAS/Cubit/
            // Sierra writes unreadable wherever no Python fallback exists.
            std::vector<std::string> recs = read_names(ncid, varid);
            rInfo.mInfoRecords.insert(rInfo.mInfoRecords.end(), recs.begin(), recs.end());
        } else if (key == "qa_records") {
            // (num_qa_rec, four, len_string): four strings per record.
            const std::vector<std::string> recs = read_names(ncid, varid);
            for (std::size_t k = 0; k + 3 < recs.size(); k += 4)
                rInfo.mQaRecords.push_back({recs[k], recs[k + 1], recs[k + 2], recs[k + 3]});
        } else if (key.starts_with("assembly_entity")) {
            // An assembly: its members' ids, `_id`, `_type` and `_name` attributes.
            ExoRawAssembly raw;
            raw.mMembers = read_ints(ncid, varid);
            raw.mId = exo_att_int(ncid, varid, "_id");
            raw.mType = static_cast<int>(exo_att_int(ncid, varid, "_type"));
            raw.mName = exo_att_text(ncid, varid, "_name");
            raw_assemblies.push_back(std::move(raw));
        } else if (key == "eb_names") {
            eb_names = read_names(ncid, varid);
        } else if (key == "ns_names") {
            ns_names = read_names(ncid, varid);
        } else if (key == "ss_names") {
            ss_names = read_names(ncid, varid);
        } else if (key == "node_num_map") {
            node_num_map = read_ints(ncid, varid);
        } else if (key == "elem_num_map") {
            elem_num_map = read_ints(ncid, varid);
        } else if (key == "eb_prop1") {
            eb_ids = read_ints(ncid, varid);
        } else if (key == "ns_prop1") {
            ns_ids = read_ints(ncid, varid);
        } else if (key == "ss_prop1") {
            ss_ids = read_ints(ncid, varid);
        } else if (key.starts_with("node_ns")) {
            node_sets[exo_suffix(key, 7)] = read_ints(ncid, varid);
        } else if (key.starts_with("elem_ss")) {
            side_elems[exo_suffix(key, 7)] = read_ints(ncid, varid);
        } else if (key.starts_with("side_ss")) {
            side_sides[exo_suffix(key, 7)] = read_ints(ncid, varid);
        } else if (key.starts_with("attrib_name")) {
            // Tested before "attrib", which is its prefix.
            attrib_names[exo_suffix(key, 11)] = read_names(ncid, varid);
        } else if (key.starts_with("attrib")) {
            attribs[exo_suffix(key, 6)] =
                read_var(ncid, varid, std::vector<std::size_t>(dims.size(), 0), dims);
        } else if (key.starts_with("ebepecnt")) {
            ragged_counts[exo_suffix(key, 8)] = read_ints(ncid, varid);
        } else if (key.starts_with("fbepecnt")) {
            face_counts[exo_suffix(key, 8)] = read_ints(ncid, varid);
        } else if (key.starts_with("fbconn")) {
            std::vector<std::int64_t> ids = read_ints(ncid, varid);
            for (std::int64_t& v : ids)
                --v;
            const int blk = exo_suffix(key, 6);
            // `(faces, nodes per face)`: a face block of one shape, which has no fbepecnt.
            if (dims.size() == 2)
                face_counts.try_emplace(blk, dims[0], static_cast<std::int64_t>(dims[1]));
            face_nodes[blk] = std::move(ids);
        } else if (key.starts_with("facconn")) {
            // Beside a connect{k}, the faces of ordinary elements, which their nodes give.
            int connect = 0;
            if (nc_inq_varid(ncid, ("connect" + key.substr(7)).c_str(), &connect) == NC_NOERR)
                continue;
            // An NFACED element block: the face ids of every element, resolved below.
            std::vector<std::int64_t> ids = read_ints(ncid, varid);
            for (std::int64_t& v : ids)
                --v;
            const int blk = exo_suffix(key, 7);
            ragged_faces[blk] = std::move(ids);
            Block pending;
            pending.mType = "polyhedron";
            pending.mKind = 4;
            blocks.emplace_back(blk, std::move(pending));
        } else if (key.starts_with("connect")) {
            std::string elem_type = read_att_text(ncid, varid, "elem_type");
            std::transform(elem_type.begin(), elem_type.end(), elem_type.begin(),
                           [](unsigned char c) { return std::toupper(c); });
            if (elem_type == "NSIDED") {
                // The nodes of every element back to back; `ebepecnt{k}` says how many each has.
                std::vector<std::int64_t> ids = read_ints(ncid, varid);
                for (std::int64_t& v : ids)
                    --v;
                Block pending;
                pending.mType = "polygon";
                pending.mKind = 3;
                pending.mFlat = std::move(ids);
                blocks.emplace_back(
                    key.size() > 7 ? static_cast<int>(detail::strtoll_token(key.c_str() + 7)) : 1,
                    std::move(pending));
                continue;
            }
            const std::string cell_type =
                exo_cell_type(elem_type, dims.size() == 2 ? dims[1] : std::size_t{1});
            if (cell_type.empty())
                throw ReadError("Exodus: unknown element type " + elem_type);
            NDArray conn = read_var(ncid, varid, std::vector<std::size_t>(dims.size(), 0), dims);
            // 1-based to 0-based, the dtype switch taken once.
            const std::size_t nconn = conn.Size();
            if (nconn > 0) {
                switch (conn.Dtype()) {
                    case DType::Int32: {
                        std::int32_t* p = conn.As<std::int32_t>();
                        parallel_for_bw(nconn, [&](std::size_t i) { p[i] -= 1; });
                        break;
                    }
                    case DType::Int64: {
                        std::int64_t* p = conn.As<std::int64_t>();
                        parallel_for_bw(nconn, [&](std::size_t i) { p[i] -= 1; });
                        break;
                    }
                    default:
                        throw ReadError("Exodus: unexpected connectivity dtype");
                }
            }
            // The quadratic solids list their nodes in SEACAS's order: the
            // "exodus" entries of the node-ordering registry.
            if (const detail::NodeOrder* order = detail::node_order("exodus", cell_type))
                conn = exo_gather_columns(conn, order->mToMeshio);
            int blk = key.size() > 7 ? static_cast<int>(detail::strtoll_token(key.c_str() + 7)) : 1;
            blocks.emplace_back(blk, Block{cell_type, std::move(conn)});
        } else if (key == "coord") {
            NDArray coord = read_var(ncid, varid, std::vector<std::size_t>(dims.size(), 0), dims);
            std::size_t d = dims.size() >= 1 ? dims[0] : 0;
            std::size_t n = dims.size() >= 2 ? dims[1] : 0;
            NDArray pts(coord.Dtype(), {n, d});
            // (d, n) to (n, d), the dtype switch taken once.
            const auto transpose = [&](auto* pDst, const auto* pSrc) {
                parallel_for_bw(n, [&](std::size_t i) {
                    for (std::size_t c = 0; c < d; ++c)
                        pDst[i * d + c] = pSrc[c * n + i];
                });
            };
            if (coord.Dtype() == DType::Float32)
                transpose(pts.As<float>(), coord.As<float>());
            else
                transpose(pts.As<double>(), coord.As<double>());
            mesh.AssignPoints(std::move(pts));
            have_coord = true;
        } else if (key == "coordx" || key == "coordy" || key == "coordz") {
            int c = key.back() - 'x';
            NDArray v = read_var(ncid, varid, std::vector<std::size_t>(dims.size(), 0), dims);
            if (exact_points == 1 && v.Size() == num_nodes) {
                axes.emplace(c, std::move(v));
                continue;
            }
            const detail::DoubleView vv(v);
            double* xyz = points_xyz.As<double>();
            parallel_for_bw(std::min(num_nodes, v.Size()), [&](std::size_t i) {
                xyz[i * 3 + static_cast<std::size_t>(c)] = vv[i];
            });
        } else if (key == "name_nset_var" || key == "name_sset_var") {
            set_var_names[key == "name_nset_var" ? 0 : 1] = read_names(ncid, varid);
        } else if (key.starts_with("vals_nset_var") || key.starts_with("vals_sset_var")) {
            // `vals_[ns]set_var<v>[ns]s<s>(time_step, entries)`: the selected step's values.
            std::size_t p = 13;
            const std::size_t v_at = p;
            while (p < key.size() && std::isdigit(static_cast<unsigned char>(key[p])))
                ++p;
            if (p == v_at || p + 2 >= key.size() || key[p + 1] != 's')
                continue;
            const int v = static_cast<int>(detail::strtoll_token(key.substr(v_at, p - v_at)));
            const int set_no = static_cast<int>(detail::strtoll_token(key.c_str() + p + 2));
            std::vector<std::size_t> start(dims.size(), 0), count = dims;
            if (!count.empty()) {
                count[0] = 1;
                start[0] = exo_step_offset(step, dims[0], key);
            }
            NDArray values = read_var(ncid, varid, start, count);
            std::vector<std::size_t> shape(dims.begin() + 1, dims.end());
            values.Reshape(shape);
            set_var_values[{key[5] == 'n' ? 0 : 1, v, set_no}] = std::move(values);
        } else if (key == "name_glo_var") {
            global_names = read_names(ncid, varid);
        } else if (key == "vals_glo_var") {
            // (time_step, num_glo_var): the requested step's row of globals.
            std::vector<std::size_t> start(dims.size(), 0), count = dims;
            if (!count.empty()) {
                count[0] = 1;
                start[0] = exo_step_offset(step, dims[0], key);
            }
            NDArray v = read_var(ncid, varid, start, count);
            const detail::DoubleView vv(v);
            global_values.assign(v.Size(), 0.0);
            for (std::size_t i = 0; i < v.Size(); ++i)
                global_values[i] = vv[i];
        } else if (key == "name_nod_var") {
            point_data_names = read_names(ncid, varid);
            point_arrays = exo_read_shapes(ncid, varid, point_data_names);
        } else if (key.starts_with("vals_nod_var")) {
            int idx = key.size() == 12
                          ? 0
                          : static_cast<int>(detail::strtoll_token(key.c_str() + 12)) - 1;
            // dims: (time_step, ...) -> the one requested step
            std::vector<std::size_t> start(dims.size(), 0), count = dims;
            if (!count.empty()) {
                count[0] = 1;
                start[0] = exo_step_offset(step, dims[0], key);
            }
            // The classic layout of the Exodus II 2.x API, one variable for them all:
            // vals_nod_var(time_step, num_nod_var, num_nodes).
            if (key.size() == 12 && dims.size() == 3) {
                count[1] = 1;
                for (std::size_t k = 0; k < dims[1]; ++k) {
                    start[1] = k;
                    NDArray v = read_var(ncid, varid, start, count);
                    v.Reshape({dims[2]});
                    pd.emplace(static_cast<int>(k), std::move(v));
                }
                continue;
            }
            NDArray v = read_var(ncid, varid, start, count);
            std::vector<std::size_t> shape(dims.begin() + 1, dims.end());
            v.Reshape(shape);
            pd.emplace(idx, std::move(v));
        } else if (key == "name_elem_var") {
            cell_data_names = read_names(ncid, varid);
            cell_arrays = exo_read_shapes(ncid, varid, cell_data_names);
        } else if (key.starts_with("vals_elem_var")) {
            // vals_elem_var(\d+)?(eb(\d+))?
            std::string rest = key.substr(13);
            int idx = 0, block = 0;
            std::size_t eb = rest.find("eb");
            std::string first = eb == std::string::npos ? rest : rest.substr(0, eb);
            if (!first.empty())
                idx = static_cast<int>(detail::strtoll_token(first)) - 1;
            if (eb != std::string::npos)
                block = static_cast<int>(detail::strtoll_token(rest.c_str() + eb + 2)) - 1;
            std::vector<std::size_t> start(dims.size(), 0), count = dims;
            if (!count.empty()) {
                count[0] = 1;
                start[0] = exo_step_offset(step, dims[0], key);
            }
            NDArray v = read_var(ncid, varid, start, count);
            std::vector<std::size_t> shape(dims.begin() + 1, dims.end());
            v.Reshape(shape);
            cd[idx].emplace(block, std::move(v));
        }
        // all other variables (time_whole, coor_names, eb_prop1, ...) ignored
    }

    if (!axes.empty()) {
        std::vector<const NDArray*> cols;
        cols.reserve(axes.size());
        for (const auto& [axis, values] : axes)
            cols.push_back(&values);
        mesh.AssignPoints(column_stack(cols));
    } else if (!have_coord) {
        mesh.AssignPoints(std::move(points_xyz));
    }

    // Resolve the NSIDED and NFACED placeholders now that every variable has been read.
    {
        std::vector<std::vector<std::int64_t>> face_rows;  // the face blocks' faces, in block order
        for (const auto& [j, nodes] : face_nodes) {
            const auto cit = face_counts.find(j);
            if (cit == face_counts.end())
                throw ReadError("Exodus: face block " + std::to_string(j) + " has no fbepecnt" +
                                std::to_string(j));
            std::size_t at = 0;
            for (const std::int64_t count : cit->second) {
                if (count < 0 || at + static_cast<std::size_t>(count) > nodes.size())
                    throw ReadError("Exodus: fbepecnt" + std::to_string(j) +
                                    " does not add up to fbconn" + std::to_string(j));
                face_rows.emplace_back(nodes.begin() + static_cast<std::int64_t>(at),
                                       nodes.begin() + static_cast<std::int64_t>(at) + count);
                at += static_cast<std::size_t>(count);
            }
        }
        std::vector<std::pair<int, Block>> resolved;
        for (auto& [blk, block] : blocks) {
            if (block.mKind < 3) {
                resolved.emplace_back(blk, std::move(block));
                continue;
            }
            const auto cit = ragged_counts.find(blk);
            if (cit == ragged_counts.end())
                throw ReadError("Exodus: ragged block " + std::to_string(blk) + " has no ebepecnt" +
                                std::to_string(blk));
            const std::vector<std::int64_t>& per_element = cit->second;
            if (block.mKind == 3) {
                Block out;
                out.mType = "polygon";
                out.mKind = 1;
                out.mRowOffsets.push_back(0);
                std::size_t at = 0;
                for (const std::int64_t count : per_element) {
                    if (count < 0 || at + static_cast<std::size_t>(count) > block.mFlat.size())
                        throw ReadError("Exodus: ebepecnt" + std::to_string(blk) +
                                        " does not add up to connect" + std::to_string(blk));
                    out.mFlat.insert(out.mFlat.end(),
                                     block.mFlat.begin() + static_cast<std::int64_t>(at),
                                     block.mFlat.begin() + static_cast<std::int64_t>(at) + count);
                    at += static_cast<std::size_t>(count);
                    out.mRowOffsets.push_back(static_cast<std::int64_t>(out.mFlat.size()));
                }
                resolved.emplace_back(blk, std::move(out));
                continue;
            }
            const std::vector<std::int64_t>& ids = ragged_faces[blk];
            std::vector<std::int64_t> flat, rows{0}, faces{0};
            std::size_t at = 0;
            for (const std::int64_t count : per_element) {
                if (count < 0 || at + static_cast<std::size_t>(count) > ids.size())
                    throw ReadError("Exodus: ebepecnt" + std::to_string(blk) +
                                    " does not add up to facconn" + std::to_string(blk));
                for (std::int64_t q = 0; q < count; ++q) {
                    const std::int64_t id = ids[at + static_cast<std::size_t>(q)];
                    if (id < 0 || static_cast<std::size_t>(id) >= face_rows.size())
                        throw ReadError("Exodus: facconn" + std::to_string(blk) +
                                        " names a face the file does not have");
                    const auto& face = face_rows[static_cast<std::size_t>(id)];
                    flat.insert(flat.end(), face.begin(), face.end());
                    rows.push_back(static_cast<std::int64_t>(flat.size()));
                }
                at += static_cast<std::size_t>(count);
                faces.push_back(static_cast<std::int64_t>(rows.size() - 1));
            }
            for (auto& g : detail::group_polyhedra_by_node_count(std::move(flat), std::move(rows),
                                                                 std::move(faces))) {
                Block out;
                if (g.mCells.size() != per_element.size())
                    out.mCells = std::move(g.mCells);
                out.mType = "polyhedron" + std::to_string(g.mNodeCount);
                out.mKind = 2;
                out.mFlat = std::move(g.mFlat);
                out.mRowOffsets = std::move(g.mRowOffsets);
                out.mFaceOffsets = std::move(g.mFaceOffsets);
                resolved.emplace_back(blk, std::move(out));
            }
        }
        blocks = std::move(resolved);
    }

    std::stable_sort(blocks.begin(), blocks.end(),
                     [](const auto& a, const auto& b) { return a.first < b.first; });
    std::vector<std::string> block_types;
    std::vector<int> block_keys;  // the file's block number per mesh block position
    ExoElementOrder order;
    block_types.reserve(blocks.size());
    block_keys.reserve(blocks.size());
    for (auto& b : blocks) {
        block_types.push_back(b.second.mType);
        block_keys.push_back(b.first);
        order.mBlockCells.push_back(std::move(b.second.mCells));
        if (b.second.mKind == 1)
            mesh.AddPolygonBlock(b.second.mType, std::move(b.second.mFlat),
                                 std::move(b.second.mRowOffsets));
        else if (b.second.mKind == 2)
            mesh.AddPolyhedronBlock(b.second.mType, std::move(b.second.mFlat),
                                    std::move(b.second.mRowOffsets),
                                    std::move(b.second.mFaceOffsets));
        else
            mesh.AddCellBlock(b.second.mType, std::move(b.second.mData));
    }

    order.Resolve(mesh, block_keys);

    exo_add_regions(mesh, block_types, block_keys, order, eb_names, eb_ids, ns_names, ns_ids,
                    node_sets, ss_names, ss_ids, side_elems, side_sides);
    rInfo.mAssemblies = exo_resolve_assemblies(raw_assemblies, eb_names, eb_ids, ns_names, ns_ids,
                                               ss_names, ss_ids);
    exo_add_assembly_regions(mesh, rInfo.mAssemblies);
    exo_add_attributes(mesh, block_keys, order, attribs, attrib_names);

    // Point data with X/Y/Z + _R/_Z recombination.
    for (std::size_t k = 0; k < point_data_names.size(); ++k)
        if (!pd.contains(static_cast<int>(k)))
            throw ReadError("Exodus: no values for the nodal variable '" + point_data_names[k] +
                            "'");
    // The arrays this library split itself first, each as it was.
    for (auto a = point_arrays.rbegin(); a != point_arrays.rend(); ++a) {
        std::vector<const NDArray*> cols;
        for (std::size_t c = 0; c < a->mCount; ++c)
            cols.push_back(&pd.at(static_cast<int>(a->mFirst + c)));
        mesh.AddPointData(a->mName, exo_join_components(cols, a->mTrailing));
        const auto first = static_cast<std::ptrdiff_t>(a->mFirst);
        const auto count = static_cast<std::ptrdiff_t>(a->mCount);
        point_data_names.erase(point_data_names.begin() + first,
                               point_data_names.begin() + first + count);
        std::map<int, NDArray> rest;  // the variables renumbered to the names left
        for (auto& [index, values] : pd) {
            if (index < first)
                rest.emplace(index, std::move(values));
            else if (index >= first + count)
                rest.emplace(index - static_cast<int>(count), std::move(values));
        }
        pd = std::move(rest);
    }
    if (!point_data_names.empty()) {
        Categorized cat = categorize(point_data_names);
        for (const auto& kv : cat.mSingle)
            mesh.AddPointData(kv.first, std::move(pd.at(kv.second)));
        for (std::size_t i = 0; i < cat.mDoubleIdx.size(); ++i)
            mesh.AddPointData(cat.mDoubleName[i], column_stack({&pd.at(cat.mDoubleIdx[i][0]),
                                                                &pd.at(cat.mDoubleIdx[i][1])}));
        for (std::size_t i = 0; i < cat.mTripleIdx.size(); ++i)
            mesh.AddPointData(cat.mTripleName[i], column_stack({&pd.at(cat.mTripleIdx[i][0]),
                                                                &pd.at(cat.mTripleIdx[i][1]),
                                                                &pd.at(cat.mTripleIdx[i][2])}));
    }

    std::map<int, std::vector<std::size_t>> cell_trailing;
    for (const ExoArray& a : cell_arrays) {
        const int first = static_cast<int>(a.mFirst);
        std::map<int, NDArray> joined;
        for (const int key : block_keys) {
            std::vector<const NDArray*> cols;
            for (std::size_t c = 0; c < a.mCount; ++c) {
                const auto variable = cd.find(first + static_cast<int>(c));
                if (variable == cd.end() || !variable->second.contains(key - 1))
                    break;
                cols.push_back(&variable->second.at(key - 1));
            }
            if (cols.size() == a.mCount)
                joined.try_emplace(key - 1, exo_join_components(cols, a.mTrailing));
        }
        if (joined.empty())
            continue;
        for (std::size_t c = 0; c < a.mCount; ++c)
            cd.erase(first + static_cast<int>(c));
        cd.emplace(first, std::move(joined));
        cell_data_names[a.mFirst] = a.mName;
        cell_trailing.emplace(first, a.mTrailing);
    }
    // Cell data, one variable per element variable and block. A variable a block does not
    // have (a zero of `elem_var_tab`) is NaN there.
    for (const auto& r_variable : cd) {
        // Not a structured binding: Clang cannot capture one under OpenMP.
        const auto index = r_variable.first;
        const auto& of_block = r_variable.second;
        if (index < 0 || static_cast<std::size_t>(index) >= cell_data_names.size())
            continue;
        // The component count comes from the variable's own trailing dimensions:
        // standard Exodus element variables are scalar per element, meshio++'s
        // own writer emits the trailing dims, as the nodal path does.
        const NDArray& first = of_block.begin()->second;
        std::size_t ncomp = 1;
        for (std::size_t d = 1; d < first.Shape().size(); ++d)
            ncomp *= first.Shape()[d];
        const bool floating = first.Dtype() == DType::Float32 || first.Dtype() == DType::Float64;
        const bool keep = std::all_of(block_keys.begin(), block_keys.end(), [&](int Key) {
            const auto it = of_block.find(Key - 1);
            return it == of_block.end() ? floating : it->second.Dtype() == first.Dtype();
        });
        const DType dt = keep ? first.Dtype() : DType::Float64;  // NaN needs a floating type
        std::vector<NDArray> out_blocks;
        for (std::size_t b = 0; b < block_keys.size(); ++b) {
            const std::size_t n = mesh.Cells(b).NumCells();
            std::vector<std::size_t> shape{n};
            if (const auto t = cell_trailing.find(index); t != cell_trailing.end())
                shape.insert(shape.end(), t->second.begin(), t->second.end());
            else if (ncomp > 1)
                shape.push_back(ncomp);
            NDArray out(dt, shape);
            const auto it = of_block.find(block_keys[b] - 1);
            detail::dispatch_dtype(dt, [&]<class T>() {
                T* dst = out.As<T>();
                if (it == of_block.end()) {
                    std::fill(dst, dst + out.Size(), std::numeric_limits<T>::quiet_NaN());
                    return;
                }
                if (it->second.Size() != order.mFileCells.at(block_keys[b]) * ncomp)
                    throw ReadError("Exodus: the values of element variable '" +
                                    cell_data_names[static_cast<std::size_t>(index)] +
                                    "' do not fit block " + std::to_string(block_keys[b]));
                const auto gather = [&](const auto& rSource) {
                    for (std::size_t c = 0; c < n; ++c)
                        for (std::size_t q = 0, at = order.Row(b, c) * ncomp; q < ncomp; ++q)
                            dst[c * ncomp + q] = static_cast<T>(rSource[at + q]);
                };
                if (it->second.Dtype() == dt)
                    gather(it->second.As<T>());
                else
                    gather(detail::DoubleView(it->second));
            });
            out_blocks.push_back(std::move(out));
        }
        mesh.AddCellData(cell_data_names[static_cast<std::size_t>(index)], std::move(out_blocks));
    }

    // The number maps as the global ids of doc/ghosts.md: `global:node_id` per point and
    // `global:cell_id` per cell, block-major as `elem_num_map` is. An identity map is not kept.
    if (rOptions.WantsAnyData()) {
        if (rOptions.WantsArray(detail::kGlobalNodeId)) {
            NDArray ids = exo_number_map(node_num_map, mesh.NumPoints());
            if (ids.Size() > 0)
                mesh.AddPointData(detail::kGlobalNodeId, std::move(ids));
        }
        std::size_t total_cells = 0;
        for (const auto cb : mesh.CellRange())
            total_cells += cb.NumCells();
        if (rOptions.WantsArray(detail::kGlobalCellId)) {
            NDArray ids = exo_number_map(elem_num_map, total_cells);
            if (ids.Size() > 0) {
                std::vector<NDArray> per_block;
                std::size_t at = 0;
                for (const auto cb : mesh.CellRange()) {
                    NDArray b(DType::Int64, {cb.NumCells()});
                    for (std::size_t c = 0; c < cb.NumCells(); ++c)
                        b.As<std::int64_t>()[c] =
                            ids.As<std::int64_t>()[order.mFileBase[at] + order.Row(at, c)];
                    ++at;
                    per_block.push_back(std::move(b));
                }
                mesh.AddCellData(detail::kGlobalCellId, std::move(per_block));
            }
        }
    }

    // The time of the step actually returned, so the writer's
    // `field_data["exodus:time"]` closes into a round trip rather than being
    // write-only. `read_metadata` still owns the *whole* list of steps -- this
    // is the one value this mesh is a snapshot at.
    if (step < time_values.size()) {
        NDArray tv(DType::Float64, {1});
        *reinterpret_cast<double*>(tv.Data()) = time_values[step];
        mesh.AddFieldData("exodus:time", std::move(tv));
    }
    // Set variables: a value per node (or side) of a set, in the set's own order, under the
    // set's name as the regions use it.
    for (auto& [id, values] : set_var_values) {
        const int kind = id[0], var = id[1], set_no = id[2];
        const std::vector<std::string>& names = set_var_names[static_cast<std::size_t>(kind)];
        if (var < 1 || static_cast<std::size_t>(var) > names.size() || set_no < 1)
            continue;
        const std::string set_name =
            kind == 0
                ? exo_group_name(ns_names, ns_ids, static_cast<std::size_t>(set_no - 1), "Nodeset")
                : exo_group_name(ss_names, ss_ids, static_cast<std::size_t>(set_no - 1), "Sideset");
        mesh.AddFieldData(std::string("exodus:") + (kind == 0 ? "nset:" : "sset:") + set_name +
                              ":" + names[static_cast<std::size_t>(var - 1)],
                          std::move(values));
    }
    // Global variables (MOOSE's postprocessor values): one scalar each.
    for (std::size_t g = 0; g < global_names.size() && g < global_values.size(); ++g) {
        NDArray gv(DType::Float64, {1});
        *gv.As<double>() = global_values[g];
        mesh.AddFieldData("exodus:global:" + global_names[g], std::move(gv));
    }
    // User title attribute (skip the default meshio++ provenance banner).
    {
        std::size_t title_len = 0;
        if (nc_inq_attlen(ncid, NC_GLOBAL, "title", &title_len) == NC_NOERR && title_len > 0) {
            const std::string title = read_att_text(ncid, NC_GLOBAL, "title");
            if (!title.empty() && !title.starts_with("Written by meshio++") &&
                !title.starts_with("Created by meshio++")) {
                detail::set_field_string(mesh, "title", title);
            }
        }
    }

    return mesh;
}

}  // namespace

Mesh read_exodus(const std::string& rPath, const ReadOptions& rOptions) {
    detail::LibraryLock lock;
    // The provenance strings have nowhere to go on this path -- the flat
    // bindings have no `info` slot. Dropping them is what `registry.cpp` already
    // does for MedInfo, and is not a reason to fail the read.
    ExodusInfo info;
    return read_exodus(rPath, info, rOptions);
}

MeshMetadata read_exodus_metadata(const std::string& rPath, const ReadOptions& rOptions) {
    detail::LibraryLock lock;
    // No native cheap path yet: Exodus's counts live in dimensions that would be
    // cheap to walk, but the cell-block *types* come from per-variable
    // `elem_type` attributes, so a summary still has to visit every connect{k}.
    // What this override does buy is `mTimeValues`, which a full read discards
    // and which is the only way to discover how many steps `mTimeStep` may name.
    ExodusInfo info;
    MeshMetadata meta = metadata_from_mesh(read_exodus(rPath, info, rOptions));
    meta.mFellBackToFullRead = true;

    const int ncid = detail::nc::open_read(rPath, "Exodus/netCDF");
    struct Closer {
        int mId;
        ~Closer() { nc_close(mId); }
    } closer{ncid};
    meta.mTimeValues = exo_time_values(ncid);
    // Exodus is the one format whose provenance block is NOT in the file's
    // head bytes -- it rides the netCDF `title` global attribute -- so the
    // generic scanner in `registry_read_metadata` cannot see it. Read it here,
    // where the file is already open for the time values, and hand it to the
    // same scanner so the two paths agree on what counts as a block.
    {
        // Probe first: `read_att_text` throws on a missing attribute, and a
        // file with no `title` is an ordinary case, not an error.
        std::size_t title_len = 0;
        if (nc_inq_attlen(ncid, NC_GLOBAL, "title", &title_len) == NC_NOERR) {
            detail::ProvenanceReadResult found =
                detail::scan_provenance_text(read_att_text(ncid, NC_GLOBAL, "title"));
            meta.mProvenance = std::move(found.mLines);
            meta.mProvenanceRecognised = found.mRecognised;
        }
    }
    return meta;
}

namespace {

struct ExoWriteSet {
    std::string mName;
    std::int64_t mId;
    std::vector<long long> mEntities;
    std::vector<long long> mSides;
};

template <class M>
std::vector<ExoWriteSet> exo_write_sets(const M& rMesh, RegionKind Kind,
                                        const std::vector<std::string>& rSkip = {}) {
    std::vector<const Region*> regions;
    std::unordered_set<std::int64_t> ids;
    for (std::size_t i = 0; i < rMesh.NumRegions(); ++i) {
        const Region& region = rMesh.Region(i);
        if (region.mKind != Kind)
            continue;
        // An assembly's region (roadmap 8.5) goes back as the assembly, not as a set.
        if (std::find(rSkip.begin(), rSkip.end(), region.mName) != rSkip.end())
            continue;
        if (region.mName.find('\0') != std::string::npos)
            throw WriteError("Exodus: set names cannot contain NUL characters");
        if (region.mTag >= 0 && !ids.insert(region.mTag).second)
            throw WriteError("Exodus: duplicate set id " + std::to_string(region.mTag));
        regions.push_back(&region);
    }
    std::sort(regions.begin(), regions.end(),
              [](const Region* pA, const Region* pB) { return pA->Key() < pB->Key(); });
    const auto bases = detail::block_bases(rMesh);
    std::int64_t next_id = 1;
    std::vector<ExoWriteSet> sets;
    for (const Region* region : regions) {
        while (ids.count(next_id))
            ++next_id;
        const auto id = region->mTag >= 0 ? region->mTag : next_id;
        ids.insert(id);
        ExoWriteSet set{region->mName, id, {}, {}};
        const auto* entries = region->Entries();
        for (std::size_t i = 0; i < region->NumEntries(); ++i) {
            const auto entity = entries[i * region->Stride()];
            if (Kind == RegionKind::Point) {
                if (entity < 0 || static_cast<std::size_t>(entity) >= rMesh.NumPoints())
                    throw WriteError("Exodus: node set '" + region->mName +
                                     "' has an invalid point");
            } else {
                const auto [block, row] = detail::global_to_block_row(bases, entity);
                (void)row;
                if (block == static_cast<std::size_t>(-1))
                    throw WriteError("Exodus: side set '" + region->mName +
                                     "' has an invalid cell");
                const auto facet = entries[2 * i + 1];
                int side = 1;
                while (exo_face_index(rMesh.Cells(block).Type(), side) >= 0 &&
                       exo_face_index(rMesh.Cells(block).Type(), side) != facet)
                    ++side;
                if (exo_face_index(rMesh.Cells(block).Type(), side) < 0)
                    throw WriteError("Exodus: side set '" + region->mName +
                                     "' has an unsupported facet");
                set.mSides.push_back(side);
            }
            set.mEntities.push_back(entity + 1);
        }
        sets.push_back(std::move(set));
    }
    return sets;
}

void exo_put_sets(int Ncid, int StringDim, const std::vector<ExoWriteSet>& rSets, bool Sides) {
    if (rSets.empty())
        return;
    const std::string prefix = Sides ? "ss" : "ns";
    int dim = 0, prop = 0, names = 0, status = 0;
    check(nc_def_dim(Ncid, Sides ? "num_side_sets" : "num_node_sets", rSets.size(), &dim),
          "set count", true);
    check(nc_def_var(Ncid, (prefix + "_prop1").c_str(), NC_INT64, 1, &dim, &prop), "set ids", true);
    check(nc_put_att_text(Ncid, prop, "name", 2, "ID"), "set id property", true);
    check(nc_def_var(Ncid, (prefix + "_status").c_str(), NC_INT, 1, &dim, &status), "set status",
          true);
    const int dims[] = {dim, StringDim};
    check(nc_def_var(Ncid, (prefix + "_names").c_str(), NC_CHAR, 2, dims, &names), "set names",
          true);
    for (std::size_t i = 0; i < rSets.size(); ++i) {
        const auto& set = rSets[i];
        const long long id = set.mId;
        const int active = !set.mEntities.empty();
        check(nc_put_var1_longlong(Ncid, prop, &i, &id), "set id", true);
        check(nc_put_var1_int(Ncid, status, &i, &active), "set status", true);
        const std::size_t start[] = {i, 0}, count[] = {1, set.mName.size()};
        if (!set.mName.empty())
            check(nc_put_vara_text(Ncid, names, start, count, set.mName.data()), "set name", true);
        const auto suffix = std::to_string(i + 1);
        int entry_dim = 0, var = 0;
        const std::string entry_name = (Sides ? "num_side_ss" : "num_nod_ns") + suffix;
        check(nc_def_dim(Ncid, entry_name.c_str(), set.mEntities.size(), &entry_dim), "set size",
              true);
        const std::string entity_name = (Sides ? "elem_ss" : "node_ns") + suffix;
        check(nc_def_var(Ncid, entity_name.c_str(), NC_INT64, 1, &entry_dim, &var), "set entries",
              true);
        if (!set.mEntities.empty())
            check(nc_put_var_longlong(Ncid, var, set.mEntities.data()), "set entries", true);
        if (Sides) {
            check(nc_def_var(Ncid, ("side_ss" + suffix).c_str(), NC_INT64, 1, &entry_dim, &var),
                  "set sides", true);
            if (!set.mSides.empty())
                check(nc_put_var_longlong(Ncid, var, set.mSides.data()), "set sides", true);
        }
    }
}

}  // namespace

namespace {

/// `node_num_map` (from `global:node_id`) and `elem_num_map` (from `global:cell_id`, block-major
/// as the file numbers elements), each only when the mesh carries the array with one integer per
/// point or cell; the reader's twin is `exo_number_map`.
bool exo_integer(DType Dt) {
    return Dt != DType::Float32 && Dt != DType::Float64;
}

template <class M>
void exo_write_number_map(int Ncid, const M& rMesh, int NodeDim, int ElemDim) {
    const auto put = [&](const char* pVar, int Dim, const std::vector<std::int64_t>& rIds) {
        bool fits = true;
        for (const std::int64_t v : rIds)
            fits = fits && v >= std::numeric_limits<std::int32_t>::min() &&
                   v <= std::numeric_limits<std::int32_t>::max();
        int var = 0;
        check(nc_def_var(Ncid, pVar, fits ? NC_INT : NC_INT64, 1, &Dim, &var), pVar, true);
        if (rIds.empty())
            return;
        if (fits) {
            std::vector<int> narrow(rIds.begin(), rIds.end());
            check(nc_put_var_int(Ncid, var, narrow.data()), pVar, true);
        } else {
            std::vector<long long> wide(rIds.begin(), rIds.end());
            check(nc_put_var_longlong(Ncid, var, wide.data()), pVar, true);
        }
    };
    if (rMesh.HasPointData(detail::kGlobalNodeId)) {
        const NDArray& a = rMesh.PointData(detail::kGlobalNodeId);
        if (a.Size() == rMesh.NumPoints() && exo_integer(a.Dtype())) {
            std::vector<std::int64_t> ids(a.Size());
            for (std::size_t i = 0; i < ids.size(); ++i)
                ids[i] = detail::read_int(a, i);
            put("node_num_map", NodeDim, ids);
        }
    }
    if (rMesh.HasCellData(detail::kGlobalCellId) &&
        rMesh.CellDataNumBlocks(detail::kGlobalCellId) == rMesh.NumCellBlocks()) {
        std::vector<std::int64_t> ids;
        bool ok = true;
        for (std::size_t b = 0; b < rMesh.NumCellBlocks() && ok; ++b) {
            const NDArray& a = rMesh.CellData(detail::kGlobalCellId, b);
            ok = a.Size() == rMesh.Cells(b).NumCells() && exo_integer(a.Dtype());
            for (std::size_t i = 0; ok && i < a.Size(); ++i)
                ids.push_back(detail::read_int(a, i));
        }
        if (ok)
            put("elem_num_map", ElemDim, ids);
    }
}

/// The assemblies as `assembly_entity<id>` variables (SEACAS's layout: the
/// members' ids over `num_entity_assembly<id>`, `_id`, `_type`, `_name` and
/// `_typename` attributes), their member names mapped to the ids this write gives
/// the blocks and sets; a name that is not one is dropped with a warning, and an
/// assembly left empty is not written (Exodus refuses one). Twin of
/// `_write_assemblies`.
void exo_put_assemblies(int Ncid, const std::vector<ExoWriteSet>& rNodeSets,
                        const std::vector<ExoWriteSet>& rSideSets,
                        const std::vector<ExodusAssembly>& rAssemblies,
                        const std::vector<std::string>& rBlockNames) {
    std::size_t dropped = 0;
    for (const ExodusAssembly& a : rAssemblies) {
        std::vector<long long> ids;
        for (const std::string& m : a.mMembers) {
            bool found = false;
            if (a.mType == 1) {
                for (std::size_t k = 0; k < rBlockNames.size() && !found; ++k)
                    if (rBlockNames[k] == m ||
                        (rBlockNames[k].empty() && m == "Block " + std::to_string(k))) {
                        ids.push_back(static_cast<long long>(k));
                        found = true;
                    }
            } else if (a.mType == 2 || a.mType == 3) {
                for (const ExoWriteSet& set : a.mType == 2 ? rNodeSets : rSideSets)
                    if (!found && set.mName == m) {
                        ids.push_back(set.mId);
                        found = true;
                    }
            } else if (a.mType == 16) {
                for (const ExodusAssembly& other : rAssemblies)
                    if (!found && other.mName == m) {
                        ids.push_back(other.mId);
                        found = true;
                    }
            }
            dropped += found ? 0 : 1;
        }
        if (ids.empty()) {
            log::warn("Exodus: assembly '{}' has no member this mesh holds; not written", a.mName);
            continue;
        }
        const std::string id = std::to_string(a.mId);
        int dim = 0, var = 0;
        check(nc_def_dim(Ncid, ("num_entity_assembly" + id).c_str(), ids.size(), &dim),
              "assembly dim", true);
        check(nc_def_var(Ncid, ("assembly_entity" + id).c_str(), NC_INT64, 1, &dim, &var),
              "assembly", true);
        const long long aid = a.mId;
        check(nc_put_att_longlong(Ncid, var, "_id", NC_INT64, 1, &aid), "assembly id", true);
        check(nc_put_att_int(Ncid, var, "_type", NC_INT, 1, &a.mType), "assembly type", true);
        check(nc_put_att_text(Ncid, var, "_name", a.mName.size() + 1, a.mName.c_str()),
              "assembly name", true);
        const std::string_view type_name = a.mType == 1    ? "element block"
                                           : a.mType == 2  ? "node set"
                                           : a.mType == 3  ? "side set"
                                           : a.mType == 16 ? "assembly"
                                                           : "unknown";
        check(nc_put_att_text(Ncid, var, "_typename", type_name.size() + 1, type_name.data()),
              "assembly typename", true);
        check(nc_put_var_longlong(Ncid, var, ids.data()), "assembly members", true);
    }
    if (dropped)
        log::warn("Exodus: {} assembly member(s) name no block or set of this mesh; dropped",
                  dropped);
}

/// `info_records` (80 bytes each) and `qa_records` (four strings of at most 32
/// bytes each); nothing is defined when there are none. Twin of
/// `_write_info_records` and `_write_qa_records`.
void exo_write_records(int Ncid, int LineDim, int FourDim, int StringDim, std::size_t StringSize,
                       const ExodusInfo& rInfo) {
    const auto put = [&](int Var, std::size_t Row, std::size_t Col, const std::string& rText,
                         std::size_t Max, bool Qa) {
        const std::size_t n = std::min(rText.size(), Max);
        if (n == 0)
            return;
        std::size_t start[3] = {Row, Qa ? Col : 0, 0};
        std::size_t count[3] = {1, Qa ? 1 : n, n};
        check(nc_put_vara_text(Ncid, Var, start, count, rText.data()), "records", true);
    };
    if (!rInfo.mInfoRecords.empty()) {
        int dim = 0, var = 0;
        check(nc_def_dim(Ncid, "num_info", rInfo.mInfoRecords.size(), &dim), "num_info", true);
        int dims[2] = {dim, LineDim};
        check(nc_def_var(Ncid, "info_records", NC_CHAR, 2, dims, &var), "info_records", true);
        for (std::size_t k = 0; k < rInfo.mInfoRecords.size(); ++k)
            put(var, k, 0, rInfo.mInfoRecords[k], 80, false);
    }
    if (!rInfo.mQaRecords.empty()) {
        int dim = 0, var = 0;
        check(nc_def_dim(Ncid, "num_qa_rec", rInfo.mQaRecords.size(), &dim), "num_qa_rec", true);
        int dims[3] = {dim, FourDim, StringDim};
        check(nc_def_var(Ncid, "qa_records", NC_CHAR, 3, dims, &var), "qa_records", true);
        for (std::size_t k = 0; k < rInfo.mQaRecords.size(); ++k)
            for (std::size_t c = 0; c < 4; ++c)
                put(var, k, c, rInfo.mQaRecords[k][c], std::min<std::size_t>(32, StringSize - 1),
                    true);
    }
}

/// The coordinates of points `Row`..., an axis to a variable.
void exo_put_points(int Ncid, const std::vector<int>& rAxes, std::size_t Row,
                    const NDArray& rPoints) {
    if (rPoints.Size() == 0)
        return;
    const std::size_t n = rPoints.Shape()[0], dim = detail::cols(rPoints);
    NDArray column(rPoints.Dtype(), {n});
    for (std::size_t c = 0; c < rAxes.size(); ++c) {
        detail::dispatch_dtype(rPoints.Dtype(), [&]<class T>() {
            const T* src = rPoints.As<T>();
            T* dst = column.As<T>();
            for (std::size_t i = 0; i < n; ++i)
                dst[i] = src[(i * dim) + c];
        });
        check(nc_put_vara(Ncid, rAxes[c], &Row, &n, column.Data()), "coord", true);
    }
}

/// The coordinate variables of a large-model file, one per dimension.
constexpr std::array<const char*, 3> kExoAxes = {"coordx", "coordy", "coordz"};

/// Values per row of an array: the product of its trailing dimensions.
std::size_t exo_num_components(const std::vector<std::size_t>& rShape) {
    std::size_t n = 1;
    for (std::size_t d = 1; d < rShape.size(); ++d)
        n *= rShape[d];
    return n;
}

/// The arrays of one kind (nodal or element) as the variables they are written as.
struct ExoVariables {
    std::vector<std::string> mNames;     ///< by variable
    std::vector<long long> mShapes;      ///< the `meshio_shapes` attribute
    std::vector<std::size_t> mFirst{0};  ///< by array: its first variable

    void Add(const std::string& rName, const std::vector<std::size_t>& rShape) {
        const std::size_t n = exo_num_components(rShape);
        if (rShape.size() > 1) {
            mShapes.push_back(static_cast<long long>(mNames.size()));
            mShapes.push_back(static_cast<long long>(rShape.size() - 1));
            for (std::size_t d = 1; d < rShape.size(); ++d)
                mShapes.push_back(static_cast<long long>(rShape[d]));
        }
        const std::vector<std::size_t> trailing(
            rShape.begin() + std::min<std::ptrdiff_t>(1, std::ssize(rShape)), rShape.end());
        for (std::size_t c = 0; c < n; ++c)
            mNames.push_back(rName + exo_component_suffix(trailing, c));
        mFirst.push_back(mNames.size());
    }

    /// The name variable `pVar` over the new dimension `pDim`, and its attribute.
    int Define(int Ncid, const char* pDim, const char* pVar, int StringDim) const {
        int dim = 0, var = 0;
        check(nc_def_dim(Ncid, pDim, mNames.size(), &dim), pDim, true);
        const int dims[2] = {dim, StringDim};
        check(nc_def_var(Ncid, pVar, NC_CHAR, 2, dims, &var), pVar, true);
        if (!mShapes.empty())
            check(nc_put_att_longlong(Ncid, var, kExoShapes, NC_INT64, mShapes.size(),
                                      mShapes.data()),
                  kExoShapes, true);
        for (std::size_t k = 0; k < mNames.size(); ++k) {
            const std::size_t start[2] = {k, 0}, count[2] = {1, mNames[k].size()};
            if (count[1] > 0)
                check(nc_put_vara_text(Ncid, var, start, count, mNames[k].c_str()), pVar, true);
        }
        return dim;
    }
};

/// Rows `Row`... of one step of an array, each component to its variable.
void exo_put_components(int Ncid, const std::vector<int>& rVars, std::size_t Step, std::size_t Row,
                        const NDArray& rData, const char* pWhat) {
    if (rData.Size() == 0)
        return;
    const std::size_t rows = rData.Shape()[0], ncomp = rVars.size();
    const std::size_t start[2] = {Step, Row}, count[2] = {1, rows};
    if (ncomp == 1) {
        check(nc_put_vara(Ncid, rVars[0], start, count, rData.Data()), pWhat, true);
        return;
    }
    NDArray column(rData.Dtype(), {rows});
    for (std::size_t c = 0; c < ncomp; ++c) {
        detail::dispatch_dtype(rData.Dtype(), [&]<class T>() {
            const T* src = rData.As<T>();
            T* dst = column.As<T>();
            for (std::size_t r = 0; r < rows; ++r)
                dst[r] = src[(r * ncomp) + c];
        });
        check(nc_put_vara(Ncid, rVars[c], start, count, column.Data()), pWhat, true);
    }
}

/// `<prefix><k+1><suffix>(time_step, entries)` for the variables [First, Last).
std::vector<int> exo_def_components(int Ncid, const std::string& rPrefix, std::size_t First,
                                    std::size_t Last, const std::string& rSuffix, DType Type,
                                    int TimeDim, int EntryDim) {
    std::vector<int> vars;
    const int dims[2] = {TimeDim, EntryDim};
    for (std::size_t k = First; k < Last; ++k) {
        const std::string name = rPrefix + std::to_string(k + 1) + rSuffix;
        int var = 0;
        check(nc_def_var(Ncid, name.c_str(), nc_type_of(Type), 2, dims, &var), name.c_str(), true);
        check(nc_def_var_fill(Ncid, var, NC_NOFILL, nullptr), "nofill", true);
        vars.push_back(var);
    }
    return vars;
}

/// Cells as Exodus stores them: 1-based, in SEACAS's node order.
NDArray exo_file_conn(const std::string& rType, const NDArray& rConn) {
    NDArray shifted(rConn.Dtype(), rConn.Shape());
    const detail::NodeOrder* order = detail::node_order("exodus", rType);
    const std::vector<int>* perm =
        order && order->mFromMeshio.size() == detail::cols(rConn) ? &order->mFromMeshio : nullptr;
    const std::size_t ncols = detail::cols(rConn);
    // Exodus is 1-based, in SEACAS's node order; the dtype switch taken once.
    const std::size_t nconn = rConn.Size();
    if (nconn > 0) {
        const detail::Int64View cv(rConn);
        auto src = [&](std::size_t i) {
            return perm ? (i / ncols) * ncols + static_cast<std::size_t>((*perm)[i % ncols]) : i;
        };
        switch (shifted.Dtype()) {
            case DType::Int32: {
                std::int32_t* p = shifted.As<std::int32_t>();
                parallel_for_bw(nconn, [&](std::size_t i) {
                    p[i] = static_cast<std::int32_t>(cv[src(i)] + 1);
                });
                break;
            }
            case DType::Int64: {
                std::int64_t* p = shifted.As<std::int64_t>();
                parallel_for_bw(nconn, [&](std::size_t i) { p[i] = cv[src(i)] + 1; });
                break;
            }
            default:
                throw WriteError("Exodus: unexpected connectivity dtype");
        }
    }
    return shifted;
}

/// The variables a declared mesh's rows go to, once `exo_write_file` has defined
/// everything and written the rest.
struct ExoStreamVars {
    int mNcid = -1;  ///< left open
    std::vector<int> mCoord;                              ///< by dimension
    std::vector<int> mConnect;                            ///< by block
    std::vector<std::vector<int>> mNodal;                 ///< by point data array
    std::vector<std::vector<std::vector<int>>> mElement;  ///< by cell data array, then block
};

/// The mesh's assemblies, or those its regions describe.
template <class M>
std::vector<ExodusAssembly> exo_assemblies_for_write(const M& rMesh, const ExodusInfo* pInfo) {
    return pInfo && !pInfo->mAssemblies.empty() ? pInfo->mAssemblies
                                                : exo_assemblies_from_regions(rMesh);
}

/// What a member of a Nemesis family says besides its own mesh.
struct ExoPiece {
    const std::vector<ExodusAssembly>* mpAssemblies = nullptr;  ///< the whole mesh's
    const std::vector<std::string>* mpBlockNames = nullptr;     ///< the whole mesh's
    /// The whole mesh's counts.
    std::size_t mNumNodes = 0, mNumElems = 0;
    std::vector<std::int64_t> mBlockSizes;
    std::vector<std::pair<std::int64_t, std::int64_t>> mNodeSets, mSideSets;  ///< id and size
    std::int64_t mNumPieces = 0;
    /// Local 1-based numbers: the nodes no other piece has and the others, the elements
    /// with no side on another piece and the others.
    std::vector<std::int64_t> mInternalNodes, mBorderNodes, mInternalElems, mBorderElems;
    /// By neighbouring piece, what is shared with it, in the order both pieces have it.
    std::map<std::int64_t, std::vector<std::int64_t>> mNodeMaps;
    std::map<std::int64_t, std::vector<std::pair<std::int64_t, std::int64_t>>> mElemMaps;
};

/// A variable of integers over a dimension of its own size, or nothing when there are
/// none (a dimension of size 0 is the unlimited one).
void exo_put_ints(int Ncid, const char* pName, int Dim, const std::vector<std::int64_t>& rValues) {
    const bool fits = std::all_of(rValues.begin(), rValues.end(), [](std::int64_t v) {
        return v >= std::numeric_limits<std::int32_t>::min() &&
               v <= std::numeric_limits<std::int32_t>::max();
    });
    int var = 0;
    check(nc_def_var(Ncid, pName, fits ? NC_INT : NC_INT64, 1, &Dim, &var), pName, true);
    const std::vector<long long> values(rValues.begin(), rValues.end());
    check(nc_put_var_longlong(Ncid, var, values.data()), pName, true);
}

/// The Nemesis part of a family's member, as SEACAS's `decomp` lays it out: the whole
/// mesh's counts, the internal and border nodes and elements, and what is shared with
/// which piece. Twin of `_write_piece`.
template <class M>
void exo_put_piece(int Ncid, const M& rMesh, int BlockDim, const ExoPiece& rPiece) {
    const auto dim = [&](const char* pName, std::size_t Size) {
        int id = 0;
        check(nc_def_dim(Ncid, pName, Size, &id), pName, true);
        return id;
    };
    const float version = 2.6f;
    check(nc_put_att_float(Ncid, NC_GLOBAL, "nemesis_file_version", NC_FLOAT, 1, &version),
          "nemesis_file_version", true);
    check(nc_put_att_float(Ncid, NC_GLOBAL, "nemesis_api_version", NC_FLOAT, 1, &version),
          "nemesis_api_version", true);
    dim("num_nodes_global", rPiece.mNumNodes);
    dim("num_elems_global", rPiece.mNumElems);
    dim("num_processors", static_cast<std::size_t>(rPiece.mNumPieces));
    const int d_file = dim("num_procs_file", 1);
    int ftype = 0;
    const int zero = 0;
    check(nc_def_var(Ncid, "nem_ftype", NC_INT, 0, nullptr, &ftype), "nem_ftype", true);
    check(nc_put_var_int(Ncid, ftype, &zero), "nem_ftype", true);

    std::vector<std::int64_t> ids, status;
    for (std::size_t k = 0; k < rMesh.NumCellBlocks(); ++k) {
        ids.push_back(static_cast<std::int64_t>(k));
        status.push_back(rMesh.Cells(k).NumCells() > 0 ? 1 : 0);
    }
    const int d_blocks = dim("num_el_blk_global", ids.size());
    exo_put_ints(Ncid, "el_blk_ids_global", d_blocks, ids);
    exo_put_ints(Ncid, "el_blk_cnt_global", d_blocks, rPiece.mBlockSizes);
    exo_put_ints(Ncid, "eb_status", BlockDim, status);
    for (const bool sides : {false, true}) {
        const auto& sets = sides ? rPiece.mSideSets : rPiece.mNodeSets;
        if (sets.empty())
            continue;
        std::vector<std::int64_t> set_ids, sizes;
        for (const auto& [id, size] : sets) {
            set_ids.push_back(id);
            sizes.push_back(size);
        }
        const int d_sets = dim(sides ? "num_ss_global" : "num_ns_global", sets.size());
        exo_put_ints(Ncid, sides ? "ss_ids_global" : "ns_ids_global", d_sets, set_ids);
        exo_put_ints(Ncid, sides ? "ss_side_cnt_global" : "ns_node_cnt_global", d_sets, sizes);
        exo_put_ints(Ncid, sides ? "ss_df_cnt_global" : "ns_df_cnt_global", d_sets,
                     std::vector<std::int64_t>(sets.size(), 0));
    }

    struct List {
        const char *mpStatus, *mpDim, *mpVar;
        const std::vector<std::int64_t>* mpValues;
    };
    const std::vector<std::int64_t> none;
    for (const List& r_list :
         {List{"int_n_stat", "num_int_node", "node_mapi", &rPiece.mInternalNodes},
          List{"bor_n_stat", "num_bor_node", "node_mapb", &rPiece.mBorderNodes},
          List{"ext_n_stat", "num_ext_node", "node_mape", &none},
          List{"int_e_stat", "num_int_elem", "elem_mapi", &rPiece.mInternalElems},
          List{"bor_e_stat", "num_bor_elem", "elem_mapb", &rPiece.mBorderElems}}) {
        exo_put_ints(Ncid, r_list.mpStatus, d_file, {r_list.mpValues->empty() ? 0 : 1});
        if (!r_list.mpValues->empty())
            exo_put_ints(Ncid, r_list.mpVar, dim(r_list.mpDim, r_list.mpValues->size()),
                         *r_list.mpValues);
    }

    // The communication maps, one after another; `*_data_idx` is where each ends.
    if (!rPiece.mNodeMaps.empty()) {
        std::vector<std::int64_t> with, ends, nodes, procs;
        for (const auto& [piece, shared] : rPiece.mNodeMaps) {
            with.push_back(piece);
            nodes.insert(nodes.end(), shared.begin(), shared.end());
            procs.insert(procs.end(), shared.size(), piece);
            ends.push_back(static_cast<std::int64_t>(nodes.size()));
        }
        const int d_maps = dim("num_n_cmaps", with.size());
        const int d_count = dim("ncnt_cmap", nodes.size());
        exo_put_ints(Ncid, "n_comm_ids", d_maps, with);
        exo_put_ints(Ncid, "n_comm_stat", d_maps, std::vector<std::int64_t>(with.size(), 1));
        exo_put_ints(Ncid, "n_comm_data_idx", d_maps, ends);
        exo_put_ints(Ncid, "n_comm_nids", d_count, nodes);
        exo_put_ints(Ncid, "n_comm_proc", d_count, procs);
    }
    if (!rPiece.mElemMaps.empty()) {
        std::vector<std::int64_t> with, ends, elems, sides, procs;
        for (const auto& [piece, shared] : rPiece.mElemMaps) {
            with.push_back(piece);
            for (const auto& [elem, side] : shared) {
                elems.push_back(elem);
                sides.push_back(side);
                procs.push_back(piece);
            }
            ends.push_back(static_cast<std::int64_t>(elems.size()));
        }
        const int d_maps = dim("num_e_cmaps", with.size());
        const int d_count = dim("ecnt_cmap", elems.size());
        exo_put_ints(Ncid, "e_comm_ids", d_maps, with);
        exo_put_ints(Ncid, "e_comm_stat", d_maps, std::vector<std::int64_t>(with.size(), 1));
        exo_put_ints(Ncid, "e_comm_data_idx", d_maps, ends);
        exo_put_ints(Ncid, "e_comm_eids", d_count, elems);
        exo_put_ints(Ncid, "e_comm_sids", d_count, sides);
        exo_put_ints(Ncid, "e_comm_proc", d_count, procs);
    }
}

/// The file of a mesh, or, with `pStream`, that of the shell of one
/// (`detail/block_sink.hpp`): the variables whose values are still to come are
/// defined and left empty.
template <class M>
void exo_write_file(const std::string& rPath, const M& rMesh, bool EmitStep, bool DoubleTime,
                    const ExodusInfo* pInfo = nullptr, ExoStreamVars* pStream = nullptr,
                    const ExoPiece* pPiece = nullptr) {
    // Validate memberships and ids before creating or truncating the destination.
    const std::vector<ExodusAssembly> assemblies =
        pPiece ? *pPiece->mpAssemblies : exo_assemblies_for_write(rMesh, pInfo);
    const std::vector<std::string> assembly_paths = exo_assembly_paths(assemblies);
    const auto node_sets = exo_write_sets(rMesh, RegionKind::Point, assembly_paths);
    const auto side_sets = exo_write_sets(rMesh, RegionKind::Side, assembly_paths);
    std::size_t string_size = 33;
    for (const auto* sets : {&node_sets, &side_sets})
        for (const auto& set : *sets)
            string_size = std::max(string_size, set.mName.size() + 1);

    // The variables of the data arrays, whose names size the file's strings.
    // `kExodusAttributePrefix` arrays are per-element attributes, constant in
    // time; the global ids are the number maps.
    std::vector<std::string> nodal_names, element_names;
    ExoVariables nodal, element;
    if (EmitStep) {
        for (const auto& name : rMesh.PointDataNames())
            if (name != detail::kGlobalNodeId) {
                nodal_names.push_back(name);
                nodal.Add(name, rMesh.PointData(name).Shape());
            }
        for (const auto& name : rMesh.CellDataNames()) {
            if (name.starts_with(kExodusAttributePrefix) || name == detail::kGlobalCellId ||
                (pPiece && name == detail::kPartitionPart))
                continue;
            const std::size_t covered = rMesh.CellDataNumBlocks(name);
            bool uniform = covered == rMesh.NumCellBlocks() && covered > 0;
            for (std::size_t b = 1; b < covered && uniform; ++b)
                uniform = exo_num_components(rMesh.CellData(name, b).Shape()) ==
                          exo_num_components(rMesh.CellData(name, 0).Shape());
            if (!uniform) {
                log::warn(
                    "Exodus: cell_data '{}' does not have one shape on every one of the {} "
                    "blocks; not written as an element variable.",
                    name, rMesh.NumCellBlocks());
                continue;
            }
            element_names.push_back(name);
            element.Add(name, rMesh.CellData(name, 0).Shape());
        }
    }
    for (const auto* names : {&nodal.mNames, &element.mNames})
        for (const std::string& name : *names)
            string_size = std::max(string_size, name.size() + 1);
    int ncid = 0;
    check(nc_create(rPath.c_str(), NC_CLOBBER | NC_NETCDF4, &ncid), "create", true);
    struct Closer {
        int mId;
        ~Closer() {
            if (mId >= 0)
                nc_close(mId);
        }
    } closer{ncid};
    // Whether an array has values. One that has not is defined without a fill:
    // the rows come later, and every one of them.
    const auto has_values = [&](const NDArray& rArray, int Var) {
        if (!detail::is_declared_only(rArray))
            return true;
        check(nc_def_var_fill(ncid, Var, NC_NOFILL, nullptr), "nofill", true);
        return false;
    };

    const NDArray& points = rMesh.Points();
    const std::size_t npts = rMesh.NumPoints();
    const std::size_t pdim = rMesh.PointDim();

    // global attributes
    {
        std::string title;
        if (auto custom_title = detail::get_field_string(rMesh, "title")) {
            title = *custom_title;
        } else {
            auto title_lines = detail::provenance_lines(detail::SlotTier::Block);
            title = title_lines[0];
            for (std::size_t i = 1; i < title_lines.size(); ++i) {
                title += '\n';
                title += title_lines[i];
            }
        }
        check(nc_put_att_text(ncid, NC_GLOBAL, "title", title.size(), title.c_str()), "title",
              true);
        float v = 5.1f;
        check(nc_put_att_float(ncid, NC_GLOBAL, "version", NC_FLOAT, 1, &v), "version", true);
        check(nc_put_att_float(ncid, NC_GLOBAL, "api_version", NC_FLOAT, 1, &v), "api_version",
              true);
        long long w = 8;
        check(nc_put_att_longlong(ncid, NC_GLOBAL, "floating_point_word_size", NC_INT64, 1, &w),
              "fpws", true);
        // The large model of the Exodus library: `coordx`... and one variable per
        // nodal variable. Without it the library looks for the other names.
        const int one = 1;
        check(nc_put_att_int(ncid, NC_GLOBAL, "file_size", NC_INT, 1, &one), "file_size", true);
        // The points are read back as they were, not as (n, 3) doubles.
        check(nc_put_att_int(ncid, NC_GLOBAL, kExoExactPoints, NC_INT, 1, &one), kExoExactPoints,
              true);
    }

    std::size_t total_elems = 0;
    for (const auto cb : rMesh.CellRange())
        total_elems += cb.NumCells();

    int d_nodes = 0, d_dim = 0, d_elem = 0, d_blk = 0, d_str = 0, d_line = 0, d_four = 0,
        d_time = 0;
    check(nc_def_dim(ncid, "num_nodes", npts, &d_nodes), "def num_nodes", true);
    check(nc_def_dim(ncid, "num_dim", pdim, &d_dim), "def num_dim", true);
    check(nc_def_dim(ncid, "num_elem", total_elems, &d_elem), "def num_elem", true);
    check(nc_def_dim(ncid, "num_el_blk", rMesh.NumCellBlocks(), &d_blk), "def num_el_blk", true);
    check(nc_def_dim(ncid, "len_string", string_size, &d_str), "def len_string", true);
    check(nc_def_dim(ncid, "len_line", 81, &d_line), "def len_line", true);
    check(nc_def_dim(ncid, "four", 4, &d_four), "def four", true);
    check(nc_def_dim(ncid, "time_step", NC_UNLIMITED, &d_time), "def time_step", true);

    // The single time step this writer emits. A `Mesh` is one state, so one
    // step is all there is to write; what changed in v9.9.0 is that its
    // recorded time is no longer hard-coded to 0 -- `field_data["exodus:time"]`
    // (the `<format>:<thing>` convention `med:num` established) supplies it, so
    // a caller writing one frame of a transient solve can label it correctly.
    // A genuine multi-step writer is a separate object with its own lifecycle,
    // the shape `XdmfTimeSeriesWriter` already has; that remains a follow-up.
    {
        int var = 0;
        check(nc_def_var(ncid, "time_whole", DoubleTime ? NC_DOUBLE : NC_FLOAT, 1, &d_time, &var),
              "def time_whole", true);
        std::size_t start = 0, count = 1;
        float t = 0.0f;
        if (rMesh.HasFieldData("exodus:time")) {
            const NDArray& tv = rMesh.FieldData("exodus:time");
            if (tv.Size() >= 1)
                t = static_cast<float>(detail::read_double(tv, 0));
            if (tv.Size() > 1)
                log::warn(
                    "Exodus: field_data[\"exodus:time\"] has {} values but this writer emits a "
                    "single time step; using the first.",
                    tv.Size());
        }
        if (EmitStep)
            check(nc_put_vara_float(ncid, var, &start, &count, &t), "time_whole", true);
    }

    // coor_names
    {
        int dims[2] = {d_dim, d_str};
        int var = 0;
        check(nc_def_var(ncid, "coor_names", NC_CHAR, 2, dims, &var), "coor_names", true);
        const char* names = "XYZ";
        for (std::size_t c = 0; c < pdim && c < 3; ++c) {
            std::size_t start[2] = {c, 0}, count[2] = {1, 1};
            check(nc_put_vara_text(ncid, var, start, count, &names[c]), "coor_names", true);
        }
    }

    // coordx, coordy, coordz
    {
        std::vector<int> axes;
        bool filled = true;
        for (std::size_t c = 0; c < pdim && c < kExoAxes.size(); ++c) {
            int var = 0;
            check(nc_def_var(ncid, kExoAxes[c], nc_type_of(points.Dtype()), 1, &d_nodes, &var),
                  "def coord", true);
            filled = has_values(points, var);
            axes.push_back(var);
        }
        if (!filled)
            pStream->mCoord = std::move(axes);
        else
            exo_put_points(ncid, axes, 0, points);
    }

    // node_num_map / elem_num_map from the global ids of doc/ghosts.md.
    exo_write_number_map(ncid, rMesh, d_nodes, d_elem);

    // eb_prop1
    {
        int var = 0;
        check(nc_def_var(ncid, "eb_prop1", NC_INT, 1, &d_blk, &var), "eb_prop1", true);
        std::vector<int> ids(rMesh.NumCellBlocks());
        for (std::size_t k = 0; k < ids.size(); ++k)
            ids[k] = static_cast<int>(k);
        if (!ids.empty())
            check(nc_put_var_int(ncid, var, ids.data()), "eb_prop1", true);
    }

    const std::vector<std::string> block_names =
        pPiece ? *pPiece->mpBlockNames : exo_block_names_from_regions(rMesh, assembly_paths);
    // eb_names, recovered from the Cell regions the reader derives from them.
    // Written only when at least one block has a name; an all-blank array is
    // what SEACAS emits when it has none, and omitting it keeps output for a
    // region-less mesh byte-identical to pre-v9.9.0.
    {
        const bool any = std::any_of(block_names.begin(), block_names.end(),
                                     [](const std::string& s) { return !s.empty(); });
        if (any) {
            int dims[2] = {d_blk, d_str};
            int var = 0;
            check(nc_def_var(ncid, "eb_names", NC_CHAR, 2, dims, &var), "def eb_names", true);
            for (std::size_t k = 0; k < block_names.size(); ++k) {
                if (block_names[k].empty())
                    continue;
                std::size_t start[2] = {k, 0};
                std::size_t count[2] = {1, std::min<std::size_t>(block_names[k].size(), 33)};
                check(nc_put_vara_text(ncid, var, start, count, block_names[k].c_str()), "eb_names",
                      true);
            }
        }
    }

    // connectivity blocks
    std::vector<int> block_elem_dims(rMesh.NumCellBlocks(), -1);
    // NFACED blocks' faces, one face block each: (element block number, the faces' node lists).
    std::vector<std::pair<std::size_t, std::vector<std::vector<std::int64_t>>>> face_blocks;
    for (std::size_t k = 0; k < rMesh.NumCellBlocks(); ++k) {
        const auto cb = rMesh.Cells(k);
        if (cb.IsPolyhedron() || cb.IsRagged() || cb.Type().starts_with("polygon") ||
            cb.Type().starts_with("polyhedron")) {
            // NSIDED (`connect` holding every element's nodes, `ebepecnt` the count of each) or
            // NFACED (`facconn` holding every element's face ids, `ebepecnt` the count of each;
            // the faces go to a face block of their own, one row per face).
            const std::size_t number = k + 1;
            const std::size_t ne = cb.NumCells();
            int d_el = 0;
            check(nc_def_dim(ncid, ("num_el_in_blk" + std::to_string(number)).c_str(), ne, &d_el),
                  "blk dim", true);
            block_elem_dims[k] = d_el;
            std::vector<std::int32_t> counts(ne);
            std::vector<std::int32_t> ids;
            if (cb.IsPolyhedron() || cb.Type().starts_with("polyhedron")) {
                std::size_t first = 0;
                for (const auto& fb : face_blocks)
                    first += fb.second.size();
                std::vector<std::vector<std::int64_t>> faces;
                for (std::size_t r = 0; r < ne; ++r) {
                    counts[r] = static_cast<std::int32_t>(cb.NumFaces(r));
                    for (std::size_t q = 0; q < cb.NumFaces(r); ++q) {
                        const auto face = cb.Face(r, q);
                        faces.emplace_back(face.first, face.first + face.second);
                        ids.push_back(static_cast<std::int32_t>(first + faces.size()));
                    }
                }
                int d_fac = 0;
                check(nc_def_dim(ncid, ("num_fac_per_el" + std::to_string(number)).c_str(),
                                 ids.size(), &d_fac),
                      "blk dim", true);
                int var = 0;
                check(nc_def_var(ncid, ("facconn" + std::to_string(number)).c_str(), NC_INT, 1,
                                 &d_fac, &var),
                      "def facconn", true);
                check(nc_put_att_text(ncid, var, "elem_type", 6, "NFACED"), "elem_type", true);
                if (!ids.empty())
                    check(nc_put_var_int(ncid, var, ids.data()), "facconn", true);
                face_blocks.emplace_back(number, std::move(faces));
            } else {
                const bool csr = cb.IsRagged();
                const std::size_t width = csr ? 0 : cb.NodesPerCell();
                std::optional<detail::Int64View> rect;
                if (!csr && ne > 0)
                    rect.emplace(cb.Conn());
                for (std::size_t r = 0; r < ne; ++r) {
                    const std::size_t count = csr ? cb.RowSize(r) : width;
                    counts[r] = static_cast<std::int32_t>(count);
                    for (std::size_t q = 0; q < count; ++q)
                        ids.push_back(
                            static_cast<std::int32_t>(csr ? cb.Row(r)[q] : (*rect)[r * width + q]) +
                            1);
                }
                int d_nod = 0;
                check(nc_def_dim(ncid, ("num_nod_per_el" + std::to_string(number)).c_str(),
                                 ids.size(), &d_nod),
                      "blk dim", true);
                int var = 0;
                check(nc_def_var(ncid, ("connect" + std::to_string(number)).c_str(), NC_INT, 1,
                                 &d_nod, &var),
                      "def connect", true);
                check(nc_put_att_text(ncid, var, "elem_type", 6, "NSIDED"), "elem_type", true);
                if (!ids.empty())
                    check(nc_put_var_int(ncid, var, ids.data()), "connect", true);
            }
            int count_var = 0;
            check(nc_def_var(ncid, ("ebepecnt" + std::to_string(number)).c_str(), NC_INT, 1, &d_el,
                             &count_var),
                  "def ebepecnt", true);
            if (!counts.empty())
                check(nc_put_var_int(ncid, count_var, counts.data()), "ebepecnt", true);
            continue;
        }
        auto it = meshio_to_exodus().find(cb.Type());
        if (it == meshio_to_exodus().end())
            throw WriteError("Exodus: unsupported cell type " + cb.Type());
        const NDArray& conn = cb.Conn();
        std::string dim1 = "num_el_in_blk" + std::to_string(k + 1);
        std::string dim2 = "num_nod_per_el" + std::to_string(k + 1);
        int d1 = 0, d2 = 0;
        check(nc_def_dim(ncid, dim1.c_str(), cb.NumCells(), &d1), "blk dim", true);
        check(nc_def_dim(ncid, dim2.c_str(), detail::cols(conn), &d2), "blk dim", true);
        block_elem_dims[k] = d1;
        int dims[2] = {d1, d2};
        int var = 0;
        std::string vname = "connect" + std::to_string(k + 1);
        check(nc_def_var(ncid, vname.c_str(), nc_type_of(conn.Dtype()), 2, dims, &var),
              "def connect", true);
        check(nc_put_att_text(ncid, var, "elem_type", it->second.size(), it->second.c_str()),
              "elem_type", true);
        if (has_values(conn, var)) {
            const NDArray shifted = exo_file_conn(cb.Type(), conn);
            if (shifted.Size() > 0)
                check(nc_put_var(ncid, var, shifted.Data()), "connect", true);
        } else {
            pStream->mConnect.push_back(var);
        }
    }

    if (!face_blocks.empty()) {
        std::size_t total_faces = 0;
        for (const auto& fb : face_blocks)
            total_faces += fb.second.size();
        int inner_d_blk = 0, d_face = 0;
        check(nc_def_dim(ncid, "num_fa_blk", face_blocks.size(), &inner_d_blk), "num_fa_blk", true);
        check(nc_def_dim(ncid, "num_face", total_faces, &d_face), "num_face", true);
        for (std::size_t j = 0; j < face_blocks.size(); ++j) {
            const auto& faces = face_blocks[j].second;
            std::vector<std::int32_t> counts, nodes;
            for (const auto& face : faces) {
                counts.push_back(static_cast<std::int32_t>(face.size()));
                for (const std::int64_t v : face)
                    nodes.push_back(static_cast<std::int32_t>(v) + 1);
            }
            const std::string suffix = std::to_string(j + 1);
            int d_fa = 0, d_nod = 0, var = 0, count_var = 0;
            check(nc_def_dim(ncid, ("num_fa_in_blk" + suffix).c_str(), faces.size(), &d_fa),
                  "face dim", true);
            check(nc_def_dim(ncid, ("num_nod_per_fa" + suffix).c_str(), nodes.size(), &d_nod),
                  "face dim", true);
            check(nc_def_var(ncid, ("fbconn" + suffix).c_str(), NC_INT, 1, &d_nod, &var),
                  "def fbconn", true);
            check(nc_put_att_text(ncid, var, "elem_type", 6, "NSIDED"), "elem_type", true);
            if (!nodes.empty())
                check(nc_put_var_int(ncid, var, nodes.data()), "fbconn", true);
            check(nc_def_var(ncid, ("fbepecnt" + suffix).c_str(), NC_INT, 1, &d_fa, &count_var),
                  "def fbepecnt", true);
            if (!counts.empty())
                check(nc_put_var_int(ncid, count_var, counts.data()), "fbepecnt", true);
        }
    }

    // Per-element attributes: every cell_data array whose name starts with
    // `kExodusAttributePrefix` goes back out as a column of `attrib{k}`, named in
    // `attrib_name{k}`. Everything else in cell_data is left alone (this writer
    // emits no `vals_elem_var` at all -- a separate, pre-existing gap).
    {
        const std::string prefix(kExodusAttributePrefix);
        std::vector<std::string> att_names;
        for (const auto& name : rMesh.CellDataNames())
            if (name.starts_with(prefix))
                att_names.push_back(name);

        for (std::size_t k = 0; k < rMesh.NumCellBlocks() && !att_names.empty(); ++k) {
            const std::size_t n = rMesh.Cells(k).NumCells();
            std::vector<std::string> names;
            std::vector<const NDArray*> cols;
            for (const auto& full : att_names) {
                const NDArray& arr = rMesh.CellData(full, k);
                // Product of ALL trailing dims, not just `detail::cols()`:
                // an `(n,1,3)` array has cols == 1 and would otherwise slip
                // past and be silently truncated to its first component. This
                // matches `_exodus.py`'s `prod(shape[1:]) != 1` twin.
                std::size_t trailing = 1;
                for (std::size_t d = 1; d < arr.Shape().size(); ++d)
                    trailing *= arr.Shape()[d];
                if (trailing != 1)
                    throw WriteError("Exodus: element attribute '" + full +
                                     "' must be scalar (one value per element)");
                // A block whose values are all non-finite never carried this
                // attribute -- that NaN is exactly what the reader fills in for a
                // block the file left it out of. Skipping it here is what makes a
                // mixed file round-trip instead of gaining NaN attributes.
                bool any_finite = false;
                for (std::size_t r = 0; r < n && !any_finite; ++r)
                    any_finite = std::isfinite(detail::read_double(arr, r));
                if (!any_finite)
                    continue;
                names.push_back(full.substr(prefix.size()));
                cols.push_back(&arr);
            }
            if (names.empty())
                continue;

            std::string dim_el = "num_el_in_blk" + std::to_string(k + 1);
            std::string dim_att = "num_att_in_blk" + std::to_string(k + 1);
            int d_el = 0, d_att = 0;
            check(nc_inq_dimid(ncid, dim_el.c_str(), &d_el), "num_el_in_blk", true);
            check(nc_def_dim(ncid, dim_att.c_str(), names.size(), &d_att), "def num_att_in_blk",
                  true);

            int dims[2] = {d_el, d_att};
            int var = 0;
            std::string vname = "attrib" + std::to_string(k + 1);
            check(nc_def_var(ncid, vname.c_str(), NC_DOUBLE, 2, dims, &var), "def attrib", true);
            NDArray flat(DType::Float64, {n, names.size()});
            double* flat_d = flat.As<double>();
            for (std::size_t c = 0; c < names.size(); ++c) {
                const detail::DoubleView col(*cols[c]);
                parallel_for_bw(n, [&](std::size_t r) { flat_d[r * names.size() + c] = col[r]; });
            }
            if (flat.Size() > 0)
                check(nc_put_var(ncid, var, flat.Data()), "attrib", true);

            int name_dims[2] = {d_att, d_str};
            int name_var = 0;
            std::string nname = "attrib_name" + std::to_string(k + 1);
            check(nc_def_var(ncid, nname.c_str(), NC_CHAR, 2, name_dims, &name_var),
                  "def attrib_name", true);
            for (std::size_t c = 0; c < names.size(); ++c) {
                std::size_t start[2] = {c, 0};
                std::size_t count[2] = {1, std::min<std::size_t>(names[c].size(), 33)};
                if (count[1] > 0)
                    check(nc_put_vara_text(ncid, name_var, start, count, names[c].c_str()),
                          "attrib_name", true);
            }
        }
    }

    // Cell data as element variables: `name_elem_var`, the truth table and one
    // `vals_elem_var{j}eb{k}` per variable and block.
    if (!element.mNames.empty()) {
        const int d_nev = element.Define(ncid, "num_elem_var", "name_elem_var", d_str);
        // Which variable exists on which block: every one on all of them.
        const int dims[2] = {d_blk, d_nev};
        int tab = 0;
        check(nc_def_var(ncid, "elem_var_tab", NC_INT, 2, dims, &tab), "def elem_var_tab", true);
        const std::vector<int> ones(rMesh.NumCellBlocks() * element.mNames.size(), 1);
        check(nc_put_var_int(ncid, tab, ones.data()), "elem_var_tab", true);
        for (std::size_t j = 0; j < element_names.size(); ++j) {
            if (pStream)
                pStream->mElement.emplace_back();
            for (std::size_t k = 0; k < rMesh.NumCellBlocks(); ++k) {
                const NDArray& data = rMesh.CellData(element_names[j], k);
                std::vector<int> vars = exo_def_components(
                    ncid, "vals_elem_var", element.mFirst[j], element.mFirst[j + 1],
                    "eb" + std::to_string(k + 1), data.Dtype(), d_time, block_elem_dims[k]);
                if (detail::is_declared_only(data))
                    pStream->mElement[j].push_back(std::move(vars));
                else
                    exo_put_components(ncid, vars, 0, 0, data, "vals_elem_var");
            }
        }
    }

    // Point data as nodal variables (`global:node_id` went out as `node_num_map`).
    if (!nodal.mNames.empty()) {
        nodal.Define(ncid, "num_nod_var", "name_nod_var", d_str);
        for (std::size_t j = 0; j < nodal_names.size(); ++j) {
            const NDArray& data = rMesh.PointData(nodal_names[j]);
            std::vector<int> vars =
                exo_def_components(ncid, "vals_nod_var", nodal.mFirst[j], nodal.mFirst[j + 1], "",
                                   data.Dtype(), d_time, d_nodes);
            if (detail::is_declared_only(data))
                pStream->mNodal.push_back(std::move(vars));
            else
                exo_put_components(ncid, vars, 0, 0, data, "vals_nod_var");
        }
    }

    if (pInfo)
        exo_write_records(ncid, d_line, d_four, d_str, string_size, *pInfo);

    // Global variables: `field_data` entries named `exodus:global:<name>`.
    if (EmitStep) {
        static const std::string kGlobalPrefix = "exodus:global:";
        std::vector<std::pair<std::string, double>> globals;
        for (const auto& name : rMesh.FieldDataNames())
            if (name.starts_with(kGlobalPrefix) && name.size() > kGlobalPrefix.size()) {
                const NDArray& gv = rMesh.FieldData(name);
                if (gv.Size() == 1)
                    globals.emplace_back(name.substr(kGlobalPrefix.size()),
                                         detail::read_double(gv, 0));
            }
        if (!globals.empty()) {
            int d_ngv = 0;
            check(nc_def_dim(ncid, "num_glo_var", globals.size(), &d_ngv), "num_glo_var", true);
            int name_var = 0, vals_var = 0;
            int ndims[2] = {d_ngv, d_str};
            check(nc_def_var(ncid, "name_glo_var", NC_CHAR, 2, ndims, &name_var), "name_glo_var",
                  true);
            int vdims[2] = {d_time, d_ngv};
            check(nc_def_var(ncid, "vals_glo_var", NC_DOUBLE, 2, vdims, &vals_var), "vals_glo_var",
                  true);
            for (std::size_t g = 0; g < globals.size(); ++g) {
                std::size_t start[2] = {g, 0};
                std::size_t count[2] = {1, std::min<std::size_t>(globals[g].first.size(), 33)};
                if (count[1] > 0)
                    check(nc_put_vara_text(ncid, name_var, start, count, globals[g].first.c_str()),
                          "name_glo_var", true);
                const std::size_t vstart[2] = {0, g}, vcount[2] = {1, 1};
                check(nc_put_vara_double(ncid, vals_var, vstart, vcount, &globals[g].second),
                      "vals_glo_var", true);
            }
        }
    }

    exo_put_sets(ncid, d_str, node_sets, false);
    exo_put_sets(ncid, d_str, side_sets, true);
    if (!assemblies.empty())
        exo_put_assemblies(ncid, node_sets, side_sets, assemblies, block_names);
    if (pPiece)
        exo_put_piece(ncid, rMesh, d_blk, *pPiece);
    if (EmitStep) {
        // Set variables: `field_data["exodus:nset:<set>:<name>"]` (and `sset`) as `name_nset_var`
        // and `vals_nset_var{v}ns{s}`, one value per node (side) of the set in its own order.
        for (const bool sides : {false, true}) {
            const std::string label = sides ? "sset" : "nset";
            const std::string prefix = "exodus:" + label + ":";
            const auto& sets = sides ? side_sets : node_sets;
            struct Entry {
                std::size_t mSet{};
                std::string mVar;
                std::vector<double> mValues;
            };
            std::vector<Entry> entries;
            for (const auto& name : rMesh.FieldDataNames()) {
                if (!name.starts_with(prefix))
                    continue;
                const std::string rest = name.substr(prefix.size());
                const std::size_t colon = rest.rfind(':');
                const NDArray& arr = rMesh.FieldData(name);
                std::size_t found = sets.size();
                if (colon != std::string::npos)
                    for (std::size_t k = 0; k < sets.size(); ++k)
                        if (sets[k].mName == rest.substr(0, colon))
                            found = k;
                const std::size_t expected = found < sets.size() ? sets[found].mEntities.size() : 0;
                if (colon == std::string::npos || colon + 1 == rest.size() ||
                    found == sets.size() || arr.Size() != expected) {
                    log::warn(
                        "Exodus: field_data '{}' does not match a set of that name and size; "
                        "dropped",
                        name);
                    continue;
                }
                Entry e{found, rest.substr(colon + 1), {}};
                const detail::DoubleView values(arr);
                for (std::size_t i = 0; i < arr.Size(); ++i)
                    e.mValues.push_back(values[i]);
                entries.push_back(std::move(e));
            }
            if (entries.empty())
                continue;
            std::vector<std::string> var_names;
            for (const Entry& e : entries)
                if (std::find(var_names.begin(), var_names.end(), e.mVar) == var_names.end())
                    var_names.push_back(e.mVar);
            std::sort(var_names.begin(), var_names.end());
            int d_nv = 0, name_var = 0;
            check(nc_def_dim(ncid, ("num_" + label + "_var").c_str(), var_names.size(), &d_nv),
                  "set var dim", true);
            const int ndims[2] = {d_nv, d_str};
            check(
                nc_def_var(ncid, ("name_" + label + "_var").c_str(), NC_CHAR, 2, ndims, &name_var),
                "name set var", true);
            for (std::size_t v = 0; v < var_names.size(); ++v) {
                const std::size_t start[2] = {v, 0},
                                  count[2] = {1, std::min<std::size_t>(var_names[v].size(), 33)};
                if (count[1] > 0)
                    check(nc_put_vara_text(ncid, name_var, start, count, var_names[v].c_str()),
                          "name set var", true);
            }
            for (const Entry& e : entries) {
                const std::size_t v =
                    static_cast<std::size_t>(std::find(var_names.begin(), var_names.end(), e.mVar) -
                                             var_names.begin()) +
                    1;
                const std::string dim_name =
                    std::string(sides ? "num_side_ss" : "num_nod_ns") + std::to_string(e.mSet + 1);
                int d_entry = 0, var = 0;
                check(nc_inq_dimid(ncid, dim_name.c_str(), &d_entry), "set dim", true);
                const int vdims[2] = {d_time, d_entry};
                const std::string vname = "vals_" + label + "_var" + std::to_string(v) +
                                          (sides ? "ss" : "ns") + std::to_string(e.mSet + 1);
                check(nc_def_var(ncid, vname.c_str(), NC_DOUBLE, 2, vdims, &var), "def set var",
                      true);
                check(nc_def_var_fill(ncid, var, NC_NOFILL, nullptr), "nofill", true);
                const std::size_t vstart[2] = {0, 0}, vcount[2] = {1, e.mValues.size()};
                if (!e.mValues.empty())
                    check(nc_put_vara_double(ncid, var, vstart, vcount, e.mValues.data()),
                          "vals set var", true);
            }
        }
    }
    if (pStream) {
        pStream->mNcid = ncid;
        closer.mId = -1;
    }
}

/// `BlockWriter`'s Exodus: everything but the values is written from the header,
/// then each slice goes to its place in its variable.
class ExodusBlockSink final : public detail::BlockSink {
public:
    using Kind = detail::BlockSlot::Kind;

    ExodusBlockSink(std::string Path, const detail::BlockShell& rShell)
        : mPath(std::move(Path)), mrShell(rShell) {
        const auto refuse = [](const std::string& rName, const char* pAs) {
            throw WriteError("Exodus: '" + rName + "' is stored as " + pAs +
                             ", which cannot be written in slices");
        };
        if (rShell.HasPointData(detail::kGlobalNodeId))
            refuse(detail::kGlobalNodeId, "the node number map");
        if (rShell.HasCellData(detail::kGlobalCellId))
            refuse(detail::kGlobalCellId, "the element number map");
        for (const std::string& r_name : rShell.CellDataNames())
            if (r_name.starts_with(kExodusAttributePrefix))
                refuse(r_name, "an element attribute");
        const detail::LibraryLock lock;
        exo_write_file(mPath, rShell, true, false, nullptr, &mVars);
    }

    void Begin(const detail::BlockSlot&) override { mRow = 0; }

    void Write(const detail::BlockSlot& rSlot, const NDArray& rRows) override {
        const detail::LibraryLock lock;
        const std::size_t n = rRows.Shape()[0];
        if (rSlot.mKind == Kind::Points) {
            exo_put_points(mVars.mNcid, mVars.mCoord, mRow, rRows);
        } else if (rSlot.mKind == Kind::Cells) {
            const NDArray conn = exo_file_conn(mrShell.Cells(rSlot.mBlock).Type(), rRows);
            const std::size_t start[2] = {mRow, 0}, count[2] = {n, rRows.Shape()[1]};
            check(nc_put_vara(mVars.mNcid, mVars.mConnect[rSlot.mBlock], start, count, conn.Data()),
                  "connect", true);
        } else {
            exo_put_components(mVars.mNcid,
                               rSlot.mKind == Kind::PointData
                                   ? mVars.mNodal[rSlot.mArray]
                                   : mVars.mElement[rSlot.mArray][rSlot.mBlock],
                               0, mRow, rRows, "variable");
        }
        mRow += n;
    }

    void Finish() override {
        const detail::LibraryLock lock;
        check(nc_close(std::exchange(mVars.mNcid, -1)), "close", true);
    }

    void Abandon() noexcept override {
        {
            const detail::LibraryLock lock;
            if (mVars.mNcid >= 0)
                nc_close(std::exchange(mVars.mNcid, -1));
        }
        std::error_code ignored;
        std::filesystem::remove(mPath, ignored);
    }

private:
    std::string mPath;
    const detail::BlockShell& mrShell;
    ExoStreamVars mVars;
    std::size_t mRow = 0;  ///< rows of the slot already written
};

struct ExoSeriesField {
    std::string mName;
    std::vector<std::string> mVariables;  ///< one per component
    DType mDtype;
    std::vector<std::size_t> mShape;
    std::size_t mBlock;
    bool mPoint;
};

std::vector<ExoSeriesField> exo_series_fields(const Mesh& rMesh) {
    std::vector<ExoSeriesField> fields;
    const auto add = [&](const std::string& name, const std::string& prefix, std::size_t first,
                         const std::string& suffix, const NDArray& data, std::size_t rows,
                         std::size_t block, bool point) {
        if (name.empty() || name.size() > 33 || name.find('\0') != std::string::npos)
            throw WriteError("Exodus: series field names must contain 1 to 33 non-NUL bytes");
        if (data.Shape().empty() || data.Shape()[0] != rows ||
            std::find(data.Shape().begin() + 1, data.Shape().end(), 0) != data.Shape().end())
            throw WriteError("Exodus: series field '" + name + "' has an invalid shape");
        const std::size_t ncomp = exo_num_components(data.Shape());
        std::vector<std::string> variables;
        for (std::size_t c = 0; c < ncomp; ++c)
            variables.push_back(prefix + std::to_string(first + c + 1) + suffix);
        fields.push_back({name, std::move(variables), data.Dtype(), data.Shape(), block, point});
        return ncomp;
    };
    std::size_t next = 0;
    for (const auto& name : rMesh.PointDataNames())
        if (name != detail::kGlobalNodeId)
            next += add(name, "vals_nod_var", next, "", rMesh.PointData(name), rMesh.NumPoints(), 0,
                        true);
    next = 0;
    for (const auto& name : rMesh.CellDataNames()) {
        if (name.starts_with(kExodusAttributePrefix) || name == detail::kGlobalCellId)
            continue;
        if (rMesh.CellDataNumBlocks(name) != rMesh.NumCellBlocks())
            throw WriteError("Exodus: series field '" + name + "' must cover every cell block");
        std::size_t ncomp = 0;
        for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
            const std::size_t of_block =
                add(name, "vals_elem_var", next, "eb" + std::to_string(b + 1),
                    rMesh.CellData(name, b), rMesh.Cells(b).NumCells(), b, false);
            if (b > 0 && of_block != ncomp)
                throw WriteError("Exodus: series field '" + name + "' has an invalid shape");
            ncomp = of_block;
        }
        next += ncomp;
    }
    return fields;
}

/// A mesh's global ids, or 1..n when it has none that number its rows apart.
std::vector<std::int64_t> exo_family_ids(const std::vector<const NDArray*>& rArrays,
                                         std::size_t Count, const char* pName) {
    std::vector<std::int64_t> ids;
    std::size_t rows = 0;
    bool integer = !rArrays.empty();
    for (const NDArray* p_array : rArrays) {
        rows += p_array->Size();
        integer = integer && exo_integer(p_array->Dtype());
    }
    if (integer && rows == Count) {
        for (const NDArray* p_array : rArrays)
            for (std::size_t i = 0; i < p_array->Size(); ++i)
                ids.push_back(detail::read_int(*p_array, i));
        std::vector<std::int64_t> sorted = ids;
        std::sort(sorted.begin(), sorted.end());
        if ((sorted.empty() || sorted.front() > 0) &&
            std::adjacent_find(sorted.begin(), sorted.end()) == sorted.end())
            return ids;
    }
    if (!rArrays.empty())
        log::warn(
            "Exodus: '{}' does not number the {} entries of the mesh with positive integers of "
            "their own; the family is numbered 1 to {}",
            pName, Count, Count);
    ids.resize(Count);
    std::iota(ids.begin(), ids.end(), std::int64_t{1});
    return ids;
}

NDArray exo_family_column(const std::vector<std::int64_t>& rValues) {
    NDArray out(DType::Int64, {rValues.size()});
    std::copy(rValues.begin(), rValues.end(), out.As<std::int64_t>());
    return out;
}

/// The part of every cell, block-major. Throws unless the parts are 0 to `Count - 1`,
/// each with a cell.
std::vector<std::size_t> exo_family_parts(const Mesh& rMesh, std::size_t Count) {
    std::vector<std::size_t> out;
    std::vector<char> used(Count, 0);
    const bool whole = rMesh.CellDataNumBlocks(detail::kPartitionPart) == rMesh.NumCellBlocks();
    for (std::size_t b = 0; whole && b < rMesh.NumCellBlocks(); ++b) {
        const NDArray& a = rMesh.CellData(detail::kPartitionPart, b);
        if (a.Size() != rMesh.Cells(b).NumCells() || !exo_integer(a.Dtype()))
            throw WriteError("Exodus: partition:part must hold one integer per cell");
        for (std::size_t i = 0; i < a.Size(); ++i) {
            const std::int64_t part = detail::read_int(a, i);
            if (part < 0 || static_cast<std::size_t>(part) >= Count)
                throw WriteError("Exodus: partition:part holds " + std::to_string(part) +
                                 ", and the family's name says " + std::to_string(Count) +
                                 " pieces");
            out.push_back(static_cast<std::size_t>(part));
            used[static_cast<std::size_t>(part)] = 1;
        }
    }
    if (!whole)
        throw WriteError("Exodus: partition:part must cover every cell block");
    for (std::size_t p = 0; p < Count; ++p)
        if (!used[p])
            throw WriteError("Exodus: piece " + std::to_string(p) + " of the " +
                             std::to_string(Count) + " of the family's name has no cell");
    return out;
}

/// The corner nodes of the side @p Side (1-based, Exodus's) of cells of type @p rType, as
/// positions in a cell's row, or nothing past the last side.
std::vector<std::size_t> exo_side_corners(const std::string& rType, int Side) {
    const int facet = exo_face_index(rType, Side);
    if (facet < 0)
        return {};
    const CellType type = cell_type_from_name(rType);
    const auto take = [&](const auto& rTable) {
        const auto& r_facet = rTable[static_cast<std::size_t>(facet)];
        return std::vector<std::size_t>(r_facet.mNodes.begin(),
                                        r_facet.mNodes.begin() + r_facet.mNumCorners);
    };
    const auto& faces = detail::cell_faces(type);
    return faces.empty() ? take(detail::cell_edges(type)) : take(faces);
}

/// The members of the Nemesis family @p rBase of @p Count pieces, one per value of
/// `partition:part`. Twin of `_write_family`.
void exo_write_family(const std::string& rBase, std::size_t Count, const Mesh& rMesh,
                      const ExodusInfo* pInfo) {
    const std::vector<std::size_t> parts = exo_family_parts(rMesh, Count);
    const std::vector<std::int64_t> bases = detail::block_bases(rMesh);
    std::vector<std::vector<std::size_t>> parts_of(rMesh.NumPoints());  // by node, ascending
    const detail::CellIncidence cell_nodes =
        detail::build_cell_node_incidence(rMesh, rMesh.NumPoints());
    for (std::size_t c = 0; c < parts.size(); ++c)
        for (std::int64_t k = cell_nodes.mOffsets[c]; k < cell_nodes.mOffsets[c + 1]; ++k) {
            auto& r_parts = parts_of[static_cast<std::size_t>(
                cell_nodes.mEntries[static_cast<std::size_t>(k)])];
            const auto at = std::lower_bound(r_parts.begin(), r_parts.end(), parts[c]);
            if (at == r_parts.end() || *at != parts[c])
                r_parts.insert(at, parts[c]);
        }
    const auto loose = static_cast<std::size_t>(
        std::count_if(parts_of.begin(), parts_of.end(), [](const auto& r) { return r.empty(); }));
    if (loose > 0)
        log::warn("Exodus: {} points belong to no cell and so to no piece; not written", loose);

    std::vector<const NDArray*> cell_id_arrays;
    if (rMesh.HasCellData(detail::kGlobalCellId))
        for (std::size_t b = 0; b < rMesh.CellDataNumBlocks(detail::kGlobalCellId); ++b)
            cell_id_arrays.push_back(&rMesh.CellData(detail::kGlobalCellId, b));
    const std::vector<std::int64_t> node_ids =
        exo_family_ids(rMesh.HasPointData(detail::kGlobalNodeId)
                           ? std::vector<const NDArray*>{&rMesh.PointData(detail::kGlobalNodeId)}
                           : std::vector<const NDArray*>{},
                       rMesh.NumPoints(), detail::kGlobalNodeId);
    const std::vector<std::int64_t> cell_ids =
        exo_family_ids(cell_id_arrays, parts.size(), detail::kGlobalCellId);

    ExoPiece common;
    const std::vector<ExodusAssembly> assemblies = exo_assemblies_for_write(rMesh, pInfo);
    const std::vector<std::string> paths = exo_assembly_paths(assemblies);
    const std::vector<std::string> block_names = exo_block_names_from_regions(rMesh, paths);
    common.mpAssemblies = &assemblies;
    common.mpBlockNames = &block_names;
    common.mNumNodes = rMesh.NumPoints();
    common.mNumElems = parts.size();
    common.mNumPieces = static_cast<std::int64_t>(Count);
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b)
        common.mBlockSizes.push_back(bases[b + 1] - bases[b]);
    for (const RegionKind kind : {RegionKind::Point, RegionKind::Side})
        for (const auto& set : exo_write_sets(rMesh, kind, paths))
            (kind == RegionKind::Point ? common.mNodeSets : common.mSideSets)
                .emplace_back(set.mId, static_cast<std::int64_t>(set.mEntities.size()));
    std::vector<ExoPiece> pieces(Count, common);

    // Every cell's and every node's number in its piece: cells block-major, nodes ascending
    // (what `build_cell_subset` gives them).
    std::vector<std::int64_t> cell_number(parts.size());
    std::vector<std::int64_t> cells_so_far(Count, 0), nodes_so_far(Count, 0);
    for (std::size_t c = 0; c < parts.size(); ++c)
        cell_number[c] = ++cells_so_far[parts[c]];
    std::vector<std::int64_t> numbers;
    for (const auto& r_parts : parts_of) {
        numbers.clear();
        for (const std::size_t p : r_parts)
            numbers.push_back(++nodes_so_far[p]);
        for (std::size_t i = 0; i < r_parts.size(); ++i) {
            ExoPiece& r_piece = pieces[r_parts[i]];
            (r_parts.size() == 1 ? r_piece.mInternalNodes : r_piece.mBorderNodes)
                .push_back(numbers[i]);
            for (std::size_t j = 0; j < r_parts.size(); ++j)
                if (j != i)
                    r_piece.mNodeMaps[static_cast<std::int64_t>(r_parts[j])].push_back(numbers[i]);
        }
    }

    // The sides two pieces share: those of shared nodes only, matched by their corners and
    // listed by them, so that both pieces have them in one order.
    struct Side {
        std::array<std::int64_t, 4> mKey{-1, -1, -1, -1};
        std::size_t mCell = 0;
        std::int64_t mSide = 0;
    };
    std::vector<Side> sides;
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const auto cells = rMesh.Cells(b);
        if (cells.IsPolyhedron() || cells.IsRagged() || cells.NumCells() == 0)
            continue;
        const detail::Int64View conn(cells.Conn());
        const std::size_t width = cells.NodesPerCell();
        const std::string& type = cells.Type();
        for (int side = 1;; ++side) {
            const std::vector<std::size_t> corners = exo_side_corners(type, side);
            if (corners.empty())
                break;
            for (std::size_t c = 0; c < cells.NumCells(); ++c) {
                Side entry;
                bool shared = true;
                for (std::size_t i = 0; i < corners.size() && shared; ++i) {
                    entry.mKey[i] = conn[c * width + corners[i]];
                    shared = parts_of[static_cast<std::size_t>(entry.mKey[i])].size() > 1;
                }
                if (!shared)
                    continue;
                std::sort(entry.mKey.begin(), entry.mKey.end());
                entry.mCell = static_cast<std::size_t>(bases[b]) + c;
                entry.mSide = side;
                sides.push_back(entry);
            }
        }
    }
    std::sort(sides.begin(), sides.end(), [](const Side& rA, const Side& rB) {
        return std::tie(rA.mKey, rA.mCell, rA.mSide) < std::tie(rB.mKey, rB.mCell, rB.mSide);
    });
    std::vector<char> at_border(parts.size(), 0);
    for (std::size_t i = 0; i < sides.size(); ++i)
        for (std::size_t j = i + 1; j < sides.size() && sides[j].mKey == sides[i].mKey; ++j) {
            const Side &r_a = sides[i], &r_b = sides[j];
            const std::size_t part_a = parts[r_a.mCell], part_b = parts[r_b.mCell];
            if (part_a == part_b)
                continue;
            at_border[r_a.mCell] = at_border[r_b.mCell] = 1;
            pieces[part_a].mElemMaps[static_cast<std::int64_t>(part_b)].emplace_back(
                cell_number[r_a.mCell], r_a.mSide);
            pieces[part_b].mElemMaps[static_cast<std::int64_t>(part_a)].emplace_back(
                cell_number[r_b.mCell], r_b.mSide);
        }
    for (std::size_t c = 0; c < parts.size(); ++c)
        (at_border[c] ? pieces[parts[c]].mBorderElems : pieces[parts[c]].mInternalElems)
            .push_back(cell_number[c]);

    const std::string count = std::to_string(Count);
    for (std::size_t p = 0; p < Count; ++p) {
        std::vector<std::vector<std::int64_t>> kept(rMesh.NumCellBlocks());
        std::vector<NDArray> piece_cells;
        for (std::size_t b = 0; b < kept.size(); ++b) {
            std::vector<std::int64_t> ids;
            for (std::int64_t c = bases[b]; c < bases[b + 1]; ++c)
                if (parts[static_cast<std::size_t>(c)] == p) {
                    kept[b].push_back(c - bases[b]);
                    ids.push_back(cell_ids[static_cast<std::size_t>(c)]);
                }
            piece_cells.push_back(exo_family_column(ids));
        }
        std::vector<std::int64_t> piece_nodes;
        for (std::size_t i = 0; i < parts_of.size(); ++i)
            if (std::binary_search(parts_of[i].begin(), parts_of[i].end(), p))
                piece_nodes.push_back(node_ids[i]);
        Mesh piece = detail::build_cell_subset(rMesh, kept, "", "", false, "Exodus", true).mMesh;
        piece.AddPointData(detail::kGlobalNodeId, exo_family_column(piece_nodes));
        piece.AddCellData(detail::kGlobalCellId, std::move(piece_cells));
        // SEACAS's name: the piece as wide as the count.
        std::string number = std::to_string(p);
        number.insert(0, count.size() - std::min(count.size(), number.size()), '0');
        exo_write_file(rBase + "." + count + "." + number, piece, true, false, pInfo, nullptr,
                       &pieces[p]);
    }
}

/// The file @p rPath names, or the whole family when it is a member's name and the mesh
/// says which piece each cell is in.
void exo_write(const std::string& rPath, const Mesh& rMesh, const ExodusInfo* pInfo) {
    const std::filesystem::path path(rPath);
    const std::string name = path.filename().string();
    std::string_view base, count, piece;
    if (!rMesh.HasCellData(detail::kPartitionPart) ||
        !detail::parse_nemesis_member(name, base, count, piece)) {
        exo_write_file(rPath, rMesh, true, false, pInfo);
        return;
    }
    constexpr std::size_t kMaxPieces = 1000000;
    const std::size_t pieces = count.size() > 7 ? kMaxPieces + 1 : std::stoul(std::string(count));
    if (pieces == 0 || pieces > kMaxPieces)
        throw WriteError("Exodus: '" + name + "' does not name a family of 1 to " +
                         std::to_string(kMaxPieces) + " pieces");
    exo_write_family((path.parent_path() / std::string(base)).string(), pieces, rMesh, pInfo);
}

}  // namespace

std::unique_ptr<detail::BlockSink> detail::make_exodus_block_sink(const std::string& rPath,
                                                                  const BlockShell& rShell) {
    return std::make_unique<ExodusBlockSink>(rPath, rShell);
}

void write_exodus(const std::string& rPath, const Mesh& rMesh) {
    detail::LibraryLock lock;
    exo_write(rPath, rMesh, nullptr);
}

void write_exodus(const std::string& rPath, const Mesh& rMesh, const ExodusInfo& rInfo) {
    detail::LibraryLock lock;
    exo_write(rPath, rMesh, &rInfo);
}

struct ExodusTimeSeriesWriter::Impl {
    std::string mPath;
    std::unique_ptr<Mesh> mGeometry;
    std::size_t mNumPoints = 0;
    std::vector<std::size_t> mBlockSizes;
    std::vector<std::string> mBlockTypes;
    std::vector<ExoSeriesField> mFields;
    int mNcid = -1;
    std::size_t mNumSteps = 0;
    bool mGrid = false;
    bool mFinalized = false;
    explicit Impl(std::string path) : mPath(std::move(path)) {}
    ~Impl() {
        if (mNcid >= 0)
            nc_close(mNcid);
    }
};

ExodusTimeSeriesWriter::ExodusTimeSeriesWriter(const std::string& rPath) {
    detail::LibraryLock lock;
    mImpl = std::make_unique<Impl>(rPath);
    try {
        if (rPath.empty())
            throw WriteError("Exodus: series path is empty");
    } catch (...) {
        mImpl.reset();
        throw;
    }
}
ExodusTimeSeriesWriter::~ExodusTimeSeriesWriter() {
    detail::LibraryLock lock;
    mImpl.reset();
}
ExodusTimeSeriesWriter::ExodusTimeSeriesWriter(ExodusTimeSeriesWriter&&) noexcept = default;
ExodusTimeSeriesWriter& ExodusTimeSeriesWriter::operator=(
    ExodusTimeSeriesWriter&& rOther) noexcept {
    detail::LibraryLock lock;
    mImpl = std::move(rOther.mImpl);
    return *this;
}

void ExodusTimeSeriesWriter::WritePointsCells(const Mesh& rMesh) {
    detail::LibraryLock lock;
    if (!mImpl || mImpl->mFinalized || mImpl->mGrid)
        throw WriteError("Exodus: write_points_cells requires a new, open series");
    auto geometry =
        detail::clone_mesh(rMesh, [](DataLocation location, const std::string& name, std::string&) {
            return location == DataLocation::Cell && name.starts_with(kExodusAttributePrefix);
        });
    exo_write_file(mImpl->mPath, geometry, false, true);
    mImpl->mNumPoints = rMesh.NumPoints();
    for (const auto block : rMesh.CellRange()) {
        mImpl->mBlockSizes.push_back(block.NumCells());
        mImpl->mBlockTypes.push_back(block.Type());
    }
    mImpl->mGeometry = std::make_unique<Mesh>(std::move(geometry));
    mImpl->mGrid = true;
}

void ExodusTimeSeriesWriter::WriteData(double Time, const Mesh& rMesh) {
    detail::LibraryLock lock;
    if (!mImpl || mImpl->mFinalized || !mImpl->mGrid)
        throw WriteError("Exodus: write_data requires write_points_cells and an open series");
    if (!std::isfinite(Time))
        throw WriteError("Exodus: series time must be finite");
    if (rMesh.NumPoints() != mImpl->mNumPoints ||
        rMesh.NumCellBlocks() != mImpl->mBlockSizes.size())
        throw WriteError("Exodus: series mesh counts do not match the fixed grid");
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b)
        if (rMesh.Cells(b).NumCells() != mImpl->mBlockSizes[b] ||
            rMesh.Cells(b).Type() != mImpl->mBlockTypes[b])
            throw WriteError("Exodus: series cell blocks do not match the fixed grid");
    auto fields = exo_series_fields(rMesh);
    if (mImpl->mNumSteps) {
        if (fields.size() != mImpl->mFields.size())
            throw WriteError("Exodus: series field schema changed");
        for (std::size_t i = 0; i < fields.size(); ++i) {
            const auto& a = fields[i];
            const auto& b = mImpl->mFields[i];
            if (a.mName != b.mName || a.mDtype != b.mDtype || a.mShape != b.mShape ||
                a.mBlock != b.mBlock || a.mPoint != b.mPoint)
                throw WriteError("Exodus: series field schema changed for '" + a.mName + "'");
        }
    } else {
        auto first = detail::clone_mesh(*mImpl->mGeometry);
        for (const auto& field : fields) {
            if (field.mPoint)
                first.AddPointData(field.mName,
                                   detail::data_owned_copy(rMesh.PointData(field.mName)));
            else
                first.AppendCellData(field.mName, detail::data_owned_copy(
                                                      rMesh.CellData(field.mName, field.mBlock)));
        }
        exo_write_file(mImpl->mPath, first, true, true);
        check(nc_open(mImpl->mPath.c_str(), NC_WRITE, &mImpl->mNcid), "open series", true);
        mImpl->mFields = std::move(fields);
        mImpl->mGeometry.reset();
    }
    const auto step = mImpl->mNumSteps;
    for (const auto& field : mImpl->mFields) {
        const auto& data =
            field.mPoint ? rMesh.PointData(field.mName) : rMesh.CellData(field.mName, field.mBlock);
        std::vector<int> vars;
        for (const std::string& name : field.mVariables)
            check(nc_inq_varid(mImpl->mNcid, name.c_str(), &vars.emplace_back()), "series field",
                  true);
        exo_put_components(mImpl->mNcid, vars, step, 0, data, "series field");
    }
    int time_var = 0;
    check(nc_inq_varid(mImpl->mNcid, "time_whole", &time_var), "series time", true);
    check(nc_put_var1_double(mImpl->mNcid, time_var, &step, &Time), "series time", true);
    ++mImpl->mNumSteps;
}

void ExodusTimeSeriesWriter::Flush() {
    detail::LibraryLock lock;
    if (mImpl && mImpl->mNcid >= 0)
        check(nc_sync(mImpl->mNcid), "flush series", true);
}
void ExodusTimeSeriesWriter::Finalize() {
    detail::LibraryLock lock;
    if (!mImpl || mImpl->mFinalized)
        return;
    if (mImpl->mNcid >= 0) {
        check(nc_close(mImpl->mNcid), "close series", true);
        mImpl->mNcid = -1;
    }
    mImpl->mFinalized = true;
    mImpl->mGeometry.reset();
}
std::size_t ExodusTimeSeriesWriter::NumSteps() const {
    return mImpl ? mImpl->mNumSteps : 0;
}
bool ExodusTimeSeriesWriter::Finalized() const {
    return !mImpl || mImpl->mFinalized;
}

}  // namespace meshioplusplus

#endif  // MESHIOPLUSPLUS_HAS_NETCDF
