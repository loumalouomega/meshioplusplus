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
#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <map>
#include <numeric>
#include <optional>
#include <set>
#include <sstream>
#include <string>
#include <system_error>
#include <unordered_map>
#include <utility>
#include <vector>

// Project includes
#include "../detail/cgns_adf.hpp"
#include "../detail/cgns_units.hpp"
#include "../detail/cgns_zone_cells.hpp"
#include "../detail/data_plumbing.hpp"
#include "../detail/region_tree.hpp"
#include "../detail/side_of_tagging.hpp"
#include "../detail/library_lock.hpp"
#include "meshioplusplus/operations/units.hpp"
#include "meshioplusplus/formats/cgns.hpp"
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/face_mesh.hpp"
#include "meshioplusplus/detail/facet_index.hpp"
#include "meshioplusplus/detail/format_compat.hpp"
#include "meshioplusplus/detail/hdf5_util.hpp"
#include "meshioplusplus/detail/length_unit.hpp"
#include "meshioplusplus/detail/node_order.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/detail/provenance.hpp"
#include "meshioplusplus/parallel.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "../detail/lattice_cells.hpp"
#include "../detail/structured_grid.hpp"
#include "../detail/typed_view.hpp"

namespace meshioplusplus {

namespace {

// --- node encoding: CGNS/ADF-over-HDF5's own convention, not an ad hoc one -
//
// Every CGNS node is an HDF5 group carrying four fixed attributes (name/
// label/type/flags) plus, when it has a payload, a dataset literally named
// " data" (leading space -- cgnslib's own ADFH.c: `#define D_DATA " data"`).
// h5::write_attr_string (variable-length UTF-8) and MED's write_attr_bytes
// (NULLPAD, size = strlen) both write the wrong encoding for this: CGNS uses
// fixed-size (33/33/3 bytes) NULLTERM strings.

void cgns_write_attr_str(hid_t loc, const std::string& rName, const std::string& rValue,
                         std::size_t size) {
    h5::Hid t(H5Tcopy(H5T_C_S1), H5Tclose);
    H5Tset_size(t, size);
    H5Tset_strpad(t, H5T_STR_NULLTERM);
    h5::Hid space(H5Screate(H5S_SCALAR), H5Sclose);
    h5::Hid a(H5Acreate2(loc, rName.c_str(), t, space, H5P_DEFAULT, H5P_DEFAULT), H5Aclose);
    if (!a.Valid())
        throw WriteError(detail::format_compat("CGNS: could not create attribute '{}'", rName));
    std::string buf(size, '\0');
    std::memcpy(buf.data(), rValue.data(), std::min(rValue.size(), size));
    H5Awrite(a, t, buf.data());
}

void cgns_write_attr_flags(hid_t loc) {
    hsize_t dim = 1;
    h5::Hid space(H5Screate_simple(1, &dim, nullptr), H5Sclose);
    h5::Hid a(H5Acreate2(loc, "flags", H5T_STD_I32LE, space, H5P_DEFAULT, H5P_DEFAULT), H5Aclose);
    if (!a.Valid())
        throw WriteError("CGNS: could not create 'flags' attribute");
    std::int32_t v = 1;
    H5Awrite(a, H5T_NATIVE_INT32, &v);
}

// The ADF two-character type code for a node's " data" payload dtype.
std::string cgns_type_code(DType dt) {
    switch (dt) {
        case DType::Int32:
            return "I4";
        case DType::Int64:
            return "I8";
        case DType::Float32:
            return "R4";
        case DType::Float64:
            return "R8";
        default:
            throw WriteError("CGNS: unsupported dtype for a CGNS node payload");
    }
}

void cgns_write_node_attrs(hid_t loc, const std::string& rName, const std::string& rLabel,
                           const std::string& rType) {
    cgns_write_attr_str(loc, "name", rName, 33);
    cgns_write_attr_str(loc, "label", rLabel, 33);
    cgns_write_attr_str(loc, "type", rType, 3);
    cgns_write_attr_flags(loc);
}

// The file and every group must track HDF5 link (and attribute) *creation*
// order -- cgnslib's has_child/has_data (ADFH.c) iterate H5_INDEX_CRT_ORDER
// with no name-order fallback, so a file created with the library defaults
// (H5P_DEFAULT) is invisible to a real CGNS reader even though every node
// and attribute is individually well-formed.

h5::Hid cgns_create_file(const std::string& rPath) {
    h5::Hid fcpl(H5Pcreate(H5P_FILE_CREATE), H5Pclose);
    H5Pset_link_creation_order(fcpl, H5P_CRT_ORDER_TRACKED | H5P_CRT_ORDER_INDEXED);
    H5Pset_attr_creation_order(fcpl, H5P_CRT_ORDER_TRACKED | H5P_CRT_ORDER_INDEXED);
    hid_t f = H5Fcreate(rPath.c_str(), H5F_ACC_TRUNC, fcpl, H5P_DEFAULT);
    if (f < 0)
        throw WriteError(detail::format_compat("CGNS: could not create file '{}'", rPath));
    return h5::Hid(f, H5Fclose);
}

h5::Hid cgns_create_group(hid_t loc, const std::string& rName) {
    h5::Hid gcpl(H5Pcreate(H5P_GROUP_CREATE), H5Pclose);
    H5Pset_link_creation_order(gcpl, H5P_CRT_ORDER_TRACKED | H5P_CRT_ORDER_INDEXED);
    H5Pset_attr_creation_order(gcpl, H5P_CRT_ORDER_TRACKED | H5P_CRT_ORDER_INDEXED);
    hid_t g = H5Gcreate2(loc, rName.c_str(), H5P_DEFAULT, gcpl, H5P_DEFAULT);
    if (g < 0)
        throw WriteError(detail::format_compat("CGNS: could not create group '{}'", rName));
    return h5::Hid(g, H5Gclose);
}

// A CHAR (ADF "C1") payload: `rS`'s bytes, zero-padded/truncated to exactly
// `total` bytes (NOT necessarily NUL-terminated -- CGNS text data like
// ZoneType's "Unstructured" carries no terminator, only its declared length).
NDArray cgns_padded_int8(const std::string& rS, std::size_t total) {
    NDArray out(DType::Int8, {total});  // zero-filled
    std::memcpy(out.As<std::int8_t>(), rS.data(), std::min(rS.size(), total));
    return out;
}

std::string cgns_hdf5_version_string() {
    unsigned maj = 0, min = 0, rel = 0;
    H5get_libversion(&maj, &min, &rel);
    auto os = detail::make_classic_ostringstream();
    os << "HDF5 Version " << maj << "." << min << "." << rel;
    return os.str();
}

// --- meshio++ <-> CGNS ElementType_t table ----------------------------------
//
// Derived from the SIDS element-numbering-conventions edge/face tables and
// cross-checked against VTK's own CGNS translator tables (doc/formats/
// cgns.md records the sources and the per-type derivation). Permutations are
// involutions (a block swap), applied identically on read and write:
// `dst[c] = src[p[c]]`, exactly `med_node_perm()`'s convention.
//
// Deliberately NOT here (a `WriteError`/`ReadError` names them instead of
// guessing): the cubic/quartic Lagrange families (line4, triangle10, quad16,
// tetra20, hexahedron64, ...), whose SIDS interior-node order is shown only
// in image-only figures with no text source to verify against, and anything
// ragged (polygon/polyhedron), which CGNS has no fixed-size representation
// for at all (MIXED/NGON_n/NFACE_n sections are not written by meshio++).
struct CgnsTypeInfo {
    std::string mCgnsName;
    int mCode;
};

const std::unordered_map<std::string, CgnsTypeInfo>& cgns_type_table() {
    // The SIDS node order of PENTA_15/18 and HEXA_20/27 differs from
    // meshio++'s; those permutations live in the node-ordering registry
    // (detail/node_order.cpp, format "cgns").
    static const std::unordered_map<std::string, CgnsTypeInfo> m = {
        {"vertex", {"NODE", 2}},
        {"line", {"BAR_2", 3}},
        {"line3", {"BAR_3", 4}},
        {"triangle", {"TRI_3", 5}},
        {"triangle6", {"TRI_6", 6}},
        {"quad", {"QUAD_4", 7}},
        {"quad8", {"QUAD_8", 8}},
        {"quad9", {"QUAD_9", 9}},
        {"tetra", {"TETRA_4", 10}},
        {"tetra10", {"TETRA_10", 11}},
        {"pyramid", {"PYRA_5", 12}},
        {"pyramid14", {"PYRA_14", 13}},
        {"wedge", {"PENTA_6", 14}},
        {"wedge15", {"PENTA_15", 15}},
        {"wedge18", {"PENTA_18", 16}},
        {"hexahedron", {"HEXA_8", 17}},
        {"hexahedron20", {"HEXA_20", 18}},
        {"hexahedron27", {"HEXA_27", 19}},
        // PYRA_13's code (21) is non-monotonic -- appended to ElementType_t
        // after MIXED in the CGNS enum -- not a typo.
        {"pyramid13", {"PYRA_13", 21}},
    };
    return m;
}

/// The gather table taking a SIDS row to meshio++'s (@p ToMeshio) or back;
/// nullptr for the identity.
const std::vector<int>* cgns_perm(const std::string& rMeshioType, bool ToMeshio) {
    const detail::NodeOrder* order = detail::node_order("cgns", rMeshioType);
    if (!order)
        return nullptr;
    return ToMeshio ? &order->mToMeshio : &order->mFromMeshio;
}

const std::unordered_map<int, std::string>& cgns_code_to_meshio() {
    static const std::unordered_map<int, std::string> m = [] {
        std::unordered_map<int, std::string> out;
        for (const auto& kv : cgns_type_table())
            out.emplace(kv.second.mCode, kv.first);
        return out;
    }();
    return m;
}

const std::unordered_map<int, std::string>& cgns_code_to_name() {
    static const std::unordered_map<int, std::string> m = {
        {2, "NODE"},      {3, "BAR_2"},     {4, "BAR_3"},    {5, "TRI_3"},     {6, "TRI_6"},
        {7, "QUAD_4"},    {8, "QUAD_8"},    {9, "QUAD_9"},   {10, "TETRA_4"},  {11, "TETRA_10"},
        {12, "PYRA_5"},   {13, "PYRA_14"},  {14, "PENTA_6"}, {15, "PENTA_15"}, {16, "PENTA_18"},
        {17, "HEXA_8"},   {18, "HEXA_20"},  {19, "HEXA_27"}, {20, "MIXED"},    {21, "PYRA_13"},
        {22, "NGON_n"},   {23, "NFACE_n"},  {24, "BAR_4"},   {26, "TRI_10"},   {28, "QUAD_16"},
        {30, "TETRA_20"}, {36, "PENTA_40"}, {39, "HEXA_64"},
    };
    return m;
}

// Apply an optional column gather (`dst[c] = src[p[c]]`) and additive shift to
// an (n, k) row-major connectivity array (CGNS is element-major/row-major,
// unlike MED's Fortran storage, so no transpose is needed -- only the
// permutation): cgns_perm(type, false) and shift=+1 write, cgns_perm(type,
// true) and shift=-1 read.
NDArray cgns_permute_conn(const NDArray& rConn, std::size_t n, std::size_t k, std::int64_t shift,
                          const std::vector<int>* pPerm) {
    const int* p = (pPerm && pPerm->size() == k) ? pPerm->data() : nullptr;
    NDArray out(rConn.Dtype(), {n, k});
    detail::dispatch_dtype(rConn.Dtype(), [&]<class T>() {
        const T* src = rConn.As<T>();
        T* dst = out.As<T>();
        const T s = static_cast<T>(shift);
        parallel_for_bw(n, [&](std::size_t i) {
            for (std::size_t c = 0; c < k; ++c) {
                const std::size_t sc = p ? static_cast<std::size_t>(p[c]) : c;
                dst[i * k + c] = static_cast<T>(src[i * k + sc] + s);
            }
        });
    });
    return out;
}

// --- legacy (pre-v9.8.0) layout: read-only, byte-for-byte the old reader ---
Mesh cgns_read_legacy(hid_t f) {
    if (!h5::exists(f, "Base"))
        throw ReadError("Expected \"Base\" in file. Malformed CGNS?");
    h5::Hid base = h5::open_group(f, "Base");
    if (!h5::exists(base, "Zone1"))
        throw ReadError("Expected \"Zone1\" in \"Base\". Malformed CGNS?");
    h5::Hid zone = h5::open_group(base, "Zone1");

    h5::Hid coords = h5::open_group(zone, "GridCoordinates");
    h5::Hid gx = h5::open_group(coords, "CoordinateX");
    h5::Hid gy = h5::open_group(coords, "CoordinateY");
    h5::Hid gz = h5::open_group(coords, "CoordinateZ");
    NDArray x = h5::read_dataset(gx, " data");
    NDArray y = h5::read_dataset(gy, " data");
    NDArray z = h5::read_dataset(gz, " data");

    const std::size_t n = x.Shape().empty() ? 0 : x.Shape()[0];
    Mesh mesh;
    NDArray pts(DType::Float64, {n, 3});
    double* pp = pts.As<double>();
    const detail::DoubleView xs(x), ys(y), zs(z);
    for (std::size_t i = 0; i < n; ++i) {
        pp[i * 3 + 0] = xs[i];
        pp[i * 3 + 1] = ys[i];
        pp[i * 3 + 2] = zs[i];
    }
    mesh.AssignPoints(std::move(pts));

    h5::Hid elems = h5::open_group(zone, "GridElements");
    h5::Hid rng = h5::open_group(elems, "ElementRange");
    h5::Hid conn = h5::open_group(elems, "ElementConnectivity");
    NDArray range = h5::read_dataset(rng, " data");
    NDArray flat = h5::read_dataset(conn, " data");

    if (range.Size() < 2)
        throw ReadError("CGNS: malformed ElementRange");
    std::int64_t idx_max = detail::read_int(range, 1);  // one header value
    if (idx_max <= 0 || flat.Size() % static_cast<std::size_t>(idx_max) != 0)
        throw ReadError("CGNS: malformed ElementConnectivity");
    std::size_t k = flat.Size() / static_cast<std::size_t>(idx_max);
    if (k != 4)
        throw ReadError("Can only read tetrahedra.");

    NDArray cells(flat.Dtype(), {static_cast<std::size_t>(idx_max), k});
    const detail::Int64View flat_values(flat);
    for (std::size_t i = 0; i < flat.Size(); ++i) {
        std::int64_t v = flat_values[i] - 1;
        switch (cells.Dtype()) {
            case DType::Int32:
                cells.As<std::int32_t>()[i] = static_cast<std::int32_t>(v);
                break;
            case DType::Int64:
                cells.As<std::int64_t>()[i] = v;
                break;
            case DType::UInt32:
                cells.As<std::uint32_t>()[i] = static_cast<std::uint32_t>(v);
                break;
            case DType::UInt64:
                cells.As<std::uint64_t>()[i] = static_cast<std::uint64_t>(v);
                break;
            default:
                throw ReadError("CGNS: unexpected connectivity dtype");
        }
    }
    mesh.AddCellBlock("tetra", std::move(cells));
    return mesh;
}

// Every reserved payload dataset this format writes (" data", " format",
// " hdf5version") starts with a leading space by the ADF-over-HDF5
// convention; no legitimate CGNS *node* (a group) is named that way, so this
// is what lets group-enumeration loops below skip a location's own payload
// dataset without mis-opening it as a group.
bool cgns_is_reserved_name(const std::string& rName) {
    return !rName.empty() && rName[0] == ' ';
}

// The two CGNS ElementType_t codes that describe a cell by its FACES rather
// than by a fixed node count.
constexpr int kCgnsNgon = 22;   // NGON_n:  a face, given as a node list
constexpr int kCgnsMixed = 20;  // MIXED: each element's own code precedes its nodes
constexpr int kCgnsNface = 23;  // NFACE_n: a cell, given as SIGNED face ids

// meshio++ spells a jagged 2D block `polygon`/`polygon2`/`polygon<N>` and a 3D
// one `polyhedron<N>`. Both families map to the face-based sections, so the
// test is on the NAME prefix -- see the note at the writer's validation loop
// for why `IsRagged()` is the wrong question.
bool cgns_is_polygon_type(const std::string& rType) {
    return rType.starts_with("polygon");
}

bool cgns_is_polyhedron_type(const std::string& rType) {
    return rType.starts_with("polyhedron");
}

/// One NGON_n / NFACE_n section, read into flat CSR.
struct CgnsPolySection {
    std::string mName;
    int mCode = 0;
    std::int64_t mFirst = 0, mLast = 0;
    std::vector<std::int64_t> mOffsets;  ///< `count + 1` entries into mData
    std::vector<std::int64_t> mData;     ///< 1-based node ids, or SIGNED face element ids
    std::size_t Count() const { return mOffsets.empty() ? 0 : mOffsets.size() - 1; }
};

/**
 * @brief Read one face-based element section.
 *
 * meshio++ writes the CGNS >= 4.0 layout (`ElementStartOffset` beside
 * `ElementConnectivity`) and reads that and the CGNS 3.x one, which has no offsets and
 * prefixes each row with its own length.
 */
CgnsPolySection cgns_read_poly_section(h5::Hid& rSect, const std::string& rName, int Code) {
    CgnsPolySection out;
    out.mName = rName;
    out.mCode = Code;

    h5::Hid rng = h5::open_group(rSect, "ElementRange");
    NDArray range = h5::read_dataset(rng, " data");
    out.mFirst = detail::read_int(range, 0);
    out.mLast = detail::read_int(range, 1);
    const std::size_t n =
        out.mLast >= out.mFirst ? static_cast<std::size_t>(out.mLast - out.mFirst + 1) : 0;

    if (!h5::exists(rSect, "ElementStartOffset")) {
        h5::Hid cg = h5::open_group(rSect, "ElementConnectivity");
        const NDArray conn = h5::read_dataset(cg, " data");
        const detail::Int64View values(conn);
        if (n > conn.Size())
            throw ReadError(detail::format_compat(
                "CGNS: section '{}' declares {} elements but ElementConnectivity has {} entries",
                rName, n, conn.Size()));
        out.mOffsets.reserve(n + 1);
        out.mOffsets.push_back(0);
        out.mData.reserve(conn.Size() - n);
        std::size_t at = 0;
        for (std::size_t i = 0; i < n; ++i) {
            const std::int64_t length = at < conn.Size() ? values[at] : -1;
            if (length < 0 || static_cast<std::size_t>(length) > conn.Size() - at - 1)
                throw ReadError(detail::format_compat(
                    "CGNS: section '{}' has no ElementStartOffset, and its ElementConnectivity "
                    "does not hold {} rows that begin with their length",
                    rName, n));
            for (std::int64_t j = 0; j < length; ++j)
                out.mData.push_back(values[++at]);
            ++at;
            out.mOffsets.push_back(static_cast<std::int64_t>(out.mData.size()));
        }
        return out;
    }

    h5::Hid og = h5::open_group(rSect, "ElementStartOffset");
    NDArray off = h5::read_dataset(og, " data");
    if (off.Size() != n + 1)
        throw ReadError(detail::format_compat(
            "CGNS: section '{}' declares {} elements but ElementStartOffset has {} entries "
            "(expected {})",
            rName, n, off.Size(), n + 1));
    out.mOffsets.resize(off.Size());
    const detail::Int64View off_values(off);
    for (std::size_t i = 0; i < off.Size(); ++i) {
        out.mOffsets[i] = off_values[i];
        if (out.mOffsets[i] < 0 || (i > 0 && out.mOffsets[i] < out.mOffsets[i - 1]))
            throw ReadError(detail::format_compat(
                "CGNS: section '{}' has an ElementStartOffset that is negative or decreasing",
                rName));
    }

    h5::Hid cg = h5::open_group(rSect, "ElementConnectivity");
    NDArray conn = h5::read_dataset(cg, " data");
    if (!out.mOffsets.empty() && out.mOffsets.back() != static_cast<std::int64_t>(conn.Size()))
        throw ReadError(detail::format_compat(
            "CGNS: section '{}' has ElementStartOffset ending at {} but ElementConnectivity has "
            "{} entries",
            rName, out.mOffsets.back(), conn.Size()));
    out.mData.resize(conn.Size());
    const detail::Int64View conn_values(conn);
    for (std::size_t i = 0; i < conn.Size(); ++i)
        out.mData[i] = conn_values[i];
    return out;
}

/// One section's element numbers and the zone's cells they are: from `mStart` in order, or,
/// for a section split by cell type or node count, `mCells` (one per element).
struct CgnsSectionRange {
    std::int64_t mFirst, mLast, mStart;
    std::vector<std::int64_t> mCells = {};
};

/// The zone-local cell of element number @p Element, or -1.
std::int64_t cgns_zone_cell(const std::vector<CgnsSectionRange>& rSections, std::int64_t Element) {
    for (const CgnsSectionRange& r : rSections)
        if (r.mFirst <= Element && Element <= r.mLast)
            return r.mCells.empty() ? r.mStart + (Element - r.mFirst)
                                    : r.mCells[static_cast<std::size_t>(Element - r.mFirst)];
    return -1;
}

/// The `(zone cell, local facet)` that owns a face of an `NGON_n` face pool (its first one),
/// by the face's element number.
using CgnsPoolFaces = std::unordered_map<std::int64_t, std::pair<std::int64_t, std::int64_t>>;

/// The cells of a zone whose faces name them (`ParentElements`, `(2, faces)`) and that has no
/// `NFACE_n`, as the `NFACE_n` section it leaves out: a face counts for its first parent as it
/// is and for its second reversed. Empty when no face has a parent.
std::optional<CgnsPolySection> cgns_cells_from_parents(
    hid_t Zone, const std::map<std::int64_t, CgnsPolySection>& rPoly) {
    std::vector<std::pair<std::int64_t, std::int64_t>> uses;  // (cell element, signed face)
    std::int64_t last_face = 0;
    for (const auto& [first, section] : rPoly) {
        last_face = std::max(last_face, section.mLast);
        h5::Hid sect = h5::open_group(Zone, section.mName);
        const char* name = h5::exists(sect, "ParentElements") ? "ParentElements" : "ParentData";
        if (!h5::exists(sect, name))
            return std::nullopt;
        h5::Hid node = h5::open_group(sect, name);
        const NDArray parents = h5::read_dataset(node, " data");
        const std::size_t n = section.Count();
        if (parents.Size() < 2 * n)
            throw ReadError(
                detail::format_compat("CGNS: section '{}' has {} faces but its {} holds {} values",
                                      section.mName, n, name, parents.Size()));
        const detail::Int64View values(parents);
        for (std::size_t f = 0; f < n; ++f) {
            const std::int64_t face = first + static_cast<std::int64_t>(f);
            if (values[f] > 0)
                uses.emplace_back(values[f], face);
            if (values[n + f] > 0)
                uses.emplace_back(values[n + f], -face);
        }
    }
    if (uses.empty())
        return std::nullopt;
    std::stable_sort(uses.begin(), uses.end(),
                     [](const auto& rA, const auto& rB) { return rA.first < rB.first; });
    CgnsPolySection cells;
    cells.mName = "ParentElements";
    cells.mCode = kCgnsNface;
    cells.mOffsets.push_back(0);
    for (std::size_t u = 0; u < uses.size(); ++u) {
        if (u > 0 && uses[u].first != uses[u - 1].first) {
            if (uses[u].first != uses[u - 1].first + 1)
                throw ReadError(detail::format_compat(
                    "CGNS: the faces' ParentElements name no face of element {}",
                    uses[u - 1].first + 1));
            cells.mOffsets.push_back(static_cast<std::int64_t>(u));
        }
        cells.mData.push_back(uses[u].second);
    }
    cells.mOffsets.push_back(static_cast<std::int64_t>(uses.size()));
    // The cells' own element numbers, unless a file counts them from one beside the faces.
    cells.mFirst = uses.front().first > last_face ? uses.front().first : last_face + 1;
    cells.mLast = cells.mFirst + static_cast<std::int64_t>(cells.Count()) - 1;
    return cells;
}

/// The elements of one type in a `MIXED` section.
struct CgnsMixedGroup {
    std::string mType;
    std::vector<std::size_t> mMembers;  ///< indices in the section
    std::vector<std::int64_t> mConn;    ///< 0-based, in meshio++'s node order
};

/// A `MIXED` section, in which each element's type code precedes its nodes, as one group per
/// type in the order they first appear. (CGNS 4's `ElementStartOffset` repeats what the codes
/// say.)
std::vector<CgnsMixedGroup> cgns_read_mixed_section(hid_t Section, const std::string& rName,
                                                    std::size_t Count, std::int64_t PointOffset) {
    h5::Hid node = h5::open_group(Section, "ElementConnectivity");
    const NDArray conn = h5::read_dataset(node, " data");
    const detail::Int64View values(conn);
    if (Count > conn.Size())
        throw ReadError(detail::format_compat(
            "CGNS: section '{}' declares {} elements but ElementConnectivity has {} entries", rName,
            Count, conn.Size()));
    struct Kind {
        std::size_t mGroup;
        std::size_t mNodes;
        const std::vector<int>* mpPerm;
    };
    std::map<std::int64_t, Kind> kinds;
    std::vector<CgnsMixedGroup> groups;
    std::size_t at = 0;
    for (std::size_t e = 0; e < Count; ++e) {
        const std::int64_t code = at < conn.Size() ? values[at] : -1;
        auto kind = kinds.find(code);
        if (kind == kinds.end()) {
            const auto type = code < 0 || code > INT32_MAX
                                  ? cgns_code_to_meshio().end()
                                  : cgns_code_to_meshio().find(static_cast<int>(code));
            if (type == cgns_code_to_meshio().end())
                throw ReadError(detail::format_compat(
                    "CGNS: element {} of the MIXED section '{}' has type code {}, which "
                    "meshio++ does not read",
                    e + 1, rName, code));
            const auto nodes =
                static_cast<std::size_t>(cell_type_num_nodes(cell_type_from_name(type->second)));
            kind = kinds.emplace(code, Kind{groups.size(), nodes, cgns_perm(type->second, true)})
                       .first;
            groups.push_back({type->second, {}, {}});
        }
        const auto& [group, nodes, p_perm] = kind->second;
        if (nodes > conn.Size() - at - 1)
            throw ReadError(detail::format_compat(
                "CGNS: the ElementConnectivity of the MIXED section '{}' ends inside element {}",
                rName, e + 1));
        groups[group].mMembers.push_back(e);
        for (std::size_t j = 0; j < nodes; ++j) {
            const std::size_t from = p_perm ? static_cast<std::size_t>((*p_perm)[j]) : j;
            groups[group].mConn.push_back(values[at + 1 + from] - 1 + PointOffset);
        }
        at += 1 + nodes;
    }
    if (at != conn.Size())
        throw ReadError(detail::format_compat(
            "CGNS: the ElementConnectivity of the MIXED section '{}' has {} entries, but its {} "
            "elements take {}",
            rName, conn.Size(), Count, at));
    return groups;
}

/// The `(cell, facet)` that owns each face a zone's `NFACE_n` cells use, by element number.
CgnsPoolFaces cgns_pool_faces(const std::map<std::int64_t, CgnsPolySection>& rPoly,
                              const std::vector<CgnsSectionRange>& rSections) {
    CgnsPoolFaces owners;
    for (const auto& [first, section] : rPoly) {
        if (section.mCode != kCgnsNface)
            continue;
        for (std::size_t c = 0; c < section.Count(); ++c) {
            const std::int64_t cell =
                cgns_zone_cell(rSections, section.mFirst + static_cast<std::int64_t>(c));
            for (std::int64_t j = section.mOffsets[c]; cell >= 0 && j < section.mOffsets[c + 1];
                 ++j) {
                const std::int64_t face = section.mData[static_cast<std::size_t>(j)];
                owners.try_emplace(face < 0 ? -face : face, cell, j - section.mOffsets[c]);
            }
        }
    }
    return owners;
}

/**
 * @brief Write one face-based element section.
 *
 * CGNS >= 4.0 stores a variable-length section as `ElementStartOffset`
 * (`nElems + 1` cumulative offsets) beside `ElementConnectivity`; CGNS 3.x
 * instead prefixed each row with its own length inline. meshio++ writes the
 * 4.0 layout **only** -- a writer picks its layout, so the version split that
 * makes `cg_poly_elements_read` worth having on the READ side simply does not
 * arise here.
 */
void cgns_write_poly_section(h5::Hid& rZone, const std::string& rName, int Code, std::int64_t First,
                             std::int64_t Last, const std::vector<std::int64_t>& rOffsets,
                             const std::vector<std::int64_t>& rData, int GzipLevel) {
    h5::Hid sect = cgns_create_group(rZone, rName);
    cgns_write_node_attrs(sect, rName, "Elements_t", "I4");
    {
        NDArray sdata(DType::Int32, {2});
        sdata.As<std::int32_t>()[0] = Code;
        sdata.As<std::int32_t>()[1] = 0;  // ElementSizeBoundary: unsorted
        h5::write_dataset(sect, " data", sdata);
    }
    h5::Hid rng = cgns_create_group(sect, "ElementRange");
    cgns_write_node_attrs(rng, "ElementRange", "IndexRange_t", cgns_type_code(DType::Int64));
    {
        NDArray rdata(DType::Int64, {2});
        rdata.As<std::int64_t>()[0] = First;
        rdata.As<std::int64_t>()[1] = Last;
        h5::write_dataset(rng, " data", rdata);
    }
    {
        NDArray off(DType::Int64, {rOffsets.size()});
        std::copy(rOffsets.begin(), rOffsets.end(), off.As<std::int64_t>());
        h5::Hid g = cgns_create_group(sect, "ElementStartOffset");
        cgns_write_node_attrs(g, "ElementStartOffset", "DataArray_t", cgns_type_code(DType::Int64));
        h5::write_dataset(g, " data", off, GzipLevel);
    }
    {
        NDArray conn(DType::Int64, {rData.size()});
        std::copy(rData.begin(), rData.end(), conn.As<std::int64_t>());
        h5::Hid g = cgns_create_group(sect, "ElementConnectivity");
        cgns_write_node_attrs(g, "ElementConnectivity", "DataArray_t",
                              cgns_type_code(DType::Int64));
        h5::write_dataset(g, " data", conn, GzipLevel);
    }
}

// Whether the root has a child group whose "label" attribute is
// "CGNSBase_t" -- the structural (not extension/version-based) discriminator
// between the spec layout and the pre-v9.8.0 legacy one.
bool cgns_is_spec_layout(hid_t f) {
    for (const std::string& name : h5::group_links(f)) {
        if (cgns_is_reserved_name(name))
            continue;
        h5::Hid g = h5::open_group(f, name);
        if (h5::has_attr(g, "label") && h5::read_attr_string(g, "label") == "CGNSBase_t")
            return true;
    }
    return false;
}

// --- FlowSolution_t: point/cell data ----------------------------------------
//
// CGNS has NO component concept: one `DataArray_t` is one scalar, and there is
// no `NumberOfComponents` anywhere in the SIDS. A k>1 meshio++ array is
// therefore split into k sibling `DataArray_t` nodes suffixed `_0.._k-1` and
// re-joined on read from a contiguous run -- a documented meshio++ convention
// (see doc/formats/cgns.md), not something SIDS specifies.
constexpr const char* kCgnsVertexSolution = "FlowSolution";
constexpr const char* kCgnsCellSolution = "FlowSolutionCells";

/// `<base>_<i>` for a component of a multi-component array, or `<base>` when
/// the array is scalar. The single owner of the suffix convention.
std::string cgns_component_name(const std::string& rBase, std::size_t k, std::size_t i) {
    return k <= 1 ? rBase : rBase + "_" + std::to_string(i);
}

/// Write one `DataArray_t` holding component `i` of `rArr` (stride `k`).
/// The width of one `DimensionalUnits_t` name (C1 [5][32]).
constexpr std::size_t kCgnsArrayUnitWidth = 32;

/// The SIDS unit children (detail/cgns_units.hpp) of a solution array, for a
/// declared `meshio:unit:<array>`.
void cgns_write_array_units(hid_t g, const FieldUnit& rUnit) {
    const auto r8 = [&](const char* pName, const char* pLabel, const double* pValues,
                        std::size_t n) {
        NDArray a(DType::Float64, {n});
        std::copy(pValues, pValues + n, a.As<double>());
        h5::Hid node = cgns_create_group(g, pName);
        cgns_write_node_attrs(node, pName, pLabel, "R8");
        h5::write_dataset(node, " data", a);
    };
    h5::Hid dc = cgns_create_group(g, "DataClass");
    cgns_write_node_attrs(dc, "DataClass", "DataClass_t", "C1");
    const std::string dimensional = "Dimensional";
    h5::write_dataset(dc, " data", cgns_padded_int8(dimensional, dimensional.size()));
    NDArray units(DType::Int8, {std::size_t{5}, kCgnsArrayUnitWidth});
    std::int8_t* p = units.As<std::int8_t>();
    std::memset(p, ' ', 5 * kCgnsArrayUnitWidth);
    for (std::size_t r = 0; r < 5; ++r) {
        const std::string name = detail::cgns_si_unit_names()[r];
        // NOLINTNEXTLINE(bugprone-not-null-terminated-result): a field of a fixed width
        std::memcpy(p + r * kCgnsArrayUnitWidth, name.data(), name.size());
    }
    h5::Hid du = cgns_create_group(g, "DimensionalUnits");
    cgns_write_node_attrs(du, "DimensionalUnits", "DimensionalUnits_t", "C1");
    h5::write_dataset(du, " data", units);
    const std::array<double, 5> exps = detail::cgns_sids_exponents(rUnit);
    r8("DimensionalExponents", "DimensionalExponents_t", exps.data(), 5);
    const std::array<double, 3> extra = detail::cgns_sids_additional(rUnit);
    if (extra[0] != 0.0 || extra[1] != 0.0 || extra[2] != 0.0)
        r8("AdditionalExponents", "AdditionalExponents_t", extra.data(), 3);
    if (rUnit.mScale != 1.0) {
        const double conv[2] = {rUnit.mScale, 0.0};
        r8("DataConversion", "DataConversion_t", conv, 2);
    }
}

/// The unit a solution array's SIDS children state, when they state one.
bool cgns_read_array_units(hid_t g, FieldUnit& rOut) {
    if (!h5::exists(g, "DimensionalExponents"))
        return false;
    const auto r8 = [&](const char* pName, double* pOut, std::size_t n) {
        if (!h5::exists(g, pName))
            return false;
        h5::Hid node = h5::open_group(g, pName);
        if (!h5::exists(node, " data"))
            return false;
        const NDArray raw = h5::read_dataset(node, " data");
        if (raw.Size() < n)
            return false;
        for (std::size_t i = 0; i < n; ++i)
            pOut[i] = detail::read_double(raw, i);
        return true;
    };
    std::array<double, 5> exps{};
    std::array<double, 3> extra{};
    double conv[2] = {1.0, 0.0};
    if (!r8("DimensionalExponents", exps.data(), 5))
        return false;
    r8("AdditionalExponents", extra.data(), 3);
    r8("DataConversion", conv, 2);
    if (conv[1] != 0.0)
        return false;  // an offset scale (Celsius) is no meshio:unit
    std::array<std::string, 5> names;
    if (h5::exists(g, "DimensionalUnits")) {
        h5::Hid du = h5::open_group(g, "DimensionalUnits");
        if (h5::exists(du, " data")) {
            const NDArray raw = h5::read_dataset(du, " data");
            for (std::size_t r = 0; r < 5 && (r + 1) * kCgnsArrayUnitWidth <= raw.Size(); ++r) {
                std::string text(kCgnsArrayUnitWidth, '\0');
                for (std::size_t i = 0; i < kCgnsArrayUnitWidth; ++i)
                    text[i] = static_cast<char>(detail::read_int(raw, r * kCgnsArrayUnitWidth + i));
                const std::size_t end = text.find_last_not_of(std::string("\0 ", 2));
                names[r] = end == std::string::npos ? std::string() : text.substr(0, end + 1);
                if (names[r] == "Null")
                    names[r].clear();
            }
        }
    }
    return detail::cgns_unit_from_sids(exps, extra, conv[0], names, rOut);
}

void cgns_write_solution_array(hid_t sol, const std::string& rName, const NDArray& rArr,
                               std::size_t rows, std::size_t k, std::size_t i, int gzip_level,
                               const FieldUnit* pUnit = nullptr) {
    NDArray col(DType::Float64, {rows});
    double* dst = col.As<double>();
    const detail::DoubleView values(rArr);
    for (std::size_t r = 0; r < rows; ++r)
        dst[r] = values[r * k + i];
    h5::Hid g = cgns_create_group(sol, rName);
    cgns_write_node_attrs(g, rName, "DataArray_t", "R8");
    h5::write_dataset(g, " data", col, gzip_level);
    if (pUnit)
        cgns_write_array_units(g, *pUnit);
}

/// The `FlowSolution_t` node plus its `GridLocation_t` child, or an invalid
/// handle when the caller has nothing to write.
h5::Hid cgns_create_solution(hid_t zone, const std::string& rName, const std::string& rLocation) {
    h5::Hid sol = cgns_create_group(zone, rName);
    cgns_write_node_attrs(sol, rName, "FlowSolution_t", "MT");
    h5::Hid gl = cgns_create_group(sol, "GridLocation");
    cgns_write_node_attrs(gl, "GridLocation", "GridLocation_t", "C1");
    // Like ZoneType's payload: the declared length carries the string, with no
    // trailing NUL.
    h5::write_dataset(gl, " data", cgns_padded_int8(rLocation, rLocation.size()));
    return sol;
}

/// Re-join a zone's `DataArray_t` children into meshio++ arrays, undoing the
/// `_0.._k-1` split. Returns `name -> (rows, k)` interleaved Float64 arrays.
/// `rExpectedRows` is `NVertex`/`NCell`; a mismatch is a `ReadError`.
/// One zone's solutions as read: point arrays and per-block cell arrays, in the order met.
struct CgnsZoneFields {
    std::size_t mPoints = 0;
    std::vector<std::size_t> mBlocks;
    std::vector<std::string> mPointNames, mCellNames;
    std::map<std::string, NDArray> mPoint;
    std::map<std::string, std::vector<NDArray>> mCell;

    void AddPoint(const std::string& rName, NDArray Array) {
        if (!mPoint.count(rName))
            mPointNames.push_back(rName);
        mPoint.insert_or_assign(rName, std::move(Array));
    }
    void AddCell(const std::string& rName, std::vector<NDArray> Blocks) {
        if (!mCell.count(rName))
            mCellNames.push_back(rName);
        mCell.insert_or_assign(rName, std::move(Blocks));
    }
};

/// The per-zone solutions of a file as `point_data` and `cell_data`: each array concatenated over
/// the zones in block order, a zone without it filled with NaN (`merge`'s `Fill` policy); the twin
/// of the Python `_join_zone_fields`. One zone's arrays are added as they are.
void cgns_add_zone_fields(Mesh& rMesh, std::vector<CgnsZoneFields>& rZones) {
    std::vector<std::string> point_names, cell_names;
    for (const auto& z : rZones) {
        for (const auto& n : z.mPointNames)
            if (std::find(point_names.begin(), point_names.end(), n) == point_names.end())
                point_names.push_back(n);
        for (const auto& n : z.mCellNames)
            if (std::find(cell_names.begin(), cell_names.end(), n) == cell_names.end())
                cell_names.push_back(n);
    }
    for (const std::string& name : point_names) {
        if (rZones.size() == 1) {
            rMesh.AddPointData(name, std::move(rZones[0].mPoint.at(name)));
            continue;
        }
        const NDArray* tmpl = nullptr;
        for (const auto& z : rZones)
            if (z.mPoint.count(name)) {
                tmpl = &z.mPoint.at(name);
                break;
            }
        if (!tmpl)
            throw ReadError("CGNS: point data array '" + name + "' missing from all zones");
        std::size_t total = 0, cols = detail::cols(*tmpl);
        for (const auto& z : rZones)
            total += z.mPoints;
        std::vector<std::size_t> shape = tmpl->Shape();
        shape[0] = total;
        NDArray out(DType::Float64, shape);
        double* dst = out.As<double>();
        std::size_t row = 0;
        for (const auto& z : rZones) {
            if (z.mPoint.count(name)) {
                const detail::DoubleView v(z.mPoint.at(name));
                for (std::size_t i = 0; i < z.mPoints * cols; ++i)
                    dst[row * cols + i] = v[i];
            } else {
                for (std::size_t i = 0; i < z.mPoints * cols; ++i)
                    dst[row * cols + i] = std::nan("");
            }
            row += z.mPoints;
        }
        rMesh.AddPointData(name, std::move(out));
    }
    for (const std::string& name : cell_names) {
        const NDArray* tmpl = nullptr;
        for (const auto& z : rZones)
            if (z.mCell.count(name) && !z.mCell.at(name).empty()) {
                tmpl = &z.mCell.at(name)[0];
                break;
            }
        std::vector<NDArray> blocks;
        for (auto& z : rZones) {
            if (z.mCell.count(name)) {
                for (NDArray& b : z.mCell.at(name))
                    blocks.push_back(std::move(b));
            } else if (tmpl) {
                for (const std::size_t nb : z.mBlocks)
                    blocks.push_back(detail::cgns_nan_like(*tmpl, nb));
            }
        }
        rMesh.AddCellData(name, std::move(blocks));
    }
}

/// A solution array without its rind planes: `Rind_t` is `(lo, hi)` per index direction, `i` first,
/// and the array's own axes are the reverse of that (`(nk, nj, ni)`); a 1-D array (an unstructured
/// zone) uses the first pair. The result is flat, as the callers take arrays.
NDArray cgns_strip_rind(const NDArray& rA, const std::vector<std::int64_t>& rRind) {
    bool any = false;
    for (const std::int64_t v : rRind)
        any = any || v != 0;
    if (!any)
        return rA;
    const std::vector<std::size_t>& shape = rA.Shape();
    const std::size_t nd = std::max<std::size_t>(shape.size(), 1);
    std::vector<std::size_t> lo(nd, 0), hi(nd, 0);
    for (std::size_t ax = 0; ax < nd; ++ax) {
        const std::size_t pair = nd - 1 - ax;  // axis 0 is the slowest, k
        if (2 * pair + 1 < rRind.size()) {
            lo[ax] = static_cast<std::size_t>(std::max<std::int64_t>(rRind[2 * pair], 0));
            hi[ax] = static_cast<std::size_t>(std::max<std::int64_t>(rRind[2 * pair + 1], 0));
        }
    }
    std::vector<std::size_t> dims = shape.empty() ? std::vector<std::size_t>{rA.Size()} : shape;
    std::vector<std::size_t> out_dims(nd);
    std::size_t out_count = 1;
    for (std::size_t ax = 0; ax < nd; ++ax) {
        if (lo[ax] + hi[ax] > dims[ax])
            throw ReadError("CGNS: a solution's Rind is larger than its array");
        out_dims[ax] = dims[ax] - lo[ax] - hi[ax];
        out_count *= out_dims[ax];
    }
    NDArray out(rA.Dtype(), {out_count});
    const std::size_t isz = dtype_size(rA.Dtype());
    std::vector<std::size_t> idx(nd, 0);
    for (std::size_t n = 0; n < out_count; ++n) {
        std::size_t src = 0;
        for (std::size_t ax = 0; ax < nd; ++ax)
            src = src * dims[ax] + idx[ax] + lo[ax];
        std::memcpy(out.Data() + n * isz, rA.Data() + src * isz, isz);
        for (std::size_t ax = nd; ax-- > 0;) {
            if (++idx[ax] < out_dims[ax])
                break;
            idx[ax] = 0;
        }
    }
    return out;
}

/// The `(lo, hi)` rind planes per index direction of @p Node (`Rind_t`), or none.
std::vector<std::int64_t> cgns_read_rind(hid_t Node) {
    std::vector<std::int64_t> rind;
    if (!h5::exists(Node, "Rind"))
        return rind;
    h5::Hid rn = h5::open_group(Node, "Rind");
    if (h5::exists(rn, " data")) {
        const NDArray rv = h5::read_dataset(rn, " data");
        for (std::size_t i = 0; i < rv.Size(); ++i)
            rind.push_back(detail::read_int(rv, i));
    }
    return rind;
}

std::vector<std::pair<std::string, NDArray>> cgns_read_solution(
    hid_t sol, const std::string& rSolName, std::size_t expected_rows,
    std::map<std::string, FieldUnit>* pUnits = nullptr, bool AllowUniform = false) {
    const std::vector<std::int64_t> rind = cgns_read_rind(sol);
    const auto read_values = [&](hid_t Node) {
        NDArray a = cgns_strip_rind(h5::read_dataset(Node, " data"), rind);
        if (!AllowUniform || a.Size() != 1 || expected_rows == 1)
            return a;
        NDArray filled(DType::Float64, {expected_rows});
        std::fill_n(filled.As<double>(), expected_rows, detail::read_double(a, 0));
        return filled;
    };
    // Collect the raw arrays in name order first; `group_links` is name-sorted,
    // so a `_0.._k-1` run arrives contiguous and in component order for k < 10.
    // For k >= 10 the lexicographic order would interleave, so components are
    // placed by their parsed index rather than by arrival.
    std::vector<std::string> raw_names;
    for (const std::string& child : h5::group_links(sol)) {
        if (cgns_is_reserved_name(child) || child == "GridLocation")
            continue;
        h5::Hid g = h5::open_group(sol, child);
        if (!(h5::has_attr(g, "label") && h5::read_attr_string(g, "label") == "DataArray_t"))
            continue;
        raw_names.push_back(child);
    }

    // Group by base name: a trailing `_<digits>` marks a component of a
    // multi-component array, anything else is a scalar in its own right.
    std::map<std::string, std::map<std::size_t, std::string>> components;
    std::vector<std::string> base_order;
    for (const std::string& n : raw_names) {
        std::string base = n;
        std::size_t idx = 0;
        const std::size_t us = n.rfind('_');
        if (us != std::string::npos && us + 1 < n.size() &&
            n.find_first_not_of("0123456789", us + 1) == std::string::npos) {
            base = n.substr(0, us);
            idx = static_cast<std::size_t>(std::stoull(n.substr(us + 1)));
        }
        if (!components.count(base))
            base_order.push_back(base);
        components[base][idx] = n;
    }

    std::vector<std::pair<std::string, NDArray>> out;
    for (const std::string& base : base_order) {
        const std::map<std::size_t, std::string>& parts = components[base];
        // A genuine multi-component array is a contiguous 0..k-1 run. Anything
        // else (a lone `foo_7`, a gap) is treated as a scalar under its own
        // literal name -- guessing would invent components.
        bool contiguous = true;
        std::size_t expect = 0;
        for (const auto& kv : parts) {
            if (kv.first != expect++)
                contiguous = false;
        }
        const std::size_t k = parts.size();
        if (!contiguous || (k == 1 && parts.begin()->first != 0)) {
            for (const auto& kv : parts) {
                h5::Hid g = h5::open_group(sol, kv.second);
                NDArray a = read_values(g);
                if (a.Size() != expected_rows)
                    throw ReadError(detail::format_compat(
                        "CGNS: '{}/{}' has {} values but the zone has {} entities at this "
                        "GridLocation",
                        rSolName, kv.second, a.Size(), expected_rows));
                FieldUnit unit;
                if (pUnits && cgns_read_array_units(g, unit))
                    (*pUnits)[kv.second] = unit;
                out.emplace_back(kv.second, std::move(a));
            }
            continue;
        }

        std::vector<NDArray> cols;
        cols.reserve(k);
        for (const auto& kv : parts) {
            h5::Hid g = h5::open_group(sol, kv.second);
            NDArray a = read_values(g);
            if (a.Size() != expected_rows)
                throw ReadError(detail::format_compat(
                    "CGNS: '{}/{}' has {} values but the zone has {} entities at this "
                    "GridLocation",
                    rSolName, kv.second, a.Size(), expected_rows));
            cols.push_back(std::move(a));
        }
        NDArray joined(DType::Float64, k > 1 ? std::vector<std::size_t>{expected_rows, k}
                                             : std::vector<std::size_t>{expected_rows});
        double* dst = joined.As<double>();
        for (std::size_t i = 0; i < k; ++i) {
            const detail::DoubleView column(cols[i]);
            for (std::size_t r = 0; r < expected_rows; ++r)
                dst[r * k + i] = column[r];
        }
        if (pUnits) {
            h5::Hid g = h5::open_group(sol, parts.begin()->second);
            FieldUnit unit;
            if (cgns_read_array_units(g, unit))
                (*pUnits)[base] = unit;
        }
        out.emplace_back(base, std::move(joined));
    }
    return out;
}

constexpr const char* kCgnsFieldData = "FieldData";
constexpr const char* kCgnsRegionName = "RegionName";
constexpr const char* kCgnsRegionTag = "RegionTag";
/// The `UserDefinedData_t` child of a `ZoneSubRegion_t` holding what CGNS has no place for:
/// the region's tag, its own dimension and, when the node name is not it, its name. Inside
/// it these are not region data arrays, which `cgnscheck` requires to hold one value per
/// entry; files up to v20.2.0 put them directly under the node, which is still read.
constexpr const char* kCgnsRegionMeta = "meshio";
constexpr const char* kCgnsRegionDim = "RegionDim";
/// The `ZoneSubRegion_t` nodes the writer gives the cell data of a mesh's faces and edges, and
/// the entry of their `meshio` child that says they are no regions. (SIDS has no place for the
/// values in a FlowSolution_t: cgnslib opens no file with one at FaceCenter.)
constexpr const char* kCgnsFaceData = "FaceData";
constexpr const char* kCgnsEdgeData = "EdgeData";
constexpr const char* kCgnsDataOnly = "DataOnly";

/// Whether CGNS can name a node `rName` (1 to 32 characters, no `/`).
bool cgns_valid_node_name(const std::string& rName) {
    return !rName.empty() && rName.size() <= 32 && rName.find('/') == std::string::npos &&
           rName[0] != ' ';
}

void cgns_write_c1_node(hid_t parent, const std::string& rName, const std::string& rLabel,
                        const std::string& rText) {
    h5::Hid node = cgns_create_group(parent, rName);
    cgns_write_node_attrs(node, rName, rLabel, "C1");
    h5::write_dataset(node, " data", cgns_padded_int8(rText, rText.size()));
}

std::string cgns_read_c1(hid_t node) {
    const NDArray raw = h5::read_dataset(node, " data");
    std::string out(raw.Size(), '\0');
    for (std::size_t i = 0; i < raw.Size(); ++i)
        out[i] = static_cast<char>(detail::read_int(raw, i));
    const std::size_t end = out.find_last_not_of(std::string("\0 ", 2));
    return end == std::string::npos ? std::string() : out.substr(0, end + 1);
}

// --- DimensionalUnits_t: the length unit (roadmap 7.1.4) ----------------------

bool cgns_find_child_by_label(hid_t loc, const std::string& rLabel, std::string& rName);

/// SIDS length unit names, metres per unit.
constexpr std::pair<const char*, double> kCgnsLengthUnits[] = {{"Meter", 1.0},
                                                               {"Centimeter", 0.01},
                                                               {"Millimeter", 0.001},
                                                               {"Foot", 0.3048},
                                                               {"Inch", 0.0254}};
constexpr std::size_t kCgnsUnitWidth = 32;

/// The mesh's length unit as the base's `DimensionalUnits_t` (C1 [5][32]: Mass,
/// Length, Time, Temperature, Angle; the others `Null`); false when it has
/// none CGNS can name.
bool cgns_write_dimensional_units(hid_t base, const Mesh& rMesh) {
    const double unit = detail::mesh_length_unit(rMesh);
    if (!(unit > 0.0))
        return false;
    const char* name = nullptr;
    for (const auto& [n, v] : kCgnsLengthUnits)
        if (std::abs(v - unit) <= 1e-12 * v)
            name = n;
    if (!name) {
        log::warn(
            "CGNS: a length unit of {} m has no DimensionalUnits name (Meter, Centimeter, "
            "Millimeter, Foot, Inch); kept as field data only.",
            unit);
        return false;
    }
    const std::string rows[5] = {"Null", name, "Null", "Null", "Null"};
    NDArray data(DType::Int8, {std::size_t{5}, kCgnsUnitWidth});
    std::int8_t* p = data.As<std::int8_t>();
    std::memset(p, ' ', 5 * kCgnsUnitWidth);
    for (std::size_t r = 0; r < 5; ++r)
        // NOLINTNEXTLINE(bugprone-not-null-terminated-result): a field of a fixed width
        std::memcpy(p + r * kCgnsUnitWidth, rows[r].data(), rows[r].size());
    h5::Hid node = cgns_create_group(base, "DimensionalUnits");
    cgns_write_node_attrs(node, "DimensionalUnits", "DimensionalUnits_t", "C1");
    h5::write_dataset(node, " data", data);
    return true;
}

/// The metres per unit a node's `DimensionalUnits_t` child names, or 0.
double cgns_read_dimensional_units(hid_t loc) {
    std::string child;
    if (!cgns_find_child_by_label(loc, "DimensionalUnits_t", child))
        return 0.0;
    h5::Hid node = h5::open_group(loc, child);
    if (!h5::exists(node, " data"))
        return 0.0;
    const NDArray raw = h5::read_dataset(node, " data");
    if (raw.Size() < 2 * kCgnsUnitWidth)
        return 0.0;
    std::string text(kCgnsUnitWidth, '\0');
    for (std::size_t i = 0; i < kCgnsUnitWidth; ++i)
        text[i] = static_cast<char>(detail::read_int(raw, kCgnsUnitWidth + i));
    const std::size_t end = text.find_last_not_of(std::string("\0 ", 2));
    text = end == std::string::npos ? std::string() : text.substr(0, end + 1);
    for (const auto& [n, v] : kCgnsLengthUnits)
        if (text == n)
            return v;
    return 0.0;
}

constexpr const char* kCgnsBcTypePrefix = "cgns:bc_type:";

/// The boundary-condition type a region is written with (its
/// `field_data["cgns:bc_type:<name>"]`, as read from a `BC_t`), or empty for a
/// region written as a `ZoneSubRegion_t`. Twin of `_bc_type`.
std::string cgns_bc_type(const Mesh& rMesh, const Region& rRegion) {
    const std::string key = kCgnsBcTypePrefix + rRegion.mName;
    if (!rMesh.HasFieldData(key))
        return {};
    const NDArray& a = rMesh.FieldData(key);
    std::string out(a.Size(), '\0');
    for (std::size_t i = 0; i < a.Size(); ++i)
        out[i] = static_cast<char>(detail::read_int(a, i));
    return out;
}

/// Whether `field_data` entry @p rName is a BC type that rides its `BC_t` node.
bool cgns_is_written_bc_type(const Mesh& rMesh, const std::string& rName) {
    if (!rName.starts_with(kCgnsBcTypePrefix))
        return false;
    const std::string region = rName.substr(std::string(kCgnsBcTypePrefix).size());
    for (std::size_t k = 0; k < rMesh.NumRegions(); ++k)
        if (rMesh.Region(k).mName == region)
            return true;
    return false;
}

/// `field_data` as `DataArray_t` children of a `UserDefinedData_t` node; the arrays keep their
/// shape and are stored as I4/I8/R4/R8. `pSkip`, when set, names an array left out.
void cgns_write_field_data(hid_t zone, const Mesh& rMesh, const char* pSkip = nullptr) {
    std::vector<std::pair<std::string, NDArray>> arrays;
    const std::string unit_prefix = kFieldUnitPrefix;
    for (const std::string& name : rMesh.FieldDataNames()) {
        if (pSkip && name == pSkip)
            continue;
        if (cgns_is_written_bc_type(rMesh, name))
            continue;  // the BC_t node's own value
        if (name == detail::kRegionTreeKey ||
            name == std::string(detail::kRegionTreeKey) + ":offsets")
            continue;  // the tree's empty nodes are written as Family_t nodes
        // A solution array's unit travels as its SIDS DimensionalExponents.
        if (name.starts_with(unit_prefix)) {
            const std::string array = name.substr(unit_prefix.size());
            if (rMesh.HasPointData(array) || rMesh.HasCellData(array))
                continue;
        }
        const NDArray& a = rMesh.FieldData(name);
        DType target{};
        switch (a.Dtype()) {
            case DType::Float32:
                target = DType::Float32;
                break;
            case DType::Float64:
                target = DType::Float64;
                break;
            case DType::Int8:
            case DType::Int16:
            case DType::Int32:
                target = DType::Int32;
                break;
            case DType::Int64:
            case DType::UInt8:
            case DType::UInt16:
            case DType::UInt32:
            case DType::UInt64:
                target = DType::Int64;
                break;
            default:
                target = DType::Float64;
                log::warn("CGNS: field_data '{}' cannot be a CGNS node (not numeric); not written.",
                          name);
                continue;
        }
        if (!cgns_valid_node_name(name) || a.Size() == 0) {
            log::warn(
                "CGNS: field_data '{}' cannot be a CGNS node (name over 32 characters or with "
                "'/', or empty); not written.",
                name);
            continue;
        }
        NDArray out(target, a.Ndim() ? a.Shape() : std::vector<std::size_t>{1});
        for (std::size_t i = 0; i < a.Size(); ++i) {
            switch (target) {
                case DType::Float32:
                    out.As<float>()[i] = static_cast<float>(detail::read_double(a, i));
                    break;
                case DType::Float64:
                    out.As<double>()[i] = detail::read_double(a, i);
                    break;
                case DType::Int32:
                    out.As<std::int32_t>()[i] = static_cast<std::int32_t>(detail::read_int(a, i));
                    break;
                default:
                    out.As<std::int64_t>()[i] = detail::read_int(a, i);
                    break;
            }
        }
        arrays.emplace_back(name, std::move(out));
    }
    if (arrays.empty())
        return;
    h5::Hid group = cgns_create_group(zone, kCgnsFieldData);
    cgns_write_node_attrs(group, kCgnsFieldData, "UserDefinedData_t", "MT");
    for (const auto& [name, a] : arrays) {
        h5::Hid g = cgns_create_group(group, name);
        cgns_write_node_attrs(g, name, "DataArray_t", cgns_type_code(a.Dtype()));
        h5::write_dataset(g, " data", a);
    }
}

/// What the elements of a written file are numbered, for its regions and solutions.
struct CgnsWrittenElements {
    std::vector<std::int64_t> mStarts{0};       ///< each block's first cell, then their count
    std::vector<std::int64_t> mFirsts;          ///< each block's first element, -1 when it is empty
    std::optional<detail::GlobalFaces> mFaces;  ///< the polyhedra's faces, the `NGON_n` pool
    std::int64_t mFirstFace = 0;                ///< the pool's first element
    std::vector<std::size_t> mPolyhedra;        ///< the blocks `mFaces` was built from
    std::vector<std::int64_t> mPolyhedraBefore;  ///< per such block, the polyhedra before it

    /// The block of cell @p Cell, or the block count.
    std::size_t Block(std::int64_t Cell) const {
        const auto next = std::upper_bound(mStarts.begin(), mStarts.end(), Cell);
        return next == mStarts.begin() ? mFirsts.size()
                                       : static_cast<std::size_t>(next - mStarts.begin()) - 1;
    }
    /// The element that is face @p Facet of polyhedron @p Cell, or 0.
    std::int64_t Face(std::int64_t Cell, std::int64_t Facet) const {
        const std::size_t block = Block(Cell);
        const auto poly = std::find(mPolyhedra.begin(), mPolyhedra.end(), block);
        if (!mFaces || poly == mPolyhedra.end())
            return 0;
        const std::int64_t row =
            mPolyhedraBefore[static_cast<std::size_t>(poly - mPolyhedra.begin())] + Cell -
            mStarts[block];
        const auto cell = static_cast<std::size_t>(row);
        if (Facet < 0 || static_cast<std::size_t>(Facet) >= mFaces->NumCellFaces(cell))
            return 0;
        const std::int64_t face = mFaces->CellFaces(cell)[Facet];
        return mFirstFace + (face > 0 ? face : -face) - 1;
    }
};

/// A list of element or point numbers as a `PointList` child of @p Parent.
void cgns_write_point_list(hid_t Parent, const std::vector<std::int64_t>& rIds, bool Wide) {
    NDArray list(Wide ? DType::Int64 : DType::Int32, {rIds.size(), std::size_t{1}});
    detail::dispatch_dtype(list.Dtype(), [&]<class T>() {
        std::transform(rIds.begin(), rIds.end(), list.As<T>(),
                       [](std::int64_t Id) { return static_cast<T>(Id); });
    });
    h5::Hid pl = cgns_create_group(Parent, "PointList");
    cgns_write_node_attrs(pl, "PointList", "IndexArray_t", Wide ? "I8" : "I4");
    h5::write_dataset(pl, " data", list);
}

/// A `ZoneSubRegion_t` of the points or elements @p rIds at @p rLocation; @p Dim is its
/// `RegionCellDimension`.
h5::Hid cgns_create_subregion(hid_t Zone, const std::string& rName, int Dim,
                              const std::string& rLocation, const std::vector<std::int64_t>& rIds,
                              bool Wide) {
    h5::Hid node = cgns_create_group(Zone, rName);
    cgns_write_node_attrs(node, rName, "ZoneSubRegion_t", "I4");
    NDArray dim(DType::Int32, {1});
    dim.As<std::int32_t>()[0] = Dim;
    h5::write_dataset(node, " data", dim);
    cgns_write_c1_node(node, "GridLocation", "GridLocation_t", rLocation);
    cgns_write_point_list(node, rIds, Wide);
    return node;
}

/// The `meshio` child of a `ZoneSubRegion_t`, holding the integers @p rValues.
h5::Hid cgns_write_region_meta(hid_t Node,
                               const std::vector<std::pair<const char*, int>>& rValues) {
    h5::Hid meta = cgns_create_group(Node, kCgnsRegionMeta);
    cgns_write_node_attrs(meta, kCgnsRegionMeta, "UserDefinedData_t", "MT");
    for (const auto& [name, value] : rValues) {
        h5::Hid entry = cgns_create_group(meta, name);
        cgns_write_node_attrs(entry, name, "DataArray_t", "I4");
        NDArray number(DType::Int32, {1});
        number.As<std::int32_t>()[0] = value;
        h5::write_dataset(entry, " data", number);
    }
    return meta;
}

/// The numbers a side region is written with, and whether they are faces of the `NGON_n` pool:
/// they are when every facet is one of a polyhedron, else they are the facets' points.
bool cgns_side_numbers(const Mesh& rMesh, const Region& rRegion,
                       const CgnsWrittenElements& rElements, std::vector<std::int64_t>& rIds) {
    const std::int64_t* entries = rRegion.Entries();
    const std::size_t n = rRegion.NumEntries();
    for (std::size_t q = 0; q < n; ++q) {
        const std::int64_t face = rElements.Face(entries[2 * q], entries[2 * q + 1]);
        if (face == 0)
            break;
        rIds.push_back(face);
    }
    const bool faces = n > 0 && rIds.size() == n;
    if (!faces) {
        rIds.clear();
        CellType type;
        std::vector<std::int64_t> nodes;
        for (std::size_t q = 0; q < n; ++q)
            if (detail::facet_nodes(rMesh, entries[2 * q], entries[2 * q + 1], type, nodes))
                for (const std::int64_t node : nodes)
                    rIds.push_back(node + 1);
    }
    std::sort(rIds.begin(), rIds.end());
    rIds.erase(std::unique(rIds.begin(), rIds.end()), rIds.end());
    return faces;
}

/// Point and cell regions as `ZoneSubRegion_t` nodes: `GridLocation` plus a 1-based `PointList`
/// (a cell region lists element ids), a valid `RegionCellDimension` as the node value (the
/// region's own when it is one, else its cells'), and its tag, own dimension and name in the
/// `meshio` child (`kCgnsRegionMeta`). A region with a `cgns:bc_type:` entry goes back as the
/// `BC_t` it was; a side region is written only as one (`cgns_side_numbers`).
void cgns_write_regions(hid_t zone, const Mesh& rMesh, const CgnsWrittenElements& rElements,
                        std::size_t NumPoints, std::vector<std::string>& rFamilies) {
    std::set<std::string> used{kCgnsFaceData, kCgnsEdgeData};
    std::size_t sides = 0;
    std::vector<std::string> as_points;
    int zone_dim = 0;
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b)
        zone_dim =
            std::max(zone_dim, detail::cgns_block_dimension(std::string(rMesh.Cells(b).Type())));
    h5::Hid zone_bc;  // created with the first BC
    // A region's cell dimension: its own when set, else that of its first cell's block
    // (a point region, or an empty one, takes the zone's).
    auto region_dimension = [&](const Region& rRegion) {
        int dim = rRegion.mDim;
        if (dim < 0 && rRegion.mKind == RegionKind::Cell && rRegion.NumEntries() > 0) {
            const std::size_t b = rElements.Block(rRegion.Entries()[0]);
            if (b < rMesh.NumCellBlocks())
                dim = detail::cgns_block_dimension(std::string(rMesh.Cells(b).Type()));
        }
        return dim;
    };
    for (std::size_t k = 0; k < rMesh.NumRegions(); ++k) {
        const Region& region = rMesh.Region(k);
        const std::string bc_type = cgns_bc_type(rMesh, region);
        std::vector<std::int64_t> ids;
        bool side_faces = false;
        if (region.mKind == RegionKind::Side) {
            if (bc_type.empty()) {
                ++sides;
                continue;
            }
            side_faces = cgns_side_numbers(rMesh, region, rElements, ids);
            if (!side_faces)
                as_points.push_back(region.mName);
        }
        for (std::size_t q = 0; region.mKind != RegionKind::Side && q < region.NumEntries(); ++q) {
            const std::int64_t e = region.Entries()[q];
            if (region.mKind == RegionKind::Point) {
                ids.push_back(e + 1);
                continue;
            }
            const std::size_t b = rElements.Block(e);
            if (b < rElements.mFirsts.size())
                ids.push_back(rElements.mFirsts[b] + (e - rElements.mStarts[b]));
        }
        // A boundary condition named by a `/` path is a BC of a nested family (roadmap 8.5):
        // the node takes the leaf name and a FamilyName names the family's path. A
        // `FamilySpecified` BC names its family too, which is the region's name.
        const bool family_bc = !bc_type.empty() && region.mName.find('/') != std::string::npos;
        const std::string wanted =
            family_bc ? detail::leaf_region_name(region.mName) : region.mName;
        const bool free_name = cgns_valid_node_name(wanted) && !used.count(wanted);
        const std::string node_name = free_name ? wanted : "Region" + std::to_string(k);
        // So does the second BC of a name (its points beside its facets, say).
        const bool names_family = family_bc || bc_type == "FamilySpecified" ||
                                  (!bc_type.empty() && !free_name && cgns_valid_node_name(wanted));
        used.insert(node_name);
        bool wide = NumPoints > static_cast<std::size_t>(INT32_MAX);
        for (const std::int64_t id : ids)
            wide = wide || id > INT32_MAX;
        if (!bc_type.empty()) {
            // A boundary condition read from a BC_t goes back as one: its type as the
            // node's value, GridLocation from the cells' dimension against the zone's.
            if (!zone_bc.Valid()) {
                zone_bc = cgns_create_group(zone, "ZoneBC");
                cgns_write_node_attrs(zone_bc, "ZoneBC", "ZoneBC_t", "MT");
            }
            std::string location = side_faces ? "FaceCenter" : "Vertex";
            if (region.mKind == RegionKind::Cell) {
                const int dim = region_dimension(region);
                location = dim == zone_dim - 1 ? (zone_dim == 3 ? "FaceCenter" : "EdgeCenter")
                           : dim == 1 && zone_dim == 3 ? "EdgeCenter"
                                                       : "CellCenter";
            }
            h5::Hid bc = cgns_create_group(zone_bc, node_name);
            cgns_write_node_attrs(bc, node_name, "BC_t", "C1");
            h5::write_dataset(bc, " data", cgns_padded_int8(bc_type, bc_type.size()));
            cgns_write_c1_node(bc, "GridLocation", "GridLocation_t", location);
            if (names_family) {
                const auto parts = detail::split_region_path(region.mName);
                const std::string path = detail::join_region_path(parts, parts.size());
                // A base-level family by its bare name, the form every reader (and
                // cgnscheck, which compares bare names) resolves; a nested one by its path.
                cgns_write_c1_node(bc, "FamilyName", "FamilyName_t",
                                   parts.size() == 1 ? path : "/Base/" + path);
                if (std::find(rFamilies.begin(), rFamilies.end(), path) == rFamilies.end())
                    rFamilies.push_back(path);
            }
            cgns_write_point_list(bc, ids, wide);
            continue;
        }
        // SIDS: RegionCellDimension lies in 1 .. the zone's cell dimension.
        int cell_dim = region.mKind == RegionKind::Point ? zone_dim : region_dimension(region);
        if (cell_dim < 1 || cell_dim > zone_dim)
            cell_dim = zone_dim;
        const h5::Hid g = cgns_create_subregion(
            zone, node_name, std::max(cell_dim, 1),
            region.mKind == RegionKind::Point ? "Vertex" : "CellCenter", ids, wide);
        const h5::Hid meta = cgns_write_region_meta(
            g, {{kCgnsRegionTag, static_cast<int>(region.mTag)}, {kCgnsRegionDim, region.mDim}});
        if (node_name != region.mName)
            cgns_write_c1_node(meta, kCgnsRegionName, "DataArray_t", region.mName);
    }
    if (sides)
        log::warn(
            "CGNS: {} side region(s) without a boundary condition type "
            "(field_data[\"cgns:bc_type:<name>\"]) not written.",
            sides);
    if (!as_points.empty())
        log::warn(
            "CGNS: {} boundary condition(s) on facets of cells, such as '{}', are written as the "
            "facets' points, because the facets are no elements of the mesh.",
            as_points.size(), as_points.front());
}

/// Where a region or boundary condition of a zone may point.
struct CgnsZoneIndex {
    std::vector<CgnsSectionRange> mSections;
    CgnsPoolFaces mPoolFaces;
    std::size_t mNumPoints = 0;
    std::int64_t mCellsBefore = 0;  ///< the mesh's cells before the zone's
    std::int64_t mPointOffset = 0;  ///< the mesh's points before the zone's
    bool mStructured = false;
    std::array<std::int64_t, 3> mDims{1, 1, 1};  ///< points per direction, when structured
    std::int64_t mLastElement = 0;               ///< the largest element number of its sections

    /// The largest number an unstructured zone's point set may hold.
    std::int64_t LastNumber(bool AtPoints) const {
        return AtPoints ? static_cast<std::int64_t>(mNumPoints) : mLastElement;
    }
};

/// What a point set names: points, cells, and `(cell, facet)` pairs, all in the mesh's
/// numbering.
struct CgnsPlaced {
    std::vector<std::int64_t> mPoints, mCells, mSides;
    bool mPlanesAsSides = true;  ///< a lattice plane of points as its facets
    std::size_t mDropped = 0;    ///< elements that are neither a cell nor a face of one
};

/// A zone's `UserDefinedData_t` "FieldData" arrays into `field_data`.
void cgns_read_field_data(hid_t zone, Mesh& rMesh) {
    for (const std::string& child : h5::group_links(zone)) {
        if (cgns_is_reserved_name(child) || child != kCgnsFieldData)
            continue;
        h5::Hid group = h5::open_group(zone, child);
        if (!(h5::has_attr(group, "label") &&
              h5::read_attr_string(group, "label") == "UserDefinedData_t"))
            continue;
        for (const std::string& name : h5::group_links(group)) {
            if (cgns_is_reserved_name(name))
                continue;
            h5::Hid g = h5::open_group(group, name);
            if (!(h5::has_attr(g, "label") && h5::read_attr_string(g, "label") == "DataArray_t") ||
                !h5::exists(g, " data"))
                continue;
            rMesh.AddFieldData(name, h5::read_dataset(g, " data"));
        }
    }
}

/// Whether a `ZoneSubRegion_t` only holds the data of faces or edges (`kCgnsDataOnly`).
bool cgns_is_data_only(hid_t Node) {
    if (!h5::exists(Node, kCgnsRegionMeta))
        return false;
    h5::Hid meta = h5::open_group(Node, kCgnsRegionMeta);
    return h5::exists(meta, kCgnsDataOnly);
}

/// @p Node's `GridLocation`, or @p rDefault.
std::string cgns_grid_location(hid_t Node, const std::string& rDefault) {
    if (h5::exists(Node, "GridLocation")) {
        h5::Hid gl = h5::open_group(Node, "GridLocation");
        if (h5::exists(gl, " data"))
            return cgns_read_c1(gl);
    }
    return rDefault;
}

/// Whether @p rLocation places a structured zone's face indices along one direction
/// (`IFaceCenter`, `JFaceCenter`, `KFaceCenter`), and which.
std::optional<std::size_t> cgns_face_direction(const std::string& rLocation) {
    if (rLocation == "IFaceCenter")
        return 0;
    if (rLocation == "JFaceCenter")
        return 1;
    if (rLocation == "KFaceCenter")
        return 2;
    return std::nullopt;
}

/// A structured zone's lattice: which cell sits at an `(i, j, k)`, and the number a facet of
/// it has. The directions of one point have no cells (`lattice_cells`).
class CgnsLattice {
public:
    explicit CgnsLattice(const std::array<std::int64_t, 3>& rDims) : mDims(rDims) {
        std::int64_t stride = 1;
        for (std::size_t a = 0; a < 3; ++a) {
            if (mDims[a] < 2)
                continue;
            mAxes.push_back(a);
            mStride[a] = stride;
            stride *= mDims[a] - 1;
        }
    }

    const std::vector<std::size_t>& Axes() const { return mAxes; }
    std::int64_t Points(std::size_t Axis) const { return mDims[Axis]; }

    /// The 0-based point at 1-based @p rIjk.
    std::int64_t Point(const std::array<std::int64_t, 3>& rIjk) const {
        return (rIjk[0] - 1) + mDims[0] * ((rIjk[1] - 1) + mDims[1] * (rIjk[2] - 1));
    }
    /// The 0-based cell whose lowest corner is the 1-based point @p rIjk.
    std::int64_t Cell(const std::array<std::int64_t, 3>& rIjk) const {
        std::int64_t cell = 0;
        for (const std::size_t a : mAxes)
            cell += (rIjk[a] - 1) * mStride[a];
        return cell;
    }
    /// The number of a cell's facet across @p Axis (`cell_faces` of a hexahedron, `cell_edges`
    /// of a quadrilateral).
    std::int64_t Facet(std::size_t Axis, bool High) const {
        if (mAxes.size() == 3)
            return static_cast<std::int64_t>(2 * Axis) + (High ? 1 : 0);
        if (Axis == mAxes.front())
            return High ? 1 : 3;
        return High ? 2 : 0;
    }
    /// The facet in the plane @p rIjk[Axis] of the cell at the other two indices: of the cell
    /// above the plane, or below it on the last one.
    void AddSide(std::array<std::int64_t, 3> Ijk, std::size_t Axis, std::int64_t CellsBefore,
                 std::vector<std::int64_t>& rSides) const {
        const bool high = Ijk[Axis] == mDims[Axis];
        if (high)
            --Ijk[Axis];
        rSides.push_back(CellsBefore + Cell(Ijk));
        rSides.push_back(Facet(Axis, high));
    }

private:
    std::array<std::int64_t, 3> mDims;
    std::array<std::int64_t, 3> mStride{0, 0, 0};
    std::vector<std::size_t> mAxes;
};

/// What a structured zone's index range names: SIDS stores `(first i, j, k, last i, j, k)`. At
/// `Vertex` a range filling a plane of the lattice is that plane's facets, any other its
/// points; at a face location it is faces and at `CellCenter` cells.
void cgns_place_range(const NDArray& rRange, const CgnsZoneIndex& rZone,
                      const std::string& rLocation, const std::string& rWhat, CgnsPlaced& rOut) {
    const std::size_t idim = rRange.Size() / 2;
    std::array<std::int64_t, 3> lo{1, 1, 1}, hi{1, 1, 1};
    if (idim < 1 || idim > 3 || rRange.Size() % 2 != 0)
        throw ReadError(detail::format_compat("CGNS: {} has a malformed PointRange", rWhat));
    const CgnsLattice lattice(rZone.mDims);
    std::vector<std::size_t> fixed;
    for (std::size_t a = 0; a < 3; ++a) {
        if (a < idim) {
            const std::int64_t first = detail::read_int(rRange, a);
            const std::int64_t last = detail::read_int(rRange, idim + a);
            lo[a] = std::min(first, last);
            hi[a] = std::max(first, last);
        }
        if (lo[a] < 1 || hi[a] > rZone.mDims[a])
            throw ReadError(
                detail::format_compat("CGNS: {} names a vertex the zone does not have", rWhat));
        if (lo[a] == hi[a] && rZone.mDims[a] > 1)
            fixed.push_back(a);
    }
    const auto each = [&](const auto& rVisit) {
        std::array<std::int64_t, 3> ijk{};
        for (ijk[2] = lo[2]; ijk[2] <= hi[2]; ++ijk[2])
            for (ijk[1] = lo[1]; ijk[1] <= hi[1]; ++ijk[1])
                for (ijk[0] = lo[0]; ijk[0] <= hi[0]; ++ijk[0])
                    rVisit(ijk);
    };
    const bool at_points = rLocation == "Vertex";
    std::optional<std::size_t> axis = cgns_face_direction(rLocation);
    const bool facets =
        at_points ? rOut.mPlanesAsSides : rLocation == "FaceCenter" || rLocation == "EdgeCenter";
    if (!axis && facets && fixed.size() == 1 && lattice.Axes().size() > 1)
        axis = fixed.front();
    if (at_points && !axis) {
        each([&](const auto& rIjk) {
            rOut.mPoints.push_back(rZone.mPointOffset + lattice.Point(rIjk));
        });
        return;
    }
    if (axis ? rZone.mDims[*axis] < 2 : rLocation != "CellCenter") {
        log::warn("CGNS: {} is at {}, and its PointRange does not say on which facets; not read.",
                  rWhat, rLocation);
        return;
    }
    // The cells the indices count: a range of points covers one fewer per direction.
    for (const std::size_t a : lattice.Axes()) {
        if (axis && a == *axis)
            continue;
        if (at_points)
            --hi[a];
        else if (hi[a] > rZone.mDims[a] - 1)
            throw ReadError(
                detail::format_compat("CGNS: {} names a cell the zone does not have", rWhat));
    }
    each([&](const auto& rIjk) {
        if (axis)
            lattice.AddSide(rIjk, *axis, rZone.mCellsBefore, rOut.mSides);
        else
            rOut.mCells.push_back(rZone.mCellsBefore + lattice.Cell(rIjk));
    });
}

/// A structured zone's `PointList`: one `(i, j, k)` per entry.
void cgns_place_ijk_list(const NDArray& rList, const CgnsZoneIndex& rZone,
                         const std::string& rLocation, const std::string& rWhat, CgnsPlaced& rOut) {
    const std::size_t idim = rList.Ndim() == 2 ? rList.Shape()[1] : 1;
    if (idim < 1 || idim > 3 || rList.Size() % idim != 0)
        throw ReadError(detail::format_compat("CGNS: {} has a malformed PointList", rWhat));
    const CgnsLattice lattice(rZone.mDims);
    const bool at_points = rLocation == "Vertex";
    const std::optional<std::size_t> axis = cgns_face_direction(rLocation);
    if (axis ? rZone.mDims[*axis] < 2 : !at_points && rLocation != "CellCenter") {
        rOut.mDropped += rList.Size() / idim;
        return;
    }
    for (std::size_t n = 0; n < rList.Size() / idim; ++n) {
        std::array<std::int64_t, 3> ijk{1, 1, 1};
        for (std::size_t a = 0; a < idim; ++a)
            ijk[a] = detail::read_int(rList, n * idim + a);
        for (std::size_t a = 0; a < 3; ++a) {
            const bool counts_points = at_points || (axis && *axis == a) || rZone.mDims[a] < 2;
            if (ijk[a] < 1 || ijk[a] > rZone.mDims[a] - (counts_points ? 0 : 1))
                throw ReadError(
                    detail::format_compat("CGNS: {} names a vertex the zone does not have", rWhat));
        }
        if (at_points)
            rOut.mPoints.push_back(rZone.mPointOffset + lattice.Point(ijk));
        else if (axis)
            lattice.AddSide(ijk, *axis, rZone.mCellsBefore, rOut.mSides);
        else
            rOut.mCells.push_back(rZone.mCellsBefore + lattice.Cell(ijk));
    }
}

/// Place one number of an unstructured zone's point set.
void cgns_place_number(std::int64_t Number, const CgnsZoneIndex& rZone, bool AtPoints,
                       const std::string& rWhat, CgnsPlaced& rOut) {
    if (AtPoints) {
        if (Number < 1 || static_cast<std::size_t>(Number) > rZone.mNumPoints)
            throw ReadError(
                detail::format_compat("CGNS: {} names a vertex the zone does not have", rWhat));
        rOut.mPoints.push_back(Number - 1 + rZone.mPointOffset);
        return;
    }
    if (const std::int64_t cell = cgns_zone_cell(rZone.mSections, Number); cell >= 0) {
        rOut.mCells.push_back(rZone.mCellsBefore + cell);
        return;
    }
    const auto face = rZone.mPoolFaces.find(Number);
    if (face == rZone.mPoolFaces.end()) {
        ++rOut.mDropped;
        return;
    }
    rOut.mSides.push_back(rZone.mCellsBefore + face->second.first);
    rOut.mSides.push_back(face->second.second);
}

/// What @p Node's point set names at @p rLocation; false when it has none. The set is a
/// `PointList` or `PointRange`, or the `ElementList` or `ElementRange` CGNS had before 3.1,
/// which count elements at any location.
bool cgns_place_point_set(hid_t Node, const CgnsZoneIndex& rZone, const std::string& rLocation,
                          const std::string& rWhat, CgnsPlaced& rOut) {
    for (const char* name : {"PointList", "ElementList", "PointRange", "ElementRange"}) {
        if (!h5::exists(Node, name))
            continue;
        h5::Hid holder = h5::open_group(Node, name);
        if (!h5::exists(holder, " data"))
            continue;
        const std::string kind = name;
        const NDArray set = h5::read_dataset(holder, " data");
        const bool elements = kind.starts_with("Element");
        const bool range = kind.ends_with("Range");
        if (rZone.mStructured && !elements) {
            if (range)
                cgns_place_range(set, rZone, rLocation, rWhat, rOut);
            else
                cgns_place_ijk_list(set, rZone, rLocation, rWhat, rOut);
            return true;
        }
        const bool at_points = rLocation == "Vertex" && !elements;
        if (!range) {
            for (std::size_t i = 0; i < set.Size(); ++i)
                cgns_place_number(detail::read_int(set, i), rZone, at_points, rWhat, rOut);
            return true;
        }
        if (set.Size() != 2)
            throw ReadError(detail::format_compat("CGNS: {} has a malformed {}", rWhat, kind));
        // The numbers past the zone's last are counted, not visited: a corrupt range is long.
        const std::int64_t first = detail::read_int(set, 0);
        const std::int64_t last = detail::read_int(set, 1);
        const std::int64_t known = rZone.LastNumber(at_points);
        if (at_points && (first < 1 || last > known))
            throw ReadError(
                detail::format_compat("CGNS: {} names a vertex the zone does not have", rWhat));
        for (std::int64_t v = std::max<std::int64_t>(first, 1); v <= std::min(last, known); ++v)
            cgns_place_number(v, rZone, at_points, rWhat, rOut);
        if (last > known)
            rOut.mDropped += static_cast<std::size_t>(last - std::max(known, first - 1));
        return true;
    }
    return false;
}

/// The regions a set of placed entries makes under one name: at most one per kind.
void cgns_add_placed(const std::string& rName, CgnsPlaced& rPlaced, int Dim, std::int64_t Tag,
                     std::vector<Region>& rRegions) {
    const auto add = [&](RegionKind Kind, const std::vector<std::int64_t>& rIds) {
        NDArray ids = Kind == RegionKind::Side
                          ? NDArray::Uninit(DType::Int64, {rIds.size() / 2, std::size_t{2}})
                          : NDArray::Uninit(DType::Int64, {rIds.size()});
        std::copy(rIds.begin(), rIds.end(), ids.As<std::int64_t>());
        rRegions.emplace_back(rName, Kind, Dim, Tag, std::move(ids));
    };
    if (!rPlaced.mPoints.empty())
        add(RegionKind::Point, rPlaced.mPoints);
    if (!rPlaced.mSides.empty())
        add(RegionKind::Side, rPlaced.mSides);
    if (!rPlaced.mCells.empty() || (rPlaced.mPoints.empty() && rPlaced.mSides.empty()))
        add(RegionKind::Cell, rPlaced.mCells);
}

/// The `ZoneSubRegion_t` children of a zone as regions.
void cgns_read_regions(hid_t zone, std::vector<Region>& rRegions, const CgnsZoneIndex& rZone) {
    std::size_t dropped = 0;
    for (const std::string& child : h5::group_links(zone)) {
        if (cgns_is_reserved_name(child))
            continue;
        h5::Hid node = h5::open_group(zone, child);
        if (!(h5::has_attr(node, "label") &&
              h5::read_attr_string(node, "label") == "ZoneSubRegion_t"))
            continue;
        if (cgns_is_data_only(node))
            continue;
        if (!h5::exists(node, "PointList") && !h5::exists(node, "PointRange")) {
            log::warn("CGNS: ZoneSubRegion '{}' has no PointList or PointRange; not read.", child);
            continue;
        }
        std::string location = "Vertex";
        if (h5::exists(node, "GridLocation")) {
            h5::Hid gl = h5::open_group(node, "GridLocation");
            if (h5::exists(gl, " data"))
                location = cgns_read_c1(gl);
        }
        std::int64_t dim = -1, tag = -1;
        if (h5::exists(node, " data")) {
            const NDArray v = h5::read_dataset(node, " data");
            if (v.Size() > 0)
                dim = detail::read_int(v, 0);
        }
        // The tag, own dimension and name sit in the `meshio` child, or, in files up to
        // v20.2.0, directly under the node (with no own dimension: the value is it).
        const bool has_meta = h5::exists(node, kCgnsRegionMeta);
        h5::Hid meta = has_meta ? h5::open_group(node, kCgnsRegionMeta) : h5::Hid();
        const hid_t holder = has_meta ? meta.Get() : node.Get();
        auto read_scalar = [&](const char* pName, std::int64_t& rOut) {
            if (!h5::exists(holder, pName))
                return;
            h5::Hid t = h5::open_group(holder, pName);
            if (h5::exists(t, " data")) {
                const NDArray v = h5::read_dataset(t, " data");
                if (v.Size() > 0)
                    rOut = detail::read_int(v, 0);
            }
        };
        read_scalar(kCgnsRegionTag, tag);
        if (has_meta)
            read_scalar(kCgnsRegionDim, dim);
        std::string name = child;
        if (h5::exists(holder, kCgnsRegionName)) {
            h5::Hid n = h5::open_group(holder, kCgnsRegionName);
            if (h5::exists(n, " data"))
                name = cgns_read_c1(n);
        }
        CgnsPlaced placed;
        cgns_place_point_set(node, rZone, location, "ZoneSubRegion '" + child + "'", placed);
        dropped += placed.mDropped;
        cgns_add_placed(name, placed, static_cast<int>(dim), tag, rRegions);
    }
    if (dropped)
        log::warn(
            "CGNS: {} region cell(s) name elements that are no cell or face of the mesh; dropped.",
            dropped);
}

/// A base's `Family_t` tree (roadmap 8.5): every family's `/` path below the base, a
/// parent before its children (CPEX 0043 family trees: `Family_t` children of a
/// `Family_t`). The twin of the Python `_read_families`.
struct CgnsFamilies {
    std::string mBase;
    std::vector<std::string> mPaths;
};

void cgns_read_family_tree(hid_t parent, const std::string& rPrefix, std::vector<std::string>& rOut,
                           int Depth) {
    if (Depth > 32)
        throw ReadError("CGNS: Family_t nodes nest too deeply");
    for (const std::string& child : h5::group_links(parent)) {
        if (cgns_is_reserved_name(child))
            continue;
        h5::Hid node = h5::open_group(parent, child);
        if (!(h5::has_attr(node, "label") && h5::read_attr_string(node, "label") == "Family_t"))
            continue;
        std::string path = rPrefix;
        if (!path.empty())
            path += '/';
        path += child;
        rOut.push_back(path);
        cgns_read_family_tree(node, path, rOut, Depth + 1);
    }
}

/// The family a `FamilyName_t` value names, as a `/` path below the base: a path
/// (`/<base>/A/B` or `A/B`) as it is, a bare name that is a base-level family as it is,
/// and a bare name that is the leaf of exactly one nested family as that family's path.
std::string cgns_family_path(const CgnsFamilies& rFamilies, std::string Value) {
    if (!Value.empty() && Value[0] == '/') {
        auto parts = detail::split_region_path(Value);
        if (!parts.empty() && parts.front() == rFamilies.mBase)
            parts.erase(parts.begin());
        return detail::join_region_path(parts, parts.size());
    }
    if (Value.find('/') != std::string::npos ||
        std::find(rFamilies.mPaths.begin(), rFamilies.mPaths.end(), Value) !=
            rFamilies.mPaths.end())
        return Value;
    std::string found;
    for (const std::string& path : rFamilies.mPaths)
        if (detail::leaf_region_name(path) == Value) {
            if (!found.empty())
                return Value;  // ambiguous: keep the name
            found = path;
        }
    return found.empty() ? Value : found;
}

/// A node's `FamilyName` child, as a family path, or empty.
std::string cgns_node_family(hid_t node, const CgnsFamilies& rFamilies) {
    if (!h5::exists(node, "FamilyName"))
        return {};
    h5::Hid fam = h5::open_group(node, "FamilyName");
    if (!h5::exists(fam, " data"))
        return {};
    const std::string family = cgns_read_c1(fam);
    return family.empty() ? family : cgns_family_path(rFamilies, family);
}

/// The `ZoneBC_t/BC_t` children of a zone as regions, and the BC types as
/// `field_data["cgns:bc_type:<region>"]` (the type's characters as `uint8`): the twin of
/// the Python `_read_bcs`. `cgns_place_point_set` says what a BC's entries are: points,
/// cells (the boundary elements of the file's own sections) or facets of cells (a plane of a
/// structured zone, faces of an `NGON_n` pool). The region is named after the BC's
/// `FamilyName` when it has one (a nested family by its `/` path, roadmap 8.5), else after
/// the BC, and `cgns_add_regions` merges those sharing a name and kind.
void cgns_read_bcs(hid_t zone, Mesh& rMesh, std::vector<Region>& rRegions,
                   const CgnsZoneIndex& rZone, const CgnsFamilies& rFamilies) {
    std::size_t dropped = 0;
    for (const std::string& child : h5::group_links(zone)) {
        if (cgns_is_reserved_name(child))
            continue;
        h5::Hid zone_bc = h5::open_group(zone, child);
        if (!(h5::has_attr(zone_bc, "label") &&
              h5::read_attr_string(zone_bc, "label") == "ZoneBC_t"))
            continue;
        for (const std::string& bc_name : h5::group_links(zone_bc)) {
            if (cgns_is_reserved_name(bc_name))
                continue;
            h5::Hid node = h5::open_group(zone_bc, bc_name);
            if (!(h5::has_attr(node, "label") && h5::read_attr_string(node, "label") == "BC_t"))
                continue;
            CgnsPlaced placed;
            if (!cgns_place_point_set(node, rZone, cgns_grid_location(node, "Vertex"),
                                      "BC '" + bc_name + "'", placed)) {
                log::warn("CGNS: BC '{}' has no PointList or PointRange; not read.", bc_name);
                continue;
            }
            dropped += placed.mDropped;
            std::string name = cgns_node_family(node, rFamilies);
            if (name.empty())
                name = bc_name;
            cgns_add_placed(name, placed, -1, -1, rRegions);
            const std::string text = h5::exists(node, " data") ? cgns_read_c1(node) : std::string();
            if (!text.empty()) {
                NDArray chars(DType::UInt8, {text.size()});
                std::memcpy(chars.Data(), text.data(), text.size());
                rMesh.AddFieldData(kCgnsBcTypePrefix + name, std::move(chars));
            }
        }
    }
    if (dropped)
        log::warn(
            "CGNS: {} BC element(s) name elements that are no cell or face of the mesh; dropped.",
            dropped);
}

// ---- Facet data: FaceCenter/EdgeCenter solutions and BCDataSet_t (roadmap 8.4) ----

/// The element (or point) numbers of @p Node's own `PointList` or `PointRange` (an
/// unstructured zone's one-dimensional pair), in order; false when it has neither. A range of
/// more than @p Limit numbers is refused.
bool cgns_point_set(hid_t Node, std::int64_t Limit, std::vector<std::int64_t>& rIds) {
    rIds.clear();
    if (h5::exists(Node, "PointList")) {
        h5::Hid pl = h5::open_group(Node, "PointList");
        const NDArray list = h5::read_dataset(pl, " data");
        for (std::size_t i = 0; i < list.Size(); ++i)
            rIds.push_back(detail::read_int(list, i));
        return true;
    }
    if (h5::exists(Node, "PointRange")) {
        h5::Hid pr = h5::open_group(Node, "PointRange");
        const NDArray range = h5::read_dataset(pr, " data");
        if (range.Size() != 2)
            throw ReadError("CGNS: a PointRange of an unstructured zone is not a pair");
        const std::int64_t first = detail::read_int(range, 0);
        const std::int64_t last = detail::read_int(range, 1);
        if (first < 1 || last > Limit)
            throw ReadError("CGNS: a PointRange names entities the zone does not have");
        for (std::int64_t v = first; v <= last; ++v)
            rIds.push_back(v);
        return true;
    }
    return false;
}

/// Scatter the rows of @p rValues onto zone-local points @p rPoints (1-based) into
/// @p rArray, created NaN-filled with @p NumPoints rows when empty or of another width.
void cgns_scatter_points(const NDArray& rValues, const std::vector<std::int64_t>& rPoints,
                         std::size_t NumPoints, NDArray& rArray) {
    const std::size_t k = detail::cols(rValues);
    if (rArray.Size() == 0 || detail::cols(rArray) != k)
        rArray = detail::cgns_nan_like(rValues, NumPoints);
    const detail::DoubleView v(rValues);
    double* dst = rArray.As<double>();
    for (std::size_t r = 0; r < rPoints.size(); ++r) {
        const std::int64_t p = rPoints[r] - 1;
        if (p < 0 || static_cast<std::size_t>(p) >= NumPoints)
            continue;
        for (std::size_t i = 0; i < k; ++i)
            dst[static_cast<std::size_t>(p) * k + i] = v[r * k + i];
    }
}

/// The zone-local cells of dimension @p Dim, in element number order.
std::vector<std::int64_t> cgns_cells_of_dim(const Mesh& rMesh, std::size_t BlocksBefore,
                                            const std::vector<std::size_t>& rBlockCells,
                                            const std::vector<CgnsSectionRange>& rSections,
                                            int Dim) {
    std::vector<std::uint8_t> wanted;
    for (std::size_t b = 0; b < rBlockCells.size(); ++b) {
        const std::string type(rMesh.Cells(BlocksBefore + b).Type());
        const bool of_dim = detail::cgns_block_dimension(type) == Dim;
        wanted.insert(wanted.end(), rBlockCells[b], static_cast<std::uint8_t>(of_dim));
    }
    std::vector<std::int64_t> cells;
    for (const CgnsSectionRange& r : rSections)
        for (std::int64_t e = r.mFirst; e <= r.mLast; ++e) {
            const std::int64_t cell = r.mCells.empty()
                                          ? r.mStart + (e - r.mFirst)
                                          : r.mCells[static_cast<std::size_t>(e - r.mFirst)];
            if (wanted[static_cast<std::size_t>(cell)] != 0)
                cells.push_back(cell);
        }
    return cells;
}

/// A zone's `ZoneBC_t/BC_t/BCDataSet_t/BCData_t` arrays (the twin of the Python
/// `_read_bc_data`): each `DataArray_t` lists one value per entity of the data set's
/// `PointList`/`PointRange` (else its BC's) at its `GridLocation` (else its BC's): element
/// numbers at `FaceCenter`, `EdgeCenter` and `CellCenter`, which become cell data on those
/// elements (NaN elsewhere), point numbers at `Vertex`, which become point data. Arrays of one
/// name merge across BCs; a name a FlowSolution of the zone already uses gets `@bc`.
void cgns_read_bc_data(hid_t Zone, const CgnsZoneIndex& rZone,
                       const std::vector<std::size_t>& rBlockCells, CgnsZoneFields& rFields,
                       std::set<std::size_t>& rTouched) {
    std::vector<std::string> cell_order, point_order;
    std::map<std::string, std::vector<NDArray>> cells;
    std::map<std::string, NDArray> points;
    std::size_t dropped = 0;
    for (const std::string& child : h5::group_links(Zone)) {
        if (cgns_is_reserved_name(child))
            continue;
        h5::Hid zone_bc = h5::open_group(Zone, child);
        if (!(h5::has_attr(zone_bc, "label") &&
              h5::read_attr_string(zone_bc, "label") == "ZoneBC_t"))
            continue;
        for (const std::string& bc_name : h5::group_links(zone_bc)) {
            if (cgns_is_reserved_name(bc_name))
                continue;
            h5::Hid bc = h5::open_group(zone_bc, bc_name);
            if (!(h5::has_attr(bc, "label") && h5::read_attr_string(bc, "label") == "BC_t"))
                continue;
            std::vector<std::int64_t> bc_ids;
            const std::string bc_location = cgns_grid_location(bc, "Vertex");
            bool bc_set_read = false, bc_has_set = false;  // read when a data set needs it
            for (const std::string& ds_name : h5::group_links(bc)) {
                if (cgns_is_reserved_name(ds_name))
                    continue;
                h5::Hid ds = h5::open_group(bc, ds_name);
                if (!(h5::has_attr(ds, "label") &&
                      h5::read_attr_string(ds, "label") == "BCDataSet_t"))
                    continue;
                std::vector<std::int64_t> ids;
                const std::string location = cgns_grid_location(ds, bc_location);
                const bool at_points = location == "Vertex";
                if (!cgns_point_set(ds, rZone.LastNumber(at_points), ids)) {
                    if (!bc_set_read)
                        bc_has_set =
                            cgns_point_set(bc, rZone.LastNumber(bc_location == "Vertex"), bc_ids);
                    bc_set_read = true;
                    if (!bc_has_set)
                        continue;
                    ids = bc_ids;
                }
                std::vector<std::int64_t> zone_cells;
                if (!at_points)
                    for (const std::int64_t e : ids) {
                        zone_cells.push_back(cgns_zone_cell(rZone.mSections, e));
                        dropped += zone_cells.back() < 0 ? 1U : 0U;
                    }
                for (const std::string& data_name : h5::group_links(ds)) {
                    if (cgns_is_reserved_name(data_name))
                        continue;
                    h5::Hid data = h5::open_group(ds, data_name);
                    if (!(h5::has_attr(data, "label") &&
                          h5::read_attr_string(data, "label") == "BCData_t"))
                        continue;
                    // One value stands for the whole boundary (SIDS's DataGlobal).
                    for (auto& [name, arr] :
                         cgns_read_solution(data, data_name, ids.size(), nullptr, true)) {
                        if (at_points) {
                            if (!points.count(name))
                                point_order.push_back(name);
                            cgns_scatter_points(arr, ids, rZone.mNumPoints, points[name]);
                        } else {
                            if (!cells.count(name))
                                cell_order.push_back(name);
                            detail::cgns_scatter_cells(arr, zone_cells, rBlockCells, cells[name],
                                                       rTouched);
                        }
                    }
                }
            }
        }
    }
    if (dropped)
        log::warn(
            "CGNS: {} BCDataSet value(s) name elements that are no cells of the mesh; dropped.",
            dropped);
    auto free_name = [](std::string Name, const auto& rTaken) {
        if (rTaken.count(Name)) {
            log::warn(
                "CGNS: BCDataSet array '{}' shares its name with a FlowSolution array; "
                "read as '{}@bc'.",
                Name, Name);
            Name += "@bc";
        }
        return Name;
    };
    for (const std::string& name : point_order)
        rFields.AddPoint(free_name(name, rFields.mPoint), std::move(points[name]));
    for (const std::string& name : cell_order)
        rFields.AddCell(free_name(name, rFields.mCell), std::move(cells[name]));
}

/// The `DataArray_t` children of a zone's `ZoneSubRegion_t` nodes, which list one value per
/// point or element of the node's own point set: point data or cell data, NaN elsewhere. An
/// array whose name a solution has already gets `@<subregion>`, unless meshio++ wrote it to go
/// with that solution. Twin of `_read_subregion_data`.
void cgns_read_subregion_data(hid_t Zone, const CgnsZoneIndex& rZone,
                              const std::vector<std::size_t>& rBlockCells, CgnsZoneFields& rFields,
                              std::map<std::string, FieldUnit>& rUnits,
                              std::set<std::size_t>& rTouched) {
    for (const std::string& child : h5::group_links(Zone)) {
        if (cgns_is_reserved_name(child))
            continue;
        h5::Hid node = h5::open_group(Zone, child);
        // Files up to v20.2.0 have a region's tag among the node's own arrays.
        if (!(h5::has_attr(node, "label") &&
              h5::read_attr_string(node, "label") == "ZoneSubRegion_t") ||
            h5::exists(node, kCgnsRegionTag))
            continue;
        std::string array;
        if (!cgns_find_child_by_label(node, "DataArray_t", array))
            continue;
        const std::string location = cgns_grid_location(node, "Vertex");
        const bool at_points = location == "Vertex";
        std::vector<std::int64_t> ids;
        if (!cgns_point_set(node, rZone.LastNumber(at_points), ids))
            continue;
        std::vector<std::int64_t> cells;
        std::size_t dropped = 0;
        for (std::size_t i = 0; !at_points && i < ids.size(); ++i) {
            cells.push_back(cgns_zone_cell(rZone.mSections, ids[i]));
            dropped += cells.back() < 0 ? 1U : 0U;
        }
        if (dropped)
            log::warn(
                "CGNS: {} of ZoneSubRegion '{}''s values name elements that are no cells of the "
                "mesh; dropped.",
                dropped, child);
        const bool own = cgns_is_data_only(node);
        std::set<std::size_t> touched;
        for (auto& [name, arr] : cgns_read_solution(node, child, ids.size(), &rUnits, true)) {
            const bool taken = !own && (at_points ? rFields.mPoint.count(name) != 0
                                                  : rFields.mCell.count(name) != 0);
            const std::string key = taken ? name + "@" + child : name;
            if (at_points) {
                NDArray values =
                    rFields.mPoint.count(key) ? std::move(rFields.mPoint.at(key)) : NDArray();
                cgns_scatter_points(arr, ids, rZone.mNumPoints, values);
                rFields.AddPoint(key, std::move(values));
                continue;
            }
            std::vector<NDArray> blocks;
            if (rFields.mCell.count(key))
                blocks = std::move(rFields.mCell.at(key));
            detail::cgns_scatter_cells(arr, cells, rBlockCells, blocks, touched);
            rFields.AddCell(key, std::move(blocks));
        }
        if (location != "CellCenter")
            rTouched.insert(touched.begin(), touched.end());
    }
}

/// The `GridConnectivity1to1_t` children of a zone's `ZoneGridConnectivity_t` as point regions
/// named `cgns:interface:<name>` over the zone's own points, and the donor zone's name as
/// `field_data["cgns:interface_donor:<name>"]` (the characters as `uint8`). Abutting and
/// overset interfaces (`GridConnectivity_t`) are not read.
void cgns_read_interfaces(hid_t zone, Mesh& rMesh, std::vector<Region>& rRegions,
                          const CgnsZoneIndex& rZone) {
    for (const std::string& child : h5::group_links(zone)) {
        if (cgns_is_reserved_name(child))
            continue;
        h5::Hid conn = h5::open_group(zone, child);
        if (!(h5::has_attr(conn, "label") &&
              h5::read_attr_string(conn, "label") == "ZoneGridConnectivity_t"))
            continue;
        for (const std::string& name : h5::group_links(conn)) {
            if (cgns_is_reserved_name(name))
                continue;
            h5::Hid node = h5::open_group(conn, name);
            if (!(h5::has_attr(node, "label") &&
                  h5::read_attr_string(node, "label") == "GridConnectivity1to1_t"))
                continue;
            CgnsPlaced placed;
            placed.mPlanesAsSides = false;
            cgns_place_point_set(node, rZone, "Vertex", "interface '" + name + "'", placed);
            const std::vector<std::int64_t>& entries = placed.mPoints;
            if (entries.empty()) {
                log::warn("CGNS: interface '{}' lists no points this reader can place; not read.",
                          name);
                continue;
            }
            NDArray arr = NDArray::Uninit(DType::Int64, {entries.size()});
            std::copy(entries.begin(), entries.end(), arr.As<std::int64_t>());
            rRegions.emplace_back("cgns:interface:" + name, RegionKind::Point, std::move(arr));
            if (h5::exists(node, " data")) {
                const std::string donor = cgns_read_c1(node);
                if (!donor.empty()) {
                    NDArray chars(DType::UInt8, {donor.size()});
                    std::memcpy(chars.Data(), donor.data(), donor.size());
                    rMesh.AddFieldData("cgns:interface_donor:" + name, std::move(chars));
                }
            }
        }
    }
}

/// Regions of several zones as one list: those with the same name and kind merge, their entries
/// joined.
void cgns_add_regions(Mesh& rMesh, std::vector<Region>& rRegions) {
    std::vector<Region> merged;
    for (Region& r : rRegions) {
        auto it = std::find_if(merged.begin(), merged.end(), [&](const Region& m) {
            return m.mName == r.mName && m.mKind == r.mKind;
        });
        if (it == merged.end()) {
            merged.push_back(std::move(r));
            continue;
        }
        const std::size_t stride = r.Stride();
        NDArray joined =
            NDArray::Uninit(DType::Int64, {(it->NumEntries() + r.NumEntries()) * stride});
        std::int64_t* dst = joined.As<std::int64_t>();
        std::copy(it->Entries(), it->Entries() + it->NumEntries() * stride, dst);
        std::copy(r.Entries(), r.Entries() + r.NumEntries() * stride,
                  dst + it->NumEntries() * stride);
        if (stride == 2)
            joined.Reshape({joined.Size() / 2, 2});
        it->mEntries = std::move(joined);
    }
    for (Region& r : merged)
        rMesh.AddRegion(std::move(r));
}

}  // namespace

/// The `Family_t` nodes (a tree, CPEX 0043) under the base for the family paths of the
/// BCs written: `A/B` makes `Family_t` `A` with a `Family_t` child `B`. The twin of the
/// Python `_write_family_tree`.
void cgns_write_family_tree(hid_t base, const std::vector<std::string>& rPaths) {
    for (const std::string& path : rPaths) {
        h5::Hid parent = h5::open_group(base, ".");
        for (const std::string& seg : detail::split_region_path(path)) {
            h5::Hid node = h5::exists(parent, seg) ? h5::open_group(parent, seg)
                                                   : cgns_create_group(parent, seg);
            if (!h5::has_attr(node, "label"))
                cgns_write_node_attrs(node, seg, "Family_t", "MT");
            parent = std::move(node);
        }
    }
}

void write_cgns(const std::string& rPath, const Mesh& rMesh, int gzip_level) {
    detail::LibraryLock lock;
    // No provenance slot in this format: drop the notes this write raises on
    // the way out rather than let them reach the next file written.
    const detail::ProvenanceSlotlessWrite slotless;
    h5::SilenceErrors silence;

    const std::size_t point_dim = rMesh.PointDim();
    if (point_dim > 3)
        throw WriteError(
            detail::format_compat("CGNS: PhysicalDimension must be 1..3, got {}", point_dim));

    // Validate every cell type up front (before any file is created) and
    // compute CellDim = the max topological dimension over all blocks.
    int cell_dim = 0;
    // Blocks that go out as NGON_n (2D: their cells ARE faces) and as
    // NGON_n + NFACE_n (3D: their cells are lists of signed face ids).
    // Classified by TYPE NAME, not `IsRagged()`: a *uniform* polygon block
    // (every cell the same node count) stores rectangularly and so is not
    // structurally ragged, yet still has no fixed-size ElementType_t.
    std::vector<std::size_t> ngon_blocks, nface_blocks;
    for (std::size_t bi = 0; bi < rMesh.NumCellBlocks(); ++bi) {
        const auto cb = rMesh.Cells(bi);
        const std::string& ctype(cb.Type());
        if (cgns_is_polygon_type(ctype)) {
            ngon_blocks.push_back(bi);
            if (cell_dim < 2)
                cell_dim = 2;
            continue;
        }
        if (cgns_is_polyhedron_type(ctype)) {
            nface_blocks.push_back(bi);
            cell_dim = 3;
            continue;
        }
        if (cb.IsRagged())
            throw WriteError(detail::format_compat(
                "CGNS: cell type '{}' is a ragged block with no CGNS representation (only "
                "polygon*/polyhedron* map to NGON_n/NFACE_n)",
                ctype));
        auto it = cgns_type_table().find(ctype);
        if (it == cgns_type_table().end()) {
            const CellType ct = cell_type_from_name(ctype);
            if (ct != CellType::Custom)
                throw WriteError(detail::format_compat(
                    "CGNS: cell type '{}' maps to a CGNS ElementType_t but its CGNS node "
                    "ordering is not yet verified in meshio++; refusing to write a guessed "
                    "ordering",
                    ctype));
            throw WriteError(detail::format_compat(
                "CGNS: cell type '{}' has no fixed-size CGNS ElementType_t equivalent", ctype));
        }
        const int d = cell_type_dimension(cell_type_from_name(ctype));
        if (d > cell_dim)
            cell_dim = d;
    }

    int phys_dim = static_cast<int>(std::max(point_dim, static_cast<std::size_t>(cell_dim)));
    phys_dim = std::clamp(phys_dim, 1, 3);
    const int cgns_cell_dim = cell_dim > 0 ? cell_dim : phys_dim;

    // NCell counts the zone's cells -- the blocks at CellDim. The face-based
    // families must be counted too (`cgns_block_dimension`): `cell_type_from_name`
    // does not know `polygon<N>`/`polyhedron<N>`, so NCell would come out too small. That is not
    // cosmetic: cgnscheck sizes its cell arrays from NCell and then reads NFACE_n, so an undercount
    // corrupts its heap rather than producing a diagnostic (found exactly that way).
    std::size_t n_cells_at_dim = 0;
    for (const auto cb : rMesh.CellRange()) {
        const std::string& ctype(cb.Type());
        if (detail::cgns_block_dimension(ctype) == cgns_cell_dim)
            n_cells_at_dim += cb.NumCells();
    }

    h5::Hid f = cgns_create_file(rPath);
    cgns_write_attr_str(f, "name", "HDF5 MotherNode", 33);
    cgns_write_attr_str(f, "label", "Root Node of HDF5 File", 33);
    cgns_write_attr_str(f, "type", "MT", 3);
    h5::write_dataset(f, " format", cgns_padded_int8("IEEE_LITTLE_32", 15));
    h5::write_dataset(f, " hdf5version", cgns_padded_int8(cgns_hdf5_version_string(), 33));

    h5::Hid cgver = cgns_create_group(f, "CGNSLibraryVersion");
    cgns_write_node_attrs(cgver, "CGNSLibraryVersion", "CGNSLibraryVersion_t", "R4");
    NDArray ver(DType::Float32, {1});
    // 4.0 is not cosmetic when a face-based section is present: BELOW it,
    // NGON_n/NFACE_n use the 3.x layout, where each row is prefixed inline by
    // its own length instead of being described by ElementStartOffset. cgnslib
    // switches on this number, so declaring 3.1 while writing 4.0 arrays makes
    // its reader splice offsets into the connectivity and then corrupt its own
    // heap -- found with cgnscheck, which aborted rather than diagnosing it.
    // Files with no such section read identically under either number, so they
    // keep 3.1 and their bytes are unchanged.
    ver.As<float>()[0] = (ngon_blocks.empty() && nface_blocks.empty()) ? 3.1f : 4.0f;
    h5::write_dataset(cgver, " data", ver);

    h5::Hid base = cgns_create_group(f, "Base");
    cgns_write_node_attrs(base, "Base", "CGNSBase_t", "I4");
    {
        NDArray basedata(DType::Int32, {2});
        basedata.As<std::int32_t>()[0] = cgns_cell_dim;
        basedata.As<std::int32_t>()[1] = phys_dim;
        h5::write_dataset(base, " data", basedata);
    }
    const bool units_written = cgns_write_dimensional_units(base, rMesh);

    const std::size_t n_points = rMesh.NumPoints();
    const bool wide = n_points > static_cast<std::size_t>(INT32_MAX) ||
                      n_cells_at_dim > static_cast<std::size_t>(INT32_MAX) ||
                      !ngon_blocks.empty() || !nface_blocks.empty();
    const DType zone_dt = wide ? DType::Int64 : DType::Int32;

    h5::Hid zone = cgns_create_group(base, "Zone1");
    cgns_write_node_attrs(zone, "Zone1", "Zone_t", cgns_type_code(zone_dt));
    {
        NDArray zdata(zone_dt, {3, 1});
        detail::dispatch_dtype(zone_dt, [&]<class T>() {
            T* d = zdata.As<T>();
            d[0] = static_cast<T>(n_points);
            d[1] = static_cast<T>(n_cells_at_dim);
            d[2] = static_cast<T>(0);
        });
        h5::write_dataset(zone, " data", zdata);
    }

    h5::Hid zt = cgns_create_group(zone, "ZoneType");
    cgns_write_node_attrs(zt, "ZoneType", "ZoneType_t", "C1");
    h5::write_dataset(zt, " data", cgns_padded_int8("Unstructured", 12));

    h5::Hid coords = cgns_create_group(zone, "GridCoordinates");
    cgns_write_node_attrs(coords, "GridCoordinates", "GridCoordinates_t", "MT");
    {
        const NDArray& points = rMesh.Points();
        const detail::DoubleView point_values(points);
        const DType coord_dt = points.Dtype() == DType::Float32 ? DType::Float32 : DType::Float64;
        const char* names[3] = {"CoordinateX", "CoordinateY", "CoordinateZ"};
        const std::size_t n_coords = phys_dim >= 3 ? 3 : 2;
        for (std::size_t c = 0; c < n_coords; ++c) {
            h5::Hid g = cgns_create_group(coords, names[c]);
            NDArray col(coord_dt, {n_points});
            detail::dispatch_dtype(coord_dt, [&]<class T>() {
                T* dst = col.As<T>();
                parallel_for_bw(n_points, [&](std::size_t i) {
                    dst[i] =
                        static_cast<T>((c < point_dim) ? point_values[i * point_dim + c] : 0.0);
                });
            });
            cgns_write_node_attrs(g, names[c], "DataArray_t", cgns_type_code(coord_dt));
            h5::write_dataset(g, " data", col, gzip_level);
        }
    }

    // Elements: one Elements_t section per meshio++ cell block, in mesh
    // order, with contiguous non-overlapping 1-based ElementRanges. Unlike
    // MED, sections of the same type are NOT consolidated -- CGNS has no
    // "two sections, one type" restriction.
    std::int64_t next = 1;
    std::unordered_map<std::string, int> type_counts;

    // ---- the face-based sections come first ---------------------------------
    // NFACE_n references faces by ELEMENT id, so every face must already have
    // one: the NGON_n section is emitted ahead of the NFACE_n sections that
    // point into it. Faces are deduplicated across the polyhedral blocks ONLY
    // (see build_global_faces' block-filtered overload) -- a hexahedron in the
    // same mesh keeps its own HEXA_8 section, and putting its faces here would
    // leave NGON_n elements no cell ever references.
    CgnsWrittenElements elements;
    elements.mFirsts.assign(rMesh.NumCellBlocks(), -1);
    if (!nface_blocks.empty()) {
        elements.mPolyhedra = nface_blocks;
        const detail::GlobalFaces& gf =
            elements.mFaces.emplace(detail::build_global_faces(rMesh, nface_blocks));
        if (gf.mNumNonManifold > 0)
            log::warn(
                "CGNS: {} face(s) are shared by three or more cells; NFACE_n still "
                "references them correctly, but the mesh is non-manifold",
                gf.mNumNonManifold);

        std::vector<std::int64_t> off{0}, data;
        off.reserve(gf.NumFaces() + 1);
        for (std::size_t inner_f = 0; inner_f < gf.NumFaces(); ++inner_f) {
            for (std::size_t j = 0; j < gf.FaceSize(inner_f); ++j)
                data.push_back(gf.Face(inner_f)[j] + 1);  // CGNS node ids are 1-based
            off.push_back(static_cast<std::int64_t>(data.size()));
        }
        const std::int64_t first = next;
        const std::int64_t last = next + static_cast<std::int64_t>(gf.NumFaces()) - 1;
        next = last + 1;
        elements.mFirstFace = first;
        cgns_write_poly_section(zone, "NGON_n_1", kCgnsNgon, first, last, off, data, gzip_level);

        // One NFACE_n per polyhedral block, so the reader can rebuild the
        // blocks rather than one merged one.
        std::size_t compact = 0;
        int nface_idx = 0;
        for (std::size_t bi : nface_blocks) {
            const std::size_t nc = rMesh.Cells(bi).NumCells();
            elements.mPolyhedraBefore.push_back(static_cast<std::int64_t>(compact));
            if (nc == 0)
                continue;
            std::vector<std::int64_t> coff{0}, cdata;
            for (std::size_t c = compact; c < compact + nc; ++c) {
                for (std::size_t j = 0; j < gf.NumCellFaces(c); ++j) {
                    const std::int64_t sid = gf.CellFaces(c)[j];
                    const std::int64_t fid = first + (sid > 0 ? sid : -sid) - 1;
                    cdata.push_back(sid > 0 ? fid : -fid);  // sign = "traverse reversed"
                }
                coff.push_back(static_cast<std::int64_t>(cdata.size()));
            }
            compact += nc;
            const std::int64_t cf = next;
            elements.mFirsts[bi] = cf;
            const std::int64_t cl = next + static_cast<std::int64_t>(nc) - 1;
            next = cl + 1;
            cgns_write_poly_section(zone, detail::format_compat("NFACE_n_{}", ++nface_idx),
                                    kCgnsNface, cf, cl, coff, cdata, gzip_level);
        }
    }
    // A 2D jagged block is itself a face list, so it needs no dedup at all.
    {
        int idx = nface_blocks.empty() ? 0 : 1;
        for (std::size_t bi : ngon_blocks) {
            const auto cb = rMesh.Cells(bi);
            const std::size_t nc = cb.NumCells();
            if (nc == 0)
                continue;
            std::vector<std::int64_t> off{0}, data;
            std::optional<detail::Int64View> block_conn;
            if (!cb.IsRagged())
                block_conn.emplace(cb.Conn());
            for (std::size_t i = 0; i < nc; ++i) {
                if (cb.IsRagged()) {
                    const std::int64_t* row = cb.Row(i);
                    for (std::size_t j = 0; j < cb.RowSize(i); ++j)
                        data.push_back(row[j] + 1);
                } else {
                    const std::size_t npc = cb.NodesPerCell();
                    for (std::size_t j = 0; j < npc; ++j)
                        data.push_back((*block_conn)[i * npc + j] + 1);
                }
                off.push_back(static_cast<std::int64_t>(data.size()));
            }
            const std::int64_t first = next;
            elements.mFirsts[bi] = first;
            const std::int64_t last = next + static_cast<std::int64_t>(nc) - 1;
            next = last + 1;
            cgns_write_poly_section(zone, detail::format_compat("NGON_n_{}", ++idx), kCgnsNgon,
                                    first, last, off, data, gzip_level);
        }
    }

    for (std::size_t k = 0; k < rMesh.NumCellBlocks(); ++k)
        elements.mStarts.push_back(elements.mStarts.back() +
                                   static_cast<std::int64_t>(rMesh.Cells(k).NumCells()));
    for (std::size_t k = 0; k < rMesh.NumCellBlocks(); ++k) {
        const auto cb = rMesh.Cells(k);
        const std::string& ctype(cb.Type());
        if (cgns_is_polygon_type(ctype) || cgns_is_polyhedron_type(ctype))
            continue;  // already emitted above as NGON_n / NFACE_n
        const CgnsTypeInfo& info = cgns_type_table().at(ctype);
        const std::size_t npc = cb.NodesPerCell();
        const std::size_t nc = cb.NumCells();
        if (nc == 0)
            continue;  // a zero-length ElementRange is not representable

        const std::int64_t first = next;
        elements.mFirsts[k] = first;
        const std::int64_t last = next + static_cast<std::int64_t>(nc) - 1;
        next = last + 1;

        const int idx = ++type_counts[info.mCgnsName];
        const std::string section_name = detail::format_compat("{}_{}", info.mCgnsName, idx);

        h5::Hid sect = cgns_create_group(zone, section_name);
        cgns_write_node_attrs(sect, section_name, "Elements_t", "I4");
        {
            NDArray sdata(DType::Int32, {2});
            sdata.As<std::int32_t>()[0] = info.mCode;
            sdata.As<std::int32_t>()[1] = 0;  // ElementSizeBoundary: unsorted
            h5::write_dataset(sect, " data", sdata);
        }

        const bool section_wide =
            (cb.Conn().Dtype() != DType::Int32) || (n_points > static_cast<std::size_t>(INT32_MAX));
        const DType out_dt = section_wide ? DType::Int64 : DType::Int32;

        h5::Hid rng = cgns_create_group(sect, "ElementRange");
        cgns_write_node_attrs(rng, "ElementRange", "IndexRange_t", cgns_type_code(out_dt));
        {
            NDArray rdata(out_dt, {2});
            detail::dispatch_dtype(out_dt, [&]<class T>() {
                T* d = rdata.As<T>();
                d[0] = static_cast<T>(first);
                d[1] = static_cast<T>(last);
            });
            h5::write_dataset(rng, " data", rdata);
        }

        NDArray conn = cgns_permute_conn(cb.Conn(), nc, npc, +1, cgns_perm(ctype, false));
        // Widen to the section's chosen dtype if it disagrees with Conn()'s.
        if (conn.Dtype() != out_dt) {
            NDArray widened(out_dt, {nc, npc});
            const detail::Int64View conn_values(conn);
            detail::dispatch_dtype(out_dt, [&]<class T>() {
                T* dst = widened.As<T>();
                for (std::size_t i = 0; i < nc * npc; ++i)
                    dst[i] = static_cast<T>(conn_values[i]);
            });
            conn = std::move(widened);
        }
        conn.Reshape({nc * npc});

        h5::Hid ec = cgns_create_group(sect, "ElementConnectivity");
        cgns_write_node_attrs(ec, "ElementConnectivity", "DataArray_t", cgns_type_code(out_dt));
        h5::write_dataset(ec, " data", conn, gzip_level);
    }

    // FlowSolution_t: point_data at "Vertex", cell_data at "CellCenter".
    // Names come from the sorted *DataNames() accessors, so output order is
    // deterministic. field_data (neither per-vertex nor per-cell) is written below
    // as a UserDefinedData_t node.
    {
        std::vector<std::string> pnames = rMesh.PointDataNames();
        if (!pnames.empty()) {
            h5::Hid sol = cgns_create_solution(zone, kCgnsVertexSolution, "Vertex");
            for (const std::string& name : pnames) {
                const NDArray& a = rMesh.PointData(name);
                const std::size_t rows = detail::rows(a);
                const std::size_t k = detail::cols(a);
                if (rows != n_points) {
                    log::warn(
                        "CGNS: point_data '{}' has {} rows but the mesh has {} points; not "
                        "written.",
                        name, rows, n_points);
                    continue;
                }
                FieldUnit unit;
                const bool has_unit = get_field_unit(rMesh, name, unit);
                for (std::size_t i = 0; i < k; ++i)
                    cgns_write_solution_array(sol, cgns_component_name(name, k, i), a, rows, k, i,
                                              gzip_level, has_unit ? &unit : nullptr);
            }
        }
    }
    {
        // A zone-wide CellCenter array has one row per zone cell, and only the
        // blocks at CellDim are zone cells (SIDS): the values of a volume mesh's
        // boundary triangles have no place in it.
        std::vector<std::size_t> zone_blocks;
        std::vector<std::size_t> facet_blocks;
        for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
            const std::string ctype(rMesh.Cells(b).Type());
            (detail::cgns_block_dimension(ctype) == cgns_cell_dim ? zone_blocks : facet_blocks)
                .push_back(b);
        }
        // Rows follow the element numbers, and the face-based sections come first.
        const auto section_rank = [&](std::size_t b) {
            const std::string ctype(rMesh.Cells(b).Type());
            return cgns_is_polyhedron_type(ctype) ? 0 : cgns_is_polygon_type(ctype) ? 1 : 2;
        };
        std::stable_sort(zone_blocks.begin(), zone_blocks.end(), [&](std::size_t a, std::size_t b) {
            return section_rank(a) < section_rank(b);
        });
        const auto any_value = [&](const std::string& rName,
                                   const std::vector<std::size_t>& rBlocks) {
            return std::any_of(rBlocks.begin(), rBlocks.end(), [&](std::size_t b) {
                const NDArray& d = rMesh.CellData(rName, b);
                const detail::DoubleView values(d);
                for (std::size_t i = 0; i < d.Size(); ++i)
                    if (!std::isnan(values[i]))
                        return true;
                return false;
            });
        };

        // Array rName over rBlocks, whose cells are Rows in number, in a solution that
        // rCreate makes with the first.
        const auto write_array = [&](const std::string& rName,
                                     const std::vector<std::size_t>& rBlocks, std::size_t Rows,
                                     h5::Hid& rSolution, const auto& rCreate) {
            const std::size_t k = detail::cols(rMesh.CellData(rName, rBlocks.front()));
            std::size_t rows = 0;
            bool consistent = true;
            for (const std::size_t b : rBlocks) {
                const NDArray& d = rMesh.CellData(rName, b);
                if (detail::cols(d) != k || detail::rows(d) != rMesh.Cells(b).NumCells())
                    consistent = false;
                rows += detail::rows(d);
            }
            if (!consistent || rows != Rows) {
                log::warn(
                    "CGNS: cell_data '{}' does not line up with the zone's cells; not written.",
                    rName);
                return;
            }
            if (!rSolution.Valid())
                rSolution = rCreate();
            // Concatenate the blocks, in element order, into one interleaved (rows, k)
            // buffer, then split it per component.
            NDArray merged(DType::Float64, k > 1 ? std::vector<std::size_t>{rows, k}
                                                 : std::vector<std::size_t>{rows});
            double* dst = merged.As<double>();
            std::size_t row = 0;
            for (const std::size_t b : rBlocks) {
                const NDArray& d = rMesh.CellData(rName, b);
                const std::size_t nb = detail::rows(d);
                const detail::DoubleView values(d);
                for (std::size_t j = 0; j < nb * k; ++j)
                    dst[row * k + j] = values[j];
                row += nb;
            }
            FieldUnit unit;
            const bool has_unit = get_field_unit(rMesh, rName, unit);
            for (std::size_t i = 0; i < k; ++i)
                cgns_write_solution_array(rSolution, cgns_component_name(rName, k, i), merged, rows,
                                          k, i, gzip_level, has_unit ? &unit : nullptr);
        };

        std::vector<std::string> names;  // those with an array on every block
        for (const std::string& name : rMesh.CellDataNames()) {
            if (rMesh.CellDataNumBlocks(name) == rMesh.NumCellBlocks())
                names.push_back(name);
            else
                log::warn("CGNS: cell_data '{}' covers {} of {} blocks; not written.", name,
                          rMesh.CellDataNumBlocks(name), rMesh.NumCellBlocks());
        }
        h5::Hid sol;
        for (const std::string& name : names) {
            // Data of the facets alone, such as a FaceCenter solution read earlier, has no
            // values here.
            if (zone_blocks.empty() || (!facet_blocks.empty() && any_value(name, facet_blocks) &&
                                        (name == kSideOfName || !any_value(name, zone_blocks))))
                continue;
            write_array(name, zone_blocks, n_cells_at_dim, sol, [&] {
                return cgns_create_solution(zone, kCgnsCellSolution, "CellCenter");
            });
        }

        // The values on a volume's faces and on edges go to a ZoneSubRegion_t of those elements.
        std::set<std::string> left;
        for (const int dim : {2, 1, 0}) {
            std::vector<std::size_t> blocks;
            std::vector<std::int64_t> ids;
            for (const std::size_t b : facet_blocks)
                if (detail::cgns_block_dimension(std::string(rMesh.Cells(b).Type())) == dim &&
                    rMesh.Cells(b).NumCells() > 0)
                    blocks.push_back(b);
            std::stable_sort(blocks.begin(), blocks.end(), [&](std::size_t a, std::size_t b) {
                return elements.mFirsts[a] < elements.mFirsts[b];
            });
            for (const std::size_t b : blocks)
                for (std::size_t c = 0; c < rMesh.Cells(b).NumCells(); ++c)
                    ids.push_back(elements.mFirsts[b] + static_cast<std::int64_t>(c));
            h5::Hid facet_sol;
            for (const std::string& name : names) {
                if (blocks.empty() || name == kSideOfName || !any_value(name, blocks))
                    continue;
                if (dim == 0) {
                    left.insert(name);
                    continue;
                }
                write_array(name, blocks, ids.size(), facet_sol, [&] {
                    h5::Hid node = cgns_create_subregion(
                        zone, dim == 2 ? kCgnsFaceData : kCgnsEdgeData, dim,
                        dim == 2 ? "FaceCenter" : "EdgeCenter", ids, next > INT32_MAX);
                    cgns_write_region_meta(node, {{kCgnsDataOnly, 1}});
                    return node;
                });
            }
        }
        const std::size_t dropped = left.size();
        if (dropped > 0) {
            log::warn(
                "CGNS: the values of {} cell_data array(s) on vertex cells were not written: "
                "there is no GridLocation for them.",
                dropped);
            detail::provenance_note("data-dropped",
                                    std::to_string(dropped) +
                                        " cell_data array(s) lost their values on vertex cells -- "
                                        "CGNS has no GridLocation for them");
        }
    }

    cgns_write_field_data(zone, rMesh, units_written ? detail::kLengthUnitName : nullptr);
    std::vector<std::string> families;
    cgns_write_regions(zone, rMesh, elements, n_points, families);
    // The region tree's empty nodes (meshio:tree) are families nothing is in.
    for (const std::string& path : detail::get_region_tree_nodes(rMesh))
        if (std::find(families.begin(), families.end(), path) == families.end())
            families.push_back(path);
    cgns_write_family_tree(base, families);
}

namespace {

/// The name of `loc`'s first child whose `label` attribute is `rLabel`, or
/// `false` if none has it -- the same "found by label, never by name"
/// discipline every other structural lookup in this file uses (a
/// `BaseIterativeData_t`/`ZoneIterativeData_t` node's own name is arbitrary;
/// cgnslib itself writes `TimeIterValues`/`ZoneIterativeData` by convention,
/// not by requirement).
bool cgns_find_child_by_label(hid_t loc, const std::string& rLabel, std::string& rName) {
    for (const std::string& child : h5::group_links(loc)) {
        if (cgns_is_reserved_name(child))
            continue;
        h5::Hid g = h5::open_group(loc, child);
        if (h5::has_attr(g, "label") && h5::read_attr_string(g, "label") == rLabel) {
            rName = child;
            return true;
        }
    }
    return false;
}

/// A zone's transient step data, read from its base's `BaseIterativeData_t`
/// and its own `ZoneIterativeData_t` -- both optional, and empty when absent.
struct CgnsIterativeData {
    std::vector<double> mTimeValues;                 ///< BaseIterativeData_t/TimeValues.
    std::vector<std::string> mFlowSolutionPointers;  ///< ZoneIterativeData_t/FlowSolutionPointers,
                                                     ///< one FlowSolution_t name per step.
    std::vector<std::string> mGridPointers;          ///< likewise GridCoordinatesPointers.
};

/// @p Parent's child @p pName as a list of names: a CGNS `Character` DataArray_t of ADF
/// dimensions {32, N}, which HDF5 stores as (N, 32), one space-padded name per row.
std::vector<std::string> cgns_read_name_list(hid_t Parent, const char* pName) {
    std::vector<std::string> names;
    if (!h5::exists(Parent, pName))
        return names;
    h5::Hid node = h5::open_group(Parent, pName);
    if (!h5::exists(node, " data"))
        return names;
    const NDArray raw = h5::read_dataset(node, " data");
    constexpr std::size_t kWidth = 32;
    for (std::size_t i = 0; i < raw.Size() / kWidth; ++i) {
        std::string name(kWidth, '\0');
        for (std::size_t c = 0; c < kWidth; ++c)
            name[c] = static_cast<char>(detail::read_int(raw, i * kWidth + c));
        // A NUL ends the name whatever follows it: CFL3D leaves its buffer's rest behind.
        name.resize(std::min(name.find('\0'), name.size()));
        while (!name.empty() && name.back() == ' ')
            name.pop_back();
        names.push_back(std::move(name));
    }
    return names;
}

CgnsIterativeData cgns_read_iterative_data(hid_t base, hid_t zone) {
    CgnsIterativeData out;

    std::string biter_name;
    if (cgns_find_child_by_label(base, "BaseIterativeData_t", biter_name)) {
        h5::Hid biter = h5::open_group(base, biter_name);
        if (h5::exists(biter, "TimeValues")) {
            h5::Hid tv = h5::open_group(biter, "TimeValues");
            if (h5::exists(tv, " data")) {
                NDArray raw = h5::read_dataset(tv, " data");
                out.mTimeValues.reserve(raw.Size());
                const detail::DoubleView time_values(raw);
                for (std::size_t i = 0; i < raw.Size(); ++i)
                    out.mTimeValues.push_back(time_values[i]);
            }
        }
    }

    std::string ziter_name;
    if (cgns_find_child_by_label(zone, "ZoneIterativeData_t", ziter_name)) {
        h5::Hid ziter = h5::open_group(zone, ziter_name);
        out.mFlowSolutionPointers = cgns_read_name_list(ziter, "FlowSolutionPointers");
        out.mGridPointers = cgns_read_name_list(ziter, "GridCoordinatesPointers");
    }

    return out;
}

/// The zone's `GridCoordinates_t` to read: the one `GridCoordinatesPointers` names for the
/// time step asked for, else `GridCoordinates`, the name SIDS gives the original grid, else the
/// first one.
std::string cgns_grid_coordinates_name(hid_t Zone, const std::string& rZoneName,
                                       const CgnsIterativeData& rIter,
                                       const ReadOptions& rOptions) {
    if (!rIter.mGridPointers.empty()) {
        const std::string& target =
            rIter.mGridPointers[rOptions.ResolveTimeStep(rIter.mGridPointers.size())];
        if (h5::exists(Zone, target))
            return target;
    }
    std::string name = "GridCoordinates";
    if (!h5::exists(Zone, name) && !cgns_find_child_by_label(Zone, "GridCoordinates_t", name))
        throw ReadError(detail::format_compat("CGNS: zone '{}' has no GridCoordinates", rZoneName));
    return name;
}

/// The base to read: @p rBase by name or by position (0 is the first), else the one
/// `ReadOptions::mPiece` counts to, else the first, with a warning when there are more and
/// @p Warn. The bases are told by their label, never by a name.
std::string cgns_select_base(hid_t File, const ReadOptions& rOptions, const std::string& rBase,
                             bool Warn) {
    std::vector<std::string> names;
    for (const std::string& name : h5::group_links(File)) {
        if (cgns_is_reserved_name(name))
            continue;
        const h5::Hid g = h5::open_group(File, name);
        if (h5::has_attr(g, "label") && h5::read_attr_string(g, "label") == "CGNSBase_t")
            names.push_back(name);
    }
    if (!rBase.empty()) {
        if (std::find(names.begin(), names.end(), rBase) != names.end())
            return rBase;
        std::size_t at = 0;
        const auto parsed = std::from_chars(rBase.data(), rBase.data() + rBase.size(), at);
        if (parsed.ec == std::errc() && parsed.ptr == rBase.data() + rBase.size() &&
            at < names.size())
            return names[at];
        throw ReadError(detail::format_compat("CGNS: the file has no base '{}' ({} base(s) found)",
                                              rBase, names.size()));
    }
    if (rOptions.mPieceSet)
        return names[rOptions.ResolvePiece(names.size())];
    if (Warn && names.size() > 1)
        log::warn(
            "CGNS: file has {} CGNSBase_t nodes; only the first ('{}') is read; select a "
            "piece (its position, from 0) to read another.",
            names.size(), names.front());
    return names.front();
}

Mesh cgns_read_impl(const std::string& rPath, const ReadOptions& rOptions,
                    const std::string& rBase) {
    h5::SilenceErrors silence;
    h5::Hid f = h5::open_file_read(rPath);

    if (!cgns_is_spec_layout(f))
        return cgns_read_legacy(f);

    const std::string base_name = cgns_select_base(f, rOptions, rBase, true);
    h5::Hid base = h5::open_group(f, base_name);
    std::int64_t cell_dim = 0;
    if (h5::exists(base, " data")) {
        const NDArray dims = h5::read_dataset(base, " data");
        cell_dim = dims.Size() > 0 ? detail::read_int(dims, 0) : 0;
    }
    CgnsFamilies families;
    families.mBase = base_name;
    cgns_read_family_tree(base, std::string(), families.mPaths, 0);
    double length_unit = cgns_read_dimensional_units(base);

    Mesh mesh;
    NDArray points;  // accumulated across zones
    std::vector<NDArray> point_chunks;
    std::set<std::size_t> facet_blocks;  // global blocks holding facet data (8.4)
    std::int64_t point_offset = 0;
    std::size_t point_dim_out = 3;

    // FlowSolution_t is only read for a single-zone file: across several zones
    // the point/cell arrays would have to be concatenated in exactly the order
    // the zones happen to be listed in, and a solution present on only some
    // zones has no defensible filler. Our own writer emits one zone.
    std::vector<CgnsZoneFields> zone_fields;
    std::map<std::string, FieldUnit> solution_units;
    std::vector<Region> all_regions;
    [[maybe_unused]] std::size_t n_zones = 0;  // only counted; the loop still opens each zone
    for (const std::string& zname : h5::group_links(base)) {
        if (cgns_is_reserved_name(zname))
            continue;
        h5::Hid z = h5::open_group(base, zname);
        if (h5::has_attr(z, "label") && h5::read_attr_string(z, "label") == "Zone_t")
            ++n_zones;
    }

    for (const std::string& zname : h5::group_links(base)) {
        if (cgns_is_reserved_name(zname))
            continue;  // Base's own " data" payload ([CellDim, PhysDim])
        h5::Hid zone = h5::open_group(base, zname);
        if (!(h5::has_attr(zone, "label") && h5::read_attr_string(zone, "label") == "Zone_t"))
            continue;
        if (const double zone_unit = cgns_read_dimensional_units(zone); zone_unit > 0.0)
            length_unit = zone_unit;

        // A Structured zone is expanded to its lattice: `Zone_t`'s value is the
        // (vertex, cell, boundary-vertex) sizes, one row each, `i` the fastest index.
        bool structured = false;
        std::array<std::int64_t, 3> structured_dims{1, 1, 1};
        if (h5::exists(zone, "ZoneType")) {
            h5::Hid zt = h5::open_group(zone, "ZoneType");
            if (h5::exists(zt, " data")) {
                NDArray raw = h5::read_dataset(zt, " data");
                std::string zt_name(raw.Size(), '\0');
                for (std::size_t i = 0; i < raw.Size(); ++i)
                    zt_name[i] = static_cast<char>(detail::read_int(raw, i));
                if (zt_name == "Structured") {
                    structured = true;
                    const NDArray zdata =
                        h5::exists(zone, " data") ? h5::read_dataset(zone, " data") : NDArray();
                    const std::size_t idim = zdata.Size() / 3;
                    if (idim < 1 || idim > 3)
                        throw ReadError(detail::format_compat(
                            "CGNS: structured zone '{}' has a malformed size record", zname));
                    for (std::size_t a = 0; a < idim; ++a)
                        structured_dims[a] = detail::read_int(zdata, a);
                    if (structured_dims[0] < 1 || structured_dims[1] < 1 || structured_dims[2] < 1)
                        throw ReadError(detail::format_compat(
                            "CGNS: structured zone '{}' has no points", zname));
                } else if (zt_name != "Unstructured") {
                    throw ReadError(detail::format_compat(
                        "CGNS: zone '{}' has ZoneType '{}'; only Unstructured and Structured "
                        "zones are supported.",
                        zname, zt_name));
                }
            }
        }

        const CgnsIterativeData iter = cgns_read_iterative_data(base, zone);
        h5::Hid coords =
            h5::open_group(zone, cgns_grid_coordinates_name(zone, zname, iter, rOptions));
        const std::vector<std::int64_t> coordinate_rind = cgns_read_rind(coords);
        std::vector<std::string> axes;
        for (const char* ax : {"CoordinateX", "CoordinateY", "CoordinateZ"})
            if (h5::exists(coords, ax))
                axes.emplace_back(ax);
        if (axes.empty())
            throw ReadError(detail::format_compat("CGNS: zone '{}' has no GridCoordinates", zname));
        point_dim_out = std::max<std::size_t>(2, axes.size());

        std::vector<NDArray> cols;
        std::size_t n_zone_points = 0;
        for (const std::string& ax : axes) {
            h5::Hid g = h5::open_group(coords, ax);
            NDArray c = cgns_strip_rind(h5::read_dataset(g, " data"), coordinate_rind);
            if (c.Ndim() != 1 && !structured)
                throw ReadError(
                    detail::format_compat("CGNS: zone '{}' coordinate '{}' must be 1-D, found {}-D",
                                          zname, ax, c.Ndim()));
            if (cols.empty())
                n_zone_points = c.Size();
            else if (c.Size() != n_zone_points)
                throw ReadError(detail::format_compat(
                    "CGNS: zone '{}' GridCoordinates lengths differ ({} vs {})", zname,
                    n_zone_points, c.Size()));
            cols.push_back(std::move(c));
        }
        NDArray zpts(DType::Float64, {n_zone_points, point_dim_out});
        double* pp = zpts.As<double>();
        // At most the three of CoordinateX/Y/Z, so no container to allocate.
        std::array<std::optional<detail::DoubleView>, 3> col_values;
        for (std::size_t d = 0; d < cols.size(); ++d)
            col_values[d].emplace(cols[d]);
        for (std::size_t i = 0; i < n_zone_points; ++i)
            for (std::size_t d = 0; d < point_dim_out; ++d)
                pp[i * point_dim_out + d] = d < cols.size() ? (*col_values[d])[i] : 0.0;
        point_chunks.push_back(std::move(zpts));

        // Elements_t sections found by label (never by name), ordered
        // ascending by ElementRange[0] -- reproduces write_cgns's own block
        // order exactly and is immune to HDF5 iteration order.
        struct Sect {
            std::string mName;
            std::int64_t mFirst;
        };
        // Cell counts of the blocks this zone contributes, in emission order --
        // what a zone-wide CellCenter FlowSolution is split back across.
        std::vector<std::size_t> zone_block_cells;
        detail::CgnsRegroupedCells regrouped;
        CgnsZoneIndex index;  // for the regions and boundary conditions
        index.mNumPoints = n_zone_points;
        index.mPointOffset = point_offset;
        index.mStructured = structured;
        index.mDims = structured_dims;
        std::int64_t cells_before = 0;
        for (std::size_t b = 0; b < mesh.NumCellBlocks(); ++b)
            cells_before += static_cast<std::int64_t>(mesh.Cells(b).NumCells());
        index.mCellsBefore = cells_before;

        if (structured) {
            const std::int64_t expected =
                structured_dims[0] * structured_dims[1] * structured_dims[2];
            if (static_cast<std::int64_t>(n_zone_points) != expected)
                throw ReadError(detail::format_compat(
                    "CGNS: structured zone '{}' lists {} coordinates for a {} x {} x {} lattice",
                    zname, n_zone_points, structured_dims[0], structured_dims[1],
                    structured_dims[2]));
            std::string type;
            std::vector<std::int64_t> lattice;
            std::size_t npc = 0;
            detail::lattice_cells(structured_dims[0], structured_dims[1], structured_dims[2], type,
                                  lattice, npc);
            const std::size_t nc = lattice.size() / npc;
            if (nc > 0) {
                for (std::int64_t& v : lattice)
                    v += point_offset;
                NDArray conn = NDArray::Uninit(DType::Int64, {nc, npc});
                std::memcpy(conn.Data(), lattice.data(), lattice.size() * sizeof(std::int64_t));
                const std::size_t block_idx = mesh.NumCellBlocks();
                mesh.AddCellBlock(type, std::move(conn));
                detail::set_structured_dims(mesh, block_idx, structured_dims[0], structured_dims[1],
                                            structured_dims[2]);
                zone_block_cells.push_back(nc);
            }
        }

        std::vector<Sect> sects;
        for (const std::string& sname : h5::group_links(zone)) {
            if (cgns_is_reserved_name(sname))
                continue;  // Zone1's own " data" payload ([NVertex, NCell, 0])
            h5::Hid s = h5::open_group(zone, sname);
            if (!(h5::has_attr(s, "label") && h5::read_attr_string(s, "label") == "Elements_t"))
                continue;
            h5::Hid rng = h5::open_group(s, "ElementRange");
            NDArray range = h5::read_dataset(rng, " data");
            if (range.Size() < 2)
                throw ReadError(detail::format_compat(
                    "CGNS: section '{}' has a malformed ElementRange", sname));
            sects.push_back({sname, detail::read_int(range, 0)});
            index.mLastElement = std::max(index.mLastElement, detail::read_int(range, 1));
        }
        std::sort(sects.begin(), sects.end(),
                  [](const Sect& a, const Sect& b) { return a.mFirst < b.mFirst; });

        // --- pre-pass: the face-based (NGON_n / NFACE_n) sections ------------
        // Read ahead of the main loop for two reasons. An NFACE_n may legally
        // precede the NGON_n it points into, and -- the load-bearing one -- an
        // NGON_n becomes a `polygon` cell block ONLY when no NFACE_n references
        // it: otherwise it is the shared face pool, not a set of cells, and
        // emitting it as one would double every polyhedron's geometry.
        std::map<std::int64_t, CgnsPolySection> poly;  // keyed by ElementRange start
        bool any_nface = false;
        std::vector<int> section_codes;
        for (const Sect& sec : sects) {
            h5::Hid s = h5::open_group(zone, sec.mName);
            NDArray sdata = h5::read_dataset(s, " data");
            if (sdata.Size() < 1)
                continue;
            const int code = static_cast<int>(detail::read_int(sdata, 0));
            section_codes.push_back(code);
            if (code != kCgnsNgon && code != kCgnsNface)
                continue;
            poly.emplace(sec.mFirst, cgns_read_poly_section(s, sec.mName, code));
            any_nface = any_nface || code == kCgnsNface;
        }
        // Without an NFACE_n, the cells may be those the faces name as their parents.
        const bool only_faces = !poly.empty() && !any_nface && cell_dim == 3 &&
                                std::all_of(section_codes.begin(), section_codes.end(), [](int c) {
                                    return c == kCgnsNgon || (c >= 2 && c <= 9);
                                });
        if (only_faces) {
            if (auto cells = cgns_cells_from_parents(zone, poly)) {
                any_nface = true;
                index.mLastElement = std::max(index.mLastElement, cells->mLast);
                sects.push_back({cells->mName, cells->mFirst});
                poly.emplace(cells->mFirst, std::move(*cells));
            }
        }
        // Which NGON element ids are referenced by some NFACE_n cell.
        std::set<std::int64_t> ngon_used;
        if (any_nface) {
            for (const auto& kv : poly) {
                if (kv.second.mCode != kCgnsNface)
                    continue;
                for (std::int64_t v : kv.second.mData)
                    ngon_used.insert(v < 0 ? -v : v);
            }
        }

        for (const Sect& sec : sects) {
            const std::size_t section_start =
                std::accumulate(zone_block_cells.begin(), zone_block_cells.end(), std::size_t{0});
            std::size_t block_start = section_start;
            // The section's next block takes these of its `Count` elements, which start at
            // number `First`.
            const auto add_group = [&](const std::vector<std::size_t>& rMembers, std::size_t Count,
                                       std::int64_t First) {
                if (block_start == section_start)
                    index.mSections.push_back({First, First + static_cast<std::int64_t>(Count) - 1,
                                               static_cast<std::int64_t>(section_start)});
                if (rMembers.size() != Count) {
                    regrouped.Add(section_start, Count, block_start, rMembers);
                    std::vector<std::int64_t>& r_cells = index.mSections.back().mCells;
                    r_cells.resize(Count, -1);
                    for (std::size_t r = 0; r < rMembers.size(); ++r)
                        r_cells[rMembers[r]] = static_cast<std::int64_t>(block_start + r);
                }
                block_start += rMembers.size();
                zone_block_cells.push_back(rMembers.size());
            };

            const auto face_based = poly.find(sec.mFirst);
            if (face_based != poly.end() && face_based->second.mName == sec.mName) {
                const CgnsPolySection& ps = face_based->second;
                const int code = ps.mCode;
                const std::size_t nc = ps.Count();
                if (nc == 0)
                    continue;

                if (code == kCgnsNgon) {
                    // A face pool referenced by some NFACE_n is not a set of
                    // cells; emitting it as one would duplicate every
                    // polyhedron's geometry.
                    bool referenced = false;
                    for (std::int64_t e = ps.mFirst; e <= ps.mLast && !referenced; ++e)
                        referenced = ngon_used.count(e) != 0;
                    if (referenced)
                        continue;

                    // Grouped by node count (ascending), the convention the
                    // OpenFOAM and EnSight readers already use; each group
                    // is written straight into the CSR the mesh stores.
                    std::map<std::size_t, std::vector<std::size_t>> by_n;
                    for (std::size_t i = 0; i < nc; ++i)
                        by_n[static_cast<std::size_t>(ps.mOffsets[i + 1] - ps.mOffsets[i])]
                            .push_back(i);
                    for (auto& kv : by_n) {
                        const std::vector<std::size_t>& members = kv.second;
                        const std::size_t cnt = members.size();
                        std::vector<std::int64_t> flat(cnt * kv.first);
                        std::vector<std::int64_t> row_offsets(cnt + 1);
                        for (std::size_t r = 0; r <= cnt; ++r)
                            row_offsets[r] = static_cast<std::int64_t>(r * kv.first);
                        parallel_for(cnt, [&](std::size_t r) {
                            const std::size_t lo =
                                static_cast<std::size_t>(ps.mOffsets[members[r]]);
                            for (std::size_t j = 0; j < kv.first; ++j)
                                flat[r * kv.first + j] = ps.mData[lo + j] - 1 + point_offset;
                        });
                        mesh.AddPolygonBlock("polygon" + std::to_string(kv.first), std::move(flat),
                                             std::move(row_offsets));
                        add_group(members, nc, ps.mFirst);
                    }
                    continue;
                }

                // NFACE_n: dereference each signed face id into its node ring,
                // reversing where the sign says so. First resolve every face
                // reference (serially, so the first bad one is the one
                // reported), then measure the cells in parallel and write each
                // node-count group straight into the CSR the mesh stores.
                const std::size_t nrefs = static_cast<std::size_t>(ps.mOffsets[nc]);
                std::vector<const CgnsPolySection*> ref_src(nrefs);
                std::vector<std::size_t> ref_face(nrefs);
                for (auto j = static_cast<std::size_t>(ps.mOffsets[0]); j < nrefs; ++j) {
                    const std::int64_t sid = ps.mData[j];
                    const std::int64_t fid = sid < 0 ? -sid : sid;
                    // Locate the NGON section holding element id `fid`.
                    const CgnsPolySection* src = nullptr;
                    for (const auto& kv : poly) {
                        if (kv.second.mCode == kCgnsNgon && fid >= kv.second.mFirst &&
                            fid <= kv.second.mLast) {
                            src = &kv.second;
                            break;
                        }
                    }
                    if (!src)
                        throw ReadError(detail::format_compat(
                            "CGNS: section '{}' references face element {}, which no NGON_n "
                            "section defines",
                            sec.mName, fid));
                    ref_src[j] = src;
                    ref_face[j] = static_cast<std::size_t>(fid - src->mFirst);
                }
                const auto face_size = [&](std::size_t j) {
                    const CgnsPolySection& src = *ref_src[j];
                    return static_cast<std::size_t>(src.mOffsets[ref_face[j] + 1] -
                                                    src.mOffsets[ref_face[j]]);
                };
                std::vector<std::size_t> cell_nodes(nc), cell_distinct(nc);
                parallel_for(nc, [&](std::size_t i) {
                    static thread_local std::vector<std::int64_t> ids;
                    ids.clear();
                    for (auto j = static_cast<std::size_t>(ps.mOffsets[i]);
                         j < static_cast<std::size_t>(ps.mOffsets[i + 1]); ++j) {
                        const CgnsPolySection& src = *ref_src[j];
                        const auto flo = static_cast<std::size_t>(src.mOffsets[ref_face[j]]);
                        ids.insert(
                            ids.end(), src.mData.begin() + static_cast<std::ptrdiff_t>(flo),
                            src.mData.begin() + static_cast<std::ptrdiff_t>(flo + face_size(j)));
                    }
                    cell_nodes[i] = ids.size();
                    std::sort(ids.begin(), ids.end());
                    cell_distinct[i] =
                        static_cast<std::size_t>(std::unique(ids.begin(), ids.end()) - ids.begin());
                });
                // Grouped by DISTINCT node count (ascending) -> polyhedron<N>,
                // matching the OpenFOAM/EnSight/cgnslib readers.
                std::map<std::size_t, std::vector<std::size_t>> by_n;
                for (std::size_t i = 0; i < nc; ++i)
                    by_n[cell_distinct[i]].push_back(i);
                for (auto& kv : by_n) {
                    const std::vector<std::size_t>& members = kv.second;
                    const std::size_t cnt = members.size();
                    std::vector<std::int64_t> face_offsets(cnt + 1, 0), node_at(cnt + 1, 0);
                    for (std::size_t k = 0; k < cnt; ++k) {
                        const std::size_t i = members[k];
                        face_offsets[k + 1] =
                            face_offsets[k] + (ps.mOffsets[i + 1] - ps.mOffsets[i]);
                        node_at[k + 1] = node_at[k] + static_cast<std::int64_t>(cell_nodes[i]);
                    }
                    std::vector<std::int64_t> flat(static_cast<std::size_t>(node_at[cnt]));
                    std::vector<std::int64_t> row_offsets(
                        static_cast<std::size_t>(face_offsets[cnt]) + 1, 0);
                    parallel_for(cnt, [&](std::size_t k) {
                        const std::size_t i = members[k];
                        std::int64_t node = node_at[k];
                        std::int64_t row = face_offsets[k];
                        for (auto j = static_cast<std::size_t>(ps.mOffsets[i]);
                             j < static_cast<std::size_t>(ps.mOffsets[i + 1]); ++j) {
                            const CgnsPolySection& src = *ref_src[j];
                            const auto flo = static_cast<std::size_t>(src.mOffsets[ref_face[j]]);
                            const std::size_t n = face_size(j);
                            std::int64_t* out = flat.data() + node;
                            for (std::size_t q = 0; q < n; ++q)
                                out[q] = src.mData[flo + q] - 1 + point_offset;
                            if (ps.mData[j] < 0)
                                std::reverse(out, out + n);
                            node += static_cast<std::int64_t>(n);
                            row_offsets[static_cast<std::size_t>(++row)] = node;
                        }
                    });
                    mesh.AddPolyhedronBlock("polyhedron" + std::to_string(kv.first),
                                            std::move(flat), std::move(row_offsets),
                                            std::move(face_offsets));
                    add_group(members, nc, ps.mFirst);
                }
                continue;
            }
            h5::Hid s = h5::open_group(zone, sec.mName);
            NDArray sdata = h5::read_dataset(s, " data");
            if (sdata.Size() < 1)
                throw ReadError(detail::format_compat(
                    "CGNS: section '{}' has a malformed Elements_t descriptor", sec.mName));
            const int code = static_cast<int>(detail::read_int(sdata, 0));
            if (code == kCgnsMixed) {
                h5::Hid mixed_range = h5::open_group(s, "ElementRange");
                const NDArray ends = h5::read_dataset(mixed_range, " data");
                const std::int64_t last = detail::read_int(ends, 1);
                if (last < sec.mFirst)
                    continue;
                const auto nc = static_cast<std::size_t>(last - sec.mFirst + 1);
                for (CgnsMixedGroup& r_group :
                     cgns_read_mixed_section(s, sec.mName, nc, point_offset)) {
                    const std::size_t cells = r_group.mMembers.size();
                    NDArray block =
                        NDArray::Uninit(DType::Int64, {cells, r_group.mConn.size() / cells});
                    std::copy(r_group.mConn.begin(), r_group.mConn.end(), block.As<std::int64_t>());
                    mesh.AddCellBlock(r_group.mType, std::move(block));
                    add_group(r_group.mMembers, nc, sec.mFirst);
                }
                continue;
            }
            const auto& code_map = cgns_code_to_meshio();
            auto tit = code_map.find(code);
            if (tit == code_map.end()) {
                const auto& names = cgns_code_to_name();
                auto nit = names.find(code);
                if (nit != names.end())
                    throw ReadError(detail::format_compat(
                        "CGNS: element section '{}' has type {} ({}), whose node ordering is "
                        "not yet verified in meshio++.",
                        sec.mName, nit->second, code));
                throw ReadError(detail::format_compat(
                    "CGNS: element section '{}' has unknown ElementType code {}.", sec.mName,
                    code));
            }
            const std::string& meshio_type = tit->second;
            const CgnsTypeInfo& info = cgns_type_table().at(meshio_type);

            h5::Hid rng = h5::open_group(s, "ElementRange");
            NDArray range = h5::read_dataset(rng, " data");
            const std::int64_t first = detail::read_int(range, 0);
            const std::int64_t last = detail::read_int(range, 1);
            if (last < first)
                throw ReadError(detail::format_compat(
                    "CGNS: section '{}' has an empty/overlapping ElementRange [{}, {}]", sec.mName,
                    first, last));
            const std::size_t nc = static_cast<std::size_t>(last - first + 1);
            const std::size_t npc =
                static_cast<std::size_t>(cell_type_num_nodes(cell_type_from_name(meshio_type)));

            h5::Hid conn = h5::open_group(s, "ElementConnectivity");
            NDArray flat = h5::read_dataset(conn, " data");
            if (flat.Size() != nc * npc)
                throw ReadError(detail::format_compat(
                    "CGNS: section '{}' declares {} elements of {} ({} nodes) but "
                    "ElementConnectivity has {} entries",
                    sec.mName, nc, info.mCgnsName, nc * npc, flat.Size()));

            NDArray out = cgns_permute_conn(flat, nc, npc, -1, cgns_perm(meshio_type, true));
            if (point_offset != 0) {
                detail::dispatch_dtype(out.Dtype(), [&]<class T>() {
                    T* d = out.As<T>();
                    const T off = static_cast<T>(point_offset);
                    for (std::size_t i = 0; i < nc * npc; ++i)
                        d[i] = static_cast<T>(d[i] + off);
                });
            }
            index.mSections.push_back({first, last, static_cast<std::int64_t>(section_start)});
            mesh.AddCellBlock(meshio_type, std::move(out));
            zone_block_cells.push_back(nc);
        }

        // FlowSolution_t (see the writer): "Vertex" arrays become point_data,
        // "CellCenter" arrays become cell_data split back across this zone's
        // blocks in ElementRange order. GridLocation absent => "Vertex", the
        // SIDS default.
        CgnsZoneFields zone_fields_here;
        zone_fields_here.mPoints = n_zone_points;
        zone_fields_here.mBlocks = zone_block_cells;
        {
            // The zone's cells, which a CellCenter array has a row for each of.
            std::size_t zone_total_cells = 0;
            const std::vector<std::int64_t> cell_rows =
                regrouped.Rows(mesh, mesh.NumCellBlocks() - zone_block_cells.size(),
                               zone_block_cells, zone_total_cells);

            // With iterative data, exactly one FlowSolution_t is read -- the
            // one BaseIterativeData_t/ZoneIterativeData_t name for the
            // resolved step, not every FlowSolution_t child. Without it, every
            // FlowSolution_t child is read (today's behaviour), tracking which
            // one last wrote each array name so a collision is a warning
            // rather than a silent overwrite.
            std::vector<std::string> targets;
            if (!iter.mFlowSolutionPointers.empty()) {
                const std::size_t step =
                    rOptions.ResolveTimeStep(iter.mFlowSolutionPointers.size());
                const std::string& target = iter.mFlowSolutionPointers[step];
                const bool none = target == "Null";  // SIDS: no solution at this step
                if (!none && !h5::exists(zone, target))
                    throw ReadError(detail::format_compat(
                        "CGNS: ZoneIterativeData_t/FlowSolutionPointers names '{}' for step {}, "
                        "which zone '{}' has no child with",
                        target, step, zname));
                if (!none)
                    targets.push_back(target);
            } else {
                for (const std::string& child : h5::group_links(zone)) {
                    if (cgns_is_reserved_name(child))
                        continue;
                    h5::Hid sol = h5::open_group(zone, child);
                    if (h5::has_attr(sol, "label") &&
                        h5::read_attr_string(sol, "label") == "FlowSolution_t")
                        targets.push_back(child);
                }
            }

            std::unordered_map<std::string, std::string> point_array_origin, cell_array_origin;
            for (const std::string& child : targets) {
                h5::Hid sol = h5::open_group(zone, child);
                if (!(h5::has_attr(sol, "label") &&
                      h5::read_attr_string(sol, "label") == "FlowSolution_t"))
                    throw ReadError(detail::format_compat(
                        "CGNS: '{}' named by FlowSolutionPointers is not a FlowSolution_t node",
                        child));

                std::string location = "Vertex";
                if (h5::exists(sol, "GridLocation")) {
                    h5::Hid gl = h5::open_group(sol, "GridLocation");
                    if (h5::exists(gl, " data")) {
                        NDArray raw = h5::read_dataset(gl, " data");
                        std::string s(raw.Size(), '\0');
                        for (std::size_t i = 0; i < raw.Size(); ++i)
                            s[i] = static_cast<char>(detail::read_int(raw, i));
                        while (!s.empty() && (s.back() == '\0' || s.back() == ' '))
                            s.pop_back();
                        location = s;
                    }
                }

                if (location == "Vertex") {
                    for (auto& [name, arr] :
                         cgns_read_solution(sol, child, n_zone_points, &solution_units)) {
                        auto [it, inserted] = point_array_origin.emplace(name, child);
                        if (!inserted && it->second != child)
                            log::warn(
                                "CGNS: point array '{}' is written by both FlowSolution '{}' and "
                                "'{}'; the later one wins.",
                                name, it->second, child);
                        it->second = child;
                        zone_fields_here.AddPoint(name, std::move(arr));
                    }
                } else if (location == "CellCenter") {
                    for (auto& [name, arr] :
                         cgns_read_solution(sol, child, zone_total_cells, &solution_units)) {
                        auto [it, inserted] =
                            cell_array_origin.emplace(name + '\n' + location, child);
                        if (!inserted && it->second != child)
                            log::warn(
                                "CGNS: cell array '{}' is written by both FlowSolution '{}' and "
                                "'{}'; the later one wins.",
                                name, it->second, child);
                        it->second = child;
                        if (!cell_rows.empty()) {
                            std::vector<NDArray> blocks;
                            if (zone_fields_here.mCell.count(name))
                                blocks = std::move(zone_fields_here.mCell.at(name));
                            std::set<std::size_t> touched;
                            detail::cgns_scatter_cells(arr, cell_rows, zone_block_cells, blocks,
                                                       touched);
                            zone_fields_here.AddCell(name, std::move(blocks));
                            continue;
                        }
                        // Split the zone-wide array back across the blocks.
                        const std::size_t k = detail::cols(arr);
                        std::vector<NDArray> blocks;
                        blocks.reserve(zone_block_cells.size());
                        const detail::DoubleView arr_values(arr);
                        std::size_t row = 0;
                        for (std::size_t nb : zone_block_cells) {
                            NDArray b(DType::Float64, k > 1 ? std::vector<std::size_t>{nb, k}
                                                            : std::vector<std::size_t>{nb});
                            double* dst = b.As<double>();
                            for (std::size_t r = 0; r < nb; ++r)
                                for (std::size_t i = 0; i < k; ++i)
                                    dst[r * k + i] = arr_values[(row + r) * k + i];
                            row += nb;
                            blocks.push_back(std::move(b));
                        }
                        zone_fields_here.AddCell(name, std::move(blocks));
                    }
                } else if (!structured && (location == "FaceCenter" || location == "EdgeCenter")) {
                    // Values on the zone's face (edge) elements: those its PointList or
                    // PointRange names, else every element of that dimension in section
                    // order (roadmap 8.4).
                    const std::size_t blocks_before =
                        mesh.NumCellBlocks() - zone_block_cells.size();
                    int zone_dim = 0;
                    for (std::size_t b = blocks_before; b < mesh.NumCellBlocks(); ++b)
                        zone_dim = std::max(zone_dim, detail::cgns_block_dimension(
                                                          std::string(mesh.Cells(b).Type())));
                    std::vector<std::int64_t> ids, cells;
                    if (cgns_point_set(sol, index.LastNumber(false), ids)) {
                        for (const std::int64_t e : ids)
                            cells.push_back(cgns_zone_cell(index.mSections, e));
                    } else {
                        cells = cgns_cells_of_dim(mesh, blocks_before, zone_block_cells,
                                                  index.mSections,
                                                  location == "FaceCenter" ? zone_dim - 1 : 1);
                    }
                    // The faces of polyhedra are in the NGON_n pool, not cells of the mesh.
                    if (std::none_of(cells.begin(), cells.end(),
                                     [](std::int64_t c) { return c >= 0; })) {
                        log::warn(
                            "CGNS: FlowSolution '{}' has {} values on elements that are not cells "
                            "of the mesh, so it was not read.",
                            child, location);
                        continue;
                    }
                    std::set<std::size_t> touched;
                    for (auto& [name, arr] :
                         cgns_read_solution(sol, child, cells.size(), &solution_units)) {
                        auto [it, inserted] =
                            cell_array_origin.emplace(name + '\n' + location, child);
                        if (!inserted && it->second != child)
                            log::warn(
                                "CGNS: cell array '{}' is written by both FlowSolution '{}' and "
                                "'{}'; the later one wins.",
                                name, it->second, child);
                        it->second = child;
                        std::vector<NDArray> blocks;
                        if (zone_fields_here.mCell.count(name))
                            blocks = std::move(zone_fields_here.mCell.at(name));
                        detail::cgns_scatter_cells(arr, cells, zone_block_cells, blocks, touched);
                        zone_fields_here.AddCell(name, std::move(blocks));
                    }
                    for (const std::size_t b : touched)
                        facet_blocks.insert(blocks_before + b);
                } else {
                    log::warn(
                        "CGNS: FlowSolution '{}' has GridLocation '{}'; only Vertex, CellCenter "
                        "and (unstructured) FaceCenter and EdgeCenter are supported, so it was "
                        "not read.",
                        child, location);
                }
            }
        }
        if (!structured) {
            std::set<std::size_t> touched;
            cgns_read_subregion_data(zone, index, zone_block_cells, zone_fields_here,
                                     solution_units, touched);
            cgns_read_bc_data(zone, index, zone_block_cells, zone_fields_here, touched);
            const std::size_t blocks_before = mesh.NumCellBlocks() - zone_block_cells.size();
            for (const std::size_t b : touched)
                facet_blocks.insert(blocks_before + b);
        }
        zone_fields.push_back(std::move(zone_fields_here));

        {
            std::string holder;
            if (any_nface && (cgns_find_child_by_label(zone, "ZoneBC_t", holder) ||
                              cgns_find_child_by_label(zone, "ZoneSubRegion_t", holder)))
                index.mPoolFaces = cgns_pool_faces(poly, index.mSections);
            cgns_read_regions(zone, all_regions, index);
            cgns_read_bcs(zone, mesh, all_regions, index, families);
            // A zone in a family is a cell region over the zone's cells (roadmap 8.5).
            const std::string zone_family = cgns_node_family(zone, families);
            if (!zone_family.empty()) {
                std::int64_t total = 0;
                for (std::size_t b = 0; b < mesh.NumCellBlocks(); ++b)
                    total += static_cast<std::int64_t>(mesh.Cells(b).NumCells());
                std::vector<std::int64_t> ids;
                for (std::int64_t c = cells_before; c < total; ++c)
                    ids.push_back(c);
                NDArray entries = NDArray::Uninit(DType::Int64, {ids.size()});
                std::copy(ids.begin(), ids.end(), entries.As<std::int64_t>());
                all_regions.emplace_back(zone_family, RegionKind::Cell, std::move(entries));
            }
            cgns_read_interfaces(zone, mesh, all_regions, index);
            cgns_read_field_data(zone, mesh);
        }
        point_offset += static_cast<std::int64_t>(n_zone_points);
    }

    cgns_add_zone_fields(mesh, zone_fields);
    // The SIDS units of the solution arrays (roadmap 9.10.1), unless the file's
    // FieldData already carries the meshio:unit:<array> entry.
    for (const auto& [name, unit] : solution_units) {
        FieldUnit existing;
        if ((mesh.HasPointData(name) || mesh.HasCellData(name)) &&
            !get_field_unit(mesh, name, existing))
            set_field_unit(mesh, name, unit);
    }
    cgns_add_regions(mesh, all_regions);
    // Families no region is in, nor below, are the tree's empty nodes (meshio:tree); a
    // family above another empty one is implied by it.
    {
        auto holds = [](const std::string& rName, const std::string& rAncestor) {
            return rName == rAncestor || rName.starts_with(rAncestor + "/");
        };
        std::vector<std::string> empty;
        for (const std::string& path : families.mPaths) {
            bool used = false;
            for (std::size_t r = 0; r < mesh.NumRegions() && !used; ++r)
                used = holds(mesh.Region(r).mName, path);
            if (!used)
                empty.push_back(path);
        }
        std::vector<std::string> leaves;
        for (const std::string& path : empty) {
            bool implied = false;
            for (const std::string& other : empty)
                implied = implied || (other != path && holds(other, path));
            if (!implied)
                leaves.push_back(path);
        }
        detail::set_region_tree_nodes(mesh, leaves);
    }
    if (point_chunks.empty())
        throw ReadError(
            detail::format_compat("CGNS: base '{}' has no Unstructured zones", base_name));
    if (point_chunks.size() == 1) {
        mesh.AssignPoints(std::move(point_chunks.front()));
    } else {
        // Zones may differ in coordinate count; the widest wins and the others
        // pad with zeros (the cgnslib reader's rule too).
        mesh.AssignPoints(detail::stack_padded_rows(point_chunks, 2));
    }
    if (length_unit > 0.0)
        detail::set_mesh_length_unit(mesh, length_unit);
    if (const std::size_t missing = detail::attach_side_of(mesh, facet_blocks))
        log::warn(
            "CGNS: {} facet(s) carrying face data are not a facet of any cell; their "
            "meshio:side_of is (-1, -1).",
            missing);
    return mesh;
}

MeshMetadata cgns_read_metadata_impl(const std::string& rPath, const ReadOptions& rOptions) {
    h5::SilenceErrors silence;
    h5::Hid f = h5::open_file_read(rPath);

    if (!cgns_is_spec_layout(f))
        throw ReadError(
            detail::format_compat("CGNS: '{}' has no CGNSBase_t node (legacy layout)", rPath));

    const std::string base_name = cgns_select_base(f, rOptions, std::string(), false);
    h5::Hid base = h5::open_group(f, base_name);

    MeshMetadata meta;
    meta.mFormat = "cgns";

    bool any_zone = false;
    for (const std::string& zname : h5::group_links(base)) {
        if (cgns_is_reserved_name(zname))
            continue;
        h5::Hid zone = h5::open_group(base, zname);
        if (!(h5::has_attr(zone, "label") && h5::read_attr_string(zone, "label") == "Zone_t"))
            continue;
        if (!h5::exists(zone, " data"))
            continue;
        // Zone_t's own payload is [NVertex, NCell, NBoundVertex] -- the SIDS
        // dimension triple, cheap to read with no GridCoordinates/Elements_t
        // decode at all.
        NDArray dims = h5::read_dataset(zone, " data");
        if (dims.Size() < 2)
            continue;
        any_zone = true;
        meta.mNumPoints += static_cast<std::size_t>(detail::read_int(dims, 0));
        const std::size_t zone_cells = static_cast<std::size_t>(detail::read_int(dims, 1));

        // One CellBlockInfo per Elements_t section, from ElementRange alone
        // (never ElementConnectivity). NGON_n/NFACE_n report a single ragged
        // entry each -- the exact per-node-count polygon/polyhedron grouping
        // the full reader computes needs the face data this path never reads.
        std::size_t counted_cells = 0;
        for (const std::string& sname : h5::group_links(zone)) {
            if (cgns_is_reserved_name(sname))
                continue;
            h5::Hid s = h5::open_group(zone, sname);
            if (!(h5::has_attr(s, "label") && h5::read_attr_string(s, "label") == "Elements_t"))
                continue;
            if (!h5::exists(s, " data") || !h5::exists(s, "ElementRange"))
                continue;
            NDArray sdata = h5::read_dataset(s, " data");
            if (sdata.Size() < 1)
                continue;
            const int code = static_cast<int>(detail::read_int(sdata, 0));
            h5::Hid rng = h5::open_group(s, "ElementRange");
            NDArray range = h5::read_dataset(rng, " data");
            if (range.Size() < 2)
                continue;
            const std::int64_t first = detail::read_int(range, 0);
            const std::int64_t last = detail::read_int(range, 1);
            if (last < first)
                continue;
            const std::size_t nc = static_cast<std::size_t>(last - first + 1);

            CellBlockInfo block;
            block.mNumCells = nc;
            if (code == kCgnsNgon) {
                block.mType = "polygon";
                block.mRagged = true;
            } else if (code == kCgnsNface) {
                block.mType = "polyhedron";
                block.mRagged = true;
            } else {
                const auto& code_map = cgns_code_to_meshio();
                auto tit = code_map.find(code);
                block.mType = tit != code_map.end() ? tit->second : "unknown";
                if (tit != code_map.end())
                    block.mNodesPerCell = static_cast<std::size_t>(
                        cell_type_num_nodes(cell_type_from_name(tit->second)));
            }
            meta.mCellBlocks.push_back(std::move(block));
            counted_cells += nc;
        }
        // A face-based file's NGON_n is the shared face pool, not cells in
        // their own right when an NFACE_n references it -- exactly which ones
        // are shared needs the face data this path does not read, so the
        // block-derived total can legitimately exceed `zone_cells`; that is
        // not an error here, only a looser bound than the full reader's.
        (void)zone_cells;
        (void)counted_cells;
    }
    if (!any_zone)
        throw ReadError(
            detail::format_compat("CGNS: base '{}' has no Unstructured zones", base_name));

    std::string biter_name;
    if (cgns_find_child_by_label(base, "BaseIterativeData_t", biter_name)) {
        h5::Hid biter = h5::open_group(base, biter_name);
        if (h5::exists(biter, "TimeValues")) {
            h5::Hid tv = h5::open_group(biter, "TimeValues");
            if (h5::exists(tv, " data")) {
                NDArray raw = h5::read_dataset(tv, " data");
                meta.mTimeValues.reserve(raw.Size());
                const detail::DoubleView time_values(raw);
                for (std::size_t i = 0; i < raw.Size(); ++i)
                    meta.mTimeValues.push_back(time_values[i]);
            }
        }
    }

    return meta;
}

}  // namespace

bool cgns_has_cgnslib() {
#ifdef MESHIOPLUSPLUS_HAS_CGNSLIB
    return true;
#else
    return false;
#endif
}

namespace {

/// What @p rRead makes of the HDF5 file at @p rPath, or of an ADF file's HDF5 copy.
template <class Read>
auto cgns_read_container(const std::string& rPath, const Read& rRead) {
    detail::LibraryLock lock;
    if (!detail::cgns_is_adf(rPath))
        return rRead(rPath);
    const detail::CgnsHdf5Copy copy(rPath);
    return rRead(copy.Path());
}

}  // namespace

Mesh read_cgns(const std::string& rPath) {
    return read_cgns(rPath, ReadOptions{});
}

Mesh read_cgns(const std::string& rPath, const ReadOptions& rOptions) {
    return read_cgns_base(rPath, std::string(), rOptions);
}

Mesh read_cgns_base(const std::string& rPath, const std::string& rBase,
                    const ReadOptions& rOptions) {
    return cgns_read_container(
        rPath, [&](const std::string& rFile) { return cgns_read_impl(rFile, rOptions, rBase); });
}

MeshMetadata read_cgns_metadata(const std::string& rPath, const ReadOptions& rOptions) {
    return cgns_read_container(
        rPath, [&](const std::string& rFile) { return cgns_read_metadata_impl(rFile, rOptions); });
}

namespace {

/// The names of the `FlowSolution_t` children of a series file's zone, in link order.
std::vector<std::string> cgns_series_solution_names(hid_t zone) {
    std::vector<std::string> names;
    for (const std::string& child : h5::group_links(zone)) {
        if (cgns_is_reserved_name(child))
            continue;
        h5::Hid node = h5::open_group(zone, child);
        if (h5::has_attr(node, "label") && h5::read_attr_string(node, "label") == "FlowSolution_t")
            names.push_back(child);
    }
    return names;
}

}  // namespace

struct CgnsSeriesWriter::Impl {
    std::string mPath;
    int mGzip = 4;
    std::size_t mSteps = 0;
    std::size_t mPoints = 0;
    std::vector<std::size_t> mBlockCells;
    std::vector<double> mTimes;
    std::vector<std::string> mPointers;  ///< the FlowSolution_t of each step
    bool mClosed = false;
};

CgnsSeriesWriter::CgnsSeriesWriter(const std::string& rPath, int GzipLevel)
    : mpImpl(std::make_unique<Impl>()) {
    mpImpl->mPath = rPath;
    mpImpl->mGzip = GzipLevel;
}

CgnsSeriesWriter::~CgnsSeriesWriter() = default;
CgnsSeriesWriter::CgnsSeriesWriter(CgnsSeriesWriter&&) noexcept = default;
CgnsSeriesWriter& CgnsSeriesWriter::operator=(CgnsSeriesWriter&&) noexcept = default;

void CgnsSeriesWriter::Write(double Time, const Mesh& rMesh) {
    if (!mpImpl)
        throw WriteError("CGNS series: the writer was moved from");
    Impl& s = *mpImpl;
    if (s.mClosed)
        throw WriteError("CGNS series: the writer is finalized");
    if (rMesh.NumPointData() > 0 && rMesh.NumCellData() > 0)
        throw WriteError(
            "CGNS series: a step may carry point data or cell data, not both (a "
            "step is one FlowSolution_t)");
    if (rMesh.NumPointData() == 0 && rMesh.NumCellData() == 0)
        throw WriteError("CGNS series: a step needs point data or cell data");
    if (s.mSteps > 0) {
        bool same = rMesh.NumPoints() == s.mPoints && rMesh.NumCellBlocks() == s.mBlockCells.size();
        for (std::size_t b = 0; same && b < s.mBlockCells.size(); ++b)
            same = rMesh.Cells(b).NumCells() == s.mBlockCells[b];
        if (!same)
            throw WriteError("CGNS series: step " + std::to_string(s.mSteps) +
                             "'s points or cells differ from the first step's; a file holds one "
                             "mesh -- write one file per step with '{step}'");
    }
    detail::LibraryLock lock;
    h5::SilenceErrors silence;
    if (s.mSteps == 0) {
        write_cgns(s.mPath, rMesh, s.mGzip);
        s.mPoints = rMesh.NumPoints();
        for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b)
            s.mBlockCells.push_back(rMesh.Cells(b).NumCells());
        h5::Hid f = h5::open_file_read(s.mPath);
        h5::Hid base = h5::open_group(f, "Base");
        h5::Hid zone = h5::open_group(base, "Zone1");
        const auto names = cgns_series_solution_names(zone);
        if (names.empty())
            throw WriteError("CGNS series: the first step wrote no FlowSolution_t");
        s.mPointers.push_back(names.front());
    } else {
        // The step is written as a file of its own and its solution node copied in.
        const std::string scratch = s.mPath + ".step.tmp";
        write_cgns(scratch, rMesh, s.mGzip);
        std::string source_name;
        {
            h5::Hid f = h5::open_file_read(scratch);
            h5::Hid base = h5::open_group(f, "Base");
            h5::Hid zone = h5::open_group(base, "Zone1");
            const auto names = cgns_series_solution_names(zone);
            if (names.empty()) {
                (void)std::remove(scratch.c_str());
                throw WriteError("CGNS series: a step wrote no FlowSolution_t");
            }
            source_name = names.front();
        }
        {
            h5::Hid src = h5::open_file_read(scratch);
            h5::Hid dst = h5::open_file_rw(s.mPath);
            h5::Hid src_zone = h5::open_group(h5::open_group(src, "Base"), "Zone1");
            h5::Hid dst_zone = h5::open_group(h5::open_group(dst, "Base"), "Zone1");
            const std::string new_name = source_name + "_" + std::to_string(s.mSteps);
            if (H5Ocopy(src_zone, source_name.c_str(), dst_zone, new_name.c_str(), H5P_DEFAULT,
                        H5P_DEFAULT) < 0) {
                (void)std::remove(scratch.c_str());
                throw WriteError("CGNS series: could not copy step " + std::to_string(s.mSteps));
            }
            // The copy carries the source's node name; CGNS wants it to be its own.
            h5::Hid copy = h5::open_group(dst_zone, new_name);
            for (const char* attr : {"name", "label", "type", "flags"})
                H5Adelete(copy, attr);
            cgns_write_node_attrs(copy, new_name, "FlowSolution_t", "MT");
            s.mPointers.push_back(new_name);
        }
        (void)std::remove(scratch.c_str());
    }
    s.mTimes.push_back(Time);
    ++s.mSteps;
}

std::size_t CgnsSeriesWriter::NumSteps() const noexcept {
    return mpImpl ? mpImpl->mSteps : 0;
}

void CgnsSeriesWriter::Finalize() {
    if (!mpImpl || mpImpl->mClosed)
        return;
    Impl& s = *mpImpl;
    if (s.mSteps == 0)
        throw WriteError("CGNS series: no step was written");
    detail::LibraryLock lock;
    h5::SilenceErrors silence;
    h5::Hid f = h5::open_file_rw(s.mPath);
    h5::Hid base = h5::open_group(f, "Base");
    h5::Hid zone = h5::open_group(base, "Zone1");
    // BaseIterativeData_t: the step count and the time of each step.
    {
        h5::Hid biter = cgns_create_group(base, "TimeIterValues");
        cgns_write_node_attrs(biter, "TimeIterValues", "BaseIterativeData_t", "I4");
        NDArray count(DType::Int32, {1});
        *count.As<std::int32_t>() = static_cast<std::int32_t>(s.mSteps);
        h5::write_dataset(biter, " data", count);
        h5::Hid tv = cgns_create_group(biter, "TimeValues");
        cgns_write_node_attrs(tv, "TimeValues", "DataArray_t", "R8");
        NDArray times(DType::Float64, {s.mTimes.size()});
        std::copy(s.mTimes.begin(), s.mTimes.end(), times.As<double>());
        h5::write_dataset(tv, " data", times);
    }
    // ZoneIterativeData_t: the FlowSolution_t of each step, 32 characters each.
    {
        h5::Hid ziter = cgns_create_group(zone, "ZoneIterativeData");
        cgns_write_node_attrs(ziter, "ZoneIterativeData", "ZoneIterativeData_t", "MT");
        h5::Hid fp = cgns_create_group(ziter, "FlowSolutionPointers");
        cgns_write_node_attrs(fp, "FlowSolutionPointers", "DataArray_t", "C1");
        NDArray names(DType::Int8, {s.mPointers.size(), std::size_t{32}});
        std::int8_t* np = names.As<std::int8_t>();
        for (std::size_t i = 0; i < s.mPointers.size(); ++i)
            for (std::size_t c = 0; c < 32; ++c)
                np[i * 32 + c] =
                    static_cast<std::int8_t>(c < s.mPointers[i].size() ? s.mPointers[i][c] : ' ');
        h5::write_dataset(fp, " data", names);
    }
    s.mClosed = true;
}

}  // namespace meshioplusplus

#endif  // MESHIOPLUSPLUS_HAS_HDF5
