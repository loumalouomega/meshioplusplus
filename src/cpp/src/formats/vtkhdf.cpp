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
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <string>
#include <system_error>
#include <unordered_map>
#include <utility>
#include <vector>

// Project includes
#include "../detail/library_lock.hpp"
#include "meshioplusplus/formats/vtkhdf.hpp"
#include "meshioplusplus/formats/vtkhdf_time_series.hpp"
#include "meshioplusplus/detail/grid_lattice.hpp"
#include "meshioplusplus/detail/hdf5_util.hpp"
#include "meshioplusplus/detail/mesh_carve.hpp"
#include "meshioplusplus/detail/provenance.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/detail/vtk_cells.hpp"
#include "meshioplusplus/detail/vtk_xml.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/operations/sequence.hpp"
#include "meshioplusplus/parallel.hpp"
#include "meshioplusplus/region.hpp"
#include "meshioplusplus/types.hpp"
#include "meshioplusplus/vtk_common.hpp"
#include "../detail/amr_boxes.hpp"
#include "../detail/block_sink.hpp"
#include "../detail/hdf5_row_stream.hpp"
#include "../detail/lattice_cells.hpp"
#include "../detail/region_tree.hpp"
#include "../detail/structured_grid.hpp"
#include "../detail/typed_view.hpp"
#include "../detail/ndarray_utils.hpp"
#include "../detail/vtk_polyhedron.hpp"
#include "../detail/vtk_split.hpp"
#include "../detail/vtk_write_cell.hpp"
#include "library_preflight.hpp"

namespace meshioplusplus {

namespace {

using detail::cols;
using detail::read_double;
using h5::Hid;

constexpr int kVtkhdfKnownMinor = 10;
constexpr std::int64_t kVtkhdfPolyhedron = 42;
constexpr std::size_t kVtkhdfGzipMinBytes = 4096;
const char* const kVtkhdfRoot = "VTKHDF";
const char* const kVtkhdfProvenanceAttr = "meshioplusplus:provenance";
const char* const kVtkhdfCategories[4] = {"Vertices", "Lines", "Polygons", "Strips"};

using I64 = std::int64_t;
using I64Vec = std::vector<std::int64_t>;

// ---------------------------------------------------------------------------
// small helpers
// ---------------------------------------------------------------------------
std::string vtkhdf_group_name(hid_t loc) {
    const ssize_t len = H5Iget_name(loc, nullptr, 0);
    if (len <= 0)
        return "/";
    std::string name(static_cast<std::size_t>(len), '\0');
    H5Iget_name(loc, name.data(), static_cast<std::size_t>(len) + 1);
    return name;
}

I64Vec vtkhdf_ints(hid_t g, const std::string& rName) {
    if (!h5::exists(g, rName))
        throw ReadError("meshio++: vtkhdf: '" + vtkhdf_group_name(g) + "' has no '" + rName +
                        "' dataset");
    return detail::vtu_to_int64(h5::read_dataset(g, rName));
}

I64Vec vtkhdf_int_rows(hid_t g, const std::string& rName, std::size_t Row0, std::size_t Count) {
    return detail::vtu_to_int64(h5::read_dataset_rows(g, rName, Row0, Count));
}

I64 vtkhdf_sum(const I64Vec& rV, std::size_t Lo, std::size_t Hi) {
    I64 s = 0;
    for (std::size_t i = Lo; i < Hi && i < rV.size(); ++i)
        s += rV[i];
    return s;
}

std::size_t vtkhdf_to_size(I64 V, const char* pWhat) {
    if (V < 0)
        throw ReadError(std::string("meshio++: vtkhdf: negative ") + pWhat);
    return static_cast<std::size_t>(V);
}

/// Exclusive prefix sums: where each piece starts inside a concatenation.
I64Vec vtkhdf_starts(const I64Vec& rCounts) {
    I64Vec out(rCounts.size(), 0);
    I64 acc = 0;
    for (std::size_t i = 0; i < rCounts.size(); ++i) {
        out[i] = acc;
        acc += rCounts[i];
    }
    return out;
}

bool vtkhdf_is_dataset(hid_t loc, const std::string& rName) {
    Hid d = h5::open_dataset(loc, rName);
    return d.Valid();
}

/// Names of the datasets directly under group `rGroup` of `loc`, in sorted order.
std::vector<std::string> vtkhdf_dataset_names(hid_t loc, const std::string& rGroup) {
    std::vector<std::string> out;
    if (!h5::exists(loc, rGroup))
        return out;
    Hid g = h5::open_group(loc, rGroup);
    for (const auto& name : h5::group_links(g))
        if (vtkhdf_is_dataset(g, name))
            out.push_back(name);
    return out;
}

/// The oldest VTKHDF version covering the content: {major, minor}.
std::pair<int, int> vtkhdf_needed_version(VtkhdfType Type, bool HasPoly, bool ShareFaces = false) {
    if (HasPoly && ShareFaces)
        return {2, 9};  // the first with -(n + 1) ids for a shared face
    if (HasPoly)
        return {2, 5};
    if (Type == VtkhdfType::RectilinearGrid || Type == VtkhdfType::StructuredGrid)
        return {2, 7};
    if (Type == VtkhdfType::OverlappingAMR)
        return {2, 2};
    if (Type == VtkhdfType::PartitionedDataSetCollection || Type == VtkhdfType::MultiBlockDataSet)
        return {2, 1};
    if (Type == VtkhdfType::PolyData)
        return {2, 0};
    return {1, 0};
}

const char* vtkhdf_type_name(VtkhdfType Type) {
    switch (Type) {
        case VtkhdfType::UnstructuredGrid:
            return "UnstructuredGrid";
        case VtkhdfType::PolyData:
            return "PolyData";
        case VtkhdfType::PartitionedDataSetCollection:
            return "PartitionedDataSetCollection";
        case VtkhdfType::MultiBlockDataSet:
            return "MultiBlockDataSet";
        case VtkhdfType::ImageData:
            return "ImageData";
        case VtkhdfType::RectilinearGrid:
            return "RectilinearGrid";
        case VtkhdfType::StructuredGrid:
            return "StructuredGrid";
        case VtkhdfType::OverlappingAMR:
            return "OverlappingAMR";
    }
    return "UnstructuredGrid";
}

bool vtkhdf_is_leaf(const std::string& rType) {
    return rType == "UnstructuredGrid" || rType == "PolyData";
}

/// The types read as a lattice of points and its cells.
bool vtkhdf_is_lattice(const std::string& rType) {
    return rType == "ImageData" || rType == "StructuredGrid" || rType == "RectilinearGrid";
}

bool vtkhdf_is_composite(const std::string& rType) {
    return rType == "PartitionedDataSetCollection" || rType == "MultiBlockDataSet";
}

/// Concatenate arrays along axis 0. Equal dtypes copy; mixed dtypes widen to
/// Float64 (any float involved) or Int64, as numpy's promotion would.
NDArray vtkhdf_concat_rows(const std::vector<const NDArray*>& rParts, const std::string& rWhat) {
    if (rParts.empty())
        return NDArray();
    bool same = true;
    bool any_float = false;
    for (const NDArray* p : rParts) {
        same = same && p->Dtype() == rParts[0]->Dtype();
        any_float = any_float || p->Dtype() == DType::Float32 || p->Dtype() == DType::Float64;
    }
    std::vector<std::size_t> tail = rParts[0]->Shape();
    if (tail.empty())
        tail.push_back(1);
    std::size_t rows = 0;
    for (const NDArray* p : rParts) {
        std::vector<std::size_t> s = p->Shape();
        if (s.empty())
            s.push_back(1);
        if (!std::equal(s.begin() + 1, s.end(), tail.begin() + 1, tail.end()))
            throw ReadError("meshio++: vtkhdf: cannot merge '" + rWhat +
                            "': its shape differs between pieces");
        rows += s[0];
    }
    const DType dt = same ? rParts[0]->Dtype() : (any_float ? DType::Float64 : DType::Int64);
    tail[0] = rows;
    NDArray out = NDArray::Uninit(dt, tail);
    std::size_t at = 0;
    for (const NDArray* p : rParts) {
        if (p->Size() == 0)
            continue;
        if (same) {
            std::memcpy(out.Data() + at, p->Data(), p->Nbytes());
            at += p->Nbytes();
        } else {
            // One dtype switch per piece: each element converts as read_double /
            // read_int convert it, straight into `out`.
            detail::dispatch_dtype(p->Dtype(), [&]<class T>() {
                const T* src = p->As<T>();
                if (dt == DType::Float64) {
                    double* dst = reinterpret_cast<double*>(out.Data() + at);
                    for (std::size_t i = 0; i < p->Size(); ++i)
                        dst[i] = static_cast<double>(src[i]);
                } else {
                    I64* dst = reinterpret_cast<I64*>(out.Data() + at);
                    for (std::size_t i = 0; i < p->Size(); ++i)
                        dst[i] = detail::typed_view_int<T>(src[i]);
                }
            });
            at += p->Size() * dtype_size(dt);
        }
    }
    return out;
}

/// Per-piece `count+1` boundary runs -> global per-cell END offsets.
I64Vec vtkhdf_join_offsets(const I64Vec& rRaw, const I64Vec& rCounts, const I64Vec& rTotals) {
    if (rCounts.empty())
        return {};
    I64 expected = 0;
    for (I64 c : rCounts)
        expected += c + 1;
    if (static_cast<I64>(rRaw.size()) != expected)
        throw ReadError("meshio++: vtkhdf: an Offsets dataset holds " +
                        std::to_string(rRaw.size()) + " entries; the piece counts require " +
                        std::to_string(expected));
    I64Vec out;
    out.reserve(static_cast<std::size_t>(expected) - rCounts.size());
    std::size_t at = 0;
    I64 base = 0;
    for (std::size_t j = 0; j < rCounts.size(); ++j) {
        ++at;  // drop this piece's leading boundary
        for (I64 i = 0; i < rCounts[j]; ++i)
            out.push_back(rRaw[at++] + base);
        base += rTotals[j];
    }
    return out;
}

// ---------------------------------------------------------------------------
// Steps
// ---------------------------------------------------------------------------
class VtkhdfSteps {
public:
    explicit VtkhdfSteps(hid_t G) {
        if (!h5::exists(G, "Steps"))
            return;
        mGroup = h5::open_group(G, "Steps");
        mTransient = true;
        if (!h5::has_attr(mGroup, "NSteps"))
            throw ReadError("meshio++: vtkhdf: '" + vtkhdf_group_name(G) + "/Steps' has no NSteps");
        const I64 n = h5::read_attr_int(mGroup, "NSteps");
        if (n < 1)
            throw ReadError("meshio++: vtkhdf: NSteps is zero; the file has no data");
        mCount = static_cast<std::size_t>(n);
        if (h5::exists(mGroup, "Values")) {
            const NDArray v = h5::read_dataset(mGroup, "Values");
            if (v.Size() != mCount)
                throw ReadError("meshio++: vtkhdf: Steps/Values has " + std::to_string(v.Size()) +
                                " entries but NSteps is " + std::to_string(mCount));
            for (std::size_t i = 0; i < mCount; ++i)
                mValues.push_back(read_double(v, i));
        }
    }

    /// The offset tables of one level of a transient `OverlappingAMR`, which sit in
    /// `Steps/Level<Lv>`.
    VtkhdfSteps Level(std::size_t Lv) const {
        VtkhdfSteps out;
        out.mTransient = mTransient;
        out.mCount = mCount;
        if (mTransient) {
            const std::string name = "Level" + std::to_string(Lv);
            if (!h5::exists(mGroup, name))
                throw ReadError("meshio++: vtkhdf: Steps has no " + name + " group");
            out.mGroup = h5::open_group(mGroup, name);
        }
        return out;
    }

    bool Transient() const { return mTransient; }
    /// Steps a caller may pick from: a static file has exactly one.
    std::size_t Count() const { return mTransient ? mCount : 1; }
    std::optional<double> Time(std::size_t K) const {
        if (K < mValues.size())
            return mValues[K];
        return std::nullopt;
    }
    const std::vector<double>& Values() const { return mValues; }

    /// `Steps/<name>[k]` (or `[k, col]`); nullopt if absent or too short.
    std::optional<I64> Scalar(const std::string& rName, std::size_t K, std::size_t Col = 0) const {
        if (!mTransient || !h5::exists(mGroup, rName))
            return std::nullopt;
        const auto shape = h5::dataset_shape(mGroup, rName);
        if (K >= shape[0])
            return std::nullopt;
        const I64Vec row = vtkhdf_int_rows(mGroup, rName, K, 1);
        if (row.empty())
            return std::nullopt;
        return row[std::min(Col, row.size() - 1)];
    }

    /// Start row of array `rName` for step `K`; nullopt marks a static array.
    std::optional<I64> DataStart(const std::string& rKind, const std::string& rName,
                                 std::size_t K) const {
        if (!mTransient)
            return std::nullopt;
        // The specification spells the table one "RowDataOffets" in places, and
        // vtkHDFReader asks for a singular one in an OverlappingAMR.
        for (const char* p_table : {"DataOffsets", "DataOffset", "DataOffets"}) {
            const std::string path = rKind + p_table + "/" + rName;
            if (!h5::exists(mGroup, rKind + p_table) || !h5::exists(mGroup, path))
                continue;
            const auto shape = h5::dataset_shape(mGroup, path);
            if (K >= shape[0])
                return std::nullopt;
            return vtkhdf_int_rows(mGroup, path, K, 1)[0];
        }
        return std::nullopt;
    }

    /// `(ncomp, ntuples)` of a field-data array at step `K`, if recorded.
    std::optional<std::pair<I64, I64>> FieldSize(const std::string& rName, std::size_t K) const {
        if (!mTransient)
            return std::nullopt;
        const std::string path = "FieldDataSizes/" + rName;
        if (!h5::exists(mGroup, "FieldDataSizes") || !h5::exists(mGroup, path))
            return std::nullopt;
        const auto shape = h5::dataset_shape(mGroup, path);
        if (K >= shape[0])
            return std::nullopt;
        const I64Vec row = vtkhdf_int_rows(mGroup, path, K, 1);
        if (row.size() < 2)
            return std::nullopt;
        return std::make_pair(row[0], row[1]);
    }

    /// `(first piece, piece count)` of step `K` among `Total` pieces.
    std::pair<std::size_t, std::size_t> Parts(std::size_t K, std::size_t Total) const {
        if (!mTransient)
            return {0, Total};
        std::optional<I64> nparts = Scalar("NumberOfParts", K);
        std::size_t np = 0;
        if (nparts)
            np = vtkhdf_to_size(*nparts, "NumberOfParts");
        else
            np = (Total >= mCount && Total % mCount == 0) ? Total / mCount : Total;
        std::optional<I64> part0 = Scalar("PartOffsets", K);
        std::size_t p0 = 0;
        if (part0)
            p0 = vtkhdf_to_size(*part0, "PartOffsets");
        else
            p0 = (Total >= mCount * np) ? K * np : 0;
        if (p0 + np > Total)
            throw ReadError("meshio++: vtkhdf: step " + std::to_string(K) + " names pieces [" +
                            std::to_string(p0) + ", " + std::to_string(p0 + np) +
                            ") but the file holds " + std::to_string(Total));
        return {p0, np};
    }

private:
    VtkhdfSteps() = default;

    Hid mGroup;
    bool mTransient = false;
    std::size_t mCount = 1;
    std::vector<double> mValues;
};

// ---------------------------------------------------------------------------
// One UnstructuredGrid / PolyData group, one step, a window of its pieces
// ---------------------------------------------------------------------------
struct VtkhdfLeaf {
    NDArray mPoints;
    I64Vec mConn;   ///< window-global point ids
    I64Vec mEnds;   ///< one END offset per cell into mConn
    I64Vec mTypes;  ///< VTK type id per cell
    bool mHasPoly = false;
    I64Vec mFaceConn, mFaceEnd, mToFaces, mPolyEnd;
    I64Vec mPieceOfCell;  ///< window piece index of each cell
    std::size_t mNumPieces = 0;
    std::map<std::string, NDArray> mPointData;
    std::map<std::string, NDArray> mCellRaw;
    std::map<std::string, NDArray> mFieldData;
    std::optional<double> mTime;
};

struct VtkhdfTopology {
    I64Vec mConn, mEnds, mCounts;
    I64 mC0 = 0;
};

VtkhdfTopology vtkhdf_gather_topology(hid_t Grp, const VtkhdfSteps& rSteps, std::size_t K,
                                      std::size_t Col, std::size_t Part0, std::size_t First,
                                      std::size_t Cnt, const I64Vec& rPtStarts) {
    const I64Vec ncells_all = vtkhdf_ints(Grp, "NumberOfCells");
    const I64Vec nconn_all = vtkhdf_ints(Grp, "NumberOfConnectivityIds");
    const std::size_t lo = Part0 + First, hi = Part0 + First + Cnt;
    if (hi > ncells_all.size() || hi > nconn_all.size())
        throw ReadError("meshio++: vtkhdf: '" + vtkhdf_group_name(Grp) +
                        "' has fewer pieces than the points describe");
    const I64 c_step =
        rSteps.Scalar("CellOffsets", K, Col).value_or(vtkhdf_sum(ncells_all, 0, Part0));
    const I64 n_step =
        rSteps.Scalar("ConnectivityIdOffsets", K, Col).value_or(vtkhdf_sum(nconn_all, 0, Part0));
    VtkhdfTopology t;
    t.mCounts.assign(ncells_all.begin() + static_cast<std::ptrdiff_t>(lo),
                     ncells_all.begin() + static_cast<std::ptrdiff_t>(hi));
    const I64Vec nconn(nconn_all.begin() + static_cast<std::ptrdiff_t>(lo),
                       nconn_all.begin() + static_cast<std::ptrdiff_t>(hi));
    t.mC0 = c_step + vtkhdf_sum(ncells_all, Part0, lo);
    const I64 n0 = n_step + vtkhdf_sum(nconn_all, Part0, lo);
    for (I64 v : t.mCounts)
        if (v < 0)
            throw ReadError("meshio++: vtkhdf: negative cell count");
    for (I64 v : nconn)
        if (v < 0)
            throw ReadError("meshio++: vtkhdf: negative connectivity count");
    const I64 c_total = vtkhdf_sum(t.mCounts, 0, t.mCounts.size());
    const I64 n_total = vtkhdf_sum(nconn, 0, nconn.size());
    if (t.mC0 < 0 || n0 < 0)
        throw ReadError("meshio++: vtkhdf: negative offset in the Steps tables");
    if (c_total < 0 || n_total < 0)
        throw ReadError("meshio++: vtkhdf: negative topology total");
    t.mConn = vtkhdf_int_rows(Grp, "Connectivity", static_cast<std::size_t>(n0),
                              static_cast<std::size_t>(n_total));
    const I64Vec offs = vtkhdf_int_rows(Grp, "Offsets", static_cast<std::size_t>(t.mC0) + lo,
                                        static_cast<std::size_t>(c_total) + Cnt);
    // piece-local -> window-global point ids
    std::size_t at = 0;
    for (std::size_t j = 0; j < nconn.size(); ++j)
        for (I64 i = 0; i < nconn[j]; ++i)
            t.mConn[at++] += rPtStarts[j];
    t.mEnds = vtkhdf_join_offsets(offs, t.mCounts, nconn);
    if (t.mEnds.size() != static_cast<std::size_t>(c_total))
        throw ReadError("meshio++: vtkhdf: topology offsets disagree with cell count");
    I64 prev = 0;
    for (I64 e : t.mEnds) {
        if (e < prev || e > static_cast<I64>(t.mConn.size()))
            throw ReadError("meshio++: vtkhdf: Connectivity/Offsets disagree (" +
                            std::to_string(e) + " vs " + std::to_string(t.mConn.size()) + " ids)");
        prev = e;
    }
    return t;
}

void vtkhdf_gather_faces(hid_t G, std::size_t Part0, std::size_t First, std::size_t Cnt,
                         const I64Vec& rPtStarts, const VtkhdfTopology& rTopo, VtkhdfLeaf& rLeaf) {
    if (!h5::exists(G, "FaceConnectivity"))
        return;
    const I64Vec nfaces_all = vtkhdf_ints(G, "NumberOfFaces");
    const I64Vec nfconn_all = vtkhdf_ints(G, "NumberOfFaceConnectivityIds");
    const I64Vec npf_all = vtkhdf_ints(G, "NumberOfPolyhedronToFaceIds");
    const std::size_t lo = Part0 + First, hi = Part0 + First + Cnt;
    // Derived from the counts, not from Steps/FaceConnectivityOffsets and friends:
    // VTK's writer leaves the last piece out of those tables for partitioned steps.
    const I64 f0 = vtkhdf_sum(nfaces_all, 0, lo);
    const I64 fc0 = vtkhdf_sum(nfconn_all, 0, lo);
    const I64 pf0 = vtkhdf_sum(npf_all, 0, lo);
    const I64Vec nfaces(nfaces_all.begin() + static_cast<std::ptrdiff_t>(lo),
                        nfaces_all.begin() + static_cast<std::ptrdiff_t>(hi));
    const I64Vec nfconn(nfconn_all.begin() + static_cast<std::ptrdiff_t>(lo),
                        nfconn_all.begin() + static_cast<std::ptrdiff_t>(hi));
    const I64Vec npf(npf_all.begin() + static_cast<std::ptrdiff_t>(lo),
                     npf_all.begin() + static_cast<std::ptrdiff_t>(hi));
    rLeaf.mHasPoly = true;

    rLeaf.mFaceConn = vtkhdf_int_rows(G, "FaceConnectivity", static_cast<std::size_t>(fc0),
                                      static_cast<std::size_t>(vtkhdf_sum(nfconn, 0, Cnt)));
    std::size_t at = 0;
    for (std::size_t j = 0; j < nfconn.size(); ++j)
        for (I64 i = 0; i < nfconn[j]; ++i)
            rLeaf.mFaceConn[at++] += rPtStarts[j];

    const I64Vec foffs =
        vtkhdf_int_rows(G, "FaceOffsets", static_cast<std::size_t>(f0) + lo,
                        static_cast<std::size_t>(vtkhdf_sum(nfaces, 0, Cnt)) + Cnt);
    rLeaf.mFaceEnd = vtkhdf_join_offsets(foffs, nfaces, nfconn);

    rLeaf.mToFaces = vtkhdf_int_rows(G, "PolyhedronToFaces", static_cast<std::size_t>(pf0),
                                     static_cast<std::size_t>(vtkhdf_sum(npf, 0, Cnt)));
    const I64Vec fstarts = vtkhdf_starts(nfaces);
    at = 0;
    for (std::size_t j = 0; j < npf.size(); ++j) {
        const auto count = static_cast<std::size_t>(npf[j]);
        detail::vtk_shift_polyhedron_face_ids(rLeaf.mToFaces.data() + at, count, nfaces[j],
                                              fstarts[j], lo + j, "meshio++: vtkhdf");
        at += count;
    }

    const I64 c_total = vtkhdf_sum(rTopo.mCounts, 0, rTopo.mCounts.size());
    const I64Vec poffs =
        vtkhdf_int_rows(G, "PolyhedronOffsets", static_cast<std::size_t>(rTopo.mC0) + lo,
                        static_cast<std::size_t>(c_total) + Cnt);
    rLeaf.mPolyEnd = vtkhdf_join_offsets(poffs, rTopo.mCounts, npf);
}

NDArray vtkhdf_read_span(hid_t G, const std::string& rKind, const std::string& rName,
                         const VtkhdfSteps& rSteps, std::size_t K, I64 InStep, std::size_t Count) {
    const std::string path = rKind + "Data/" + rName;
    const I64 start = rSteps.DataStart(rKind, rName, K).value_or(0) + InStep;
    if (start < 0)
        throw ReadError("meshio++: vtkhdf: negative start row for " + path);
    const auto shape = h5::dataset_shape(G, path);
    if (static_cast<std::size_t>(start) + Count > shape[0])
        throw ReadError("meshio++: vtkhdf: " + path + " has " + std::to_string(shape[0]) +
                        " rows; step " + std::to_string(K) + " needs rows [" +
                        std::to_string(start) + ", " +
                        std::to_string(static_cast<std::size_t>(start) + Count) + ")");
    return h5::read_dataset_rows(G, path, static_cast<std::size_t>(start), Count);
}

void vtkhdf_read_field_data(hid_t G, const VtkhdfSteps& rSteps, std::size_t K,
                            const ReadOptions& rOpts, VtkhdfLeaf& rLeaf) {
    if (rOpts.mPointsOnly || !h5::exists(G, "FieldData"))
        return;
    for (const auto& name : vtkhdf_dataset_names(G, "FieldData")) {
        if (!rOpts.WantsArray(name))
            continue;
        const std::string path = "FieldData/" + name;
        const auto start = rSteps.DataStart("Field", name, K);
        const auto size = rSteps.FieldSize(name, K);
        if (start && size) {
            const I64 ncomp = size->first, ntuples = size->second;
            NDArray arr = h5::read_dataset_rows(G, path, static_cast<std::size_t>(*start),
                                                static_cast<std::size_t>(ntuples));
            if (ncomp > 1 && arr.Shape().size() == 1)
                arr.Reshape({static_cast<std::size_t>(ntuples), static_cast<std::size_t>(ncomp)});
            rLeaf.mFieldData.emplace(name, std::move(arr));
        } else {
            rLeaf.mFieldData.emplace(name, h5::read_dataset(G, path));
        }
    }
}

/// A `Table` (version 2.8): the columns of `RowData` as field data of a mesh with no
/// points and no cells, `NumberOfRows` rows of the asked step each
/// (`Steps/RowDataOffsets/<column>` names its first row; a column without one is
/// static). A column that is not numeric is skipped with a warning. Twin of `_read_table`.
Mesh vtkhdf_read_table(hid_t G, const ReadOptions& rOpts) {
    const VtkhdfSteps steps(G);
    const std::size_t k = rOpts.ResolveTimeStep(steps.Count());
    const I64Vec rows = vtkhdf_ints(G, "NumberOfRows");
    if (rows.empty())
        throw ReadError("meshio++: vtkhdf: NumberOfRows is empty");
    const std::size_t count = vtkhdf_to_size(rows[std::min(k, rows.size() - 1)], "NumberOfRows");
    Mesh mesh;
    mesh.AssignPoints(NDArray(DType::Float64, {0, 3}));
    if (rOpts.WantsAnyData())
        for (const auto& name : vtkhdf_dataset_names(G, "RowData")) {
            if (!rOpts.WantsArray(name))
                continue;
            const Hid d = h5::open_dataset(G, ("RowData/" + name).c_str());
            const Hid type(H5Dget_type(d), H5Tclose);
            const H5T_class_t cls = H5Tget_class(type);
            if (cls != H5T_INTEGER && cls != H5T_FLOAT) {
                log::warn("meshio++: vtkhdf: skipping column '{}': it is not numeric", name);
                continue;
            }
            mesh.AddFieldData(name, vtkhdf_read_span(G, "Row", name, steps, k, 0, count));
        }
    if (const auto t = steps.Time(k)) {
        NDArray time(DType::Float64, {1});
        time.As<double>()[0] = *t;
        mesh.AddFieldData(kSequenceTimeKey, std::move(time));
    }
    return mesh;
}

/// Read step `K` of group `G`; `Only` < 0 keeps every piece of the step.
VtkhdfLeaf vtkhdf_read_leaf(hid_t G, const std::string& rKind, const VtkhdfSteps& rSteps,
                            std::size_t K, std::int64_t Only, const ReadOptions& rOpts) {
    const I64Vec npts_all = vtkhdf_ints(G, "NumberOfPoints");
    const auto [part0, nparts] = rSteps.Parts(K, npts_all.size());
    std::size_t first = 0, cnt = nparts;
    if (Only >= 0) {
        if (static_cast<std::size_t>(Only) >= nparts)
            throw ReadError("meshio++: vtkhdf: piece " + std::to_string(Only) +
                            " is out of range (" + std::to_string(nparts) + ")");
        first = static_cast<std::size_t>(Only);
        cnt = 1;
    }
    const std::size_t lo = part0 + first, hi = part0 + first + cnt;
    const I64Vec npts(npts_all.begin() + static_cast<std::ptrdiff_t>(lo),
                      npts_all.begin() + static_cast<std::ptrdiff_t>(hi));
    const I64 p_step = rSteps.Scalar("PointOffsets", K).value_or(vtkhdf_sum(npts_all, 0, part0));
    const I64 in_step_pts = vtkhdf_sum(npts_all, part0, lo);
    const I64 n_pts = vtkhdf_sum(npts, 0, npts.size());
    if (p_step < 0)
        throw ReadError("meshio++: vtkhdf: negative PointOffsets");

    VtkhdfLeaf leaf;
    leaf.mNumPieces = cnt;
    leaf.mPoints =
        h5::read_dataset_rows(G, "Points", static_cast<std::size_t>(p_step + in_step_pts),
                              static_cast<std::size_t>(n_pts));
    if (leaf.mPoints.Shape().size() != 2)
        throw ReadError("meshio++: vtkhdf: Points must be a two-dimensional dataset");
    const I64Vec pt_starts = vtkhdf_starts(npts);

    I64 c_in_step = 0;
    if (rKind == "UnstructuredGrid") {
        VtkhdfTopology t = vtkhdf_gather_topology(G, rSteps, K, 0, part0, first, cnt, pt_starts);
        leaf.mConn = std::move(t.mConn);
        leaf.mEnds = std::move(t.mEnds);
        leaf.mTypes =
            vtkhdf_int_rows(G, "Types", static_cast<std::size_t>(t.mC0),
                            static_cast<std::size_t>(vtkhdf_sum(t.mCounts, 0, t.mCounts.size())));
        vtkhdf_gather_faces(G, part0, first, cnt, pt_starts, t, leaf);
        for (std::size_t j = 0; j < t.mCounts.size(); ++j)
            leaf.mPieceOfCell.insert(leaf.mPieceOfCell.end(),
                                     static_cast<std::size_t>(t.mCounts[j]), static_cast<I64>(j));
        c_in_step = vtkhdf_sum(vtkhdf_ints(G, "NumberOfCells"), part0, lo);
    } else {
        // Topology is stored per category (Vertices, Lines, Polygons, Strips), but
        // VTK's cell order -- and so the order of CellData -- is piece-major:
        // piece 0's cells in category order, then piece 1's (measured with
        // vtkHDFWriter). Gather each category, then interleave.
        struct Row {
            I64 mPiece, mCat, mStart, mSize;
        };
        std::vector<Row> rows;
        I64Vec conn_all;
        I64Vec piece_cells(npts_all.size(), 0);
        for (std::size_t col = 0; col < 4; ++col) {
            if (!h5::exists(G, kVtkhdfCategories[col]))
                continue;
            Hid sub = h5::open_group(G, kVtkhdfCategories[col]);
            const I64Vec nc_all = vtkhdf_ints(sub, "NumberOfCells");
            for (std::size_t i = 0; i < nc_all.size() && i < piece_cells.size(); ++i)
                piece_cells[i] += nc_all[i];
            VtkhdfTopology t =
                vtkhdf_gather_topology(sub, rSteps, K, col, part0, first, cnt, pt_starts);
            const I64 base = static_cast<I64>(conn_all.size());
            conn_all.insert(conn_all.end(), t.mConn.begin(), t.mConn.end());
            std::size_t cell = 0;
            for (std::size_t j = 0; j < t.mCounts.size(); ++j) {
                for (I64 i = 0; i < t.mCounts[j]; ++i, ++cell) {
                    const I64 end = t.mEnds[cell];
                    const I64 begin = cell == 0 ? 0 : t.mEnds[cell - 1];
                    rows.push_back(
                        {static_cast<I64>(j), static_cast<I64>(col), base + begin, end - begin});
                }
            }
        }
        std::stable_sort(rows.begin(), rows.end(), [](const Row& a, const Row& b) {
            return a.mPiece != b.mPiece ? a.mPiece < b.mPiece : a.mCat < b.mCat;
        });
        I64 acc = 0;
        for (const Row& r : rows) {
            for (I64 i = 0; i < r.mSize; ++i)
                leaf.mConn.push_back(conn_all[static_cast<std::size_t>(r.mStart + i)]);
            acc += r.mSize;
            leaf.mEnds.push_back(acc);
            leaf.mTypes.push_back(detail::vtk_poly_cell_type(static_cast<std::size_t>(r.mCat),
                                                             static_cast<std::size_t>(r.mSize)));
            leaf.mPieceOfCell.push_back(r.mPiece);
        }
        c_in_step = vtkhdf_sum(piece_cells, part0, lo);
    }

    const std::size_t n_cells = leaf.mTypes.size();
    if (!rOpts.mPointsOnly) {
        for (const auto& name : vtkhdf_dataset_names(G, "CellData"))
            if (rOpts.WantsArray(name))
                leaf.mCellRaw.emplace(
                    name, vtkhdf_read_span(G, "Cell", name, rSteps, K, c_in_step, n_cells));
        for (const auto& name : vtkhdf_dataset_names(G, "PointData"))
            if (rOpts.WantsArray(name))
                leaf.mPointData.emplace(name,
                                        vtkhdf_read_span(G, "Point", name, rSteps, K, in_step_pts,
                                                         static_cast<std::size_t>(n_pts)));
    }
    vtkhdf_read_field_data(G, rSteps, K, rOpts, leaf);
    if (rSteps.Transient())
        leaf.mTime = rSteps.Time(K);
    return leaf;
}

// ---------------------------------------------------------------------------
// cells
// ---------------------------------------------------------------------------
void vtkhdf_append_cell_data(Mesh& rMesh, const VtkhdfLeaf& rLeaf, std::size_t R0, std::size_t R1) {
    for (const auto& kv : rLeaf.mCellRaw)
        rMesh.AppendCellData(kv.first, detail::slice_rows(kv.second, R0, R1));
}

void vtkhdf_append_cell_data_rows(Mesh& rMesh, const VtkhdfLeaf& rLeaf,
                                  const std::vector<std::size_t>& rRows) {
    for (const auto& kv : rLeaf.mCellRaw)
        rMesh.AppendCellData(kv.first, detail::vtk_gather_rows(kv.second, rRows));
}

/// Decode polyhedra `[Lo, Hi)` into `polyhedron<N>` blocks (N = unique node count),
/// bucketed in first-seen order -- the convention the VTU, OpenFOAM, MED and CGNS
/// readers all use -- so the run may be reordered; `rPerm` records where each lands.
std::size_t vtkhdf_polyhedron_run(Mesh& rMesh, const VtkhdfLeaf& rLeaf, std::size_t Lo,
                                  std::size_t Hi, I64Vec& rPerm, std::size_t At) {
    if (!rLeaf.mHasPoly)
        throw ReadError(
            "meshio++: vtkhdf: a cell has VTK type 42 (polyhedron) but the file carries no "
            "FaceConnectivity/FaceOffsets/PolyhedronToFaces/PolyhedronOffsets datasets");
    // Cell c's faces are mToFaces[ps[c] .. pe[c]); every index is checked here,
    // so the group builders below read mFaceConn without re-validating.
    std::vector<I64> ps_of, pe_of;
    std::vector<std::size_t> counts;
    I64Vec uniq;
    for (std::size_t c = Lo; c < Hi; ++c) {
        if (c >= rLeaf.mPolyEnd.size())
            throw ReadError("meshio++: vtkhdf: PolyhedronOffsets is shorter than the cell count");
        const I64 ps = c > 0 ? rLeaf.mPolyEnd[c - 1] : 0;
        const I64 pe = rLeaf.mPolyEnd[c];
        if (ps < 0 || pe < ps || static_cast<std::size_t>(pe) > rLeaf.mToFaces.size())
            throw ReadError("meshio++: vtkhdf: PolyhedronOffsets entry out of range");
        uniq.clear();
        const auto nfaces_total = static_cast<I64>(rLeaf.mFaceEnd.size());
        for (I64 i = ps; i < pe; ++i) {
            const auto [f, rev] = detail::vtk_decode_signed_face_id(
                rLeaf.mToFaces[static_cast<std::size_t>(i)], nfaces_total, c, "meshio++: vtkhdf");
            (void)rev;
            const I64 fs = f > 0 ? rLeaf.mFaceEnd[f - 1] : 0;
            const I64 fe = rLeaf.mFaceEnd[f];
            if (fs < 0 || fe < fs || static_cast<std::size_t>(fe) > rLeaf.mFaceConn.size())
                throw ReadError("meshio++: vtkhdf: FaceOffsets entry out of range");
            uniq.insert(uniq.end(), rLeaf.mFaceConn.begin() + fs, rLeaf.mFaceConn.begin() + fe);
        }
        std::sort(uniq.begin(), uniq.end());
        counts.push_back(
            static_cast<std::size_t>(std::unique(uniq.begin(), uniq.end()) - uniq.begin()));
        ps_of.push_back(ps);
        pe_of.push_back(pe);
    }
    std::vector<std::size_t> order;
    std::map<std::size_t, std::vector<std::size_t>> groups;
    for (std::size_t i = 0; i < counts.size(); ++i) {
        if (groups.find(counts[i]) == groups.end())
            order.push_back(counts[i]);
        groups[counts[i]].push_back(i);
    }
    for (std::size_t n : order) {
        const auto& idx = groups[n];
        I64Vec flat, face_rows{0}, cell_faces{0};
        std::vector<std::size_t> rows;
        rows.reserve(idx.size());
        const auto nfaces_total = static_cast<I64>(rLeaf.mFaceEnd.size());
        for (std::size_t i : idx) {
            for (I64 k = ps_of[i]; k < pe_of[i]; ++k) {
                const auto [f, rev] =
                    detail::vtk_decode_signed_face_id(rLeaf.mToFaces[static_cast<std::size_t>(k)],
                                                      nfaces_total, Lo + i, "meshio++: vtkhdf");
                const I64 fs = f > 0 ? rLeaf.mFaceEnd[f - 1] : 0;
                const I64 fe = rLeaf.mFaceEnd[f];
                if (rev) {
                    for (I64 p = fe; p > fs; --p)
                        flat.push_back(rLeaf.mFaceConn[static_cast<std::size_t>(p - 1)]);
                } else {
                    flat.insert(flat.end(), rLeaf.mFaceConn.begin() + fs,
                                rLeaf.mFaceConn.begin() + fe);
                }
                face_rows.push_back(static_cast<I64>(flat.size()));
            }
            cell_faces.push_back(static_cast<I64>(face_rows.size() - 1));
            rows.push_back(Lo + i);
            rPerm[Lo + i] = static_cast<I64>(At++);
        }
        rMesh.AddPolyhedronBlock("polyhedron" + std::to_string(n), std::move(flat),
                                 std::move(face_rows), std::move(cell_faces));
        vtkhdf_append_cell_data_rows(rMesh, rLeaf, rows);
    }
    return At;
}

/// Refuse a leaf whose arrays per cell disagree.
void vtkhdf_check_cells(const VtkhdfLeaf& rLeaf) {
    const std::size_t n = rLeaf.mTypes.size();
    if (rLeaf.mEnds.size() != n)
        throw ReadError("meshio++: vtkhdf: cell offsets disagree with cell types (" +
                        std::to_string(rLeaf.mEnds.size()) + " vs " + std::to_string(n) + ")");
    if (rLeaf.mPieceOfCell.size() != n)
        throw ReadError("meshio++: vtkhdf: cell pieces disagree with cell types");
    I64 prev_end = 0;
    for (I64 e : rLeaf.mEnds) {
        if (e < prev_end || e > static_cast<I64>(rLeaf.mConn.size()))
            throw ReadError("meshio++: vtkhdf: Connectivity/Offsets disagree");
        prev_end = e;
    }
}

/// Cells from the flat VTK arrays; returns `perm` (file cell -> block-major
/// index, or -1 when `Lenient` dropped it). Polyhedra bucket per piece.
I64Vec vtkhdf_build_cells(Mesh& rMesh, const VtkhdfLeaf& rLeaf, bool Lenient) {
    const auto& vmap = vtk_to_meshio_type();
    const auto& nmap = num_nodes_per_cell();
    const std::size_t n = rLeaf.mTypes.size();
    I64Vec perm(n, 0);
    std::size_t at = 0;
    std::size_t a = 0;
    while (a < n) {
        std::size_t b = a + 1;
        while (b < n && rLeaf.mTypes[b] == rLeaf.mTypes[a])
            ++b;
        const I64 vtk_type = rLeaf.mTypes[a];
        if (vtk_type == kVtkhdfPolyhedron) {
            std::size_t lo = a;
            for (std::size_t i = a + 1; i <= b; ++i) {
                if (i == b || rLeaf.mPieceOfCell[i] != rLeaf.mPieceOfCell[i - 1]) {
                    at = vtkhdf_polyhedron_run(rMesh, rLeaf, lo, i, perm, at);
                    lo = i;
                }
            }
            a = b;
            continue;
        }
        auto it = vmap.find(static_cast<int>(vtk_type));
        if (it == vmap.end()) {
            if (!Lenient)
                throw ReadError("meshio++: vtkhdf: VTK type " + std::to_string(vtk_type) +
                                " has no meshio++ cell type; set lenient to skip such cells");
            log::warn("meshio++: vtkhdf: skipping {} cell(s) of VTK type {}.", b - a, vtk_type);
            for (std::size_t i = a; i < b; ++i)
                perm[i] = -1;
            a = b;
            continue;
        }
        const std::string& meshio_type = it->second;
        const I64 first = a > 0 ? rLeaf.mEnds[a - 1] : 0;
        if (is_special_cell(meshio_type)) {
            // Split further wherever the per-cell node count changes.
            std::size_t i = a;
            while (i < b) {
                const I64 prev = i == 0 ? 0 : rLeaf.mEnds[i - 1];
                const I64 sz = rLeaf.mEnds[i] - prev;
                std::size_t j = i + 1;
                while (j < b && rLeaf.mEnds[j] - rLeaf.mEnds[j - 1] == sz)
                    ++j;
                const std::size_t m = j - i;
                NDArray data = NDArray::Uninit(DType::Int64, {m, static_cast<std::size_t>(sz)});
                I64* out = data.As<I64>();
                for (std::size_t r = 0; r < m; ++r)
                    for (I64 c = 0; c < sz; ++c)
                        out[r * static_cast<std::size_t>(sz) + static_cast<std::size_t>(c)] =
                            rLeaf.mConn[static_cast<std::size_t>(rLeaf.mEnds[i + r] - sz + c)];
                rMesh.AddCellBlock(meshio_type, std::move(data));
                vtkhdf_append_cell_data(rMesh, rLeaf, i, j);
                for (std::size_t r = i; r < j; ++r)
                    perm[r] = static_cast<I64>(at++);
                i = j;
            }
        } else {
            auto nit = nmap.find(meshio_type);
            if (nit == nmap.end())
                throw ReadError("meshio++: vtkhdf: '" + meshio_type +
                                "' has no fixed node count and is not a polygon or Lagrange cell");
            const std::size_t nn = static_cast<std::size_t>(nit->second);
            const std::size_t m = b - a;
            for (std::size_t r = 0; r < m; ++r) {
                const I64 prev = r == 0 ? first : rLeaf.mEnds[a + r - 1];
                if (rLeaf.mEnds[a + r] - prev != static_cast<I64>(nn))
                    throw ReadError("meshio++: vtkhdf: '" + meshio_type + "' cells must have " +
                                    std::to_string(nn) + " nodes, found " +
                                    std::to_string(rLeaf.mEnds[a + r] - prev));
            }
            const std::vector<int> order = vtk_to_meshio_order(static_cast<int>(vtk_type));
            NDArray data = NDArray::Uninit(DType::Int64, {m, nn});
            I64* out = data.As<I64>();
            for (std::size_t r = 0; r < m; ++r) {
                const std::size_t base = static_cast<std::size_t>(rLeaf.mEnds[a + r]) - nn;
                for (std::size_t j = 0; j < nn; ++j)
                    out[r * nn + j] =
                        rLeaf
                            .mConn[base + (order.empty() ? j : static_cast<std::size_t>(order[j]))];
            }
            rMesh.AddCellBlock(meshio_type, std::move(data));
            vtkhdf_append_cell_data(rMesh, rLeaf, a, b);
            for (std::size_t r = a; r < b; ++r)
                perm[r] = static_cast<I64>(at++);
        }
        a = b;
    }
    return perm;
}

/// Take apart the leaf's poly-vertices, poly-lines and strips, and drop its empty cells
/// (detail/vtk_split.hpp), with every array that has a row per cell.
void vtkhdf_split_cells(VtkhdfLeaf& rLeaf) {
    vtkhdf_check_cells(rLeaf);
    detail::VtkSplitCells split;
    if (!detail::vtk_split_cells(rLeaf.mConn.data(), rLeaf.mEnds, rLeaf.mTypes, split))
        return;
    const auto gather = [&](I64Vec& rRows) {
        I64Vec out;
        out.reserve(split.mParent.size());
        for (const std::size_t parent : split.mParent)
            out.push_back(rRows[parent]);
        rRows = std::move(out);
    };
    if (rLeaf.mPolyEnd.size() == rLeaf.mTypes.size())
        gather(rLeaf.mPolyEnd);
    gather(rLeaf.mPieceOfCell);
    for (auto& kv : rLeaf.mCellRaw)
        kv.second = detail::vtk_gather_rows(kv.second, split.mParent);
    rLeaf.mConn = std::move(split.mConn);
    rLeaf.mEnds = std::move(split.mOffsets);
    rLeaf.mTypes = std::move(split.mTypes);
}

/// Build the mesh from a leaf. `rPieceNames[p]` names window piece `p` (empty
/// vector = attach no regions).
Mesh vtkhdf_assemble(VtkhdfLeaf& rLeaf, const ReadOptions& rOpts,
                     const std::vector<std::string>& rPieceNames) {
    Mesh mesh;
    mesh.AssignPoints(std::move(rLeaf.mPoints));
    vtkhdf_split_cells(rLeaf);
    const I64Vec perm = vtkhdf_build_cells(mesh, rLeaf, rOpts.mLenient);
    for (auto& kv : rLeaf.mPointData)
        mesh.AddPointData(kv.first, std::move(kv.second));
    for (auto& kv : rLeaf.mFieldData)
        mesh.AddFieldData(kv.first, std::move(kv.second));
    if (rLeaf.mTime) {
        NDArray t = NDArray::Uninit(DType::Float64, {1});
        t.As<double>()[0] = *rLeaf.mTime;
        mesh.AddFieldData(kSequenceTimeKey, std::move(t));
    }
    if (!rPieceNames.empty()) {
        std::vector<I64Vec> entries(rPieceNames.size());
        for (std::size_t i = 0; i < perm.size(); ++i)
            if (perm[i] >= 0)
                entries[static_cast<std::size_t>(rLeaf.mPieceOfCell[i])].push_back(perm[i]);
        for (std::size_t p = 0; p < rPieceNames.size(); ++p)
            // tag = the piece's position in the file, which a writer sorts by to restore
            // the order (the mesh stores regions sorted by name, so it cannot carry it).
            mesh.AddRegion(Region(rPieceNames[p], RegionKind::Cell, -1,
                                  static_cast<std::int64_t>(p),
                                  detail::NDArrayUtils::Int64Vector(entries[p])));
    }
    return mesh;
}

// ---------------------------------------------------------------------------
// composites
// ---------------------------------------------------------------------------
struct VtkhdfBlock {
    std::string mName;  ///< the name: the assembly path, or the block's own for a flat one
    std::string mPath;  ///< the assembly path, used when names collide
    Hid mGroup;
};

/// The optional `Name` attribute (version 2.10) of a block or an assembly group,
/// which overrides its HDF5 name; empty when absent.
std::string vtkhdf_name_attr(hid_t Loc) {
    return h5::has_attr(Loc, "Name") ? h5::read_attr_string(Loc, "Name") : std::string();
}

/// `rName` as VTK turns it into a `vtkDataAssembly` node name (`MakeValidNodeName`):
/// other characters than letters, digits, `_`, `-` and `.` go, and a first one that is
/// no letter or `_` gets a `_` before it.
std::string vtkhdf_node_name(const std::string& rName) {
    const auto is_letter = [](char C) { return (C >= 'a' && C <= 'z') || (C >= 'A' && C <= 'Z'); };
    std::string out;
    for (const char c : rName)
        if (is_letter(c) || (c >= '0' && c <= '9') || c == '_' || c == '-' || c == '.')
            out += c;
    if (!out.empty() && !is_letter(out[0]) && out[0] != '_')
        out.insert(out.begin(), '_');
    return out;
}

/// The blocks under assembly node `Node`. `rPrefix` is its path of HDF5 names, `rShown`
/// the one of `Name` attributes, `rGroupName` its own `Name`, `Depth` its depth.
bool vtkhdf_walk_assembly(hid_t Node, bool Pdc, const std::string& rPrefix,
                          const std::string& rShown, const std::string& rGroupName,
                          std::size_t Depth, std::vector<VtkhdfBlock>& rOut,
                          std::vector<std::string>& rEmptyGroups) {
    bool found_any = false;
    for (const auto& name : h5::group_links_crt(Node)) {
        if (h5::is_soft_link(Node, name)) {
            if (!h5::open_object(Node, name).Valid())
                throw ReadError("meshio++: vtkhdf: Assembly link '" + rPrefix + name +
                                "' points at '" + h5::soft_link_target(Node, name) +
                                "', which does not exist");
            VtkhdfBlock b;
            b.mPath = rPrefix + name;
            b.mGroup = h5::find_group(Node, name);
            const std::string own = b.mGroup.Valid() ? vtkhdf_name_attr(b.mGroup) : std::string();
            // The group a PartitionedDataSetCollection puts around each block (`X/X`)
            // carries the block's own name; any other nesting is kept as a path.
            const bool wrapper = Pdc && Depth == 1 &&
                                 (rPrefix == name + "/" || rPrefix == vtkhdf_node_name(name) + "/");
            if (wrapper)
                b.mName = !own.empty() ? own : !rGroupName.empty() ? rGroupName : name;
            else
                b.mName = rShown + (own.empty() ? name : own);
            rOut.push_back(std::move(b));
            found_any = true;
        } else {
            Hid child = h5::find_group(Node, name);
            if (child.Valid()) {
                const std::string own = vtkhdf_name_attr(child);
                const std::string shown = rShown + (own.empty() ? name : own);
                const bool sub = vtkhdf_walk_assembly(child, Pdc, rPrefix + name + "/", shown + "/",
                                                      own, Depth + 1, rOut, rEmptyGroups);
                if (!sub)
                    rEmptyGroups.push_back(shown);
                found_any = found_any || sub;
            }
        }
    }
    return found_any;
}

std::vector<VtkhdfBlock> vtkhdf_composite_blocks(hid_t G, const std::string& rKind,
                                                 std::vector<std::string>* pEmptyGroups = nullptr) {
    std::vector<VtkhdfBlock> blocks;
    std::vector<std::string> empty_groups;
    if (h5::exists(G, "Assembly")) {
        Hid assembly = h5::open_group(G, "Assembly");
        vtkhdf_walk_assembly(assembly, rKind == "PartitionedDataSetCollection", "", "", "", 0,
                             blocks, empty_groups);
    } else {
        for (const auto& name : h5::group_links_crt(G)) {
            if (name == "Assembly" || name == "Steps" || name == "FieldData")
                continue;
            Hid child = h5::find_group(G, name);
            if (child.Valid() && h5::has_attr(child, "Type")) {
                VtkhdfBlock b;
                const std::string own = vtkhdf_name_attr(child);
                b.mPath = name;
                b.mName = own.empty() ? name : own;
                b.mGroup = std::move(child);
                blocks.push_back(std::move(b));
            }
        }
    }
    if (pEmptyGroups)
        *pEmptyGroups = std::move(empty_groups);

    std::set<std::string> seen;
    bool collide = false;
    for (const auto& b : blocks)
        collide = !seen.insert(b.mName).second || collide;
    if (collide)
        for (auto& b : blocks)
            b.mName = b.mPath;
    if (rKind == "PartitionedDataSetCollection" && !blocks.empty()) {
        bool all_indexed = true;
        for (const auto& b : blocks)
            all_indexed = all_indexed && h5::has_attr(b.mGroup, "Index");
        if (all_indexed) {
            std::vector<std::pair<I64, std::size_t>> keyed;
            keyed.reserve(blocks.size());
            for (std::size_t i = 0; i < blocks.size(); ++i)
                keyed.emplace_back(h5::read_attr_int(blocks[i].mGroup, "Index"), i);
            std::stable_sort(keyed.begin(), keyed.end(),
                             [](const auto& a, const auto& b) { return a.first < b.first; });
            std::vector<VtkhdfBlock> sorted;
            sorted.reserve(keyed.size());
            for (const auto& kv : keyed)
                sorted.push_back(std::move(blocks[kv.second]));
            blocks = std::move(sorted);
        }
    }
    return blocks;
}

/// A composite's step count: the blocks' common count (a block with one step is
/// static, read at every step); blocks that disagree are refused by name. Twin of
/// `_composite_step_count`.
std::size_t vtkhdf_composite_steps(const std::vector<VtkhdfBlock>& rBlocks,
                                   std::vector<double>* pValues) {
    std::size_t count = 1;
    std::string first;
    for (const auto& b : rBlocks) {
        const VtkhdfSteps steps(b.mGroup);
        if (steps.Count() <= 1)
            continue;
        if (count > 1 && steps.Count() != count)
            throw ReadError("meshio++: vtkhdf: blocks '" + first + "' and '" + b.mName +
                            "' carry different numbers of time steps (" + std::to_string(count) +
                            " and " + std::to_string(steps.Count()) + ")");
        if (count == 1) {
            count = steps.Count();
            first = b.mName;
            if (pValues)
                *pValues = steps.Values();
        }
    }
    return count;
}

VtkhdfSteps vtkhdf_check_no_time(hid_t G, const std::string& rWhere) {
    VtkhdfSteps steps(G);
    if (steps.Count() > 1)
        throw ReadError(
            "meshio++: vtkhdf: " + rWhere + " carries " + std::to_string(steps.Count()) +
            " time steps; transient composite (PartitionedDataSetCollection / "
            "MultiBlockDataSet) datasets are not supported -- only UnstructuredGrid and "
            "PolyData files are transient");
    return steps;
}

/// Concatenate leaves without reordering or welding; arrays not present in every
/// leaf are dropped with a warning. The first leaf's field data is kept.
VtkhdfLeaf vtkhdf_concat_leaves(std::vector<VtkhdfLeaf>& rLeaves) {
    VtkhdfLeaf out;
    if (rLeaves.empty())
        return out;
    std::vector<const NDArray*> pts;
    I64 pt_off = 0, conn_off = 0, piece_off = 0;
    for (auto& l : rLeaves) {
        pts.push_back(&l.mPoints);
        out.mHasPoly = out.mHasPoly || l.mHasPoly;
        for (I64 c : l.mConn)
            out.mConn.push_back(c + pt_off);
        for (I64 e : l.mEnds)
            out.mEnds.push_back(e + conn_off);
        out.mTypes.insert(out.mTypes.end(), l.mTypes.begin(), l.mTypes.end());
        for (I64 p : l.mPieceOfCell)
            out.mPieceOfCell.push_back(p + piece_off);
        pt_off += static_cast<I64>(l.mPoints.Shape().empty() ? 0 : l.mPoints.Shape()[0]);
        conn_off += static_cast<I64>(l.mConn.size());
        piece_off += static_cast<I64>(l.mNumPieces);
        out.mNumPieces += l.mNumPieces;
    }
    if (out.mHasPoly) {
        // Every leaf's polyhedron arrays are window-global, so each shifts by the
        // totals of everything before it; a leaf without polyhedra still owes its
        // cells an empty span in mPolyEnd.
        I64 pto = 0, fco = 0, fo = 0, tfo = 0;
        for (auto& l : rLeaves) {
            for (I64 c : l.mFaceConn)
                out.mFaceConn.push_back(c + pto);
            for (I64 e : l.mFaceEnd)
                out.mFaceEnd.push_back(e + fco);
            for (I64 f : l.mToFaces)
                out.mToFaces.push_back(f + fo);
            if (l.mHasPoly) {
                for (I64 e : l.mPolyEnd)
                    out.mPolyEnd.push_back(e + tfo);
            } else {
                out.mPolyEnd.insert(out.mPolyEnd.end(), l.mTypes.size(), tfo);
            }
            pto += static_cast<I64>(l.mPoints.Shape().empty() ? 0 : l.mPoints.Shape()[0]);
            fco += static_cast<I64>(l.mFaceConn.size());
            fo += static_cast<I64>(l.mFaceEnd.size());
            tfo += static_cast<I64>(l.mToFaces.size());
        }
    }
    out.mPoints = vtkhdf_concat_rows(pts, "Points");

    auto common = [&](auto member, const char* pKind) {
        std::map<std::string, std::vector<const NDArray*>> merged;
        std::set<std::string> everything;
        for (auto& l : rLeaves)
            for (auto& kv : l.*member)
                everything.insert(kv.first);
        std::map<std::string, NDArray> result;
        std::vector<std::string> dropped;
        for (const auto& name : everything) {
            std::vector<const NDArray*> parts;
            for (auto& l : rLeaves) {
                auto it = (l.*member).find(name);
                if (it == (l.*member).end())
                    break;
                parts.push_back(&it->second);
            }
            if (parts.size() == rLeaves.size())
                result.emplace(name, vtkhdf_concat_rows(parts, name));
            else
                dropped.push_back(name);
        }
        if (!dropped.empty()) {
            std::string list;
            for (const auto& d : dropped)
                list += (list.empty() ? "" : ", ") + d;
            log::warn("meshio++: vtkhdf: dropping {} array(s) not present in every piece: {}",
                      pKind, list);
        }
        return result;
    };
    out.mPointData = common(&VtkhdfLeaf::mPointData, "point");
    out.mCellRaw = common(&VtkhdfLeaf::mCellRaw, "cell");
    out.mFieldData = std::move(rLeaves.front().mFieldData);
    return out;
}

Mesh vtkhdf_read_image_data(hid_t Root, const ReadOptions& rOpts, const std::string& rKind);

/// Step `K` of a composite's block. A lattice becomes the cells it is made of; its
/// annotation goes, since the blocks of the merged mesh are no longer the file's.
VtkhdfLeaf vtkhdf_read_block(hid_t G, const std::string& rType, const VtkhdfSteps& rSteps,
                             std::size_t K, std::int64_t Only, const ReadOptions& rOpts) {
    if (!vtkhdf_is_lattice(rType))
        return vtkhdf_read_leaf(G, rType, rSteps, K, Only, rOpts);
    ReadOptions opts = rOpts;
    opts.mTimeStep = static_cast<int>(K);
    const Mesh mesh = vtkhdf_read_image_data(G, opts, rType);
    VtkhdfLeaf leaf;
    leaf.mPoints = mesh.Points();
    leaf.mNumPieces = 1;
    for (const auto cb : mesh.CellRange()) {
        const int type = meshio_to_vtk_type().at(cb.Type());
        const detail::Int64View conn(cb.Conn());
        for (std::size_t i = 0; i < cb.NumCells() * cb.NodesPerCell(); ++i)
            leaf.mConn.push_back(conn[i]);
        for (std::size_t i = 1; i <= cb.NumCells(); ++i)
            leaf.mEnds.push_back(static_cast<I64>(i * cb.NodesPerCell()));
        leaf.mTypes.insert(leaf.mTypes.end(), cb.NumCells(), type);
    }
    leaf.mPieceOfCell.assign(leaf.mTypes.size(), 0);
    for (const auto& name : mesh.PointDataNames())
        leaf.mPointData.emplace(name, mesh.PointData(name));
    for (const auto& name : mesh.CellDataNames())
        leaf.mCellRaw.emplace(name, mesh.CellData(name, 0));
    for (const auto& name : mesh.FieldDataNames())
        if (name != kSequenceTimeKey && !detail::is_structured_key(name))
            leaf.mFieldData.emplace(name, mesh.FieldData(name));
    leaf.mTime = rSteps.Time(K);
    return leaf;
}

Mesh vtkhdf_read_composite(hid_t G, const std::string& rKind, const ReadOptions& rOpts) {
    std::vector<std::string> empty_groups;
    std::vector<VtkhdfBlock> blocks = vtkhdf_composite_blocks(G, rKind, &empty_groups);
    const VtkhdfSteps root_steps = vtkhdf_check_no_time(G, kVtkhdfRoot);
    // A transient composite (VTK 9.7's vtkHDFWriter writes one) keeps a Steps group
    // per block; every block is read at the requested step, a static one at 0.
    std::vector<double> times;
    const std::size_t step = rOpts.ResolveTimeStep(vtkhdf_composite_steps(blocks, &times));

    struct Planned {
        std::string mType;
        std::size_t mNumParts;
    };
    std::vector<Planned> plan;
    for (const auto& b : blocks) {
        const std::string btype =
            h5::has_attr(b.mGroup, "Type") ? h5::read_attr_string(b.mGroup, "Type") : "";
        if (!vtkhdf_is_leaf(btype) && !vtkhdf_is_lattice(btype))
            throw ReadError("meshio++: vtkhdf: composite block '" + b.mName + "' has Type '" +
                            btype +
                            "'; only UnstructuredGrid, PolyData, ImageData, StructuredGrid, "
                            "RectilinearGrid blocks are supported");
        if (vtkhdf_is_lattice(btype)) {
            plan.push_back({btype, 1});
            continue;
        }
        const VtkhdfSteps steps(b.mGroup);
        const std::size_t k = steps.Count() > 1 ? step : 0;
        plan.push_back(
            {btype, steps.Parts(k, vtkhdf_ints(b.mGroup, "NumberOfPoints").size()).second});
    }

    VtkhdfLeaf root_fd;
    vtkhdf_read_field_data(G, root_steps, 0, rOpts, root_fd);

    if (rOpts.mPieceSet) {
        std::size_t total = 0;
        for (const auto& p : plan)
            total += p.mNumParts;
        std::size_t flat = rOpts.ResolvePiece(total);
        for (std::size_t i = 0; i < plan.size(); ++i) {
            if (flat < plan[i].mNumParts) {
                const VtkhdfSteps steps(blocks[i].mGroup);
                VtkhdfLeaf leaf = vtkhdf_read_block(blocks[i].mGroup, plan[i].mType, steps,
                                                    steps.Count() > 1 ? step : 0,
                                                    static_cast<std::int64_t>(flat), rOpts);
                for (auto& kv : root_fd.mFieldData)
                    leaf.mFieldData.emplace(kv.first, std::move(kv.second));
                const detail::LibraryUnlock unlock;  // assembly only: see below
                return vtkhdf_assemble(leaf, rOpts, {});
            }
            flat -= plan[i].mNumParts;
        }
    }

    std::vector<VtkhdfLeaf> leaves;
    std::vector<std::string> piece_names;
    for (std::size_t i = 0; i < blocks.size(); ++i) {
        const VtkhdfSteps steps(blocks[i].mGroup);
        leaves.push_back(vtkhdf_read_block(blocks[i].mGroup, plan[i].mType, steps,
                                           steps.Count() > 1 ? step : 0, -1, rOpts));
        for (std::size_t j = 0; j < plan[i].mNumParts; ++j)
            piece_names.push_back(plan[i].mNumParts == 1
                                      ? blocks[i].mName
                                      : blocks[i].mName + "/piece_" + std::to_string(j));
    }
    // The blocks are merged and the mesh assembled from the arrays read above with
    // no library call, so the lock is given up for it (roadmap 5.8.2); the block
    // handles still open close after it is taken back.
    const detail::LibraryUnlock unlock;
    VtkhdfLeaf merged = vtkhdf_concat_leaves(leaves);
    if (step < times.size())
        merged.mTime = times[step];
    else if (!leaves.empty())
        merged.mTime = leaves.front().mTime;
    for (auto& kv : root_fd.mFieldData)
        merged.mFieldData.emplace(kv.first, std::move(kv.second));
    Mesh out = vtkhdf_assemble(merged, rOpts, piece_names);
    if (!empty_groups.empty())
        detail::set_region_tree_nodes(out, empty_groups);
    return out;
}

// ---------------------------------------------------------------------------
// entry: open + validate
// ---------------------------------------------------------------------------
void vtkhdf_check_version(hid_t Root) {
    if (!h5::has_attr(Root, "Version"))
        throw ReadError("meshio++: vtkhdf: '" + vtkhdf_group_name(Root) +
                        "' has no Version attribute");
    const I64Vec v = h5::read_attr_int_array(Root, "Version");
    if (v.size() != 2)
        throw ReadError("meshio++: vtkhdf: Version must be two integers");
    if (v[0] != 1 && v[0] != 2)
        throw ReadError("meshio++: vtkhdf: unsupported VTKHDF version " + std::to_string(v[0]) +
                        "." + std::to_string(v[1]) + "; this build reads 1.x and 2.x");
    if (v[0] == 2 && v[1] > kVtkhdfKnownMinor)
        log::warn(
            "meshio++: vtkhdf: file declares VTKHDF {}.{}, newer than the 2.{} this build "
            "knows; reading what it recognizes.",
            v[0], v[1], kVtkhdfKnownMinor);
}

Hid vtkhdf_open(const std::string& rPath, Hid& rRoot, std::string& rKind) {
    detail::library_preflight_hdf5(rPath, "vtkhdf");
    Hid f(H5Fopen(rPath.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT), H5Fclose);
    if (!f.Valid())
        throw ReadError("meshio++: vtkhdf: cannot open '" + rPath + "' as an HDF5 file");
    if (!h5::exists(f, kVtkhdfRoot))
        throw ReadError("meshio++: vtkhdf: '" + rPath + "' is an HDF5 file with no /" +
                        kVtkhdfRoot +
                        " group; if it holds another HDF5 format, pass that format explicitly");
    rRoot = h5::open_group(f, kVtkhdfRoot);
    rKind = h5::has_attr(rRoot, "Type") ? h5::read_attr_string(rRoot, "Type") : "";
    vtkhdf_check_version(rRoot);
    return f;
}

// ---------------------------------------------------------------------------
// writing
// ---------------------------------------------------------------------------
void vtkhdf_put(hid_t Loc, const std::string& rName, const NDArray& rArr, int Gzip) {
    const int level = (Gzip >= 0 && rArr.Nbytes() >= kVtkhdfGzipMinBytes) ? Gzip : -1;
    h5::write_dataset(Loc, rName, rArr, level);
}

void vtkhdf_put_i64(hid_t Loc, const std::string& rName, const I64Vec& rV, int Gzip) {
    vtkhdf_put(Loc, rName, detail::NDArrayUtils::Int64Vector(rV), Gzip);
}

void vtkhdf_check_name(const std::string& rName, const char* pWhat) {
    if (rName.empty() || rName.find('/') != std::string::npos)
        throw WriteError(std::string("meshio++: vtkhdf: ") + pWhat + " name '" + rName +
                         "' cannot be an HDF5 dataset name (empty or containing '/')");
}

/// A rank <= 2 view of `rArr` (trailing dimensions folded into columns). No copy.
NDArray vtkhdf_flat_view(const NDArray& rArr) {
    if (rArr.Shape().size() <= 2)
        return NDArray::MakeView(rArr.Dtype(),
                                 rArr.Shape().empty() ? std::vector<std::size_t>{1} : rArr.Shape(),
                                 const_cast<std::byte*>(rArr.Data()));
    std::size_t cols_total = 1;
    for (std::size_t i = 1; i < rArr.Shape().size(); ++i)
        cols_total *= rArr.Shape()[i];
    return NDArray::MakeView(rArr.Dtype(), {rArr.Shape()[0], cols_total},
                             const_cast<std::byte*>(rArr.Data()));
}

/// The points as `(n, 3)` in their own dtype (floats stay floats), rows `pUsed` only.
NDArray vtkhdf_points3(const NDArray& rPts, std::size_t NumPoints, std::size_t Dim,
                       const std::vector<std::size_t>* pUsed) {
    if (Dim > 3)
        throw WriteError("meshio++: vtkhdf: points must be (n, 1..3), got dimension " +
                         std::to_string(Dim));
    const DType dt = (rPts.Dtype() == DType::Float32 || rPts.Dtype() == DType::Float64)
                         ? rPts.Dtype()
                         : DType::Float64;
    const std::size_t n = pUsed ? pUsed->size() : NumPoints;
    NDArray out(dt, {n, 3});  // zero-filled: the padded columns stay 0
    // One dtype switch for the points; an integer or float32 input is converted
    // element by element, as read_double converts it, with no copy beside `out`.
    detail::dispatch_dtype(rPts.Dtype(), [&]<class T>() {
        const T* points = rPts.As<T>();
        for (std::size_t r = 0; r < n; ++r) {
            const std::size_t src = pUsed ? (*pUsed)[r] : r;
            for (std::size_t c = 0; c < Dim; ++c) {
                const double v = static_cast<double>(points[src * Dim + c]);
                if (dt == DType::Float32)
                    out.As<float>()[r * 3 + c] = static_cast<float>(v);
                else
                    out.As<double>()[r * 3 + c] = v;
            }
        }
    });
    return out;
}

struct VtkhdfCells {
    I64Vec mConn, mSizes, mTypes;
    detail::VtkFaceTable mFaces{false};
    I64Vec mFacesPerCell;
    bool mHasPoly = false;
    std::vector<std::size_t> mRows;  ///< global (block-major) index of each collected cell
};

/// Flat VTK arrays for the mesh's cells, blocks visited in `rBlockOrder`; only
/// cells with `pMask[g]` set when a mask is given. Node ids are the mesh's own.
VtkhdfCells vtkhdf_collect(const Mesh& rMesh, const std::vector<std::size_t>& rBlockOrder,
                           const std::vector<std::size_t>& rBases, const std::vector<char>* pMask,
                           bool ShareFaces = false) {
    const auto& tmap = meshio_to_vtk_type();
    VtkhdfCells out;
    out.mFaces = detail::VtkFaceTable(ShareFaces);
    for (std::size_t bi : rBlockOrder) {
        const auto cb = rMesh.Cells(bi);
        const std::size_t nc = cb.NumCells();
        const std::string& type = cb.Type();
        auto wanted = [&](std::size_t r) { return !pMask || (*pMask)[rBases[bi] + r] != 0; };
        if (cb.IsPolyhedron()) {
            out.mHasPoly = true;
            for (std::size_t r = 0; r < nc; ++r) {
                if (!wanted(r))
                    continue;
                I64Vec uniq;
                std::size_t nfaces = cb.NumFaces(r);
                for (std::size_t f = 0; f < nfaces; ++f) {
                    const auto face = cb.Face(r, f);
                    out.mFaces.Add(face.first, face.second);
                    uniq.insert(uniq.end(), face.first, face.first + face.second);
                }
                std::sort(uniq.begin(), uniq.end());
                uniq.erase(std::unique(uniq.begin(), uniq.end()), uniq.end());
                out.mConn.insert(out.mConn.end(), uniq.begin(), uniq.end());
                out.mSizes.push_back(static_cast<I64>(uniq.size()));
                out.mTypes.push_back(kVtkhdfPolyhedron);
                out.mFacesPerCell.push_back(static_cast<I64>(nfaces));
                out.mRows.push_back(rBases[bi] + r);
            }
            continue;
        }
        const bool polygon = type.starts_with("polygon");
        if (cb.IsRagged()) {
            for (std::size_t r = 0; r < nc; ++r) {
                if (!wanted(r))
                    continue;
                for (std::size_t j = 0; j < cb.RowSize(r); ++j)
                    out.mConn.push_back(cb.Row(r)[j]);
                out.mSizes.push_back(static_cast<I64>(cb.RowSize(r)));
                out.mTypes.push_back(tmap.at("polygon"));
                out.mFacesPerCell.push_back(0);
                out.mRows.push_back(rBases[bi] + r);
            }
            continue;
        }
        const auto vtk_type = detail::vtk_type_for_write(polygon ? std::string("polygon") : type);
        if (!vtk_type)
            throw WriteError("meshio++: vtkhdf: cell type '" + type + "' has no VTK cell type id");
        const NDArray& conn_array = cb.Conn();
        const std::size_t k = cols(conn_array);
        const detail::Int64View conn(conn_array);
        const std::vector<int> order =
            polygon ? std::vector<int>{} : detail::vtk_order_for_write(type);
        for (std::size_t r = 0; r < nc; ++r) {
            if (!wanted(r))
                continue;
            for (std::size_t j = 0; j < k; ++j) {
                const std::size_t col = order.empty() ? j : static_cast<std::size_t>(order[j]);
                out.mConn.push_back(conn[r * k + col]);
            }
            out.mSizes.push_back(static_cast<I64>(k));
            // NOLINTNEXTLINE(bugprone-unchecked-optional-access): checked above
            out.mTypes.push_back(*vtk_type);
            out.mFacesPerCell.push_back(0);
            out.mRows.push_back(rBases[bi] + r);
        }
    }
    return out;
}

/// Cell data over the collected rows, in collected order (`rRows` are global indices).
NDArray vtkhdf_cell_data_rows(const Mesh& rMesh, const std::string& rName,
                              const std::vector<std::size_t>& rRows,
                              const std::vector<std::size_t>& rBases) {
    const std::size_t nblocks = rMesh.NumCellBlocks();
    if (rMesh.CellDataNumBlocks(rName) != nblocks)
        throw WriteError("meshio++: vtkhdf: cell_data '" + rName + "' has data for " +
                         std::to_string(rMesh.CellDataNumBlocks(rName)) + " of " +
                         std::to_string(nblocks) + " cell blocks");
    const NDArray& first = rMesh.CellData(rName, 0);
    std::vector<std::size_t> shape = first.Shape();
    if (shape.empty())
        shape.push_back(1);
    std::size_t row_elems = 1;
    for (std::size_t i = 1; i < shape.size(); ++i)
        row_elems *= shape[i];
    shape[0] = rRows.size();
    NDArray out = NDArray::Uninit(first.Dtype(), shape);
    const std::size_t row_bytes = row_elems * dtype_size(first.Dtype());
    for (std::size_t i = 0; i < rRows.size(); ++i) {
        const std::size_t g = rRows[i];
        const std::size_t bi =
            static_cast<std::size_t>(
                std::upper_bound(rBases.begin(),
                                 rBases.begin() + static_cast<std::ptrdiff_t>(nblocks), g) -
                rBases.begin()) -
            1;
        const NDArray& blk = rMesh.CellData(rName, bi);
        if (blk.Dtype() != first.Dtype())
            throw WriteError("meshio++: vtkhdf: cell_data '" + rName +
                             "' changes dtype between cell blocks");
        if (row_bytes)
            std::memcpy(out.Data() + i * row_bytes, blk.Data() + (g - rBases[bi]) * row_bytes,
                        row_bytes);
    }
    return out;
}

void vtkhdf_write_data_groups(hid_t Grp, const Mesh& rMesh, const VtkhdfCells& rCells,
                              const std::vector<std::size_t>& rBases,
                              const std::vector<std::size_t>* pUsed, int Gzip) {
    Hid pd = h5::create_group(Grp, "PointData");
    for (const auto& name : rMesh.PointDataNames()) {
        vtkhdf_check_name(name, "point_data");
        const NDArray& arr = rMesh.PointData(name);
        if (pUsed) {
            const NDArray g = detail::vtk_gather_rows(arr, *pUsed);
            vtkhdf_put(pd, name, vtkhdf_flat_view(g), Gzip);
        } else {
            vtkhdf_put(pd, name, vtkhdf_flat_view(arr), Gzip);
        }
    }
    Hid cd = h5::create_group(Grp, "CellData");
    for (const auto& name : rMesh.CellDataNames()) {
        vtkhdf_check_name(name, "cell_data");
        if (rMesh.CellDataNumBlocks(name) == 0)
            continue;
        const NDArray rows = vtkhdf_cell_data_rows(rMesh, name, rCells.mRows, rBases);
        vtkhdf_put(cd, name, vtkhdf_flat_view(rows), Gzip);
    }
    Hid fd = h5::create_group(Grp, "FieldData");
    for (const auto& name : rMesh.FieldDataNames()) {
        vtkhdf_check_name(name, "field_data");
        vtkhdf_put(fd, name, vtkhdf_flat_view(rMesh.FieldData(name)), Gzip);
    }
}

void vtkhdf_write_type_and_version(hid_t Grp, const char* pType, std::pair<int, int> Version) {
    h5::write_attr_int_array(Grp, "Version", {Version.first, Version.second});
    h5::write_attr_string_fixed(Grp, "Type", pType);
}

std::vector<std::size_t> vtkhdf_block_bases(const Mesh& rMesh) {
    std::vector<std::size_t> bases(rMesh.NumCellBlocks() + 1, 0);
    for (std::size_t bi = 0; bi < rMesh.NumCellBlocks(); ++bi)
        bases[bi + 1] = bases[bi] + rMesh.Cells(bi).NumCells();
    return bases;
}

/// The geometry datasets of an UnstructuredGrid group: `NumberOf*`, Points, Connectivity,
/// Offsets, Types and (with polyhedra) the four face arrays. `pUsed` prunes the points.
void vtkhdf_write_ug_geometry(hid_t Grp, const Mesh& rMesh, const VtkhdfCells& rCells,
                              const std::vector<std::size_t>* pUsed, int Gzip) {
    const VtkhdfCells& cells = rCells;
    const std::size_t n_points = pUsed ? pUsed->size() : rMesh.NumPoints();
    vtkhdf_put_i64(Grp, "NumberOfPoints", {static_cast<I64>(n_points)}, -1);
    vtkhdf_put_i64(Grp, "NumberOfCells", {static_cast<I64>(cells.mTypes.size())}, -1);
    vtkhdf_put_i64(Grp, "NumberOfConnectivityIds", {static_cast<I64>(cells.mConn.size())}, -1);
    vtkhdf_put(Grp, "Points",
               vtkhdf_points3(rMesh.Points(), rMesh.NumPoints(), rMesh.PointDim(), pUsed), Gzip);
    vtkhdf_put_i64(Grp, "Connectivity", cells.mConn, Gzip);
    vtkhdf_put_i64(Grp, "Offsets", detail::vtk_span_boundaries(cells.mSizes), Gzip);
    NDArray types = NDArray::Uninit(DType::UInt8, {cells.mTypes.size()});
    for (std::size_t i = 0; i < cells.mTypes.size(); ++i)
        types.As<std::uint8_t>()[i] = static_cast<std::uint8_t>(cells.mTypes[i]);
    vtkhdf_put(Grp, "Types", types, Gzip);
    if (cells.mHasPoly) {
        const detail::VtkFaceTable& faces = cells.mFaces;
        vtkhdf_put_i64(Grp, "NumberOfFaces", {static_cast<I64>(faces.mSizes.size())}, -1);
        vtkhdf_put_i64(Grp, "NumberOfFaceConnectivityIds",
                       {static_cast<I64>(faces.mConnectivity.size())}, -1);
        vtkhdf_put_i64(Grp, "NumberOfPolyhedronToFaceIds",
                       {static_cast<I64>(faces.mToFaces.size())}, -1);
        vtkhdf_put_i64(Grp, "FaceConnectivity", faces.mConnectivity, Gzip);
        vtkhdf_put_i64(Grp, "FaceOffsets", detail::vtk_span_boundaries(faces.mSizes), Gzip);
        vtkhdf_put_i64(Grp, "PolyhedronToFaces", faces.mToFaces, Gzip);
        vtkhdf_put_i64(Grp, "PolyhedronOffsets", detail::vtk_span_boundaries(cells.mFacesPerCell),
                       Gzip);
    }
}

/// The three data groups, empty, for a series that fills them a step at a time.
void vtkhdf_create_data_groups(hid_t Grp) {
    h5::create_group(Grp, "PointData");
    h5::create_group(Grp, "CellData");
    h5::create_group(Grp, "FieldData");
}

/// The cells `rCells` (sorted global indices), numbered among the points they use,
/// which `rUsed` receives.
VtkhdfCells vtkhdf_collect_piece(const Mesh& rMesh, const std::vector<std::size_t>& rOrder,
                                 const std::vector<std::size_t>& rBases,
                                 const std::vector<std::size_t>& rCells, bool ShareFaces,
                                 std::vector<std::size_t>& rUsed) {
    std::vector<char> mask(rBases.back(), 0);
    for (std::size_t g : rCells)
        mask[g] = 1;
    VtkhdfCells cells = vtkhdf_collect(rMesh, rOrder, rBases, &mask, ShareFaces);
    std::vector<char> seen(rMesh.NumPoints(), 0);
    for (I64 c : cells.mConn)
        seen[static_cast<std::size_t>(c)] = 1;
    for (I64 c : cells.mFaces.mConnectivity)
        seen[static_cast<std::size_t>(c)] = 1;
    std::vector<I64> remap(rMesh.NumPoints(), -1);
    rUsed.clear();
    for (std::size_t i = 0; i < seen.size(); ++i)
        if (seen[i]) {
            remap[i] = static_cast<I64>(rUsed.size());
            rUsed.push_back(i);
        }
    for (I64& c : cells.mConn)
        c = remap[static_cast<std::size_t>(c)];
    for (I64& c : cells.mFaces.mConnectivity)
        c = remap[static_cast<std::size_t>(c)];
    return cells;
}

std::vector<std::size_t> vtkhdf_block_order(const Mesh& rMesh) {
    std::vector<std::size_t> order(rMesh.NumCellBlocks());
    for (std::size_t i = 0; i < order.size(); ++i)
        order[i] = i;
    return order;
}

/// An UnstructuredGrid group for `pCells` (sorted global cell indices) or, when
/// null, for the whole mesh. A subset is pruned to the points it uses, which are
/// returned. `WithData` false leaves the data groups empty.
std::vector<std::size_t> vtkhdf_write_ug_group(hid_t Grp, const Mesh& rMesh,
                                               const std::vector<std::size_t>* pCells, int Gzip,
                                               std::pair<int, int> Version, bool ShareFaces = false,
                                               bool WithData = true) {
    vtkhdf_write_type_and_version(Grp, "UnstructuredGrid", Version);
    const std::vector<std::size_t> bases = vtkhdf_block_bases(rMesh);
    const std::vector<std::size_t> order = vtkhdf_block_order(rMesh);
    std::vector<std::size_t> used;
    const VtkhdfCells cells =
        pCells ? vtkhdf_collect_piece(rMesh, order, bases, *pCells, ShareFaces, used)
               : vtkhdf_collect(rMesh, order, bases, nullptr, ShareFaces);
    vtkhdf_write_ug_geometry(Grp, rMesh, cells, pCells ? &used : nullptr, Gzip);
    if (WithData)
        vtkhdf_write_data_groups(Grp, rMesh, cells, bases, pCells ? &used : nullptr, Gzip);
    else
        vtkhdf_create_data_groups(Grp);
    return used;
}

int vtkhdf_pd_category(const std::string& rType) {
    if (rType == "vertex")
        return 0;
    if (rType == "line")
        return 1;
    if (rType == "triangle" || rType == "quad" || rType.starts_with("polygon"))
        return 2;
    throw WriteError("meshio++: vtkhdf: PolyData cannot hold '" + rType +
                     "' cells (only vertex, line, triangle, quad and polygon); write "
                     "UnstructuredGrid to keep them");
}

void vtkhdf_write_polydata_group(hid_t Grp, const Mesh& rMesh, int Gzip,
                                 std::pair<int, int> Version) {
    std::vector<int> kinds;
    kinds.reserve(rMesh.NumCellBlocks());
    for (std::size_t bi = 0; bi < rMesh.NumCellBlocks(); ++bi)
        kinds.push_back(vtkhdf_pd_category(rMesh.Cells(bi).Type()));
    // VTK's canonical PolyData cell order is Vertices, Lines, Polygons, Strips: regroup
    // the blocks (stably); cell_data follows the same order.
    std::vector<std::size_t> order;
    for (int want = 0; want < 3; ++want)
        for (std::size_t bi = 0; bi < kinds.size(); ++bi)
            if (kinds[bi] == want)
                order.push_back(bi);
    const std::vector<std::size_t> bases = vtkhdf_block_bases(rMesh);
    vtkhdf_write_type_and_version(Grp, "PolyData", Version);
    vtkhdf_put_i64(Grp, "NumberOfPoints", {static_cast<I64>(rMesh.NumPoints())}, -1);
    vtkhdf_put(Grp, "Points",
               vtkhdf_points3(rMesh.Points(), rMesh.NumPoints(), rMesh.PointDim(), nullptr), Gzip);

    I64Vec conn[3], sizes[3];
    for (std::size_t bi : order) {
        const auto cb = rMesh.Cells(bi);
        const int cat = kinds[bi];
        std::optional<detail::Int64View> block_conn;
        if (!cb.IsRagged())
            block_conn.emplace(cb.Conn());
        for (std::size_t r = 0; r < cb.NumCells(); ++r) {
            std::size_t k = 0;
            if (cb.IsRagged()) {
                k = cb.RowSize(r);
                for (std::size_t j = 0; j < k; ++j)
                    conn[cat].push_back(cb.Row(r)[j]);
            } else {
                k = cols(cb.Conn());
                for (std::size_t j = 0; j < k; ++j)
                    conn[cat].push_back((*block_conn)[r * k + j]);
            }
            if (cat == 0 && k != 1)
                throw WriteError("meshio++: vtkhdf: vertex cells must have one node");
            if (cat == 1 && k != 2)
                throw WriteError("meshio++: vtkhdf: line cells must have two nodes");
            sizes[cat].push_back(static_cast<I64>(k));
        }
    }
    for (std::size_t col = 0; col < 4; ++col) {
        Hid sub = h5::create_group(Grp, kVtkhdfCategories[col]);
        const I64Vec empty;
        const I64Vec& c = col < 3 ? conn[col] : empty;
        const I64Vec& s = col < 3 ? sizes[col] : empty;
        vtkhdf_put_i64(sub, "NumberOfCells", {static_cast<I64>(s.size())}, -1);
        vtkhdf_put_i64(sub, "NumberOfConnectivityIds", {static_cast<I64>(c.size())}, -1);
        vtkhdf_put_i64(sub, "Connectivity", c, Gzip);
        vtkhdf_put_i64(sub, "Offsets", detail::vtk_span_boundaries(s), Gzip);
    }
    VtkhdfCells cells;
    for (std::size_t bi : order)
        for (std::size_t r = 0; r < rMesh.Cells(bi).NumCells(); ++r)
            cells.mRows.push_back(bases[bi] + r);
    vtkhdf_write_data_groups(Grp, rMesh, cells, bases, nullptr, Gzip);
}

/// A double array attribute (`Origin`, `Spacing`, `Direction`).
void vtkhdf_put_attr_doubles(hid_t Loc, const char* pName, const std::vector<double>& rValues) {
    const hsize_t n = rValues.size();
    Hid space(H5Screate_simple(1, &n, nullptr), H5Sclose);
    Hid attr(H5Acreate2(Loc, pName, H5T_IEEE_F64LE, space, H5P_DEFAULT, H5P_DEFAULT), H5Aclose);
    if (attr.Get() < 0 || H5Awrite(attr, H5T_NATIVE_DOUBLE, rValues.data()) < 0)
        throw WriteError(std::string("meshio++: vtkhdf: cannot write the ") + pName + " attribute");
}

/// `rArr` (one row per point or cell of the lattice, x fastest) as VTK stores an
/// `ImageData` array: shaped `(nz, ny, nx[, components])`. No copy.
NDArray vtkhdf_image_view(const NDArray& rArr, const std::array<std::int64_t, 3>& rN) {
    std::vector<std::size_t> shape = {static_cast<std::size_t>(rN[2]),
                                      static_cast<std::size_t>(rN[1]),
                                      static_cast<std::size_t>(rN[0])};
    for (std::size_t i = 1; i < rArr.Shape().size(); ++i)
        shape.push_back(rArr.Shape()[i]);
    return NDArray::MakeView(rArr.Dtype(), shape, const_cast<std::byte*>(rArr.Data()));
}

/// The arrays of a lattice of `rDims` cells, shaped `(nz, ny, nx[, c])`. Twin of
/// `_write_lattice_data`.
void vtkhdf_write_lattice_data(hid_t Grp, const Mesh& rMesh,
                               const std::array<std::int64_t, 3>& rDims, int Gzip) {
    const std::array<std::int64_t, 3> points{rDims[0] + 1, rDims[1] + 1, rDims[2] + 1};
    Hid pd = h5::create_group(Grp, "PointData");
    for (const auto& name : rMesh.PointDataNames()) {
        vtkhdf_check_name(name, "point_data");
        vtkhdf_put(pd, name, vtkhdf_image_view(rMesh.PointData(name), points), Gzip);
    }
    Hid cd = h5::create_group(Grp, "CellData");
    for (const auto& name : rMesh.CellDataNames()) {
        vtkhdf_check_name(name, "cell_data");
        if (rMesh.CellDataNumBlocks(name) == 0)
            continue;
        vtkhdf_put(cd, name, vtkhdf_image_view(rMesh.CellData(name, 0), rDims), Gzip);
    }
    Hid fd = h5::create_group(Grp, "FieldData");
    for (const auto& name : rMesh.FieldDataNames()) {
        if (detail::is_structured_key(name))
            continue;  // the reader derives it from the dimensions
        vtkhdf_check_name(name, "field_data");
        vtkhdf_put(fd, name, vtkhdf_flat_view(rMesh.FieldData(name)), Gzip);
    }
}

/// An `ImageData` group, the layout of VTK's `vtkHDFWriter`: the lattice's attributes
/// and its point and cell arrays shaped `(nz, ny, nx[, c])`. Twin of `_write_image`.
void vtkhdf_write_image_group(hid_t Grp, const Mesh& rMesh, int Gzip, std::pair<int, int> Version) {
    detail::LatticeSpec spec;
    if (!detail::lattice_from_mesh(rMesh, spec))
        throw WriteError(
            "meshio++: vtkhdf: ImageData is a regular lattice, and this mesh is not one: it "
            "needs exactly one hexahedron block whose points tile an axis-aligned box with "
            "uniform spacing; write it as an UnstructuredGrid instead");
    vtkhdf_write_type_and_version(Grp, "ImageData", Version);
    h5::write_attr_int_array(Grp, "WholeExtent",
                             {0, spec.mDims[0], 0, spec.mDims[1], 0, spec.mDims[2]});
    vtkhdf_put_attr_doubles(Grp, "Origin", {spec.mOrigin.begin(), spec.mOrigin.end()});
    vtkhdf_put_attr_doubles(Grp, "Spacing", {spec.mSpacing.begin(), spec.mSpacing.end()});
    vtkhdf_put_attr_doubles(Grp, "Direction", {1, 0, 0, 0, 1, 0, 0, 0, 1});
    vtkhdf_write_lattice_data(Grp, rMesh, spec.mDims, Gzip);
}

/// A `RectilinearGrid` or `StructuredGrid` group, the layout of VTK's `vtkHDFWriter`:
/// `Dimensions` (point counts), `X/Y/ZCoordinates` or `Points` shaped `(nz, ny, nx, 3)`,
/// and the arrays of an `ImageData`. Twin of `_write_structured`.
void vtkhdf_write_structured_group(hid_t Grp, const Mesh& rMesh, VtkhdfType Type, int Gzip,
                                   std::pair<int, int> Version) {
    const std::string kind = vtkhdf_type_name(Type);
    const bool rectilinear = Type == VtkhdfType::RectilinearGrid;
    std::array<std::int64_t, 3> n{};
    std::array<std::vector<double>, 3> axes;
    if (!(rectilinear ? detail::rectilinear_from_mesh(rMesh, n, axes[0], axes[1], axes[2])
                      : detail::curvilinear_from_mesh(rMesh, n)))
        throw WriteError(
            "meshio++: vtkhdf: " + kind + " needs a dense structured grid: one hexahedron block " +
            (rectilinear ? "whose points lie on strictly increasing axis-aligned planes"
                         : "annotated with field_data['meshio:structured:0'] or uniform") +
            "; write this mesh as an UnstructuredGrid instead");
    vtkhdf_write_type_and_version(Grp, kind.c_str(), Version);
    h5::write_attr_int_array(Grp, "Dimensions", {n[0], n[1], n[2]});
    if (rectilinear) {
        static constexpr const char* names[] = {"XCoordinates", "YCoordinates", "ZCoordinates"};
        for (std::size_t a = 0; a < 3; ++a) {
            NDArray values(DType::Float64, {axes[a].size()});
            std::copy(axes[a].begin(), axes[a].end(), values.As<double>());
            vtkhdf_put(Grp, names[a], values, Gzip);
        }
    } else {
        NDArray points =
            vtkhdf_points3(rMesh.Points(), rMesh.NumPoints(), rMesh.PointDim(), nullptr);
        points.Reshape({static_cast<std::size_t>(n[2]), static_cast<std::size_t>(n[1]),
                        static_cast<std::size_t>(n[0]), 3});
        vtkhdf_put(Grp, "Points", points, Gzip);
    }
    vtkhdf_write_lattice_data(Grp, rMesh, {n[0] - 1, n[1] - 1, n[2] - 1}, Gzip);
}

/// An `OverlappingAMR` group from the mesh `vtkhdf_read_amr` makes: one block of
/// hexahedra per level, finer level after coarser one, each made of boxes that keep their
/// own nodes. The blanking is not stored, a reader derives it from the boxes. Twin of
/// `_write_amr`.
void vtkhdf_write_amr_group(hid_t Grp, const Mesh& rMesh, int Gzip, std::pair<int, int> Version) {
    const detail::AmrHierarchy amr =
        detail::amr_recover(rMesh, false, "meshio++: vtkhdf: OverlappingAMR",
                            "; write the mesh as an UnstructuredGrid instead");
    vtkhdf_write_type_and_version(Grp, "OverlappingAMR", Version);
    vtkhdf_put_attr_doubles(Grp, "Origin", {amr.mOrigin.begin(), amr.mOrigin.end()});
    for (std::size_t lv = 0; lv < amr.mLevels.size(); ++lv) {
        const detail::AmrLevel& r_level = amr.mLevels[lv];
        const std::size_t first_node = amr.mFirstNode[lv];
        Hid lg = h5::create_group(Grp, "Level" + std::to_string(lv));
        vtkhdf_put_attr_doubles(lg, "Spacing", {r_level.mSpacing.begin(), r_level.mSpacing.end()});
        NDArray table(DType::Int32, {r_level.mBoxes.size(), 6});
        for (std::size_t b = 0; b < r_level.mBoxes.size(); ++b)
            for (std::size_t a = 0; a < 3; ++a) {
                table.As<std::int32_t>()[(b * 6) + (2 * a)] =
                    static_cast<std::int32_t>(r_level.mBoxes[b].mLo[a]);
                table.As<std::int32_t>()[(b * 6) + (2 * a) + 1] =
                    static_cast<std::int32_t>(r_level.mBoxes[b].mHi[a]);
            }
        vtkhdf_put(lg, "AMRBox", table, Gzip);
        Hid pd = h5::create_group(lg, "PointData");
        for (const auto& name : rMesh.PointDataNames()) {
            vtkhdf_check_name(name, "point_data");
            const NDArray& arr = rMesh.PointData(name);
            std::vector<std::size_t> shape = arr.Shape();
            const std::size_t row = arr.Nbytes() / std::max<std::size_t>(shape[0], 1);
            shape[0] = amr.mFirstNode[lv + 1] - first_node;
            const NDArray part = NDArray::MakeView(
                arr.Dtype(), shape, const_cast<std::byte*>(arr.Data()) + (first_node * row));
            vtkhdf_put(pd, name, vtkhdf_flat_view(part), Gzip);
        }
        Hid cd = h5::create_group(lg, "CellData");
        for (const auto& name : rMesh.CellDataNames()) {
            vtkhdf_check_name(name, "cell_data");
            if (name != detail::kAmrLevel && name != detail::kAmrBlanked)
                vtkhdf_put(cd, name, vtkhdf_flat_view(rMesh.CellData(name, lv)), Gzip);
        }
        const Hid fd = h5::create_group(lg, "FieldData");
    }
}

// VTKHDF's composite carving is now the shared detail::carve_by_region (roadmap
// §1.1, adopted so EnSight Gold's multi-part writer does not reimplement the same
// region-vs-block fallback). `detail::MeshPart` is VTKHDF's own former `VtkhdfPiece`
// under a shared name; `StrictNames=true, RejectSlash=true` reproduce this format's
// original behaviour exactly -- a name collision or a `/` in a region name is a
// `WriteError`, never a silent rename of an Assembly link.
using VtkhdfPiece = detail::MeshPart;

void vtkhdf_write_provenance(hid_t Root) {
    std::string provenance;
    for (const auto& line : detail::provenance_lines(detail::SlotTier::Block))
        provenance += (provenance.empty() ? "" : "\n") + line;
    if (!provenance.empty())
        h5::write_attr_string(Root, kVtkhdfProvenanceAttr, provenance);
}

std::vector<VtkhdfPiece> vtkhdf_carve(const Mesh& rMesh) {
    return detail::carve_by_region(rMesh, "vtkhdf", /*StrictNames=*/true, /*RejectSlash=*/false);
}

std::pair<int, int> vtkhdf_resolve_version(VtkhdfVersion Requested, VtkhdfType Type, bool HasPoly,
                                           bool ShareFaces = false) {
    const auto needed = vtkhdf_needed_version(Type, HasPoly, ShareFaces);
    if (Requested.mMajor == 0 && Requested.mMinor == 0)
        return std::max(needed, std::make_pair(2, 0));
    const std::pair<int, int> v{Requested.mMajor, Requested.mMinor};
    if ((v.first != 1 && v.first != 2) || v.second < 0)
        throw WriteError(
            "meshio++: vtkhdf: version must be (major, minor) with major 1 or 2, got (" +
            std::to_string(v.first) + ", " + std::to_string(v.second) + ")");
    if (v.first == 2 && v.second > kVtkhdfKnownMinor)
        throw WriteError("meshio++: vtkhdf: version " + std::to_string(v.first) + "." +
                         std::to_string(v.second) + " is newer than the 2." +
                         std::to_string(kVtkhdfKnownMinor) + " this build knows");
    if (v < needed) {
        const std::string feature = HasPoly && ShareFaces ? std::string("a shared polyhedron face")
                                    : HasPoly
                                        ? std::string("polyhedral cells")
                                        : std::string("Type '") + vtkhdf_type_name(Type) + "'";
        throw WriteError("meshio++: vtkhdf: " + feature + " needs VTKHDF " +
                         std::to_string(needed.first) + "." + std::to_string(needed.second) +
                         " or newer; version " + std::to_string(v.first) + "." +
                         std::to_string(v.second) + " cannot express it");
    }
    return v;
}

/// The root group of each piece: its name, a `/` of a hierarchical one written `__`,
/// made unique and kept off the names the layout reserves.
std::vector<std::string> vtkhdf_root_names(const std::vector<VtkhdfPiece>& rPieces) {
    std::vector<std::string> root_names(rPieces.size());
    std::set<std::string> used_root;
    for (std::size_t i = 0; i < rPieces.size(); ++i) {
        std::string gname = rPieces[i].mName;
        if (gname.find('/') != std::string::npos) {
            std::string flat;
            for (char c : gname)
                flat += (c == '/') ? "__" : std::string(1, c);
            gname = flat;
        }
        if (used_root.count(gname) != 0 || gname == "Assembly" || gname == "Steps" ||
            gname == "FieldData") {
            std::size_t suffix = 1;
            while (used_root.count(gname + "_" + std::to_string(suffix)) != 0)
                ++suffix;
            gname += "_" + std::to_string(suffix);
        }
        used_root.insert(gname);
        root_names[i] = gname;
    }
    return root_names;
}

/// The `Assembly`: a tree of groups whose soft links name the blocks.
void vtkhdf_write_assembly(hid_t Root, const Mesh& rMesh, const std::vector<VtkhdfPiece>& rPieces,
                           const std::vector<std::string>& rRootNames, bool Pdc) {
    const std::vector<std::string> empty_tree_nodes = detail::get_region_tree_nodes(rMesh);
    bool has_hierarchy = !empty_tree_nodes.empty();
    for (const auto& p : rPieces)
        if (p.mName.find('/') != std::string::npos)
            has_hierarchy = true;
    Hid assembly = h5::create_group_crt(Root, "Assembly");
    if (!has_hierarchy) {
        for (std::size_t i = 0; i < rPieces.size(); ++i) {
            const std::string target = std::string("/") + kVtkhdfRoot + "/" + rRootNames[i];
            if (Pdc) {
                Hid node = h5::create_group_crt(assembly, rPieces[i].mName);
                h5::create_soft_link(node, rPieces[i].mName, target);
            } else {
                h5::create_soft_link(assembly, rPieces[i].mName, target);
            }
        }
    } else {
        auto ensure_asm_group = [&](const std::vector<std::string>& rSegs,
                                    std::size_t Depth) -> Hid {
            hid_t cur_id = assembly.Get();
            Hid owned;
            for (std::size_t d = 0; d < Depth; ++d) {
                const std::string& seg = rSegs[d];
                Hid next = h5::exists(cur_id, seg) ? h5::open_group(cur_id, seg)
                                                   : h5::create_group_crt(cur_id, seg);
                owned = std::move(next);
                cur_id = owned.Get();
            }
            return owned;
        };
        for (std::size_t i = 0; i < rPieces.size(); ++i) {
            const std::string target = std::string("/") + kVtkhdfRoot + "/" + rRootNames[i];
            const auto segs = detail::split_region_path(rPieces[i].mName);
            if (segs.size() <= 1) {
                const std::string leaf = segs.empty() ? rRootNames[i] : segs[0];
                if (Pdc) {
                    Hid node = h5::create_group_crt(assembly, leaf);
                    h5::create_soft_link(node, leaf, target);
                } else {
                    h5::create_soft_link(assembly, leaf, target);
                }
            } else {
                Hid parent = ensure_asm_group(segs, segs.size() - 1);
                h5::create_soft_link(parent, segs.back(), target);
            }
        }
        for (const std::string& p : empty_tree_nodes) {
            const auto segs = detail::split_region_path(p);
            if (!segs.empty())
                (void)ensure_asm_group(segs, segs.size());
        }
    }
}

/// One dataset of a transient file: the path of its group, its counts and, in a
/// composite, which of the mesh's points and cells it holds.
struct VtkhdfSeriesBlock {
    std::string mPath;
    std::size_t mNumPoints = 0;
    std::size_t mNumCells = 0;
    bool mHasPoly = false;
    std::vector<std::size_t> mPoints, mCells;
};

/// A composite below `Root`: one UnstructuredGrid block per piece and the Assembly.
/// Returns what each block holds. `WithData` as in `vtkhdf_write_ug_group`.
std::vector<VtkhdfSeriesBlock> vtkhdf_write_composite(hid_t Root, const Mesh& rMesh,
                                                      VtkhdfType Type, int Gzip,
                                                      std::pair<int, int> Version, bool ShareFaces,
                                                      bool WithData) {
    std::vector<VtkhdfPiece> pieces = vtkhdf_carve(rMesh);
    vtkhdf_write_type_and_version(Root, vtkhdf_type_name(Type), Version);
    const bool pdc = Type == VtkhdfType::PartitionedDataSetCollection;
    const std::vector<std::string> root_names = vtkhdf_root_names(pieces);
    std::vector<VtkhdfSeriesBlock> blocks(pieces.size());
    for (std::size_t i = 0; i < pieces.size(); ++i) {
        // A composite's root may hold only blocks and the Assembly (vtkHDFReader reads
        // every other root group as a block and then fails), so mesh-wide field_data
        // rides on each block's own FieldData group, which the block writer does.
        Hid bg = h5::create_group_crt(Root, root_names[i]);
        if (pdc)
            h5::write_attr_int(bg, "Index", static_cast<I64>(i));
        blocks[i].mPoints = vtkhdf_write_ug_group(bg, rMesh, &pieces[i].mCells, Gzip, Version,
                                                  ShareFaces, WithData);
        blocks[i].mPath = std::string(kVtkhdfRoot) + "/" + root_names[i];
        blocks[i].mNumPoints = blocks[i].mPoints.size();
        blocks[i].mNumCells = pieces[i].mCells.size();
        blocks[i].mHasPoly = h5::exists(bg, "FaceConnectivity");
    }
    vtkhdf_write_assembly(Root, rMesh, pieces, root_names, pdc);
    for (std::size_t i = 0; i < pieces.size(); ++i)
        blocks[i].mCells = std::move(pieces[i].mCells);
    return blocks;
}

/// `BlockWriter`'s UnstructuredGrid: `vtkhdf_write_ug_group`'s datasets in its
/// order, each filled as its rows come.
class VtkhdfBlockSink final : public detail::BlockSink {
public:
    using Kind = detail::BlockSlot::Kind;

    VtkhdfBlockSink(std::string Path, const detail::BlockShell& rShell, int Gzip)
        : mPath(std::move(Path)), mrShell(rShell), mGzip(Gzip) {
        std::size_t n_cells = 0;
        for (const auto cb : rShell.CellRange()) {
            const auto vtk_type = detail::vtk_type_for_write(cb.Type());
            if (!vtk_type)
                throw WriteError("meshio++: vtkhdf: cell type '" + cb.Type() +
                                 "' has no VTK cell type id");
            mTypes.push_back(static_cast<std::uint8_t>(*vtk_type));
            n_cells += cb.NumCells();
            mNumIds += cb.NumCells() * cb.NodesPerCell();
        }
        mNumCells = n_cells;
        for (const std::string& r_name : rShell.PointDataNames())
            vtkhdf_check_name(r_name, "point_data");
        for (const std::string& r_name : rShell.CellDataNames())
            vtkhdf_check_name(r_name, "cell_data");
        for (const std::string& r_name : rShell.FieldDataNames())
            vtkhdf_check_name(r_name, "field_data");
        const detail::LibraryLock lock;
        const h5::SilenceErrors silence;
        mFile = h5::create_file(mPath);
        mRoot = h5::create_group_crt(mFile, kVtkhdfRoot);
        vtkhdf_write_type_and_version(
            mRoot, "UnstructuredGrid",
            vtkhdf_resolve_version({}, VtkhdfType::UnstructuredGrid, /*HasPoly=*/false));
        vtkhdf_put_i64(mRoot, "NumberOfPoints", {static_cast<I64>(rShell.NumPoints())}, -1);
        vtkhdf_put_i64(mRoot, "NumberOfCells", {static_cast<I64>(mNumCells)}, -1);
        vtkhdf_put_i64(mRoot, "NumberOfConnectivityIds", {static_cast<I64>(mNumIds)}, -1);
    }

    void Begin(const detail::BlockSlot& rSlot) override {
        const detail::LibraryLock lock;
        const BlockWriterHeader& h = mrShell.Header();
        if (rSlot.mKind == Kind::Points) {
            Open(mRoot, "Points", mrShell.Points().Dtype(), {mrShell.NumPoints(), 3});
        } else if (rSlot.mBlock != 0) {
            return;
        } else if (rSlot.mKind == Kind::Cells) {
            Open(mRoot, "Connectivity", DType::Int64, {mNumIds});
        } else if (rSlot.mKind == Kind::PointData) {
            if (!mPointData.Valid())
                mPointData = h5::create_group(mRoot, "PointData");
            OpenArray(mPointData, h.mPointData[rSlot.mArray], mrShell.NumPoints());
        } else {
            CellGroup();
            OpenArray(mCellData, h.mCellData[rSlot.mArray], mNumCells);
        }
    }

    void Write(const detail::BlockSlot& rSlot, const NDArray& rRows) override {
        const detail::LibraryLock lock;
        const std::size_t n = rRows.Shape()[0];
        if (rSlot.mKind == Kind::Points) {
            const NDArray xyz = vtkhdf_points3(rRows, n, mrShell.PointDim(), nullptr);
            mStream.Append(xyz.Data(), n);
        } else if (rSlot.mKind == Kind::Cells) {
            const std::size_t k = mrShell.Cells(rSlot.mBlock).NodesPerCell();
            const std::vector<int> order =
                detail::vtk_order_for_write(mrShell.Cells(rSlot.mBlock).Type());
            const detail::Int64View conn(rRows);
            I64Vec ids(n * k);
            parallel_for_bw(ids.size(), [&](std::size_t i) {
                const std::size_t j = i % k;
                ids[i] = conn[i - j + (order.empty() ? j : static_cast<std::size_t>(order[j]))];
            });
            mStream.Append(ids.data(), ids.size());
        } else {
            mStream.Append(rRows.Data(), n);
        }
    }

    void End(const detail::BlockSlot& rSlot) override {
        const bool cells = rSlot.mKind == Kind::Cells;
        if ((cells || rSlot.mKind == Kind::CellData) && rSlot.mBlock + 1 < mrShell.NumCellBlocks())
            return;
        const detail::LibraryLock lock;
        mStream.Finish();
        if (rSlot.mKind == Kind::Points && mrShell.NumCellBlocks() == 0) {
            Open(mRoot, "Connectivity", DType::Int64, {0});
            mStream.Finish();
            OffsetsAndTypes();
        }
        if (cells)
            OffsetsAndTypes();
    }

    void Finish() override {
        const detail::LibraryLock lock;
        CellGroup();
        {
            const Hid field = h5::create_group(mRoot, "FieldData");
            for (const std::string& r_name : mrShell.FieldDataNames())
                vtkhdf_put(field, r_name, vtkhdf_flat_view(mrShell.FieldData(r_name)), mGzip);
            vtkhdf_write_provenance(mRoot);
        }
        h5::flush_file(mFile);
        Close();
    }

    void Abandon() noexcept override {
        const detail::LibraryLock lock;
        mStream = h5::RowStream();
        Close();
        std::error_code ignored;
        std::filesystem::remove(mPath, ignored);
    }

private:
    void Close() {
        mCellData.Reset();
        mPointData.Reset();
        mRoot.Reset();
        mFile.Reset();
    }

    /// The two groups exist, in this order, whether or not they hold anything.
    void CellGroup() {
        if (!mPointData.Valid())
            mPointData = h5::create_group(mRoot, "PointData");
        if (!mCellData.Valid())
            mCellData = h5::create_group(mRoot, "CellData");
    }

    void Open(hid_t Loc, const std::string& rName, DType Dt,
              const std::vector<std::size_t>& rShape) {
        std::size_t bytes = dtype_size(Dt);
        for (const std::size_t extent : rShape)
            bytes *= extent;
        mStream = h5::RowStream(Loc, rName, Dt, rShape, bytes >= kVtkhdfGzipMinBytes ? mGzip : -1);
    }

    /// `vtkhdf_flat_view`'s shape: trailing dimensions folded into columns.
    void OpenArray(hid_t Loc, const BlockWriterArray& rArray, std::size_t NumRows) {
        std::vector<std::size_t> shape{NumRows};
        for (const std::size_t extent : rArray.mRowShape) {
            if (shape.size() < 2)
                shape.push_back(1);
            shape[1] *= extent;
        }
        Open(Loc, rArray.mName, rArray.mDtype, shape);
    }

    void OffsetsAndTypes() {
        constexpr std::size_t window = detail::kBlockWindowBytes / sizeof(I64);
        Open(mRoot, "Offsets", DType::Int64, {mNumCells + 1});
        I64 end = 0;
        mStream.Append(&end, 1);
        I64Vec ends;
        for (const auto cb : mrShell.CellRange()) {
            const auto k = static_cast<I64>(cb.NodesPerCell());
            for (std::size_t r = 0; r < cb.NumCells(); r += window) {
                ends.resize(std::min(window, cb.NumCells() - r));
                for (I64& v : ends)
                    v = end += k;
                mStream.Append(ends.data(), ends.size());
            }
        }
        mStream.Finish();
        Open(mRoot, "Types", DType::UInt8, {mNumCells});
        std::vector<std::uint8_t> types;
        for (std::size_t b = 0; b < mrShell.NumCellBlocks(); ++b) {
            const std::size_t n = mrShell.Cells(b).NumCells();
            for (std::size_t r = 0; r < n; r += window) {
                types.assign(std::min(window, n - r), mTypes[b]);
                mStream.Append(types.data(), types.size());
            }
        }
        mStream.Finish();
    }

    std::string mPath;
    const detail::BlockShell& mrShell;
    int mGzip;
    std::vector<std::uint8_t> mTypes;  ///< the VTK type of each block
    std::size_t mNumCells = 0, mNumIds = 0;
    Hid mFile, mRoot, mPointData, mCellData;
    h5::RowStream mStream;
};

}  // namespace

// ---------------------------------------------------------------------------
// public API
// ---------------------------------------------------------------------------
void write_vtkhdf(const std::string& rPath, const Mesh& rMesh, int GzipLevel, VtkhdfType Type,
                  VtkhdfVersion Version, bool ShareFaces) {
    detail::LibraryLock lock;
    if (GzipLevel > 9)
        throw WriteError("meshio++: vtkhdf: gzip level must be 0-9");
    bool has_poly = false;
    for (const auto cb : rMesh.CellRange())
        has_poly = has_poly || cb.IsPolyhedron();
    const auto ver = vtkhdf_resolve_version(Version, Type, has_poly, ShareFaces);

    h5::SilenceErrors silence;
    Hid f = h5::create_file(rPath);
    Hid root = h5::create_group_crt(f, kVtkhdfRoot);
    if (Type == VtkhdfType::UnstructuredGrid) {
        vtkhdf_write_ug_group(root, rMesh, nullptr, GzipLevel, ver, ShareFaces);
    } else if (Type == VtkhdfType::PolyData) {
        vtkhdf_write_polydata_group(root, rMesh, GzipLevel, ver);
    } else if (Type == VtkhdfType::ImageData) {
        vtkhdf_write_image_group(root, rMesh, GzipLevel, ver);
    } else if (Type == VtkhdfType::RectilinearGrid || Type == VtkhdfType::StructuredGrid) {
        vtkhdf_write_structured_group(root, rMesh, Type, GzipLevel, ver);
    } else if (Type == VtkhdfType::OverlappingAMR) {
        vtkhdf_write_amr_group(root, rMesh, GzipLevel, ver);
    } else {
        vtkhdf_write_composite(root, rMesh, Type, GzipLevel, ver, ShareFaces, /*WithData=*/true);
    }
    vtkhdf_write_provenance(root);
}

std::unique_ptr<detail::BlockSink> detail::make_vtkhdf_block_sink(const std::string& rPath,
                                                                  const BlockShell& rShell,
                                                                  int GzipLevel) {
    return std::make_unique<VtkhdfBlockSink>(rPath, rShell, GzipLevel);
}

Mesh read_vtkhdf(const std::string& rPath) {
    return read_vtkhdf(rPath, ReadOptions{});
}

namespace {

// A floating-point attribute of any length, as doubles (`h5::` has integer and string readers
// only).
std::vector<double> vtkhdf_attr_doubles(hid_t Loc, const char* pName) {
    if (!h5::has_attr(Loc, pName))
        throw ReadError(std::string("meshio++: vtkhdf: ImageData has no ") + pName + " attribute");
    Hid attr(H5Aopen(Loc, pName, H5P_DEFAULT), H5Aclose);
    Hid space(H5Aget_space(attr), H5Sclose);
    const hssize_t n = H5Sget_simple_extent_npoints(space);
    std::vector<double> out(static_cast<std::size_t>(std::max<hssize_t>(n, 0)));
    if (!out.empty() && H5Aread(attr, H5T_NATIVE_DOUBLE, out.data()) < 0)
        throw ReadError(std::string("meshio++: vtkhdf: cannot read the ") + pName + " attribute");
    return out;
}

// An `ImageData` file as its lattice: the points (x fastest, at `Origin + Direction *
// (Spacing * index)`), the hexahedra (quads or lines when a direction has one point) and the
// `PointData`/`CellData` datasets, one row per point or cell. A transient file (a `Steps`
// group, as VTK's `vtkHDFWriter` writes one) stacks the images of a temporal array on a
// leading axis, `Steps/<Point|Cell>DataOffsets/<name>` giving each step's image; an array
// without offsets is static. The twin of the Python `_read_image_data`.
// The points and point counts of a `StructuredGrid` (`Points` shaped `(nk, nj, ni, 3)`) or
// `RectilinearGrid` (`X/Y/ZCoordinates`) group, whose `Dimensions` attribute holds the
// point counts, as VTK's `vtkHDFWriter` writes them. In a transient file
// `Steps/<X|Y|Z>CoordinatesOffsets` names step `K`'s first value and `Steps/PointOffsets`
// its entry of the leading axis `Points` then has; without them the geometry is static.
// Twin of `_structured_points`.
NDArray vtkhdf_structured_points(hid_t Root, const std::string& rKind, const VtkhdfSteps& rSteps,
                                 std::size_t K, std::array<std::int64_t, 3>& rN) {
    const auto rows = [&](const std::string& rName, I64 Start, std::size_t Count) {
        const std::size_t first = vtkhdf_to_size(Start, "step offset");
        const std::size_t have = h5::dataset_shape(Root, rName)[0];
        if (first > have || Count > have - first)
            throw ReadError("meshio++: vtkhdf: " + rName + " holds " + std::to_string(have) +
                            " rows; this step needs rows [" + std::to_string(first) + ", " +
                            std::to_string(first + Count) + ")");
        return h5::read_dataset_rows(Root, rName, first, Count);
    };
    if (!h5::has_attr(Root, "Dimensions"))
        throw ReadError("meshio++: vtkhdf: " + rKind + " has no Dimensions attribute");
    const std::vector<std::int64_t> dims = h5::read_attr_int_array(Root, "Dimensions");
    if (dims.size() != 3 || *std::min_element(dims.begin(), dims.end()) < 1)
        throw ReadError("meshio++: vtkhdf: Dimensions needs three positive integers");
    rN = {dims[0], dims[1], dims[2]};
    const auto num_points = static_cast<std::size_t>(dims[0] * dims[1] * dims[2]);
    NDArray pts(DType::Float64, {num_points, 3});
    double* pp = pts.As<double>();
    if (rKind == "StructuredGrid") {
        if (!h5::exists(Root, "Points"))
            throw ReadError("meshio++: vtkhdf: StructuredGrid has no Points dataset");
        const NDArray raw = h5::dataset_shape(Root, "Points").size() == 5
                                ? rows("Points", rSteps.Scalar("PointOffsets", K).value_or(0), 1)
                                : h5::read_dataset(Root, "Points");
        if (raw.Size() != num_points * 3)
            throw ReadError("meshio++: vtkhdf: Points holds " + std::to_string(raw.Size() / 3) +
                            " points, not the " + std::to_string(num_points) + " of Dimensions");
        const detail::DoubleView view(raw);
        for (std::size_t i = 0; i < num_points * 3; ++i)
            pp[i] = view[i];
        return pts;
    }
    std::array<std::vector<double>, 3> axes;
    static constexpr const char* axis_names[] = {"XCoordinates", "YCoordinates", "ZCoordinates"};
    for (std::size_t a = 0; a < 3; ++a) {
        if (!h5::exists(Root, axis_names[a]))
            throw ReadError(std::string("meshio++: vtkhdf: RectilinearGrid has no ") +
                            axis_names[a] + " dataset");
        const auto start = rSteps.Scalar(std::string(axis_names[a]) + "Offsets", K);
        const NDArray raw = start && h5::dataset_shape(Root, axis_names[a]).size() == 1
                                ? rows(axis_names[a], *start, static_cast<std::size_t>(rN[a]))
                                : h5::read_dataset(Root, axis_names[a]);
        if (raw.Size() != static_cast<std::size_t>(rN[a]))
            throw ReadError(std::string("meshio++: vtkhdf: ") + axis_names[a] + " holds " +
                            std::to_string(raw.Size()) + " values, not " + std::to_string(rN[a]));
        const detail::DoubleView view(raw);
        for (std::size_t i = 0; i < raw.Size(); ++i)
            axes[a].push_back(view[i]);
    }
    std::size_t at = 0;
    for (std::int64_t k = 0; k < rN[2]; ++k)
        for (std::int64_t j = 0; j < rN[1]; ++j)
            for (std::int64_t i = 0; i < rN[0]; ++i, ++at) {
                pp[(at * 3) + 0] = axes[0][static_cast<std::size_t>(i)];
                pp[(at * 3) + 1] = axes[1][static_cast<std::size_t>(j)];
                pp[(at * 3) + 2] = axes[2][static_cast<std::size_t>(k)];
            }
    return pts;
}

bool vtkhdf_rows_fit(I64 Start, std::size_t Count, std::size_t Total) {
    return Start >= 0 && Count <= Total && static_cast<std::size_t>(Start) <= Total - Count;
}

// An `OverlappingAMR` file, as vtkHDFReader reads it: per `Level<k>` group its `Spacing`
// and `AMRBox` rows (`ilo ihi jlo jhi klo khi` in that level's cell indices), each box a
// lattice at `Origin + lo * Spacing` with its own nodes, and the level's arrays
// concatenated box after box. One block per level, `vtkhdf:amr:level` per cell and the
// `vtkhdf:amr:blanked` mask (uint8) of the cells a finer level's box covers. A transient
// file names each step's boxes and rows in `Steps/Level<k>`, and may have fewer levels at
// one step than at another. Twin of the Python `_read_amr`.
Mesh vtkhdf_read_amr(hid_t Root, const ReadOptions& rOpts) {
    const VtkhdfSteps steps(Root);
    const std::size_t step = rOpts.ResolveTimeStep(steps.Count());
    if (!h5::has_attr(Root, "Origin"))
        throw ReadError("meshio++: vtkhdf: OverlappingAMR has no Origin attribute");
    const std::vector<double> origin = vtkhdf_attr_doubles(Root, "Origin");
    std::vector<detail::AmrLevel> levels;
    std::vector<VtkhdfSteps> tables;
    double num_nodes = 0;
    while (h5::exists(Root, "Level" + std::to_string(levels.size()))) {
        detail::AmrLevel lv;
        const std::string level_name = "Level" + std::to_string(levels.size());
        h5::Hid g = h5::open_group(Root, level_name);
        if (!h5::has_attr(g, "Spacing") || !h5::exists(g, "AMRBox"))
            throw ReadError("meshio++: vtkhdf: " + level_name +
                            " needs a Spacing attribute and an AMRBox dataset");
        const std::vector<double> spacing = vtkhdf_attr_doubles(g, "Spacing");
        const NDArray raw = h5::read_dataset(g, "AMRBox");
        if (raw.Size() % 6 != 0 || spacing.size() != 3)
            throw ReadError("meshio++: vtkhdf: " + level_name + "/AMRBox is not a multiple of 6");
        std::copy(spacing.begin(), spacing.end(), lv.mSpacing.begin());
        std::size_t first_box = 0, end_box = raw.Size() / 6;
        VtkhdfSteps offsets = steps.Level(levels.size());
        if (steps.Transient()) {
            // The specification's prose has the plural names, vtkHDFReader the others.
            auto first = offsets.Scalar("AMRBoxOffset", step);
            if (!first)
                first = offsets.Scalar("AMRBoxOffsets", step);
            auto count = offsets.Scalar("NumberOfAMRBox", step);
            if (!count)
                count = offsets.Scalar("NumberOfAMRBoxes", step);
            const I64 total = static_cast<I64>(end_box);
            if (!first || !count || *first < 0 || *count > total || *first > total - *count)
                throw ReadError("meshio++: vtkhdf: Steps/" + level_name +
                                " does not name the boxes of step " + std::to_string(step));
            if (*count <= 0)
                break;
            first_box = static_cast<std::size_t>(*first);
            end_box = first_box + static_cast<std::size_t>(*count);
        }
        for (std::size_t b = first_box; b < end_box; ++b) {
            detail::AmrBox box;
            double nodes = 1;
            for (std::size_t a = 0; a < 3; ++a) {
                box.mLo[a] = detail::read_int(raw, (b * 6) + (2 * a));
                box.mHi[a] = detail::read_int(raw, (b * 6) + (2 * a) + 1);
                nodes *= static_cast<double>(box.Cells(a)) + 1;
            }
            num_nodes += nodes;
            lv.mBoxes.push_back(box);
        }
        levels.push_back(std::move(lv));
        tables.push_back(std::move(offsets));
    }
    if (levels.empty() || origin.size() != 3)
        throw ReadError("meshio++: vtkhdf: OverlappingAMR has no Level0 or no Origin");
    if (num_nodes > 1e12)
        throw ReadError("meshio++: vtkhdf: the boxes of an OverlappingAMR are damaged");

    Mesh mesh;
    NDArray points;
    std::vector<detail::AmrBlock> blocks;
    const std::size_t built =
        detail::amr_build({origin[0], origin[1], origin[2]}, levels, points, blocks);
    if (built < levels.size())
        throw ReadError("meshio++: vtkhdf: Level" + std::to_string(built) +
                        " mixes boxes of different dimensions");
    std::vector<NDArray> level_of, blanked;
    std::map<std::string, std::map<std::size_t, NDArray>> point_arrays, cell_arrays;
    mesh.AssignPoints(std::move(points));
    for (std::size_t li = 0; li < levels.size(); ++li) {
        detail::AmrBlock& r_block = blocks[li];
        mesh.AddCellBlock(r_block.mType, std::move(r_block.mConn));
        NDArray lvl(DType::Int64, {r_block.mNumCells});
        std::fill_n(lvl.As<std::int64_t>(), r_block.mNumCells, static_cast<std::int64_t>(li));
        level_of.push_back(std::move(lvl));
        NDArray bl(DType::UInt8, {r_block.mBlanked.size()});
        std::copy(r_block.mBlanked.begin(), r_block.mBlanked.end(), bl.As<std::uint8_t>());
        blanked.push_back(std::move(bl));
        const std::string level_name = "Level" + std::to_string(li);
        h5::Hid g = h5::open_group(Root, level_name);
        for (const auto& [group, rows] :
             {std::make_pair(std::string("PointData"), r_block.mNumNodes),
              std::make_pair(std::string("CellData"), r_block.mNumCells)}) {
            if (!rOpts.WantsAnyData() || !h5::exists(g, group))
                continue;
            for (const auto& name : vtkhdf_dataset_names(g, group)) {
                if (!rOpts.WantsArray(name))
                    continue;
                const std::string path = group + "/" + name;
                const auto start =
                    tables[li].DataStart(group == "PointData" ? "Point" : "Cell", name, step);
                NDArray data =
                    !start ? h5::read_dataset(g, path)
                    : vtkhdf_rows_fit(*start, rows, h5::dataset_num_rows(g, path))
                        ? h5::read_dataset_rows(g, path, static_cast<std::size_t>(*start), rows)
                        : NDArray();
                if (data.Shape().empty() || data.Shape()[0] != rows)
                    throw ReadError(std::string("meshio++: vtkhdf: ")
                                        .append(level_name)
                                        .append("/")
                                        .append(group)
                                        .append("/")
                                        .append(name)
                                        .append(" does not hold a value per ")
                                        .append(group == "PointData" ? "node" : "cell")
                                        .append(" of its boxes"));
                (group == "PointData" ? point_arrays : cell_arrays)[name].emplace(li,
                                                                                  std::move(data));
            }
        }
    }
    const auto fill = [](std::map<std::size_t, NDArray>& rPer, std::size_t L, std::size_t Rows) {
        auto it = rPer.find(L);
        if (it != rPer.end())
            return std::move(it->second);
        const NDArray& like = rPer.begin()->second;
        std::vector<std::size_t> shape = like.Shape();
        shape[0] = Rows;
        return NDArray(like.Dtype(), shape);
    };
    for (auto& [name, per] : point_arrays) {
        std::vector<NDArray> parts;
        parts.reserve(levels.size());
        for (std::size_t li = 0; li < levels.size(); ++li)
            parts.push_back(fill(per, li, blocks[li].mNumNodes));
        std::vector<const NDArray*> ptrs;
        ptrs.reserve(parts.size());
        for (const NDArray& p : parts)
            ptrs.push_back(&p);
        mesh.AddPointData(name, vtkhdf_concat_rows(ptrs, name));
    }
    for (auto& [name, per] : cell_arrays) {
        std::vector<NDArray> parts;
        parts.reserve(levels.size());
        for (std::size_t li = 0; li < levels.size(); ++li)
            parts.push_back(fill(per, li, blocks[li].mNumCells));
        mesh.AddCellData(name, std::move(parts));
    }
    if (rOpts.WantsAnyData() && rOpts.WantsArray(detail::kAmrLevel))
        mesh.AddCellData(detail::kAmrLevel, std::move(level_of));
    if (rOpts.WantsAnyData() && rOpts.WantsArray(detail::kAmrBlanked))
        mesh.AddCellData(detail::kAmrBlanked, std::move(blanked));
    if (const auto t = steps.Time(step)) {
        NDArray time(DType::Float64, {1});
        time.As<double>()[0] = *t;
        mesh.AddFieldData(kSequenceTimeKey, std::move(time));
    }
    return mesh;
}

Mesh vtkhdf_read_image_data(hid_t Root, const ReadOptions& rOpts, const std::string& rKind) {
    const VtkhdfSteps steps(Root);
    const bool transient = steps.Transient();
    const std::size_t step = rOpts.ResolveTimeStep(steps.Count());
    std::int64_t ni = 0, nj = 0, nk = 0;
    NDArray pts;
    if (rKind != "ImageData") {
        std::array<std::int64_t, 3> n{};
        pts = vtkhdf_structured_points(Root, rKind, steps, step, n);
        ni = n[0];
        nj = n[1];
        nk = n[2];
    } else {
        if (!h5::has_attr(Root, "WholeExtent"))
            throw ReadError("meshio++: vtkhdf: ImageData has no WholeExtent attribute");
        const std::vector<std::int64_t> ext = h5::read_attr_int_array(Root, "WholeExtent");
        if (ext.size() != 6)
            throw ReadError("meshio++: vtkhdf: WholeExtent needs six integers");
        const std::vector<double> origin = vtkhdf_attr_doubles(Root, "Origin");
        const std::vector<double> spacing = vtkhdf_attr_doubles(Root, "Spacing");
        if (origin.size() != 3 || spacing.size() != 3)
            throw ReadError("meshio++: vtkhdf: Origin and Spacing need three numbers");
        std::vector<double> dir = {1, 0, 0, 0, 1, 0, 0, 0, 1};
        if (h5::has_attr(Root, "Direction")) {
            dir = vtkhdf_attr_doubles(Root, "Direction");
            if (dir.size() != 9)
                throw ReadError("meshio++: vtkhdf: Direction needs nine numbers");
        }
        ni = ext[1] - ext[0] + 1;
        nj = ext[3] - ext[2] + 1;
        nk = ext[5] - ext[4] + 1;
        if (ni < 1 || nj < 1 || nk < 1)
            throw ReadError("meshio++: vtkhdf: WholeExtent holds no points");
        pts = NDArray(DType::Float64, {static_cast<std::size_t>(ni * nj * nk), 3});
        double* pp = pts.As<double>();
        std::size_t at = 0;
        for (std::int64_t k = 0; k < nk; ++k)
            for (std::int64_t j = 0; j < nj; ++j)
                for (std::int64_t i = 0; i < ni; ++i, ++at) {
                    const double idx[3] = {static_cast<double>(ext[0] + i) * spacing[0],
                                           static_cast<double>(ext[2] + j) * spacing[1],
                                           static_cast<double>(ext[4] + k) * spacing[2]};
                    for (std::size_t r = 0; r < 3; ++r)
                        pp[at * 3 + r] = origin[r] + dir[r * 3] * idx[0] + dir[r * 3 + 1] * idx[1] +
                                         dir[r * 3 + 2] * idx[2];
                }
    }
    const std::size_t num_points = static_cast<std::size_t>(ni * nj * nk);
    Mesh mesh;
    mesh.AssignPoints(std::move(pts));
    std::string type;
    std::vector<std::int64_t> lattice;
    std::size_t npc = 0;
    detail::lattice_cells(ni, nj, nk, type, lattice, npc);
    const std::size_t num_cells = lattice.size() / npc;
    if (num_cells > 0) {
        NDArray conn = NDArray::Uninit(DType::Int64, {num_cells, npc});
        std::memcpy(conn.Data(), lattice.data(), lattice.size() * sizeof(std::int64_t));
        mesh.AddCellBlock(type, std::move(conn));
        detail::set_structured_dims(mesh, 0, static_cast<std::int64_t>(ni),
                                    static_cast<std::int64_t>(nj), static_cast<std::int64_t>(nk));
    }
    const auto add = [&](const char* pGroup, std::size_t Rows, bool Point) {
        if (!rOpts.WantsAnyData())
            return;
        for (const auto& name : vtkhdf_dataset_names(Root, pGroup)) {
            if (!rOpts.WantsArray(name))
                continue;
            h5::Hid g = h5::open_group(Root, pGroup);
            NDArray data = h5::read_dataset(g, name);
            const std::string offsets = std::string(Point ? "Point" : "Cell") + "DataOffsets";
            if (transient && h5::exists(Root, "Steps/" + offsets + "/" + name)) {
                // This step's image off the leading (time) axis.
                h5::Hid table = h5::open_group(Root, "Steps/" + offsets);
                const NDArray starts = h5::read_dataset(table, name);
                const std::size_t images = data.Shape().empty() ? 0 : data.Shape()[0];
                if (step >= starts.Size() || images == 0)
                    throw ReadError(std::string("meshio++: vtkhdf: Steps/")
                                        .append(offsets)
                                        .append("/")
                                        .append(name)
                                        .append(" has no entry for step ")
                                        .append(std::to_string(step)));
                const std::int64_t first = detail::read_int(starts, step);
                if (first < 0 || static_cast<std::size_t>(first) >= images)
                    throw ReadError(std::string("meshio++: vtkhdf: Steps/")
                                        .append(offsets)
                                        .append("/")
                                        .append(name)
                                        .append(" points outside its dataset"));
                const std::size_t bytes = data.Nbytes() / images;
                NDArray one = NDArray::Uninit(data.Dtype(), {bytes / dtype_size(data.Dtype())});
                std::memcpy(one.Data(), data.Data() + (static_cast<std::size_t>(first) * bytes),
                            bytes);
                data = std::move(one);
            }
            if (Rows == 0 || data.Size() % Rows != 0)
                throw ReadError(std::string("meshio++: vtkhdf: ") + pGroup + "/" + name +
                                " does not hold " + std::to_string(Rows) + " values");
            const std::size_t width = data.Size() / Rows;
            data.Reshape(width == 1 ? std::vector<std::size_t>{Rows}
                                    : std::vector<std::size_t>{Rows, width});
            if (Point)
                mesh.AddPointData(name, std::move(data));
            else
                mesh.AddCellData(name, std::vector<NDArray>{std::move(data)});
        }
    };
    add("PointData", num_points, true);
    if (num_cells > 0)
        add("CellData", num_cells, false);
    VtkhdfLeaf fields;
    vtkhdf_read_field_data(Root, steps, step, rOpts, fields);
    for (auto& kv : fields.mFieldData)
        mesh.AddFieldData(kv.first, std::move(kv.second));
    if (const auto t = steps.Time(step)) {
        NDArray time(DType::Float64, {1});
        time.As<double>()[0] = *t;
        mesh.AddFieldData(kSequenceTimeKey, std::move(time));
    }
    return mesh;
}

}  // namespace

Mesh read_vtkhdf(const std::string& rPath, const ReadOptions& rOpts) {
    detail::LibraryLock lock;
    h5::SilenceErrors silence;
    Hid root;
    std::string kind;
    Hid f = vtkhdf_open(rPath, root, kind);
    if (vtkhdf_is_composite(kind))
        return vtkhdf_read_composite(root, kind, rOpts);
    if (vtkhdf_is_lattice(kind))
        return vtkhdf_read_image_data(root, rOpts, kind);
    if (kind == "Table")
        return vtkhdf_read_table(root, rOpts);
    if (kind == "OverlappingAMR")
        return vtkhdf_read_amr(root, rOpts);
    if (!vtkhdf_is_leaf(kind))
        throw ReadError("meshio++: vtkhdf: Type '" + kind +
                        "' is not supported; this build reads UnstructuredGrid, PolyData, "
                        "PartitionedDataSetCollection, MultiBlockDataSet");
    const VtkhdfSteps steps(root);
    const std::size_t k = rOpts.ResolveTimeStep(steps.Count());
    const std::size_t nparts = steps.Parts(k, vtkhdf_ints(root, "NumberOfPoints").size()).second;
    std::int64_t only = -1;
    if (rOpts.mPieceSet) {
        only = static_cast<std::int64_t>(rOpts.ResolvePiece(nparts));
    }
    VtkhdfLeaf leaf = vtkhdf_read_leaf(root, kind, steps, k, only, rOpts);
    std::vector<std::string> names;
    if (only < 0 && nparts > 1)
        for (std::size_t j = 0; j < nparts; ++j)
            names.push_back("piece_" + std::to_string(j));
    // The mesh is assembled from the arrays read above with no library call, so the
    // lock is given up for it (roadmap 5.8.2); `f` and `root` close after it is
    // taken back.
    const detail::LibraryUnlock unlock;
    return vtkhdf_assemble(leaf, rOpts, names);
}

MeshMetadata read_vtkhdf_metadata(const std::string& rPath, const ReadOptions& rOpts) {
    detail::LibraryLock lock;
    h5::SilenceErrors silence;
    Hid root;
    std::string kind;
    Hid f = vtkhdf_open(rPath, root, kind);
    std::vector<double> times;
    if (vtkhdf_is_leaf(kind) || vtkhdf_is_lattice(kind) || kind == "Table" ||
        kind == "OverlappingAMR")
        times = VtkhdfSteps(root).Values();
    else if (vtkhdf_is_composite(kind))
        (void)vtkhdf_composite_steps(vtkhdf_composite_blocks(root, kind, nullptr), &times);

    MeshMetadata meta;
    bool native = false;
    if (kind == "UnstructuredGrid") {
        const VtkhdfSteps steps(root);
        const std::size_t k = rOpts.ResolveTimeStep(steps.Count());
        const I64Vec npts_all = vtkhdf_ints(root, "NumberOfPoints");
        const auto [part0, nparts] = steps.Parts(k, npts_all.size());
        const I64Vec ncells_all = vtkhdf_ints(root, "NumberOfCells");
        const I64 c0 = steps.Scalar("CellOffsets", k).value_or(vtkhdf_sum(ncells_all, 0, part0));
        const I64 n_cells = vtkhdf_sum(ncells_all, part0, part0 + nparts);
        const I64Vec types = vtkhdf_int_rows(root, "Types", static_cast<std::size_t>(c0),
                                             static_cast<std::size_t>(n_cells));
        // Polyhedra bucket by node count (needs the faces) and variable-size types need
        // the offsets: both are answered by a full read instead.
        const bool has_poly =
            std::find(types.begin(), types.end(), kVtkhdfPolyhedron) != types.end();
        if (!has_poly && !detail::cells_need_offsets(types)) {
            native = true;
            meta.mNumPoints = static_cast<std::size_t>(vtkhdf_sum(npts_all, part0, part0 + nparts));
            const auto shape = h5::dataset_shape(root, "Points");
            meta.mPointDim = shape.size() > 1 ? shape[1] : 3;
            meta.mCellBlocks = detail::summarize_cells({}, types);
            meta.mPointDataNames = vtkhdf_dataset_names(root, "PointData");
            meta.mCellDataNames = vtkhdf_dataset_names(root, "CellData");
            meta.mFieldDataNames = vtkhdf_dataset_names(root, "FieldData");
            meta.mHasBBox = false;
            meta.mFellBackToFullRead = false;
        }
    }
    if (!native) {
        meta = metadata_from_mesh(read_vtkhdf(rPath, rOpts));
        meta.mFellBackToFullRead = true;
    }
    meta.mTimeValues = times;
    meta.mFormat = "vtkhdf";
    return meta;
}

// ---------------------------------------------------------------------------
// transient writer
// ---------------------------------------------------------------------------
namespace {

void vtkhdf_set_int_attr(hid_t Loc, const char* pName, I64 Value) {
    if (h5::has_attr(Loc, pName))
        H5Adelete(Loc, pName);
    h5::write_attr_int(Loc, pName, Value);
}

using VtkhdfSeriesInfo = std::pair<DType, std::vector<std::size_t>>;  // dtype, trailing dims
using VtkhdfSeriesArray = std::pair<std::string, NDArray>;

/// Fold trailing dimensions into columns so the array is rank <= 2 (owning arrays only).
void vtkhdf_fold_to_rank2(NDArray& rArr) {
    if (rArr.Shape().size() <= 2)
        return;
    std::size_t rest = 1;
    for (std::size_t i = 1; i < rArr.Shape().size(); ++i)
        rest *= rArr.Shape()[i];
    rArr.Reshape({rArr.Shape()[0], rest});
}

VtkhdfSeriesInfo vtkhdf_series_info(const NDArray& rArr) {
    return {rArr.Dtype(), rArr.Shape().size() >= 2 ? std::vector<std::size_t>{detail::cols(rArr)}
                                                   : std::vector<std::size_t>{}};
}

/// One step's rows per chunk: the natural unit of "random access per step", capped so a
/// huge mesh does not get a multi-hundred-megabyte chunk.
std::size_t vtkhdf_series_chunk_rows(std::size_t Rows, const VtkhdfSeriesInfo& rInfo) {
    std::size_t row_elems = 1;
    for (std::size_t e : rInfo.second)
        row_elems *= e;
    const std::size_t row_bytes = std::max<std::size_t>(1, row_elems * dtype_size(rInfo.first));
    const std::size_t cap = std::max<std::size_t>(1, (std::size_t{4} << 20) / row_bytes);
    return std::max<std::size_t>(1, std::min(Rows, cap));
}

NDArray vtkhdf_series_scalar(I64 V) {
    NDArray a = NDArray::Uninit(DType::Int64, {1});
    a.As<I64>()[0] = V;
    return a;
}

NDArray vtkhdf_series_named(const VtkhdfTimeSeriesWriter::NamedArray& rArr, std::size_t Rows,
                            const char* pWhat) {
    if (rArr.mNumComponents == 0 || rArr.mValues.size() != Rows * rArr.mNumComponents)
        throw WriteError(std::string("meshio++: vtkhdf: ") + pWhat + " '" + rArr.mName +
                         "' holds " + std::to_string(rArr.mValues.size()) + " values; " +
                         std::to_string(Rows) + " x " + std::to_string(rArr.mNumComponents) +
                         " are required");
    NDArray a =
        NDArray::Uninit(DType::Float64, rArr.mNumComponents == 1
                                            ? std::vector<std::size_t>{Rows}
                                            : std::vector<std::size_t>{Rows, rArr.mNumComponents});
    if (!rArr.mValues.empty())
        std::memcpy(a.Data(), rArr.mValues.data(), rArr.mValues.size() * sizeof(double));
    return a;
}

}  // namespace

struct VtkhdfTimeSeriesWriter::Impl {
    Hid mFile;
    std::string mPath;
    int mGzip = -1;
    bool mFinalized = false;
    bool mAutoFlush = true;
    bool mGeometry = false;
    bool mAdopted = false;  // the grid came from an existing file (Append)
    bool mNamesFixed = false;
    VtkhdfType mType = VtkhdfType::UnstructuredGrid;
    std::vector<VtkhdfSeriesBlock> mBlocks;  // one, the whole mesh, unless a composite
    std::size_t mNumPoints = 0;              // of the mesh, not of a block
    std::size_t mNumCells = 0;
    std::size_t mNumSteps = 0;
    std::map<std::string, VtkhdfSeriesInfo> mPointInfo, mCellInfo, mFieldInfo;
    std::map<std::string, I64> mFieldTuples;  // tuples written so far, per field array

    Hid Root() const { return h5::open_group(mFile, kVtkhdfRoot); }
    bool IsComposite() const { return mType != VtkhdfType::UnstructuredGrid; }

    void Flush() {
        if (mFile.Valid() && H5Fflush(mFile, H5F_SCOPE_GLOBAL) < 0)
            throw WriteError("meshio++: vtkhdf: could not flush '" + mPath + "'");
    }

    void OpenExisting() {
        mFile = Hid(H5Fopen(mPath.c_str(), H5F_ACC_RDWR, H5P_DEFAULT), H5Fclose);
        if (!mFile.Valid())
            throw WriteError("meshio++: vtkhdf: cannot open '" + mPath + "' to append to it");
        const std::string why =
            "meshio++: vtkhdf: '" + mPath + "' is not a transient series this writer can continue";
        if (!h5::exists(mFile, kVtkhdfRoot))
            throw WriteError(why);
        Hid root = Root();
        const std::string kind =
            h5::has_attr(root, "Type") ? h5::read_attr_string(root, "Type") : std::string();
        bool known = false;
        for (const VtkhdfType type :
             {VtkhdfType::UnstructuredGrid, VtkhdfType::PartitionedDataSetCollection,
              VtkhdfType::MultiBlockDataSet})
            if (kind == vtkhdf_type_name(type)) {
                mType = type;
                known = true;
            }
        if (!known)
            throw WriteError(why);
        try {
            if (!IsComposite()) {
                AdoptBlock(root, kVtkhdfRoot, why);
            } else {
                for (const VtkhdfBlock& r_block : vtkhdf_composite_blocks(root, kind))
                    AdoptBlock(r_block.mGroup, r_block.mName, why);
                if (mBlocks.empty())
                    throw WriteError(why);
            }
        } catch (const ReadError& e) {
            throw WriteError(why + " (" + e.what() + ")");
        }
        mNumPoints = mBlocks[0].mNumPoints;
        mNumCells = mBlocks[0].mNumCells;
        mNamesFixed = mNumSteps > 0;
        // A composite's blocks do not say which of the mesh's points and cells they hold,
        // so a continued one needs its grid again before a step can be split.
        mGeometry = !IsComposite();
        mAdopted = true;
    }

    /// Take over one dataset of an existing file; the first one has the names and types.
    void AdoptBlock(hid_t Grp, const std::string& rName, const std::string& rWhy) {
        if (!h5::exists(Grp, "Steps"))
            throw WriteError(rWhy);
        const I64Vec npts = vtkhdf_ints(Grp, "NumberOfPoints");
        const I64Vec ncells = vtkhdf_ints(Grp, "NumberOfCells");
        if (npts.size() != 1 || ncells.size() != 1)
            throw WriteError(rWhy + " (it is partitioned)");
        VtkhdfSeriesBlock block;
        block.mPath = rName;
        block.mNumPoints = static_cast<std::size_t>(npts[0]);
        block.mNumCells = static_cast<std::size_t>(ncells[0]);
        block.mHasPoly = h5::exists(Grp, "FaceConnectivity");
        Hid steps = h5::open_group(Grp, "Steps");
        const auto num_steps = static_cast<std::size_t>(h5::read_attr_int(steps, "NSteps"));
        if (!mBlocks.empty() && num_steps != mNumSteps)
            throw WriteError(rWhy + " (its blocks have different numbers of steps)");
        const bool first = mBlocks.empty();
        mBlocks.push_back(std::move(block));
        if (!first)
            return;
        mNumSteps = num_steps;
        const auto adopt = [&](const char* pGroup, std::map<std::string, VtkhdfSeriesInfo>& rInfo) {
            for (const auto& name : vtkhdf_dataset_names(Grp, pGroup)) {
                Hid d = h5::open_dataset(Grp, (std::string(pGroup) + "/" + name).c_str());
                Hid dt(H5Dget_type(d), H5Tclose);
                auto shape = h5::dataset_shape(Grp, std::string(pGroup) + "/" + name);
                shape.erase(shape.begin());
                rInfo[name] = {h5::dtype_from_h5(dt), shape};
            }
        };
        adopt("PointData", mPointInfo);
        adopt("CellData", mCellInfo);
        adopt("FieldData", mFieldInfo);
        for (const auto& kv : mFieldInfo)
            mFieldTuples[kv.first] =
                static_cast<I64>(h5::dataset_num_rows(Grp, "FieldData/" + kv.first));
    }

    /// Check the grid against the one a continued series has; a composite's blocks
    /// learn from it which points and cells they hold.
    void MatchGrid(const Mesh& rMesh, std::size_t NumCells) {
        if (!IsComposite()) {
            if (rMesh.NumPoints() != mNumPoints)
                throw WriteError("meshio++: vtkhdf: the appended series has " +
                                 std::to_string(mNumPoints) + " points but the mesh has " +
                                 std::to_string(rMesh.NumPoints()));
            if (NumCells != mNumCells)
                throw WriteError("meshio++: vtkhdf: the appended series has " +
                                 std::to_string(mNumCells) + " cells but the mesh has " +
                                 std::to_string(NumCells));
            return;
        }
        std::vector<VtkhdfPiece> pieces = vtkhdf_carve(rMesh);
        const std::vector<std::string> root_names = vtkhdf_root_names(pieces);
        const std::vector<std::size_t> bases = vtkhdf_block_bases(rMesh);
        const std::vector<std::size_t> order = vtkhdf_block_order(rMesh);
        std::vector<VtkhdfSeriesBlock> blocks;
        for (std::size_t i = 0; i < pieces.size(); ++i) {
            const auto it = std::find_if(
                mBlocks.begin(), mBlocks.end(),
                [&](const VtkhdfSeriesBlock& rBlock) { return rBlock.mPath == pieces[i].mName; });
            std::vector<std::size_t> points;
            (void)vtkhdf_collect_piece(rMesh, order, bases, pieces[i].mCells,
                                       /*ShareFaces=*/false, points);
            if (it == mBlocks.end() || it->mNumPoints != points.size() ||
                it->mNumCells != pieces[i].mCells.size())
                throw WriteError("meshio++: vtkhdf: the mesh's block '" + pieces[i].mName + "' (" +
                                 std::to_string(points.size()) + " points, " +
                                 std::to_string(pieces[i].mCells.size()) +
                                 " cells) is not one of the appended series");
            VtkhdfSeriesBlock block = *it;
            block.mPath = std::string(kVtkhdfRoot) + "/" + root_names[i];
            block.mPoints = std::move(points);
            block.mCells = std::move(pieces[i].mCells);
            blocks.push_back(std::move(block));
        }
        if (blocks.size() != mBlocks.size())
            throw WriteError("meshio++: vtkhdf: the appended series has " +
                             std::to_string(mBlocks.size()) + " blocks but the mesh has " +
                             std::to_string(blocks.size()));
        mBlocks = std::move(blocks);
    }

    void WriteGeometry(const Mesh& rMesh) {
        if (mFinalized)
            throw WriteError("meshio++: vtkhdf: the series is already finalized");
        const std::size_t num_cells = vtkhdf_block_bases(rMesh).back();
        if (mAdopted) {
            mAdopted = false;  // the one allowed re-statement of the grid
            MatchGrid(rMesh, num_cells);
            mNumPoints = rMesh.NumPoints();
            mNumCells = num_cells;
            mGeometry = true;
            return;
        }
        if (mGeometry)
            throw WriteError("meshio++: vtkhdf: WritePointsCells was already called");
        bool has_poly = false;
        for (const auto cb : rMesh.CellRange())
            has_poly = has_poly || cb.IsPolyhedron();
        Hid root = h5::create_group_crt(mFile, kVtkhdfRoot);
        const auto version = vtkhdf_resolve_version({}, mType, has_poly);
        if (IsComposite()) {
            mBlocks = vtkhdf_write_composite(root, rMesh, mType, mGzip, version,
                                             /*ShareFaces=*/false, /*WithData=*/false);
        } else {
            vtkhdf_write_ug_group(root, rMesh, nullptr, mGzip, version, /*ShareFaces=*/false,
                                  /*WithData=*/false);
            mBlocks = {{kVtkhdfRoot, rMesh.NumPoints(), num_cells, has_poly, {}, {}}};
        }
        vtkhdf_write_provenance(root);
        mNumPoints = rMesh.NumPoints();
        mNumCells = num_cells;
        mGeometry = true;
        if (mAutoFlush)
            Flush();
    }

    static void CheckSet(const char* pWhat,
                         const std::map<std::string, VtkhdfSeriesInfo>& rExpected,
                         const std::vector<VtkhdfSeriesArray>& rGot, std::size_t Step) {
        for (const auto& [name, arr] : rGot) {
            auto it = rExpected.find(name);
            if (it == rExpected.end())
                throw WriteError(
                    "meshio++: vtkhdf: step " + std::to_string(Step) + " introduces " + pWhat +
                    " '" + name +
                    "', which the first step did not have; the set of array names is fixed "
                    "at the first WriteData");
            const VtkhdfSeriesInfo info = vtkhdf_series_info(arr);
            if (info != it->second)
                throw WriteError("meshio++: vtkhdf: step " + std::to_string(Step) +
                                 " changes the dtype or "
                                 "component count of " +
                                 pWhat + " '" + name + "'");
        }
        for (const auto& kv : rExpected) {
            const bool present =
                std::any_of(rGot.begin(), rGot.end(),
                            [&](const VtkhdfSeriesArray& a) { return a.first == kv.first; });
            if (!present)
                throw WriteError("meshio++: vtkhdf: step " + std::to_string(Step) + " is missing " +
                                 pWhat + " '" + kv.first + "', which the first step had");
        }
    }

    void CreateStepTables(hid_t Root, const VtkhdfSeriesBlock& rBlock,
                          const std::vector<VtkhdfSeriesArray>& rPoint,
                          const std::vector<VtkhdfSeriesArray>& rCell,
                          const std::vector<VtkhdfSeriesArray>& rField) {
        Hid steps = h5::create_group(Root, "Steps");
        vtkhdf_set_int_attr(steps, "NSteps", 0);
        h5::create_appendable_dataset(steps, "Values", DType::Float64, {}, 256, -1);
        std::vector<const char*> zero_tables = {"PartOffsets", "PointOffsets", "CellOffsets",
                                                "ConnectivityIdOffsets"};
        if (rBlock.mHasPoly)
            for (const char* t :
                 {"FaceConnectivityOffsets", "FaceOffsetsOffsets", "PolyhedronToFaceIdOffsets"})
                zero_tables.push_back(t);
        zero_tables.push_back("NumberOfParts");
        for (const char* t : zero_tables)
            h5::create_appendable_dataset(steps, t, DType::Int64, {}, 256, -1);
        h5::create_group(steps, "PointDataOffsets");
        h5::create_group(steps, "CellDataOffsets");
        h5::create_group(steps, "FieldDataOffsets");
        h5::create_group(steps, "FieldDataSizes");
        Hid pd = h5::open_group(Root, "PointData");
        for (const auto& [name, arr] : rPoint) {
            const VtkhdfSeriesInfo info = vtkhdf_series_info(arr);
            h5::create_appendable_dataset(pd, name, info.first, info.second,
                                          vtkhdf_series_chunk_rows(rBlock.mNumPoints, info), mGzip);
            h5::create_appendable_dataset(steps, "PointDataOffsets/" + name, DType::Int64, {}, 256,
                                          -1);
            mPointInfo[name] = info;
        }
        Hid cd = h5::open_group(Root, "CellData");
        for (const auto& [name, arr] : rCell) {
            const VtkhdfSeriesInfo info = vtkhdf_series_info(arr);
            h5::create_appendable_dataset(cd, name, info.first, info.second,
                                          vtkhdf_series_chunk_rows(rBlock.mNumCells, info), mGzip);
            h5::create_appendable_dataset(steps, "CellDataOffsets/" + name, DType::Int64, {}, 256,
                                          -1);
            mCellInfo[name] = info;
        }
        Hid fd = h5::open_group(Root, "FieldData");
        for (const auto& [name, arr] : rField) {
            const VtkhdfSeriesInfo info = vtkhdf_series_info(arr);
            h5::create_appendable_dataset(
                fd, name, info.first, info.second,
                vtkhdf_series_chunk_rows(arr.Shape().empty() ? 1 : arr.Shape()[0], info), mGzip);
            h5::create_appendable_dataset(steps, "FieldDataOffsets/" + name, DType::Int64, {}, 256,
                                          -1);
            h5::create_appendable_dataset(steps, "FieldDataSizes/" + name, DType::Int64, {2}, 256,
                                          -1);
            mFieldInfo[name] = info;
            mFieldTuples[name] = 0;
        }
    }

    void RequireGrid() const {
        if (mFinalized)
            throw WriteError("meshio++: vtkhdf: the series is already finalized");
        if (!mGeometry)
            throw WriteError("meshio++: vtkhdf: WritePointsCells must be called before WriteData");
    }

    /// One step's rows of one block, all but its `NSteps`.
    void AppendBlock(const VtkhdfSeriesBlock& rBlock, double Time,
                     const std::vector<VtkhdfSeriesArray>& rPoint,
                     const std::vector<VtkhdfSeriesArray>& rCell,
                     const std::vector<VtkhdfSeriesArray>& rField) {
        Hid root = h5::open_group(mFile, rBlock.mPath.c_str());
        const I64 step = static_cast<I64>(mNumSteps);
        NDArray time = NDArray::Uninit(DType::Float64, {1});
        time.As<double>()[0] = Time;
        h5::append_rows(root, "Steps/Values", time);
        for (const char* t :
             {"PartOffsets", "PointOffsets", "CellOffsets", "ConnectivityIdOffsets"})
            h5::append_rows(root, std::string("Steps/") + t, vtkhdf_series_scalar(0));
        h5::append_rows(root, "Steps/NumberOfParts", vtkhdf_series_scalar(1));
        if (rBlock.mHasPoly)
            for (const char* t :
                 {"FaceConnectivityOffsets", "FaceOffsetsOffsets", "PolyhedronToFaceIdOffsets"})
                h5::append_rows(root, std::string("Steps/") + t, vtkhdf_series_scalar(0));
        for (const auto& [name, arr] : rPoint) {
            h5::append_rows(root, "PointData/" + name,
                            IsComposite() ? detail::vtk_gather_rows(arr, rBlock.mPoints)
                                          : vtkhdf_flat_view(arr));
            h5::append_rows(root, "Steps/PointDataOffsets/" + name,
                            vtkhdf_series_scalar(step * static_cast<I64>(rBlock.mNumPoints)));
        }
        for (const auto& [name, arr] : rCell) {
            h5::append_rows(root, "CellData/" + name,
                            IsComposite() ? detail::vtk_gather_rows(arr, rBlock.mCells)
                                          : vtkhdf_flat_view(arr));
            h5::append_rows(root, "Steps/CellDataOffsets/" + name,
                            vtkhdf_series_scalar(step * static_cast<I64>(rBlock.mNumCells)));
        }
        for (const auto& [name, arr] : rField) {
            const I64 tuples = static_cast<I64>(arr.Shape().empty() ? 1 : arr.Shape()[0]);
            const I64 ncomp = static_cast<I64>(detail::cols(arr));
            h5::append_rows(root, "FieldData/" + name, arr);
            h5::append_rows(root, "Steps/FieldDataOffsets/" + name,
                            vtkhdf_series_scalar(mFieldTuples[name]));
            NDArray sizes = NDArray::Uninit(DType::Int64, {1, 2});
            sizes.As<I64>()[0] = ncomp;
            sizes.As<I64>()[1] = tuples;
            h5::append_rows(root, "Steps/FieldDataSizes/" + name, sizes);
        }
    }

    void AppendStep(double Time, const std::vector<VtkhdfSeriesArray>& rPoint,
                    const std::vector<VtkhdfSeriesArray>& rCell,
                    const std::vector<VtkhdfSeriesArray>& rField) {
        RequireGrid();
        for (const auto& [name, arr] : rPoint)
            if (arr.Shape().empty() || arr.Shape()[0] != mNumPoints)
                throw WriteError("meshio++: vtkhdf: point_data '" + name + "' has " +
                                 std::to_string(arr.Shape().empty() ? 0 : arr.Shape()[0]) +
                                 " rows; the series has " + std::to_string(mNumPoints) + " points");
        for (const auto& [name, arr] : rCell)
            if (arr.Shape().empty() || arr.Shape()[0] != mNumCells)
                throw WriteError("meshio++: vtkhdf: cell_data '" + name + "' has " +
                                 std::to_string(arr.Shape().empty() ? 0 : arr.Shape()[0]) +
                                 " rows; the series has " + std::to_string(mNumCells) + " cells");
        if (mNamesFixed) {
            CheckSet("point_data", mPointInfo, rPoint, mNumSteps);
            CheckSet("cell_data", mCellInfo, rCell, mNumSteps);
            CheckSet("field_data", mFieldInfo, rField, mNumSteps);
        } else {
            for (const VtkhdfSeriesBlock& r_block : mBlocks)
                CreateStepTables(h5::open_group(mFile, r_block.mPath.c_str()), r_block, rPoint,
                                 rCell, rField);
            mNamesFixed = true;
        }
        for (const VtkhdfSeriesBlock& r_block : mBlocks)
            AppendBlock(r_block, Time, rPoint, rCell, rField);
        for (const auto& [name, arr] : rField)
            mFieldTuples[name] += static_cast<I64>(arr.Shape().empty() ? 1 : arr.Shape()[0]);
        ++mNumSteps;
        // Last, so that every block has its rows before any of them counts the step.
        for (const VtkhdfSeriesBlock& r_block : mBlocks) {
            Hid steps = h5::open_group(mFile, (r_block.mPath + "/Steps").c_str());
            vtkhdf_set_int_attr(steps, "NSteps", static_cast<I64>(mNumSteps));
        }
        if (mAutoFlush)
            Flush();
    }

    void Finalize() {
        if (mFinalized)
            return;
        mFinalized = true;
        if (mFile.Valid()) {
            const int rc = H5Fflush(mFile, H5F_SCOPE_GLOBAL);
            mFile.Reset();
            if (rc < 0)
                throw WriteError("meshio++: vtkhdf: could not flush '" + mPath + "'");
        }
    }
};

VtkhdfTimeSeriesWriter::VtkhdfTimeSeriesWriter(const std::string& rPath, int GzipLevel,
                                               VtkhdfSeriesMode Mode, VtkhdfType Type) {
    detail::LibraryLock lock;
    mImpl = std::make_unique<Impl>();
    try {
        if (GzipLevel > 9)
            throw WriteError("meshio++: vtkhdf: gzip level must be 0-9");
        if (Type != VtkhdfType::UnstructuredGrid && !vtkhdf_is_composite(vtkhdf_type_name(Type)))
            throw WriteError(std::string("meshio++: vtkhdf: dataset_type '") +
                             vtkhdf_type_name(Type) +
                             "' is not one a series can have; expected one of UnstructuredGrid, "
                             "PartitionedDataSetCollection, MultiBlockDataSet");
        h5::SilenceErrors silence;
        mImpl->mPath = rPath;
        mImpl->mType = Type;
        mImpl->mGzip = GzipLevel;
        if (Mode == VtkhdfSeriesMode::Append && std::filesystem::exists(rPath))
            mImpl->OpenExisting();
        else
            mImpl->mFile = h5::create_file(rPath);
    } catch (...) {
        mImpl.reset();
        throw;
    }
}

VtkhdfTimeSeriesWriter::~VtkhdfTimeSeriesWriter() {
    detail::LibraryLock lock;
    if (!mImpl)
        return;
    try {
        h5::SilenceErrors silence;
        mImpl->Finalize();
    } catch (...) {
        // Ignored: an exception must not leave a destructor; Finalize() is how a caller sees it
    }
    mImpl.reset();
}

VtkhdfTimeSeriesWriter::VtkhdfTimeSeriesWriter(VtkhdfTimeSeriesWriter&&) noexcept = default;
VtkhdfTimeSeriesWriter& VtkhdfTimeSeriesWriter::operator=(
    VtkhdfTimeSeriesWriter&& rOther) noexcept {
    detail::LibraryLock lock;
    if (this != &rOther) {
        try {
            if (mImpl)
                mImpl->Finalize();
        } catch (...) {
            // Ignored: as in the destructor.
        }
        mImpl = std::move(rOther.mImpl);
    }
    return *this;
}

void VtkhdfTimeSeriesWriter::WritePointsCells(const Mesh& rMesh) {
    detail::LibraryLock lock;
    if (!mImpl)
        throw WriteError("meshio++: vtkhdf: this writer was moved from");
    h5::SilenceErrors silence;
    mImpl->WriteGeometry(rMesh);
}

void VtkhdfTimeSeriesWriter::WriteData(double Time, const Mesh& rMesh) {
    detail::LibraryLock lock;
    if (!mImpl)
        throw WriteError("meshio++: vtkhdf: this writer was moved from");
    h5::SilenceErrors silence;
    std::vector<VtkhdfSeriesArray> point, cell, field;
    for (const auto& name : rMesh.PointDataNames()) {
        vtkhdf_check_name(name, "point_data");
        point.emplace_back(name, vtkhdf_flat_view(rMesh.PointData(name)));
    }
    const std::vector<std::size_t> bases = vtkhdf_block_bases(rMesh);
    std::vector<std::size_t> rows(bases.back());
    for (std::size_t i = 0; i < rows.size(); ++i)
        rows[i] = i;
    for (const auto& name : rMesh.CellDataNames()) {
        vtkhdf_check_name(name, "cell_data");
        if (rMesh.CellDataNumBlocks(name) == 0)
            continue;
        NDArray a = vtkhdf_cell_data_rows(rMesh, name, rows, bases);
        vtkhdf_fold_to_rank2(a);
        cell.emplace_back(name, std::move(a));
    }
    for (const auto& name : rMesh.FieldDataNames()) {
        if (name == kSequenceTimeKey)
            continue;  // the step's time is `Time`, recorded in Steps/Values
        vtkhdf_check_name(name, "field_data");
        field.emplace_back(name, vtkhdf_flat_view(rMesh.FieldData(name)));
    }
    mImpl->AppendStep(Time, point, cell, field);
}

void VtkhdfTimeSeriesWriter::WriteData(double Time, const std::vector<NamedArray>& rPointData,
                                       const std::vector<NamedArray>& rCellData) {
    detail::LibraryLock lock;
    if (!mImpl)
        throw WriteError("meshio++: vtkhdf: this writer was moved from");
    h5::SilenceErrors silence;
    mImpl->RequireGrid();
    std::vector<VtkhdfSeriesArray> point, cell, field;
    for (const auto& a : rPointData) {
        vtkhdf_check_name(a.mName, "point_data");
        point.emplace_back(a.mName, vtkhdf_series_named(a, mImpl->mNumPoints, "point_data"));
    }
    for (const auto& a : rCellData) {
        vtkhdf_check_name(a.mName, "cell_data");
        cell.emplace_back(a.mName, vtkhdf_series_named(a, mImpl->mNumCells, "cell_data"));
    }
    mImpl->AppendStep(Time, point, cell, field);
}

void VtkhdfTimeSeriesWriter::Flush() {
    detail::LibraryLock lock;
    if (mImpl && !mImpl->mFinalized) {
        h5::SilenceErrors silence;
        mImpl->Flush();
    }
}

void VtkhdfTimeSeriesWriter::SetAutoFlush(bool Enable) {
    if (mImpl)
        mImpl->mAutoFlush = Enable;
}

bool VtkhdfTimeSeriesWriter::AutoFlush() const {
    return mImpl && mImpl->mAutoFlush;
}

void VtkhdfTimeSeriesWriter::Finalize() {
    detail::LibraryLock lock;
    if (mImpl) {
        h5::SilenceErrors silence;
        mImpl->Finalize();
    }
}

std::size_t VtkhdfTimeSeriesWriter::NumSteps() const {
    return mImpl ? mImpl->mNumSteps : 0;
}

bool VtkhdfTimeSeriesWriter::Finalized() const {
    return !mImpl || mImpl->mFinalized;
}

}  // namespace meshioplusplus

#endif  // MESHIOPLUSPLUS_HAS_HDF5
