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
#include <cstring>
#include <filesystem>
#include <limits>
#include <string>
#include <system_error>
#include <vector>

// External includes
#ifdef MESHIOPLUSPLUS_HAS_ZLIB
#include <zlib.h>
#endif

// Project includes
#include "meshioplusplus/detail/hdf5_util.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/parallel.hpp"
#include "../formats/library_preflight.hpp"
#include "hdf5_row_stream.hpp"
#include "library_lock.hpp"
#include "read_limits.hpp"
#include "dtype_table.hpp"

namespace meshioplusplus::h5 {

namespace {

/// The refusal of an external link that the last traversal on this thread met.
std::string& h5u_refused_link() {
    thread_local std::string refused;
    return refused;
}

/// HDF5 asks before it opens the file of an external link; a negative answer
/// fails the traversal.
herr_t h5u_external_link(const char* pParentFile, const char*, const char* pFile, const char*,
                         unsigned*, hid_t, void*) {
    const std::string parent = pParentFile ? pParentFile : "";
    const std::string target = pFile ? pFile : "";
    if (detail::external_file_allowed(parent, target))
        return 0;
    h5u_refused_link() = detail::external_file_refusal(parent, target);
    return -1;
}

/// An access property list of class @p Class whose links are checked, or the
/// default one when HDF5 cannot make it.
hid_t h5u_make_access(hid_t Class) {
    const hid_t list = H5Pcreate(Class);
    if (list < 0 || H5Pset_elink_cb(list, h5u_external_link, nullptr) < 0)
        return H5P_DEFAULT;
    return list;
}

/// @p Id as it is, or the ReadError of the external link that stopped it.
hid_t h5u_followed(hid_t Id) {
    std::string& r_refused = h5u_refused_link();
    if (Id < 0 && !r_refused.empty()) {
        const std::string message = std::move(r_refused);
        r_refused.clear();
        throw ReadError(message);
    }
    r_refused.clear();
    return Id;
}

/// `H5Lvisit`'s callback: refuses an external link by what it stores.
herr_t h5u_visit_link(hid_t Group, const char* pName, const H5L_info_t* pInfo, void* pData) {
    if (pInfo->type != H5L_TYPE_EXTERNAL)
        return 0;
    std::vector<char> value(pInfo->u.val_size + 1, '\0');
    const char* p_file = nullptr;
    if (H5Lget_val(Group, pName, value.data(), value.size(), H5P_DEFAULT) < 0 ||
        H5Lunpack_elink_val(value.data(), pInfo->u.val_size, nullptr, &p_file, nullptr) < 0)
        return -1;
    const std::string& r_path = *static_cast<const std::string*>(pData);
    if (detail::external_file_allowed(r_path, p_file))
        return 0;
    h5u_refused_link() = detail::external_file_refusal(r_path, p_file);
    return -1;
}

hid_t h5u_link_access() {
    static const hid_t list = h5u_make_access(H5P_LINK_ACCESS);
    return list;
}

}  // namespace

Hid open_file_read(const std::string& rPath) {
    detail::library_preflight_hdf5(rPath, "HDF5");
    Hid f(H5Fopen(rPath.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT), H5Fclose);
    if (!f.Valid())
        throw ReadError("HDF5: could not open file " + rPath);
    return f;
}

void check_external_links(const std::string& rPath) {
    const Hid file = open_file_read(rPath);
    std::string path = rPath;
    if (H5Lvisit(file, H5_INDEX_NAME, H5_ITER_NATIVE, h5u_visit_link, &path) < 0)
        h5u_followed(-1);
}

Hid create_file(const std::string& rPath) {
    Hid f(H5Fcreate(rPath.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT), H5Fclose);
    if (!f.Valid())
        throw WriteError("HDF5: could not create file " + rPath);
    return f;
}

Hid open_file_rw(const std::string& rPath) {
    Hid f(H5Fopen(rPath.c_str(), H5F_ACC_RDWR, H5P_DEFAULT), H5Fclose);
    if (!f.Valid())
        throw WriteError("HDF5: could not open file for writing " + rPath);
    return f;
}

void flush_file(Hid& rFile) {
    if (!rFile.Valid())
        return;
    if (H5Fflush(rFile, H5F_SCOPE_GLOBAL) < 0)
        throw WriteError("HDF5: could not flush file");
}

std::vector<std::string> link_names(hid_t loc) {
    H5G_info_t info{};
    std::vector<std::string> out;
    if (H5Gget_info(loc, &info) < 0)
        return out;
    // info.nlinks comes from the file: cap it before looping, and cap each
    // name length before allocating (a corrupted header can claim billions).
    if (info.nlinks > 1048576)
        throw ReadError("HDF5: group claims too many links");
    for (hsize_t i = 0; i < info.nlinks; ++i) {
        const ssize_t len =
            H5Lget_name_by_idx(loc, ".", H5_INDEX_NAME, H5_ITER_INC, i, nullptr, 0, H5P_DEFAULT);
        if (len <= 0)
            continue;
        if (len > 4096)
            throw ReadError("HDF5: link name too long");
        std::string name(static_cast<std::size_t>(len), '\0');
        H5Lget_name_by_idx(loc, ".", H5_INDEX_NAME, H5_ITER_INC, i, name.data(),
                           static_cast<std::size_t>(len) + 1, H5P_DEFAULT);
        out.push_back(std::move(name));
    }
    return out;
}

bool exists(hid_t loc, const std::string& rName) {
    return h5u_followed(H5Lexists(loc, rName.c_str(), h5u_link_access())) > 0;
}

Hid open_dataset(hid_t Loc, const std::string& rName) {
    static const hid_t list = h5u_make_access(H5P_DATASET_ACCESS);
    return {h5u_followed(H5Dopen2(Loc, rName.c_str(), list)), H5Dclose};
}

Hid open_object(hid_t Loc, const std::string& rName) {
    return {h5u_followed(H5Oopen(Loc, rName.c_str(), h5u_link_access())), H5Oclose};
}

Hid find_group(hid_t Loc, const std::string& rName) {
    static const hid_t list = h5u_make_access(H5P_GROUP_ACCESS);
    return {h5u_followed(H5Gopen2(Loc, rName.c_str(), list)), H5Gclose};
}

Hid open_group(hid_t loc, const std::string& rName) {
    Hid g = find_group(loc, rName);
    if (!g.Valid())
        throw ReadError("HDF5: missing group '" + rName + "'");
    return g;
}

Hid create_group(hid_t loc, const std::string& rName) {
    Hid g(H5Gcreate2(loc, rName.c_str(), H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT), H5Gclose);
    if (!g.Valid())
        throw WriteError("HDF5: could not create group '" + rName + "'");
    return g;
}

hid_t native_type(DType dt) {
    return detail::DTypeUtils::Pick<hid_t>(
        dt, {H5T_NATIVE_FLOAT, H5T_NATIVE_DOUBLE, H5T_NATIVE_INT8, H5T_NATIVE_INT16,
             H5T_NATIVE_INT32, H5T_NATIVE_INT64, H5T_NATIVE_UINT8, H5T_NATIVE_UINT16,
             H5T_NATIVE_UINT32, H5T_NATIVE_UINT64});
}

hid_t file_type(DType dt) {
    return detail::DTypeUtils::Pick<hid_t>(
        dt, {H5T_IEEE_F32LE, H5T_IEEE_F64LE, H5T_STD_I8LE, H5T_STD_I16LE, H5T_STD_I32LE,
             H5T_STD_I64LE, H5T_STD_U8LE, H5T_STD_U16LE, H5T_STD_U32LE, H5T_STD_U64LE});
}

DType dtype_from_h5(hid_t type_id) {
    H5T_class_t cls = H5Tget_class(type_id);
    std::size_t sz = H5Tget_size(type_id);
    if (cls == H5T_FLOAT)
        return sz == 4 ? DType::Float32 : DType::Float64;
    if (cls == H5T_INTEGER) {
        bool is_signed = H5Tget_sign(type_id) != H5T_SGN_NONE;
        switch (sz) {
            case 1:
                return is_signed ? DType::Int8 : DType::UInt8;
            case 2:
                return is_signed ? DType::Int16 : DType::UInt16;
            case 4:
                return is_signed ? DType::Int32 : DType::UInt32;
            default:
                return is_signed ? DType::Int64 : DType::UInt64;
        }
    }
    throw ReadError("HDF5: unsupported datatype class");
}

namespace {

// Direct chunk I/O (H5Dwrite_chunk / H5Dread_chunk) arrived in HDF5 1.10.2,
// and gzip in parallel needs zlib itself.
#if defined(MESHIOPLUSPLUS_HAS_ZLIB) && H5_VERSION_GE(1, 10, 2)
#define MESHIOPLUSPLUS_H5_PARALLEL_DEFLATE 1
#endif

/// Target bytes per chunk of a compressed dataset (the appendable datasets'
/// policy below): large enough that the chunk index stays small, small
/// enough that the chunks spread over the threads.
constexpr std::size_t kH5uChunkBytes = std::size_t{1} << 20;

/**
 * @brief Rows per chunk for a gzip dataset of `rDims` holding `ElemBytes`-byte
 * elements: every row whose `kH5uChunkBytes` allow, or all of them when the
 * whole dataset fits (one chunk, as every dataset had before chunking).
 */
hsize_t h5u_chunk_rows(const std::vector<hsize_t>& rDims, std::size_t ElemBytes) {
    std::size_t row_bytes = ElemBytes;
    for (std::size_t i = 1; i < rDims.size(); ++i)
        row_bytes *= static_cast<std::size_t>(rDims[i]);
    const hsize_t rows = std::max<hsize_t>(1, kH5uChunkBytes / std::max<std::size_t>(1, row_bytes));
    return std::min(rows, rDims[0]);
}

#ifdef MESHIOPLUSPLUS_H5_PARALLEL_DEFLATE
/**
 * @brief The deflate level of `d` when its whole filter pipeline is deflate
 * alone and its chunks hold whole rows of `rDims` (the layout every writer
 * here creates), with the rows per chunk in `rChunkRows`; -1 otherwise.
 */
int h5u_deflate_only_level(hid_t d, const std::vector<hsize_t>& rDims, hsize_t& rChunkRows) {
    if (rDims.empty())
        return -1;
    Hid dcpl(H5Dget_create_plist(d), H5Pclose);
    if (!dcpl.Valid() || H5Pget_layout(dcpl) != H5D_CHUNKED || H5Pget_nfilters(dcpl) != 1)
        return -1;
    unsigned flags = 0;
    unsigned cd_values[1] = {0};
    std::size_t nelmts = 1;
    unsigned filter_config = 0;
    if (H5Pget_filter2(dcpl, 0, &flags, &nelmts, cd_values, 0, nullptr, &filter_config) !=
        H5Z_FILTER_DEFLATE)
        return -1;
    std::vector<hsize_t> chunk(rDims.size(), 0);
    if (H5Pget_chunk(dcpl, static_cast<int>(chunk.size()), chunk.data()) !=
        static_cast<int>(chunk.size()))
        return -1;
    for (std::size_t i = 1; i < rDims.size(); ++i)
        if (chunk[i] != rDims[i])
            return -1;  // chunks that split a row: not this path's shape
    if (chunk[0] == 0)
        return -1;
    rChunkRows = chunk[0];
    // H5Pset_deflate stores the level as the one client value; none means 6.
    return nelmts >= 1 ? static_cast<int>(cd_values[0]) : 6;
}

/**
 * @brief Write `NRows` rows of `RowBytes` bytes each from `pSrc` into the
 * chunked, deflate-filtered dataset `d` of rank `Rank`, from row `Row0` (a
 * multiple of `ChunkRows`), chunk by chunk: compress every chunk in parallel
 * exactly as HDF5's deflate filter would (`compress2` at `Level`, the last
 * chunk zero-padded to full size, as the library pads it with the default
 * fill value), then write them in ascending order. Returns false, having
 * written nothing, when the file type of `Dt` is not its memory layout byte
 * for byte.
 */
bool h5u_write_deflate_chunks(hid_t d, const void* pSrc, DType Dt, std::size_t RowBytes,
                              hsize_t Row0, hsize_t NRows, std::size_t Rank, hsize_t ChunkRows,
                              int Level) {
    if (H5Tequal(file_type(Dt), native_type(Dt)) <= 0)
        return false;
    const std::size_t total = static_cast<std::size_t>(NRows) * RowBytes;
    const std::size_t chunk_bytes = static_cast<std::size_t>(ChunkRows) * RowBytes;
    const std::size_t nchunks = static_cast<std::size_t>((NRows + ChunkRows - 1) / ChunkRows);
    const auto* src = static_cast<const Bytef*>(pSrc);
    std::vector<std::vector<Bytef>> packed(nchunks);
    std::vector<int> status(nchunks, Z_OK);
    {
        // No HDF5 call in here: another thread may use the library meanwhile
        // (roadmap 5.8.2).
        const detail::LibraryUnlock unlock;
        parallel_for(
            nchunks,
            [&](std::size_t c) {
                const std::size_t first = c * chunk_bytes;
                const std::size_t have = std::min(chunk_bytes, total - first);
                std::vector<Bytef> padded;
                const Bytef* in = src + first;
                if (have < chunk_bytes) {
                    padded.assign(chunk_bytes, 0);
                    std::memcpy(padded.data(), in, have);
                    in = padded.data();
                }
                uLongf n = compressBound(static_cast<uLong>(chunk_bytes));
                packed[c].resize(n);
                status[c] =
                    compress2(packed[c].data(), &n, in, static_cast<uLong>(chunk_bytes), Level);
                packed[c].resize(n);
            },
            1);
    }
    std::vector<hsize_t> offset(Rank, 0);
    for (std::size_t c = 0; c < nchunks; ++c) {
        if (status[c] != Z_OK)
            throw WriteError("HDF5: zlib could not compress a chunk");
        offset[0] = Row0 + static_cast<hsize_t>(c) * ChunkRows;
        if (H5Dwrite_chunk(d, H5P_DEFAULT, 0, offset.data(), packed[c].size(), packed[c].data()) <
            0)
            throw WriteError("HDF5: failed writing a chunk");
        std::vector<Bytef>().swap(packed[c]);
    }
    return true;
}

/**
 * @brief Read rows `[Row0, Row0 + Count)` of the gzip-compressed, row-chunked
 * dataset `d` (of extent `rDims`) straight into `rOut` with the chunks
 * inflated in parallel and the library lock given up while they inflate (the
 * I/O stays serial and locked: HDF5 is not thread-safe). Returns false,
 * having read nothing, for any layout it does not cover -- not chunked, a
 * filter pipeline other than deflate alone, chunks that split a row, a window
 * within one chunk, a chunk never written, or a file type that is not the
 * memory layout -- so the caller falls back to `H5Dread`.
 */
bool h5u_read_deflate_chunks(hid_t d, hid_t FileType, NDArray& rOut,
                             const std::vector<hsize_t>& rDims, hsize_t Row0, hsize_t Count) {
    if (rDims.empty() || rOut.Size() == 0 || Count == 0 ||
        H5Tequal(FileType, native_type(rOut.Dtype())) <= 0)
        return false;
    std::vector<hsize_t> chunk(rDims.size(), 0);
    for (std::size_t i = 1; i < rDims.size(); ++i)
        chunk[i] = rDims[i];
    if (h5u_deflate_only_level(d, rDims, chunk[0]) < 0)
        return false;
    const hsize_t chunk_rows = chunk[0];
    const hsize_t c_first = Row0 / chunk_rows;
    const hsize_t c_last = (Row0 + Count - 1) / chunk_rows;
    if (c_last == c_first)
        return false;  // one chunk: nothing to spread over threads

    const std::size_t row_bytes = rOut.Nbytes() / static_cast<std::size_t>(Count);
    const std::size_t chunk_bytes = static_cast<std::size_t>(chunk_rows) * row_bytes;
    const std::size_t nchunks = static_cast<std::size_t>(c_last - c_first + 1);
    std::vector<std::vector<Bytef>> packed(nchunks);
    std::vector<std::uint32_t> masks(nchunks, 0);
    std::vector<hsize_t> offset(rDims.size(), 0);
    for (std::size_t c = 0; c < nchunks; ++c) {
        offset[0] = (c_first + static_cast<hsize_t>(c)) * chunk_rows;
        hsize_t stored = 0;
        if (H5Dget_chunk_storage_size(d, offset.data(), &stored) < 0 || stored == 0)
            return false;  // unallocated: H5Dread supplies the fill value
        packed[c].resize(static_cast<std::size_t>(stored));
#if H5_VERSION_GE(2, 0, 0)
        std::size_t got = packed[c].size();
        const herr_t rc =
            H5Dread_chunk2(d, H5P_DEFAULT, offset.data(), &masks[c], packed[c].data(), &got);
        if (rc >= 0 && got != packed[c].size())
            return false;
#else
        const herr_t rc = H5Dread_chunk(d, H5P_DEFAULT, offset.data(), &masks[c], packed[c].data());
#endif
        if (rc < 0)
            return false;
    }

    auto* dst = reinterpret_cast<Bytef*>(rOut.Data());
    std::vector<std::uint8_t> ok(nchunks, 0);
    {
        // No HDF5 call in here: another thread may use the library meanwhile
        // (roadmap 5.8.2).
        const detail::LibraryUnlock unlock;
        parallel_for(
            nchunks,
            [&](std::size_t c) {
                // The rows of this chunk inside the window, and where they go.
                const hsize_t r0 = (c_first + static_cast<hsize_t>(c)) * chunk_rows;
                const hsize_t lo = std::max(r0, Row0);
                const hsize_t hi = std::min(r0 + chunk_rows, Row0 + Count);
                const std::size_t src_off = static_cast<std::size_t>(lo - r0) * row_bytes;
                const std::size_t dst_off = static_cast<std::size_t>(lo - Row0) * row_bytes;
                const std::size_t want = static_cast<std::size_t>(hi - lo) * row_bytes;
                if (masks[c] & 1u) {  // the filter was skipped: the chunk is stored raw
                    if (packed[c].size() >= src_off + want) {
                        std::memcpy(dst + dst_off, packed[c].data() + src_off, want);
                        ok[c] = 1;
                    }
                    return;
                }
                // A chunk inflates whole (HDF5 pads the dataset's last one);
                // only the window's rows of it are kept.
                std::vector<Bytef> tail;
                Bytef* out = dst + dst_off;
                if (src_off != 0 || want < chunk_bytes) {
                    tail.resize(chunk_bytes);
                    out = tail.data();
                }
                uLongf n = static_cast<uLongf>(chunk_bytes);
                const int rc =
                    uncompress(out, &n, packed[c].data(), static_cast<uLong>(packed[c].size()));
                if (rc != Z_OK || n != chunk_bytes)
                    return;
                if (!tail.empty())
                    std::memcpy(dst + dst_off, tail.data() + src_off, want);
                ok[c] = 1;
            },
            1);
    }
    for (std::uint8_t k : ok)
        if (!k)
            throw ReadError("HDF5: a compressed chunk does not inflate to its declared size");
    return true;
}
#endif

/// The name of the file that holds an object, or "" when HDF5 cannot say.
std::string h5u_file_name(hid_t Id) {
    const ssize_t n = H5Fget_name(Id, nullptr, 0);
    if (n <= 0)
        return "";
    std::string name(static_cast<std::size_t>(n) + 1, '\0');
    H5Fget_name(Id, name.data(), name.size());
    name.resize(static_cast<std::size_t>(n));
    return name;
}

/// The size of @p rTarget, a file a dataset of @p rFile takes values from (0 when it
/// is absent: HDF5 reads fill values), or a ReadError when it may not be opened.
hsize_t h5u_source_bytes(const std::string& rFile, const std::string& rTarget) {
    if (!detail::external_file_allowed(rFile, rTarget))
        throw ReadError(detail::external_file_refusal(rFile, rTarget));
    const std::filesystem::path target(rTarget);
    std::error_code ec;
    const auto n = std::filesystem::file_size(
        target.is_absolute() ? target : std::filesystem::path(rFile).parent_path() / target, ec);
    return ec ? 0 : static_cast<hsize_t>(n);
}

/// The bytes that stand behind a dataset: its own storage, or the files that a
/// virtual dataset or one with external storage takes its values from.
hsize_t h5u_stored_bytes(hid_t Dset, hid_t Dcpl, H5D_layout_t Layout) {
    hsize_t stored = H5Dget_storage_size(Dset);
    const int external = Layout == H5D_CONTIGUOUS ? H5Pget_external_count(Dcpl) : 0;
    const std::string file = Layout == H5D_VIRTUAL || external > 0 ? h5u_file_name(Dset) : "";
    std::string last;
    const auto add = [&](const std::string& rTarget) {
        if (rTarget != last)
            stored += h5u_source_bytes(file, rTarget);
        last = rTarget;
    };
    for (int k = 0; k < external; ++k) {
        std::vector<char> name(4097, '\0');
        off_t offset = 0;
        hsize_t size = 0;
        if (H5Pget_external(Dcpl, static_cast<unsigned>(k), name.size() - 1, name.data(), &offset,
                            &size) < 0)
            throw ReadError("HDF5: could not read the external files of a dataset");
        add(name.data());
    }
    if (Layout == H5D_VIRTUAL) {
        std::size_t count = 0;
        if (H5Pget_virtual_count(Dcpl, &count) < 0)
            throw ReadError("HDF5: could not read the sources of a virtual dataset");
        for (std::size_t k = 0; k < count; ++k) {
            const ssize_t n = H5Pget_virtual_filename(Dcpl, k, nullptr, 0);
            if (n <= 0)
                throw ReadError("HDF5: could not read a source of a virtual dataset");
            std::vector<char> name(static_cast<std::size_t>(n) + 1, '\0');
            H5Pget_virtual_filename(Dcpl, k, name.data(), name.size());
            const std::string target(name.data());
            add(target == "." ? std::filesystem::path(file).filename().string() : target);
        }
    }
    return stored;
}

/// Refuses rows [Row0, Row1) of a dataset when they are far larger than what is
/// stored of it: chunks never written, a chunk that expands without bound, or a
/// virtual dataset over nothing.
void h5u_check_extent(hid_t Dset, hid_t Dcpl, const std::string& rName, H5D_layout_t Layout,
                      hsize_t Row0, hsize_t Row1) {
    const hsize_t stored = h5u_stored_bytes(Dset, Dcpl, Layout);
    Hid space(H5Dget_space(Dset), H5Sclose);
    Hid type(H5Dget_type(Dset), H5Tclose);
    const int rank = H5Sget_simple_extent_ndims(space);
    std::vector<hsize_t> dims(rank > 0 ? static_cast<std::size_t>(rank) : 0);
    if (rank > 0)
        H5Sget_simple_extent_dims(space, dims.data(), nullptr);
    if (!dims.empty())
        dims[0] = std::min(dims[0], Row1) - std::min(dims[0], Row0);
    const hsize_t most = std::numeric_limits<hsize_t>::max();
    hsize_t need = H5Tget_size(type);
    for (const hsize_t d : dims)
        need = d != 0 && need > most / d ? most : need * d;
    detail::check_expansion(need, stored, "HDF5 dataset '" + rName + "'");
}

/// A compact dataset must store exactly its extent's bytes, and an allocated
/// contiguous one must lie inside the file; anything else is refused before libhdf5
/// reads it. Variable-length elements are stored elsewhere, so their datasets are not
/// sized here.
void h5_check_storage(hid_t dset, const std::string& rName, H5D_layout_t Layout) {
    Hid dt(H5Dget_type(dset), H5Tclose);
    if (H5Tget_class(dt) == H5T_VLEN || H5Tis_variable_str(dt) > 0)
        return;
    Hid space(H5Dget_space(dset), H5Sclose);
    const hssize_t points = H5Sget_simple_extent_npoints(space);
    const std::size_t element = H5Tget_size(dt);
    if (points < 0 || element == 0)
        throw ReadError("HDF5: dataset '" + rName + "' has no readable extent");
    const auto n = static_cast<hsize_t>(points);
    if (n > 0 && element > std::numeric_limits<hsize_t>::max() / n)
        throw ReadError("HDF5: dataset '" + rName + "' is too large");
    const hsize_t need = n * element;
    const hsize_t stored = H5Dget_storage_size(dset);
    if (Layout == H5D_COMPACT) {
        if (stored != need)
            throw ReadError("HDF5: compact dataset '" + rName + "' stores " +
                            std::to_string(stored) + " bytes, not the " + std::to_string(need) +
                            " its extent needs");
        return;
    }
    const haddr_t at = H5Dget_offset(dset);
    if (at == HADDR_UNDEF)
        return;  // unallocated (read as fill values) or stored in external files
    Hid file(H5Iget_file_id(dset), H5Fclose);
    hsize_t size = 0;
    if (!file.Valid() || H5Fget_filesize(file, &size) < 0)
        throw ReadError("HDF5: could not size the file of dataset '" + rName + "'");
    if (stored < need || at > size || need > size - at)
        throw ReadError("HDF5: contiguous dataset '" + rName + "' needs " + std::to_string(need) +
                        " bytes at offset " + std::to_string(at) + ", past the end of its " +
                        std::to_string(size) + "-byte file");
}

// libhdf5 1.10 copies a chunk's elements out of the bytes the chunk delivers without
// checking that there are enough of them: a heap-buffer-overflow inside HDF5 1.10,
// found by the fuzzer. A chunk delivers its stored record when its filters were
// skipped, and its inflated output when deflate was applied (a shuffle keeps the
// size). So each allocated chunk that a read reaches is verified before the read: a
// chunk stored as its elements must hold the whole chunk, and a deflated one must
// inflate to exactly the whole chunk. A read of rows [Row0, Row1) reaches only the
// chunks that hold them; a whole-dataset read passes [0, max). Only shuffle and
// deflate, in that order, can be verified here, plus a trailing fletcher32 checksum,
// which libhdf5 checks on the read and whose 4 bytes are left out of the sizes below.
// Any other pipeline, such as deflate followed by shuffle (which MSC Nastran writes),
// is read unverified, so the over-read stays possible for it.
// Listing the chunks needs HDF5 1.10.5; older libraries are not checked.
//
// A compact or contiguous dataset is checked first (h5_check_storage): libhdf5 1.10
// copies a compact dataset's elements out of its stored bytes without checking that
// there are enough of them, so a compact dataset stored short -- the fuzzer found one
// stored in 0 bytes behind a 6 x 3 extent -- reads from a null or short buffer.
void h5_check_chunks(hid_t dset, const std::string& rName, hsize_t Row0, hsize_t Row1) {
    Hid dcpl(H5Dget_create_plist(dset), H5Pclose);
    const H5D_layout_t layout = H5Pget_layout(dcpl);
    h5u_check_extent(dset, dcpl, rName, layout, Row0, Row1);
    if (layout == H5D_COMPACT || layout == H5D_CONTIGUOUS) {
        h5_check_storage(dset, rName, layout);
        return;
    }
#if H5_VERSION_GE(1, 10, 5)
    if (layout != H5D_CHUNKED)
        return;
    const int nfilters = H5Pget_nfilters(dcpl);
    if (nfilters < 0)
        throw ReadError("HDF5: could not list the filters of dataset '" + rName + "'");
    std::vector<H5Z_filter_t> ids(static_cast<std::size_t>(nfilters));
    for (int f = 0; f < nfilters; ++f) {
        unsigned flags = 0;
        unsigned config = 0;
        std::size_t nelmts = 0;
        ids[static_cast<std::size_t>(f)] = H5Pget_filter2(dcpl, static_cast<unsigned>(f), &flags,
                                                          &nelmts, nullptr, 0, nullptr, &config);
    }
    // A checksum must come last: libhdf5 verifies it and strips its 4 bytes.
    const bool checksum = nfilters > 0 && ids.back() == H5Z_FILTER_FLETCHER32;
    const int inner = checksum ? nfilters - 1 : nfilters;
    bool deflate = false;
    for (int f = 0; f < inner; ++f) {
        const bool last = f == inner - 1;
        const H5Z_filter_t id = ids[static_cast<std::size_t>(f)];
        if (id == H5Z_FILTER_SHUFFLE && f == 0)
            continue;
        if (id == H5Z_FILTER_DEFLATE && last) {
            deflate = true;
            continue;
        }
        return;  // not a pipeline this check can verify: the dataset is read unverified
    }
#ifndef MESHIOPLUSPLUS_HAS_ZLIB
    if (deflate)
        return;  // this build cannot inflate a chunk to verify it: read it unverified
#endif
    Hid space(H5Dget_space(dset), H5Sclose);
    const int rank = H5Sget_simple_extent_ndims(space);
    if (rank <= 0)
        return;
    std::vector<hsize_t> chunk(static_cast<std::size_t>(rank));
    if (H5Pget_chunk(dcpl, rank, chunk.data()) != rank)
        return;
    Hid dt(H5Dget_type(dset), H5Tclose);
    hsize_t expected = H5Tget_size(dt);
    for (hsize_t c : chunk) {
        if (c == 0)
            return;
        if (expected > std::numeric_limits<std::size_t>::max() / c)
            throw ReadError("HDF5: a chunk of dataset '" + rName + "' is too large");
        expected *= c;
    }
    hsize_t nchunks = 0;
    if (H5Dget_num_chunks(dset, space, &nchunks) < 0)
        throw ReadError("HDF5: could not list the chunks of dataset '" + rName + "'");
    // Mask bits index the whole pipeline: a set bit means that filter was skipped.
    const unsigned deflate_bit = deflate ? 1u << static_cast<unsigned>(inner - 1) : 0u;
    const unsigned checksum_bit = checksum ? 1u << static_cast<unsigned>(nfilters - 1) : 0u;
    std::vector<hsize_t> offset(static_cast<std::size_t>(rank));
    std::vector<std::uint8_t> stored;
    std::vector<std::uint8_t> inflated;
    // The chunks are in this file, so no record may claim more bytes than the file holds. The
    // records come from the chunk index, which a corrupt file damages: the buffers below are
    // sized within the file's own size (the stored one at most that, the inflated one 1032 times).
    Hid file(H5Iget_file_id(dset), H5Fclose);
    hsize_t file_size = 0;
    if (!file.Valid() || H5Fget_filesize(file, &file_size) < 0)
        throw ReadError("HDF5: could not read the size of the file holding dataset '" + rName +
                        "'");
    for (hsize_t i = 0; i < nchunks; ++i) {
        unsigned mask = 0;
        haddr_t addr = 0;
        hsize_t size = 0;
        if (H5Dget_chunk_info(dset, space, i, offset.data(), &mask, &addr, &size) < 0)
            throw ReadError("HDF5: could not read chunk " + std::to_string(i) + " of dataset '" +
                            rName + "'");
        // Only the chunks that hold rows [Row0, Row1) are read, so only they are checked.
        if (offset[0] >= Row1 || offset[0] + chunk[0] <= Row0)
            continue;
        // libhdf5 strips the checksum, the 4 bytes at the end of the record, when it was applied.
        const bool checksummed = checksum && !(mask & checksum_bit);
        if (checksummed && size < 4)
            throw ReadError("HDF5: chunk " + std::to_string(i) + " of dataset '" + rName +
                            "' is shorter than its checksum");
        const hsize_t payload = checksummed ? size - 4 : size;
        if (!deflate || (mask & deflate_bit)) {
            if (payload != expected)
                throw ReadError("HDF5: chunk " + std::to_string(i) + " of dataset '" + rName +
                                "' is stored in " + std::to_string(payload) + " bytes, not " +
                                std::to_string(expected));
            continue;
        }
#ifdef MESHIOPLUSPLUS_HAS_ZLIB
        // A record larger than the file is refused before its buffer is sized.
        if (size > file_size)
            throw ReadError("HDF5: chunk " + std::to_string(i) + " of dataset '" + rName +
                            "' is recorded as " + std::to_string(size) +
                            " bytes, more than the file holds (" + std::to_string(file_size) +
                            " bytes)");
        // A zlib stream expands at most 1032 to 1, which bounds the buffer below.
        if (payload > std::numeric_limits<hsize_t>::max() / 1032 ||
            expected > payload * 1032 + 1024)
            throw ReadError("HDF5: a compressed chunk " + std::to_string(i) + " of dataset '" +
                            rName + "' cannot inflate to " + std::to_string(expected) + " bytes");
        stored.resize(static_cast<std::size_t>(size));
        inflated.resize(static_cast<std::size_t>(expected));
        unsigned read_mask = 0;
#if H5_VERSION_GE(2, 0, 0)
        std::size_t got = stored.size();
        const herr_t rc =
            H5Dread_chunk2(dset, H5P_DEFAULT, offset.data(), &read_mask, stored.data(), &got);
        if (rc < 0 || got != stored.size())
#else
        const herr_t rc =
            H5Dread_chunk(dset, H5P_DEFAULT, offset.data(), &read_mask, stored.data());
        if (rc < 0)
#endif
            throw ReadError("HDF5: could not read compressed chunk " + std::to_string(i) +
                            " of dataset '" + rName + "'");
        uLongf n = static_cast<uLongf>(inflated.size());
        const int zrc = uncompress(inflated.data(), &n, stored.data(), static_cast<uLong>(payload));
        if (zrc != Z_OK || static_cast<std::size_t>(n) != inflated.size())
            throw ReadError("HDF5: a compressed chunk " + std::to_string(i) + " of dataset '" +
                            rName + "' does not inflate to " + std::to_string(expected) + " bytes");
#else
        throw ReadError("HDF5: dataset '" + rName +
                        "' is compressed, and this build has no zlib to verify it");
#endif
    }
#else
    (void)dset;
    (void)rName;
#endif
}

}  // namespace

void verify_chunks(hid_t dset, const std::string& rName) {
    h5_check_chunks(dset, rName, 0, std::numeric_limits<hsize_t>::max());
}

void verify_chunk_rows(hid_t dset, const std::string& rName, std::size_t Row0, std::size_t Count) {
    if (Count == 0)
        return;
    const hsize_t max = std::numeric_limits<hsize_t>::max();
    const hsize_t row0 = static_cast<hsize_t>(Row0);
    const hsize_t count = static_cast<hsize_t>(Count);
    h5_check_chunks(dset, rName, row0, count > max - row0 ? max : row0 + count);
}

NDArray read_dataset(hid_t loc, const std::string& rName) {
    Hid d = open_dataset(loc, rName);
    if (!d.Valid())
        throw ReadError("HDF5: missing dataset '" + rName + "'");
    verify_chunks(d, rName);
    Hid space(H5Dget_space(d), H5Sclose);
    int ndim = H5Sget_simple_extent_ndims(space);
    std::vector<hsize_t> hdims(ndim > 0 ? static_cast<std::size_t>(ndim) : 0);
    if (ndim > 0)
        H5Sget_simple_extent_dims(space, hdims.data(), nullptr);
    Hid dt(H5Dget_type(d), H5Tclose);

    std::vector<std::size_t> shape(hdims.begin(), hdims.end());
    if (shape.empty())
        shape.push_back(1);  // scalar -> length-1

    DType mdt{};
    if (H5Tget_class(dt) == H5T_ARRAY) {
        Hid base(H5Tget_super(dt), H5Tclose);
        mdt = dtype_from_h5(base);
        int arank = H5Tget_array_ndims(dt);
        std::vector<hsize_t> adims(arank > 0 ? static_cast<std::size_t>(arank) : 0);
        if (arank > 0)
            H5Tget_array_dims2(dt, adims.data());
        for (hsize_t ad : adims)
            shape.push_back(static_cast<std::size_t>(ad));
    } else {
        mdt = dtype_from_h5(dt);
    }

    // Uninitialized: H5Dread overwrites every element (or throws), so zero-
    // filling first would be a wasted pass over the whole dataset.
    NDArray out = NDArray::Uninit(mdt, shape);
    if (out.Size() > 0) {
        // For ARRAY-typed datasets the memory type must be the matching array
        // type; for scalar types the plain native type suffices.
        if (H5Tget_class(dt) == H5T_ARRAY) {
            int arank = H5Tget_array_ndims(dt);
            std::vector<hsize_t> adims(arank > 0 ? static_cast<std::size_t>(arank) : 0);
            if (arank > 0)
                H5Tget_array_dims2(dt, adims.data());
            Hid mem(H5Tarray_create2(native_type(mdt), static_cast<unsigned>(arank), adims.data()),
                    H5Tclose);
            if (H5Dread(d, mem, H5S_ALL, H5S_ALL, H5P_DEFAULT, out.Data()) < 0)
                throw ReadError("HDF5: failed reading dataset '" + rName + "'");
        } else {
#ifdef MESHIOPLUSPLUS_H5_PARALLEL_DEFLATE
            if (!hdims.empty() && h5u_read_deflate_chunks(d, dt, out, hdims, 0, hdims[0]))
                return out;
#endif
            if (H5Dread(d, native_type(mdt), H5S_ALL, H5S_ALL, H5P_DEFAULT, out.Data()) < 0)
                throw ReadError("HDF5: failed reading dataset '" + rName + "'");
        }
    }
    return out;
}

namespace {

/// The dataset `write_dataset` and `RowStream` fill: contiguous, or (with a
/// gzip level and at least one value) chunked by `rChunkRows` whole rows.
Hid h5u_create_dataset(hid_t Loc, const std::string& rName, DType Dt,
                       const std::vector<hsize_t>& rDims, int GzipLevel, hsize_t& rChunkRows) {
    Hid space(H5Screate_simple(static_cast<int>(rDims.size()), rDims.data(), nullptr), H5Sclose);
    Hid dcpl(H5Pcreate(H5P_DATASET_CREATE), H5Pclose);
    rChunkRows = 0;
    if (GzipLevel >= 0 && std::find(rDims.begin(), rDims.end(), hsize_t{0}) == rDims.end()) {
        std::vector<hsize_t> chunk = rDims;
        rChunkRows = chunk[0] = h5u_chunk_rows(rDims, dtype_size(Dt));
        H5Pset_chunk(dcpl, static_cast<int>(chunk.size()), chunk.data());
        H5Pset_deflate(dcpl, static_cast<unsigned>(GzipLevel));
    }
    Hid d(H5Dcreate2(Loc, rName.c_str(), file_type(Dt), space, H5P_DEFAULT, dcpl, H5P_DEFAULT),
          H5Dclose);
    if (!d.Valid())
        throw WriteError("HDF5: could not create dataset '" + rName + "'");
    return d;
}

/// Rows [Row0, Row0 + Count) of a dataset of extent `rDims`, through HDF5's own
/// filters.
void h5u_write_rows(hid_t d, const std::string& rName, DType Dt, const std::vector<hsize_t>& rDims,
                    hsize_t Row0, hsize_t Count, const void* pRows) {
    Hid fspace(H5Dget_space(d), H5Sclose);
    std::vector<hsize_t> start(rDims.size(), 0), count(rDims);
    start[0] = Row0;
    count[0] = Count;
    if (H5Sselect_hyperslab(fspace, H5S_SELECT_SET, start.data(), nullptr, count.data(), nullptr) <
        0)
        throw WriteError("HDF5: could not select rows of dataset '" + rName + "'");
    Hid mem(H5Screate_simple(static_cast<int>(rDims.size()), count.data(), nullptr), H5Sclose);
    if (H5Dwrite(d, native_type(Dt), mem, fspace, H5P_DEFAULT, pRows) < 0)
        throw WriteError("HDF5: failed writing rows of dataset '" + rName + "'");
}

}  // namespace

RowStream::RowStream(hid_t Loc, const std::string& rName, DType Dt,
                     const std::vector<std::size_t>& rShape, int GzipLevel)
    : mName(rName), mDtype(Dt), mDims(rShape.begin(), rShape.end()), mGzip(GzipLevel) {
    if (mDims.empty())
        mDims.push_back(0);
    mRowBytes = dtype_size(Dt);
    for (std::size_t i = 1; i < mDims.size(); ++i)
        mRowBytes *= static_cast<std::size_t>(mDims[i]);
    mDataset = h5u_create_dataset(Loc, rName, Dt, mDims, GzipLevel, mChunkRows);
}

void RowStream::WriteRows(const void* pRows, hsize_t NumRows) {
    if (NumRows == 0)
        return;
#ifdef MESHIOPLUSPLUS_H5_PARALLEL_DEFLATE
    if (mChunkRows != 0 && mChunkRows < mDims[0] &&
        h5u_write_deflate_chunks(mDataset, pRows, mDtype, mRowBytes, mRow, NumRows, mDims.size(),
                                 mChunkRows, mGzip)) {
        mRow += NumRows;
        return;
    }
#endif
    h5u_write_rows(mDataset, mName, mDtype, mDims, mRow, NumRows, pRows);
    mRow += NumRows;
}

void RowStream::Append(const void* pRows, std::size_t NumRows) {
    if (mRowBytes == 0 || NumRows == 0)
        return;
    const auto* src = static_cast<const std::byte*>(pRows);
    if (mChunkRows == 0) {
        WriteRows(src, NumRows);
        return;
    }
    const std::size_t chunk = static_cast<std::size_t>(mChunkRows);
    if (!mPending.empty()) {
        const std::size_t take = std::min(NumRows, chunk - mPending.size() / mRowBytes);
        // resize + memcpy: GCC 13 at -O3 reports a false -Wstringop-overflow on insert.
        const std::size_t have = mPending.size();
        mPending.resize(have + take * mRowBytes);
        std::memcpy(mPending.data() + have, src, take * mRowBytes);
        src += take * mRowBytes;
        NumRows -= take;
        if (mPending.size() < chunk * mRowBytes)
            return;
        WriteRows(mPending.data(), mChunkRows);
        mPending.clear();
    }
    const std::size_t whole = NumRows / chunk * chunk;
    WriteRows(src, whole);
    mPending.assign(src + whole * mRowBytes, src + NumRows * mRowBytes);
}

void RowStream::Finish() {
    if (mRowBytes != 0)
        WriteRows(mPending.data(), mPending.size() / mRowBytes);
    std::vector<std::byte>().swap(mPending);
    mDataset.Reset();
}

void write_dataset(hid_t loc, const std::string& rName, const NDArray& rArr, int gzip_level) {
    std::vector<hsize_t> hdims(rArr.Shape().begin(), rArr.Shape().end());
    if (hdims.empty())
        hdims.push_back(0);
    hsize_t chunk_rows = 0;
    const Hid d = h5u_create_dataset(loc, rName, rArr.Dtype(), hdims, gzip_level, chunk_rows);
    const bool compress = chunk_rows != 0;
#ifdef MESHIOPLUSPLUS_H5_PARALLEL_DEFLATE
    if (compress && chunk_rows < hdims[0] &&
        h5u_write_deflate_chunks(d, rArr.Data(), rArr.Dtype(),
                                 rArr.Nbytes() / static_cast<std::size_t>(hdims[0]), 0, hdims[0],
                                 hdims.size(), chunk_rows, gzip_level))
        return;
#endif
    if (rArr.Size() > 0) {
        if (H5Dwrite(d, native_type(rArr.Dtype()), H5S_ALL, H5S_ALL, H5P_DEFAULT, rArr.Data()) < 0)
            throw WriteError("HDF5: failed writing dataset '" + rName + "'");
    }
}

bool has_attr(hid_t loc, const std::string& rName) {
    return H5Aexists(loc, rName.c_str()) > 0;
}

namespace {

// The readers take one value from an attribute, so the attribute must hold one
// element whose stored bytes are exactly its type's size. HDF5 2.2.0 still reads
// past the end of an attribute whose stored size disagrees with its type (the
// fuzz shard's HMF input stores 16 bytes for one 8-byte string), so these checks
// run before any H5Aread instead of trusting the library.
void h5u_check_one_value(hid_t a, const std::string& rName) {
    Hid space(H5Aget_space(a), H5Sclose);
    if (!space.Valid() || H5Sget_simple_extent_npoints(space) != 1)
        throw ReadError("HDF5: attribute '" + rName + "' does not hold one value");
}

void h5u_check_stored_size(hid_t a, hid_t ftype, const std::string& rName) {
    const std::size_t want = H5Tget_size(ftype);
    const std::size_t stored = static_cast<std::size_t>(H5Aget_storage_size(a));
    if (stored != want)
        throw ReadError("HDF5: attribute '" + rName + "' stores " + std::to_string(stored) +
                        " bytes for a " + std::to_string(want) + "-byte value");
}

}  // namespace

std::int64_t read_attr_int(hid_t loc, const std::string& rName) {
    Hid a(H5Aopen(loc, rName.c_str(), H5P_DEFAULT), H5Aclose);
    if (!a.Valid())
        throw ReadError("HDF5: missing attribute '" + rName + "'");
    Hid t(H5Aget_type(a), H5Tclose);
    h5u_check_one_value(a, rName);
    h5u_check_stored_size(a, t, rName);
    std::int64_t v = 0;
    if (H5Aread(a, H5T_NATIVE_INT64, &v) < 0)
        throw ReadError("HDF5: failed reading attribute '" + rName + "'");
    return v;
}

void write_attr_int(hid_t loc, const std::string& rName, std::int64_t v, hid_t ftype) {
    Hid space(H5Screate(H5S_SCALAR), H5Sclose);
    Hid a(H5Acreate2(loc, rName.c_str(), ftype, space, H5P_DEFAULT, H5P_DEFAULT), H5Aclose);
    if (!a.Valid())
        throw WriteError("HDF5: could not create attribute '" + rName + "'");
    H5Awrite(a, H5T_NATIVE_INT64, &v);
}

std::string read_attr_string(hid_t loc, const std::string& rName) {
    Hid a(H5Aopen(loc, rName.c_str(), H5P_DEFAULT), H5Aclose);
    if (!a.Valid())
        throw ReadError("HDF5: missing attribute '" + rName + "'");
    Hid t(H5Aget_type(a), H5Tclose);
    h5u_check_one_value(a, rName);
    if (H5Tis_variable_str(t) > 0) {
        // A variable-length element is a 4-byte length plus a global-heap
        // reference (4 or 8 byte address, 4 byte index): 12 or 16 bytes.
        const hsize_t stored = H5Aget_storage_size(a);
        if (stored != 12 && stored != 16)
            throw ReadError("HDF5: attribute '" + rName + "' has a malformed string reference");
        char* p = nullptr;
        Hid mt(H5Tcopy(H5T_C_S1), H5Tclose);
        H5Tset_size(mt, H5T_VARIABLE);
        H5Tset_cset(mt, H5Tget_cset(t));
        if (H5Aread(a, mt, reinterpret_cast<void*>(&p)) < 0 || p == nullptr)
            throw ReadError("HDF5: failed reading attribute '" + rName + "'");
        std::string out(p);
        H5free_memory(p);
        return out;
    }
    h5u_check_stored_size(a, t, rName);
    std::size_t sz = H5Tget_size(t);
    std::vector<char> buf(sz + 1, '\0');
    Hid mt(H5Tcopy(H5T_C_S1), H5Tclose);
    H5Tset_size(mt, sz);
    H5Tset_cset(mt, H5Tget_cset(t));
    // NULLPAD memory type: converting a NULLPAD file string into a NULLTERM
    // memory string of the same size would truncate the last character to
    // make room for the terminator.
    H5Tset_strpad(mt, H5T_STR_NULLPAD);
    if (H5Aread(a, mt, buf.data()) < 0)
        throw ReadError("HDF5: failed reading attribute '" + rName + "'");
    // trim trailing NULs/spaces
    std::string out(buf.data(), strnlen(buf.data(), sz));
    while (!out.empty() && out.back() == ' ')
        out.pop_back();
    return out;
}

void write_attr_string(hid_t loc, const std::string& rName, const std::string& rValue) {
    Hid space(H5Screate(H5S_SCALAR), H5Sclose);
    Hid t(H5Tcopy(H5T_C_S1), H5Tclose);
    H5Tset_size(t, H5T_VARIABLE);
    H5Tset_cset(t, H5T_CSET_UTF8);
    Hid a(H5Acreate2(loc, rName.c_str(), t, space, H5P_DEFAULT, H5P_DEFAULT), H5Aclose);
    if (!a.Valid())
        throw WriteError("HDF5: could not create attribute '" + rName + "'");
    const char* p = rValue.c_str();
    H5Awrite(a, t, reinterpret_cast<const void*>(&p));
}

void write_attr_string_fixed(hid_t loc, const std::string& rName, const std::string& rValue) {
    if (rValue.empty())
        throw WriteError("HDF5: fixed-length string attribute '" + rName +
                         "' cannot be empty (HDF5 has no zero-size string type)");
    for (const char raw_char : rValue) {
        unsigned char c = static_cast<unsigned char>(raw_char);
        if (c > 0x7F)
            throw WriteError("HDF5: attribute '" + rName + "' must be ASCII");
    }
    Hid space(H5Screate(H5S_SCALAR), H5Sclose);
    Hid t(H5Tcopy(H5T_C_S1), H5Tclose);
    H5Tset_size(t, rValue.size());
    H5Tset_cset(t, H5T_CSET_ASCII);
    H5Tset_strpad(t, H5T_STR_NULLPAD);
    Hid a(H5Acreate2(loc, rName.c_str(), t, space, H5P_DEFAULT, H5P_DEFAULT), H5Aclose);
    if (!a.Valid())
        throw WriteError("HDF5: could not create attribute '" + rName + "'");
    if (H5Awrite(a, t, rValue.data()) < 0)
        throw WriteError("HDF5: failed writing attribute '" + rName + "'");
}

void write_attr_int_array(hid_t loc, const std::string& rName,
                          const std::vector<std::int64_t>& rValues, hid_t ftype) {
    if (rValues.empty())
        throw WriteError("HDF5: integer array attribute '" + rName + "' cannot be empty");
    const hsize_t dim = rValues.size();
    Hid space(H5Screate_simple(1, &dim, nullptr), H5Sclose);
    Hid a(H5Acreate2(loc, rName.c_str(), ftype, space, H5P_DEFAULT, H5P_DEFAULT), H5Aclose);
    if (!a.Valid())
        throw WriteError("HDF5: could not create attribute '" + rName + "'");
    if (H5Awrite(a, H5T_NATIVE_INT64, rValues.data()) < 0)
        throw WriteError("HDF5: failed writing attribute '" + rName + "'");
}

std::vector<std::int64_t> read_attr_int_array(hid_t loc, const std::string& rName) {
    Hid a(H5Aopen(loc, rName.c_str(), H5P_DEFAULT), H5Aclose);
    if (!a.Valid())
        throw ReadError("HDF5: missing attribute '" + rName + "'");
    Hid t(H5Aget_type(a), H5Tclose);
    if (H5Tget_class(t) != H5T_INTEGER)
        throw ReadError("HDF5: attribute '" + rName + "' is not an integer");
    Hid space(H5Aget_space(a), H5Sclose);
    const hssize_t n = H5Sget_simple_extent_npoints(space);
    if (n < 0)
        throw ReadError("HDF5: could not size attribute '" + rName + "'");
    std::vector<std::int64_t> out(static_cast<std::size_t>(n));
    if (n > 0 && H5Aread(a, H5T_NATIVE_INT64, out.data()) < 0)
        throw ReadError("HDF5: failed reading attribute '" + rName + "'");
    return out;
}

std::vector<std::size_t> dataset_shape(hid_t loc, const std::string& rName) {
    Hid d = open_dataset(loc, rName);
    if (!d.Valid())
        throw ReadError("HDF5: missing dataset '" + rName + "'");
    Hid space(H5Dget_space(d), H5Sclose);
    const int ndim = H5Sget_simple_extent_ndims(space);
    std::vector<hsize_t> dims(ndim > 0 ? static_cast<std::size_t>(ndim) : 0);
    if (ndim > 0)
        H5Sget_simple_extent_dims(space, dims.data(), nullptr);
    std::vector<std::size_t> shape(dims.begin(), dims.end());
    if (shape.empty())
        shape.push_back(1);  // scalar -> length-1, as read_dataset reports it
    return shape;
}

NDArray read_dataset_rows(hid_t loc, const std::string& rName, std::size_t Row0,
                          std::size_t Count) {
    Hid d = open_dataset(loc, rName);
    if (!d.Valid())
        throw ReadError("HDF5: missing dataset '" + rName + "'");
    Hid space(H5Dget_space(d), H5Sclose);
    const int ndim = H5Sget_simple_extent_ndims(space);
    if (ndim < 1)
        throw ReadError("HDF5: dataset '" + rName + "' is scalar; it has no rows to slice");
    std::vector<hsize_t> dims(static_cast<std::size_t>(ndim));
    H5Sget_simple_extent_dims(space, dims.data(), nullptr);
    if (Row0 > dims[0] || Count > dims[0] - Row0)
        throw ReadError("HDF5: rows [" + std::to_string(Row0) + ", " +
                        std::to_string(Row0 + Count) + ") are outside dataset '" + rName + "' of " +
                        std::to_string(dims[0]) + " rows");

    Hid dt(H5Dget_type(d), H5Tclose);
    const DType mdt = dtype_from_h5(dt);
    std::vector<std::size_t> shape(dims.begin(), dims.end());
    shape[0] = Count;
    verify_chunk_rows(d, rName, Row0, Count);
    NDArray out = NDArray::Uninit(mdt, shape);  // H5Dread fills it, or throws
    if (Count == 0 || out.Size() == 0)
        return out;

    std::vector<hsize_t> start(static_cast<std::size_t>(ndim), 0);
    std::vector<hsize_t> count(dims);
    start[0] = Row0;
    count[0] = Count;
    if (H5Sselect_hyperslab(space, H5S_SELECT_SET, start.data(), nullptr, count.data(), nullptr) <
        0)
        throw ReadError("HDF5: could not select rows of dataset '" + rName + "'");
    Hid mem(H5Screate_simple(ndim, count.data(), nullptr), H5Sclose);
#ifdef MESHIOPLUSPLUS_H5_PARALLEL_DEFLATE
    if (h5u_read_deflate_chunks(d, dt, out, dims, static_cast<hsize_t>(Row0),
                                static_cast<hsize_t>(Count)))
        return out;
#endif
    if (H5Dread(d, native_type(mdt), mem, space, H5P_DEFAULT, out.Data()) < 0)
        throw ReadError("HDF5: failed reading rows of dataset '" + rName + "'");
    return out;
}

void create_appendable_dataset(hid_t loc, const std::string& rName, DType dt,
                               const std::vector<std::size_t>& rRowShape, std::size_t ChunkRows,
                               int gzip_level) {
    std::size_t row_elems = 1;
    for (std::size_t e : rRowShape) {
        if (e == 0)
            throw WriteError("HDF5: appendable dataset '" + rName +
                             "' cannot have a zero-length row dimension");
        row_elems *= e;
    }
    if (ChunkRows == 0) {
        // Aim for ~1 MiB chunks: small enough that a short series does not pad a
        // whole megabyte per dataset, large enough that a long one is not all metadata.
        constexpr std::size_t kTargetBytes = std::size_t{1} << 20;
        const std::size_t row_bytes = std::max<std::size_t>(1, row_elems * dtype_size(dt));
        ChunkRows = std::max<std::size_t>(1, kTargetBytes / row_bytes);
    }

    const int rank = static_cast<int>(rRowShape.size()) + 1;
    std::vector<hsize_t> dims(static_cast<std::size_t>(rank), 0);
    std::vector<hsize_t> maxdims(static_cast<std::size_t>(rank), 0);
    std::vector<hsize_t> chunk(static_cast<std::size_t>(rank), 0);
    maxdims[0] = H5S_UNLIMITED;
    chunk[0] = ChunkRows;
    for (std::size_t i = 0; i < rRowShape.size(); ++i) {
        dims[i + 1] = maxdims[i + 1] = chunk[i + 1] = rRowShape[i];
    }
    Hid space(H5Screate_simple(rank, dims.data(), maxdims.data()), H5Sclose);
    Hid dcpl(H5Pcreate(H5P_DATASET_CREATE), H5Pclose);
    if (H5Pset_chunk(dcpl, rank, chunk.data()) < 0)
        throw WriteError("HDF5: could not chunk dataset '" + rName + "'");
    if (gzip_level >= 0)
        H5Pset_deflate(dcpl, static_cast<unsigned>(gzip_level));
    Hid d(H5Dcreate2(loc, rName.c_str(), file_type(dt), space, H5P_DEFAULT, dcpl, H5P_DEFAULT),
          H5Dclose);
    if (!d.Valid())
        throw WriteError("HDF5: could not create dataset '" + rName + "'");
}

void append_rows(hid_t loc, const std::string& rName, const NDArray& rRows) {
    Hid d = open_dataset(loc, rName);
    if (!d.Valid())
        throw WriteError("HDF5: missing dataset '" + rName + "'");
    Hid space(H5Dget_space(d), H5Sclose);
    const int ndim = H5Sget_simple_extent_ndims(space);
    if (ndim < 1 || static_cast<std::size_t>(ndim) != rRows.Shape().size())
        throw WriteError("HDF5: appended rows for '" + rName + "' have rank " +
                         std::to_string(rRows.Shape().size()) + ", the dataset has rank " +
                         std::to_string(ndim));
    std::vector<hsize_t> dims(static_cast<std::size_t>(ndim));
    std::vector<hsize_t> maxdims(static_cast<std::size_t>(ndim));
    H5Sget_simple_extent_dims(space, dims.data(), maxdims.data());
    if (maxdims[0] != H5S_UNLIMITED)
        throw WriteError("HDF5: dataset '" + rName + "' is not extendable");
    for (std::size_t i = 1; i < dims.size(); ++i) {
        if (dims[i] != rRows.Shape()[i])
            throw WriteError("HDF5: appended rows for '" + rName +
                             "' have row shape differing "
                             "from the dataset's in dimension " +
                             std::to_string(i));
    }
    const std::size_t n = rRows.Shape()[0];
    if (n == 0)
        return;

    std::vector<hsize_t> newdims(dims);
    newdims[0] = dims[0] + n;
    if (H5Dset_extent(d, newdims.data()) < 0)
        throw WriteError("HDF5: could not extend dataset '" + rName + "'");
    // Rows [Row0, Row0 + Count) of rRows' bytes, through HDF5's own filter.
    const std::size_t row_bytes = rRows.Nbytes() / n;
    const auto write_rows = [&](hsize_t Row0, hsize_t Count, const void* pSrc) {
        h5u_write_rows(d, rName, rRows.Dtype(), dims, Row0, Count, pSrc);
    };
#ifdef MESHIOPLUSPLUS_H5_PARALLEL_DEFLATE
    // The whole chunks of a gzip dataset compressed in parallel (roadmap
    // 5.8.1): the rows that finish the dataset's last, partly written chunk
    // go through HDF5 (which reads, extends and re-deflates it); the rest
    // start on a chunk boundary and take the direct-chunk path whole-dataset
    // writes take, when they span more than one chunk.
    hsize_t chunk_rows = 0;
    const int level = h5u_deflate_only_level(d, newdims, chunk_rows);
    if (level >= 0) {
        const hsize_t aligned = (dims[0] + chunk_rows - 1) / chunk_rows * chunk_rows;
        const hsize_t head = std::min<hsize_t>(static_cast<hsize_t>(n), aligned - dims[0]);
        const hsize_t rest = static_cast<hsize_t>(n) - head;
        if (rest > chunk_rows &&
            H5Tequal(file_type(rRows.Dtype()), native_type(rRows.Dtype())) > 0) {
            const auto* src = rRows.Data();
            if (head > 0)
                write_rows(dims[0], head, src);
            if (h5u_write_deflate_chunks(d, src + static_cast<std::size_t>(head) * row_bytes,
                                         rRows.Dtype(), row_bytes, aligned, rest,
                                         static_cast<std::size_t>(ndim), chunk_rows, level))
                return;
        }
    }
#endif
    write_rows(dims[0], static_cast<hsize_t>(n), rRows.Data());
}

std::size_t dataset_num_rows(hid_t loc, const std::string& rName) {
    Hid d = open_dataset(loc, rName);
    if (!d.Valid())
        throw ReadError("HDF5: missing dataset '" + rName + "'");
    Hid space(H5Dget_space(d), H5Sclose);
    const int ndim = H5Sget_simple_extent_ndims(space);
    if (ndim < 1)
        throw ReadError("HDF5: dataset '" + rName + "' is scalar; it has no rows");
    std::vector<hsize_t> dims(static_cast<std::size_t>(ndim));
    H5Sget_simple_extent_dims(space, dims.data(), nullptr);
    return static_cast<std::size_t>(dims[0]);
}

void rewrite_dataset(hid_t loc, const std::string& rName, const NDArray& rArr) {
    Hid d = open_dataset(loc, rName);
    if (!d.Valid())
        throw WriteError("HDF5: missing dataset '" + rName + "'");
    Hid space(H5Dget_space(d), H5Sclose);
    const int ndim = H5Sget_simple_extent_ndims(space);
    std::vector<hsize_t> dims(static_cast<std::size_t>(ndim > 0 ? ndim : 0));
    if (ndim > 0)
        H5Sget_simple_extent_dims(space, dims.data(), nullptr);
    if (dims.empty())
        dims.push_back(1);
    const std::vector<std::size_t> want(dims.begin(), dims.end());
    if (rArr.Shape() != want)
        throw WriteError("HDF5: cannot rewrite dataset '" + rName + "' with a different shape");
    if (rArr.Size() == 0)
        return;
    if (H5Dwrite(d, native_type(rArr.Dtype()), H5S_ALL, H5S_ALL, H5P_DEFAULT, rArr.Data()) < 0)
        throw WriteError("HDF5: failed rewriting dataset '" + rName + "'");
}

Hid create_group_crt(hid_t loc, const std::string& rName) {
    Hid gcpl(H5Pcreate(H5P_GROUP_CREATE), H5Pclose);
    if (H5Pset_link_creation_order(gcpl, H5P_CRT_ORDER_TRACKED | H5P_CRT_ORDER_INDEXED) < 0)
        throw WriteError("HDF5: could not request creation-order tracking for group '" + rName +
                         "'");
    Hid g(H5Gcreate2(loc, rName.c_str(), H5P_DEFAULT, gcpl, H5P_DEFAULT), H5Gclose);
    if (!g.Valid())
        throw WriteError("HDF5: could not create group '" + rName + "'");
    return g;
}

void create_soft_link(hid_t loc, const std::string& rName, const std::string& rTargetPath) {
    if (H5Lcreate_soft(rTargetPath.c_str(), loc, rName.c_str(), H5P_DEFAULT, H5P_DEFAULT) < 0)
        throw WriteError("HDF5: could not create soft link '" + rName + "' -> '" + rTargetPath +
                         "'");
}

bool is_soft_link(hid_t loc, const std::string& rName) {
    if (!exists(loc, rName))
        return false;
    H5L_info_t info;
    if (H5Lget_info(loc, rName.c_str(), &info, H5P_DEFAULT) < 0)
        return false;
    return info.type == H5L_TYPE_SOFT;
}

std::string soft_link_target(hid_t loc, const std::string& rName) {
    if (!is_soft_link(loc, rName))
        throw ReadError("HDF5: '" + rName + "' is not a soft link");
    H5L_info_t info;
    if (H5Lget_info(loc, rName.c_str(), &info, H5P_DEFAULT) < 0)
        throw ReadError("HDF5: could not inspect link '" + rName + "'");
    std::vector<char> buf(info.u.val_size + 1, '\0');
    if (H5Lget_val(loc, rName.c_str(), buf.data(), buf.size(), H5P_DEFAULT) < 0)
        throw ReadError("HDF5: could not read soft link '" + rName + "'");
    return std::string(buf.data());
}

std::vector<std::string> group_links(hid_t loc) {
    H5G_info_t info;
    H5Gget_info(loc, &info);
    if (info.nlinks > 1048576)
        throw ReadError("HDF5: group claims too many links");
    std::vector<std::string> names;
    for (hsize_t i = 0; i < info.nlinks; ++i) {
        ssize_t len =
            H5Lget_name_by_idx(loc, ".", H5_INDEX_NAME, H5_ITER_INC, i, nullptr, 0, H5P_DEFAULT);
        if (len < 0)
            throw ReadError("HDF5: could not list group links");
        if (len > 4096)
            throw ReadError("HDF5: link name too long");
        // Empty names cannot be opened later; skip rather than allocate.
        if (len == 0)
            continue;
        std::string name(static_cast<std::size_t>(len), '\0');
        H5Lget_name_by_idx(loc, ".", H5_INDEX_NAME, H5_ITER_INC, i, name.data(),
                           static_cast<std::size_t>(len) + 1, H5P_DEFAULT);
        names.push_back(std::move(name));
    }
    return names;
}

std::vector<std::string> group_links_crt(hid_t loc) {
    H5G_info_t info;
    H5Gget_info(loc, &info);
    if (info.nlinks > 1048576)
        throw ReadError("HDF5: group claims too many links");
    std::vector<std::string> names;
    for (hsize_t i = 0; i < info.nlinks; ++i) {
        ssize_t len = H5Lget_name_by_idx(loc, ".", H5_INDEX_CRT_ORDER, H5_ITER_INC, i, nullptr, 0,
                                         H5P_DEFAULT);
        if (len < 0)
            return group_links(loc);  // creation order not indexed
        if (len > 4096)
            throw ReadError("HDF5: link name too long");
        if (len == 0)
            continue;
        std::string name(static_cast<std::size_t>(len), '\0');
        H5Lget_name_by_idx(loc, ".", H5_INDEX_CRT_ORDER, H5_ITER_INC, i, name.data(),
                           static_cast<std::size_t>(len) + 1, H5P_DEFAULT);
        names.push_back(std::move(name));
    }
    return names;
}

std::vector<CompoundMember> compound_members(hid_t loc, const std::string& rName) {
    Hid d = open_dataset(loc, rName);
    if (!d.Valid())
        throw ReadError("HDF5: missing dataset '" + rName + "'");
    Hid dt(H5Dget_type(d), H5Tclose);
    if (H5Tget_class(dt) != H5T_COMPOUND)
        throw ReadError("HDF5: dataset '" + rName + "' is not a compound table");
    const int n = H5Tget_nmembers(dt);
    std::vector<CompoundMember> out;
    out.reserve(n > 0 ? static_cast<std::size_t>(n) : 0u);
    for (int i = 0; i < n; ++i) {
        CompoundMember m;
        char* name = H5Tget_member_name(dt, static_cast<unsigned>(i));
        if (name != nullptr) {
            m.mName = name;
            H5free_memory(name);
        }
        Hid mt(H5Tget_member_type(dt, static_cast<unsigned>(i)), H5Tclose);
        Hid base;
        hid_t elem = mt;
        if (H5Tget_class(mt) == H5T_ARRAY) {
            const int arank = H5Tget_array_ndims(mt);
            std::vector<hsize_t> adims(arank > 0 ? static_cast<std::size_t>(arank) : 0u);
            if (arank > 0)
                H5Tget_array_dims2(mt, adims.data());
            m.mDims.assign(adims.begin(), adims.end());
            base = Hid(H5Tget_super(mt), H5Tclose);
            elem = base;
        }
        const H5T_class_t cls = H5Tget_class(elem);
        if (cls == H5T_INTEGER || cls == H5T_FLOAT) {
            m.mNumeric = true;
            m.mDtype = dtype_from_h5(elem);
        }
        out.push_back(std::move(m));
    }
    return out;
}

NDArray read_compound_member(hid_t loc, const std::string& rName, const std::string& rMember,
                             std::size_t Row0, std::size_t Count, const DType* pAs) {
    const std::vector<CompoundMember> members = compound_members(loc, rName);
    const CompoundMember* found = nullptr;
    for (const CompoundMember& m : members)
        if (m.mName == rMember)
            found = &m;
    if (found == nullptr || !found->mNumeric)
        throw ReadError("HDF5: compound table '" + rName + "' has no numeric member '" + rMember +
                        "'");
    Hid d = open_dataset(loc, rName);
    Hid space(H5Dget_space(d), H5Sclose);
    if (H5Sget_simple_extent_ndims(space) != 1)
        throw ReadError("HDF5: compound table '" + rName + "' is not one-dimensional");
    hsize_t rows = 0;
    H5Sget_simple_extent_dims(space, &rows, nullptr);
    if (Row0 > rows || Count > rows - Row0)
        throw ReadError("HDF5: rows [" + std::to_string(Row0) + ", " +
                        std::to_string(Row0 + Count) + ") are outside compound table '" + rName +
                        "' of " + std::to_string(rows) + " rows");

    std::vector<std::size_t> shape{Count};
    shape.insert(shape.end(), found->mDims.begin(), found->mDims.end());
    const DType dt = pAs != nullptr ? *pAs : found->mDtype;
    NDArray out(dt, shape);
    if (Count == 0 || out.Size() == 0)
        return out;

    Hid elem;
    if (found->mDims.empty()) {
        elem = Hid(H5Tcopy(native_type(dt)), H5Tclose);
    } else {
        std::vector<hsize_t> adims(found->mDims.begin(), found->mDims.end());
        elem = Hid(
            H5Tarray_create2(native_type(dt), static_cast<unsigned>(adims.size()), adims.data()),
            H5Tclose);
    }
    Hid mem_type(H5Tcreate(H5T_COMPOUND, H5Tget_size(elem)), H5Tclose);
    if (!mem_type.Valid() || H5Tinsert(mem_type, rMember.c_str(), 0, elem) < 0)
        throw ReadError("HDF5: could not build a memory type for '" + rName + "/" + rMember + "'");
    verify_chunk_rows(d, rName, Row0, Count);
    const hsize_t start = Row0;
    const hsize_t count = Count;
    if (H5Sselect_hyperslab(space, H5S_SELECT_SET, &start, nullptr, &count, nullptr) < 0)
        throw ReadError("HDF5: could not select rows of compound table '" + rName + "'");
    Hid mem(H5Screate_simple(1, &count, nullptr), H5Sclose);
    if (H5Dread(d, mem_type, mem, space, H5P_DEFAULT, out.Data()) < 0)
        throw ReadError("HDF5: failed reading member '" + rMember + "' of '" + rName + "'");
    return out;
}

}  // namespace meshioplusplus::h5

#endif  // MESHIOPLUSPLUS_HAS_HDF5
