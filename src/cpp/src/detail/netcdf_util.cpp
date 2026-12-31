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
// Core-private netCDF helpers shared by the netCDF-backed formats. See
// detail/netcdf_util.hpp.

#ifdef MESHIOPLUSPLUS_HAS_NETCDF

// System includes
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <limits>
#include <string>
#include <vector>

// Project includes
#include "netcdf_util.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/detail/hdf5_util.hpp"
#include "meshioplusplus/detail/parse_guard.hpp"
#include "dtype_table.hpp"
#include "../formats/library_preflight.hpp"
#include "read_limits.hpp"

namespace meshioplusplus::detail::nc {

void check(int Status, const char* pWhat, bool Writing, const char* pWho) {
    if (Status != NC_NOERR) {
        std::string msg = std::string(pWho) + ": " + pWhat + ": " + nc_strerror(Status);
        if (Writing)
            throw WriteError(msg);
        throw ReadError(msg);
    }
}

namespace {

/// Every dimension and variable against the file's size. A dimension counts eight bytes
/// an entry: the readers size their tables by dimensions before they read a variable.
void ncu_check_extents(int Ncid, std::uint64_t FileBytes, const char* pWho) {
    constexpr std::uint64_t most = std::numeric_limits<std::uint64_t>::max();
    int ndims = 0;
    int nvars = 0;
    check(nc_inq(Ncid, &ndims, &nvars, nullptr, nullptr), "inq", false, pWho);
    std::vector<int> dims(static_cast<std::size_t>(std::max(ndims, 0)));
    check(nc_inq_dimids(Ncid, &ndims, dims.data(), 0), "inq_dimids", false, pWho);
    char name[NC_MAX_NAME + 1] = {0};
    for (const int d : dims) {
        std::size_t length = 0;
        check(nc_inq_dim(Ncid, d, name, &length), "inq_dim", false, pWho);
        check_expansion(length > most / 8 ? most : length * 8, FileBytes,
                        std::string(pWho) + " dimension '" + name + "'");
    }
    for (int v = 0; v < nvars; ++v) {
        nc_type type = NC_NAT;
        check(nc_inq_varname(Ncid, v, name), "inq_varname", false, pWho);
        check(nc_inq_vartype(Ncid, v, &type), "inq_vartype", false, pWho);
        std::size_t size = 1;
        if (nc_inq_type(Ncid, type, nullptr, &size) != NC_NOERR)
            size = 1;
        std::uint64_t bytes = size;
        for (const std::size_t d : var_dims(Ncid, v, pWho))
            bytes = d != 0 && bytes > most / d ? most : bytes * d;
        check_expansion(bytes, FileBytes, std::string(pWho) + " variable '" + name + "'");
    }
}

}  // namespace

int open_read(const std::string& rPath, const char* pWho) {
    library_preflight_netcdf(rPath);
#ifdef MESHIOPLUSPLUS_HAS_HDF5
    if (H5Fis_hdf5(rPath.c_str()) > 0)
        h5::check_external_links(rPath);
#endif
    int ncid = -1;
    check(nc_open(rPath.c_str(), NC_NOWRITE, &ncid), "open", false, pWho);
    try {
        ncu_check_extents(ncid, file_bytes(rPath), pWho);
    } catch (...) {
        nc_close(ncid);
        throw;
    }
    return ncid;
}

void require_named_dims(int Ncid, int Varid, const char* pWho) {
    int nd = 0;
    check(nc_inq_varndims(Ncid, Varid, &nd), "inq_varndims", false, pWho);
    if (nd <= 0)
        return;
    std::vector<int> ids(static_cast<std::size_t>(nd));
    check(nc_inq_vardimid(Ncid, Varid, ids.data()), "inq_vardimid", false, pWho);
    for (const int id : ids) {
        char dname[NC_MAX_NAME + 1] = {0};
        check(nc_inq_dimname(Ncid, id, dname), "inq_dimname", false, pWho);
        if (std::strncmp(dname, "phony_dim_", 10) != 0)
            continue;
        char vname[NC_MAX_NAME + 1] = {0};
        check(nc_inq_varname(Ncid, Varid, vname), "inq_varname", false, pWho);
        throw ReadError(std::string("meshio++: ") + pWho + ": variable '" + vname +
                        "' uses the dimension '" + dname +
                        "', which the file does not define (netCDF invents such a name for a "
                        "dataset whose dimension scales are missing or corrupt); refusing to "
                        "read it");
    }
}

nc_type nc_type_of(DType Dtype) {
    return detail::DTypeUtils::Pick<nc_type>(
        Dtype, {NC_FLOAT, NC_DOUBLE, NC_BYTE, NC_SHORT, NC_INT, NC_INT64, NC_UBYTE, NC_USHORT,
                NC_UINT, NC_UINT64});
}

DType dtype_of(nc_type Type, const char* pWhoType) {
    switch (Type) {
        case NC_FLOAT:
            return DType::Float32;
        case NC_DOUBLE:
            return DType::Float64;
        case NC_BYTE:
            return DType::Int8;
        case NC_SHORT:
            return DType::Int16;
        case NC_INT:
            return DType::Int32;
        case NC_INT64:
            return DType::Int64;
        case NC_UBYTE:
            return DType::UInt8;
        case NC_USHORT:
            return DType::UInt16;
        case NC_UINT:
            return DType::UInt32;
        case NC_UINT64:
            return DType::UInt64;
        default:
            throw ReadError(std::string(pWhoType) + ": unsupported netCDF variable type");
    }
}

NDArray read_var(int Ncid, int Varid, const std::vector<std::size_t>& rStart,
                 const std::vector<std::size_t>& rCount, const char* pWho, const char* pWhoType) {
    nc_type t = 0;
    check(nc_inq_vartype(Ncid, Varid, &t), "inq_vartype", false, pWho);
    const DType dt = dtype_of(t, pWhoType);
    std::vector<std::size_t> shape(rCount.begin(), rCount.end());
    NDArray out(dt, shape);
    if (out.Size() > 0)
        check(nc_get_vara(Ncid, Varid, rStart.data(), rCount.data(), out.Data()), "get_vara", false,
              pWho);
    return out;
}

std::vector<std::size_t> var_dims(int Ncid, int Varid, const char* pWho) {
    int ndims = 0;
    check(nc_inq_varndims(Ncid, Varid, &ndims), "inq_varndims", false, pWho);
    std::vector<int> dimids(static_cast<std::size_t>(ndims));
    check(nc_inq_vardimid(Ncid, Varid, dimids.data()), "inq_vardimid", false, pWho);
    std::vector<std::size_t> out;
    for (int d : dimids) {
        std::size_t len = 0;
        check(nc_inq_dimlen(Ncid, d, &len), "inq_dimlen", false, pWho);
        out.push_back(len);
    }
    return out;
}

// Covers the 2-D `(n, len_string)` name arrays and the 3-D `(num_qa_rec, four,
// len_string)` QA records, which flatten to 4 strings per record.
std::vector<std::string> read_names(int Ncid, int Varid, const char* pWho) {
    const std::vector<std::size_t> dims = var_dims(Ncid, Varid, pWho);
    if (dims.empty())
        return {};
    const std::size_t w = dims.back();
    std::size_t n = 1;
    for (std::size_t k = 0; k + 1 < dims.size(); ++k)
        n *= dims[k];
    std::vector<char> buf(n * w, '\0');
    if (n * w > 0)
        check(nc_get_var_text(Ncid, Varid, buf.data()), "get names", false, pWho);
    std::vector<std::string> out;
    out.reserve(n);
    for (std::size_t i = 0; i < n; ++i)
        out.emplace_back(buf.data() + i * w, strnlen(buf.data() + i * w, w));
    return out;
}

// NetCDF.jl stores the C string's terminating NUL inside the attribute (an Exodus
// SPHERE block's `elem_type` arrives as "SPHERE\0"); fixed-width writers pad with
// spaces. Both are trimmed.
std::string read_att_text(int Ncid, int Varid, const char* pName, const char* pWho) {
    std::size_t attlen = 0;
    check(nc_inq_attlen(Ncid, Varid, pName, &attlen), pName, false, pWho);
    std::string out(attlen, '\0');
    if (attlen > 0)
        check(nc_get_att_text(Ncid, Varid, pName, out.data()), pName, false, pWho);
    const std::size_t last = out.find_last_not_of(std::string("\0 \t\r\n", 5));
    out.erase(last == std::string::npos ? 0 : last + 1);
    return out;
}

std::vector<std::int64_t> read_ints(int Ncid, int Varid, const char* pWho) {
    // nc_get_var fills the whole variable, so the buffer holds every dimension of it.
    std::size_t n = 1;
    for (const std::size_t d : var_dims(Ncid, Varid, pWho))
        n *= d;
    std::vector<std::int64_t> out(n, 0);
    if (n > 0)
        check(nc_get_var_longlong(Ncid, Varid, reinterpret_cast<long long*>(out.data())),
              "get ints", false, pWho);
    return out;
}

}  // namespace meshioplusplus::detail::nc

#endif  // MESHIOPLUSPLUS_HAS_NETCDF
