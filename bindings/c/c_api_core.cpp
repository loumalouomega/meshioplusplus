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
#include "c_api_internal.hpp"

namespace meshioplusplus::capi {

std::string& capi_last_error() {
    thread_local std::string last_error;
    return last_error;
}

mio_status fail(mio_status code, std::string msg) {
    capi_last_error() = std::move(msg);
    return code;
}

void capi_require(const void* pHandle, const char* pMessage) {
    if (!pHandle)
        throw meshioplusplus::ReadError(pMessage);
}

bool to_dtype(mio_dtype in, DType& rOut) {
    switch (in) {
        case MIO_FLOAT32:
            rOut = DType::Float32;
            return true;
        case MIO_FLOAT64:
            rOut = DType::Float64;
            return true;
        case MIO_INT8:
            rOut = DType::Int8;
            return true;
        case MIO_INT16:
            rOut = DType::Int16;
            return true;
        case MIO_INT32:
            rOut = DType::Int32;
            return true;
        case MIO_INT64:
            rOut = DType::Int64;
            return true;
        case MIO_UINT8:
            rOut = DType::UInt8;
            return true;
        case MIO_UINT16:
            rOut = DType::UInt16;
            return true;
        case MIO_UINT32:
            rOut = DType::UInt32;
            return true;
        case MIO_UINT64:
            rOut = DType::UInt64;
            return true;
    }
    return false;
}

mio_dtype from_dtype(DType in) {
    switch (in) {
        case DType::Float32:
            return MIO_FLOAT32;
        case DType::Float64:
            return MIO_FLOAT64;
        case DType::Int8:
            return MIO_INT8;
        case DType::Int16:
            return MIO_INT16;
        case DType::Int32:
            return MIO_INT32;
        case DType::Int64:
            return MIO_INT64;
        case DType::UInt8:
            return MIO_UINT8;
        case DType::UInt16:
            return MIO_UINT16;
        case DType::UInt32:
            return MIO_UINT32;
        case DType::UInt64:
            return MIO_UINT64;
    }
    return MIO_FLOAT64;  // unreachable
}

// Validate an (ndim, shape) pair from the caller and return it as the vector
// NDArray wants; MIO_MAX_NDIM bounds the rank in both directions of the API.
bool to_shape(int32_t ndim, const int64_t* pShape, std::vector<std::size_t>& rOut) {
    if (ndim < 1 || ndim > MIO_MAX_NDIM || !pShape)
        return false;
    rOut.assign(static_cast<std::size_t>(ndim), 0);
    for (int32_t i = 0; i < ndim; ++i) {
        if (pShape[i] < 0)
            return false;
        rOut[static_cast<std::size_t>(i)] = static_cast<std::size_t>(pShape[i]);
    }
    return true;
}

// Owning NDArray copied from a caller buffer (setter rule: setters copy).
NDArray copy_in(DType dt, std::vector<std::size_t> shape, const void* pData) {
    NDArray out = NDArray::Uninit(dt, std::move(shape));
    if (out.Nbytes() > 0)
        std::memcpy(out.Data(), pData, out.Nbytes());
    return out;
}

// String-getter protocol (header rule 5): copy what fits, NUL-terminate,
// return the untruncated length.
std::string capi_join_lines(const std::vector<std::string>& rLines) {
    std::string out;
    for (const std::string& r_line : rLines)
        out += (out.empty() ? "" : "\n") + r_line;
    return out;
}

int capi_int(int64_t Value) {
    if (Value < INT_MIN || Value > INT_MAX)
        throw std::invalid_argument("meshio++: an integer option is out of range");
    return static_cast<int>(Value);
}

int64_t copy_string(const std::string& rStr, char* pBuf, int64_t buflen) {
    if (pBuf && buflen > 0) {
        std::size_t n = std::min(rStr.size(), static_cast<std::size_t>(buflen - 1));
        std::memcpy(pBuf, rStr.data(), n);
        pBuf[n] = '\0';
    }
    return static_cast<int64_t>(rStr.size());
}

std::string format_or_empty(const char* pFormat) {
    return pFormat ? std::string(pFormat) : std::string();
}

std::string unknown_format_message(const std::string& rFormat, bool for_write) {
    return meshioplusplus::registry_unknown_format_message(rFormat, for_write);
}

// Fill the (data, dtype, ndim, shape) out-params from a mesh-owned NDArray;
// any out-param may be NULL.
mio_status array_out(const NDArray& rArr, const void** ppData, mio_dtype* pDtype, int32_t* pNdim,
                     int64_t* pShape) {
    const auto& shape = rArr.Shape();
    if (shape.size() > MIO_MAX_NDIM)
        return fail(MIO_ERR_INTERNAL, "meshio++: array rank exceeds MIO_MAX_NDIM");
    if (ppData)
        *ppData = rArr.Data();
    if (pDtype)
        *pDtype = from_dtype(rArr.Dtype());
    if (pNdim)
        *pNdim = static_cast<int32_t>(shape.size());
    if (pShape) {
        for (std::size_t i = 0; i < shape.size(); ++i)
            pShape[i] = static_cast<int64_t>(shape[i]);
    }
    return MIO_OK;
}

// The accessors every result handle with a mesh, a point map and per-block
// cell maps carries (`mio_<op>_result_mesh`, `_take_mesh`, `_point_map`,
// `_num_cell_maps`, `_cell_map`): one body each, the exported functions
// forwarding to them. NULL and range errors keep their codes and messages.

// A 1-D map's (data, dtype, length) out-params; any may be NULL.
mio_status capi_map_out(const NDArray& rMap, const void** ppData, mio_dtype* pDtype, int64_t* pN) {
    if (ppData)
        *ppData = rMap.Data();
    if (pDtype)
        *pDtype = from_dtype(rMap.Dtype());
    if (pN)
        *pN = rMap.Shape().empty() ? 0 : static_cast<int64_t>(rMap.Shape()[0]);
    return MIO_OK;
}

// The result's mesh, borrowed; NULL (and no error) for a NULL result.

bool block_in_range(const mio_mesh* pMesh, int64_t block) {
    return pMesh && block >= 0 && static_cast<std::size_t>(block) < pMesh->mMesh.NumCellBlocks();
}

meshioplusplus::RegionSelector capi_selector(const mio_region_selector* pSel) {
    if (!pSel || !pSel->name)
        throw std::invalid_argument("meshio++: a region selector or its name is NULL");
    if (pSel->kind < -1 || pSel->kind > 2)
        throw std::invalid_argument(
            "meshio++: a region selector's kind must be -1 or a "
            "mio_region_kind");
    meshioplusplus::RegionSelector s;
    s.mName = pSel->name;
    s.mKind = pSel->kind;
    s.mDim = pSel->dim;
    s.mTag = pSel->tag;
    return s;
}

const int64_t* capi_periodic_ids(const meshioplusplus::NDArray& rIds, int64_t* pCount) {
    if (pCount)
        *pCount = static_cast<int64_t>(rIds.Size());
    return rIds.Size() == 0 ? nullptr : rIds.As<std::int64_t>();
}

}  // namespace meshioplusplus::capi
