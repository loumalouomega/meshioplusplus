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
//
// Zarr v3 stores in PhysicsNeMo's mesh layout, after the Zarr core specification 3.0 and
// its sharding codec; see doc/formats/zarr.md.
// Python twin (over zarr-python): src/python/meshioplusplus/zarr/_zarr.py.

// System includes
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <limits>
#include <map>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <vector>

#ifdef MESHIOPLUSPLUS_HAS_ZSTD
#include <zstd.h>
#endif

// Project includes
#include "meshioplusplus/formats/zarr.hpp"
#include "meshioplusplus/detail/byteswap.hpp"
#include "meshioplusplus/detail/provenance.hpp"
#include "meshioplusplus/detail/vtu_binary.hpp"
#include "meshioplusplus/detail/zlib_inflate.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/ndarray.hpp"
#include "meshioplusplus/parallel.hpp"
#include "../detail/json_value.hpp"
#include "../detail/open_source.hpp"
#include "../detail/simplex_store.hpp"

namespace meshioplusplus {

namespace {

namespace fs = std::filesystem;
using detail::JsonValue;

constexpr const char* kZarrType = "physicsnemo_mesh_type";
constexpr const char* kZarrDataset = "meshioplusplus_dataset";
constexpr const char* kZarrProvenance = "meshioplusplus:provenance";

[[noreturn]] void zarr_fail(const std::string& rWhat) {
    throw ReadError("meshio++: zarr: " + rWhat);
}
[[noreturn]] void zarr_unsupported(const std::string& rWhat) {
    throw ReadError("meshio++: zarr: " + rWhat);
}

/// Data types by their Zarr names; `bool` and `float16` are read as another.
struct ZarrType {
    const char* mName;
    DType mDtype;
    std::size_t mStored;  ///< Bytes of one value in the store.
};
constexpr std::array<ZarrType, 12> kZarrTypes = {{{"float32", DType::Float32, 4},
                                                  {"float64", DType::Float64, 8},
                                                  {"int8", DType::Int8, 1},
                                                  {"int16", DType::Int16, 2},
                                                  {"int32", DType::Int32, 4},
                                                  {"int64", DType::Int64, 8},
                                                  {"uint8", DType::UInt8, 1},
                                                  {"uint16", DType::UInt16, 2},
                                                  {"uint32", DType::UInt32, 4},
                                                  {"uint64", DType::UInt64, 8},
                                                  {"bool", DType::UInt8, 1},
                                                  {"float16", DType::Float32, 2}}};

/// CRC-32C (Castagnoli) of some bytes.
std::uint32_t zarr_crc32c(std::string_view Bytes) {
    static const std::array<std::uint32_t, 256> table = [] {
        std::array<std::uint32_t, 256> out{};
        for (std::uint32_t i = 0; i < 256; ++i) {
            std::uint32_t crc = i;
            for (int bit = 0; bit < 8; ++bit)
                crc = (crc >> 1) ^ ((crc & 1U) ? 0x82F63B78U : 0U);
            out[i] = crc;
        }
        return out;
    }();
    std::uint32_t crc = 0xFFFFFFFFU;
    for (const char c : Bytes)
        crc = table[(crc ^ static_cast<unsigned char>(c)) & 0xFFU] ^ (crc >> 8);
    return ~crc;
}

/// How a chunk becomes bytes: the array-to-bytes codec, then the bytes-to-bytes ones.
struct ZarrCodecs {
    bool mSwap = false;
    /// Sharding: the chunk is a file of inner chunks with an index of where each is.
    bool mSharded = false;
    std::vector<std::size_t> mInnerShape;
    /// The inner chunks' codecs, and the index's (at most one of each: a tree by vector).
    std::vector<ZarrCodecs> mInner;
    std::vector<ZarrCodecs> mIndex;
    bool mIndexAtEnd = true;
    /// `zstd`, `gzip` or `crc32c`, in encoding order.
    std::vector<std::string> mBytes;
};

const JsonValue& zarr_member(const JsonValue& rObject, const char* pKey,
                             const std::string& rWhere) {
    const JsonValue* p_found = rObject.IsObject() ? rObject.Find(pKey) : nullptr;
    if (!p_found)
        zarr_fail("'" + rWhere + "' has no " + pKey);
    return *p_found;
}

std::string zarr_text(const JsonValue* pValue) {
    return pValue && pValue->IsString() ? pValue->mString : std::string();
}

ZarrCodecs zarr_codecs(const JsonValue& rList, const std::string& rWhere, int Depth = 0) {
    ZarrCodecs out;
    bool serialized = false;
    if (!rList.IsArray() || Depth > 4)
        zarr_fail("'" + rWhere + "' has no list of codecs");
    for (const JsonValue& r_codec : rList.mItems) {
        const std::string name =
            r_codec.IsString() ? r_codec.mString
                               : zarr_text(r_codec.IsObject() ? r_codec.Find("name") : nullptr);
        const JsonValue* p_config = r_codec.IsObject() ? r_codec.Find("configuration") : nullptr;
        const JsonValue none = JsonValue::Object();
        const JsonValue& r_config = p_config && p_config->IsObject() ? *p_config : none;
        if (!serialized && (name == "bytes" || name == "sharding_indexed")) {
            serialized = true;
            if (name == "bytes") {
                const bool big = zarr_text(r_config.Find("endian")) == "big";
                out.mSwap = big != (std::endian::native == std::endian::big);
                continue;
            }
            out.mSharded = true;
            out.mInnerShape = detail::store_shape(r_config.Find("chunk_shape"), "zarr", rWhere);
            out.mInner.push_back(
                zarr_codecs(zarr_member(r_config, "codecs", rWhere), rWhere, Depth + 1));
            out.mIndex.push_back(
                zarr_codecs(zarr_member(r_config, "index_codecs", rWhere), rWhere, Depth + 1));
            out.mIndexAtEnd = zarr_text(r_config.Find("index_location")) != "start";
        } else if (serialized && (name == "zstd" || name == "gzip" || name == "crc32c")) {
            out.mBytes.push_back(name);
        } else {
            zarr_unsupported("'" + rWhere + "' uses the codec '" + name +
                             "', which the native reader has not (bytes, sharding_indexed, zstd, "
                             "gzip and crc32c); zarr-python reads it");
        }
    }
    if (!serialized)
        zarr_fail("'" + rWhere + "' has no codec that makes bytes of an array");
    if (std::count_if(out.mBytes.begin(), out.mBytes.end(),
                      [](const std::string& r_name) { return r_name != "crc32c"; }) > 1)
        zarr_unsupported("'" + rWhere + "' compresses its chunks twice");
    return out;
}

/// The bytes before the bytes-to-bytes codecs; @p Expected is their number.
std::string zarr_decompress(const ZarrCodecs& rCodecs, std::string_view Bytes, std::size_t Expected,
                            const std::string& rWhere) {
    std::string held;
    for (std::size_t i = rCodecs.mBytes.size(); i-- > 0;) {
        const std::string& r_name = rCodecs.mBytes[i];
        if (r_name == "crc32c") {
            if (Bytes.size() < 4)
                zarr_fail("a chunk of '" + rWhere + "' ends before its checksum");
            const auto stored = static_cast<std::uint32_t>(detail::read_uint_le(
                reinterpret_cast<const unsigned char*>(Bytes.data()) + Bytes.size() - 4, 4));
            Bytes.remove_suffix(4);
            if (zarr_crc32c(Bytes) != stored)
                zarr_fail("a chunk of '" + rWhere + "' does not match its checksum");
            continue;
        }
        // A checksum written before the compression is inside it.
        const std::size_t inside =
            Expected + 4 * static_cast<std::size_t>(std::count(
                               rCodecs.mBytes.begin(),
                               rCodecs.mBytes.begin() + static_cast<std::ptrdiff_t>(i), "crc32c"));
        if (r_name == "zstd") {
            if (!detail::vtk_codec_available(detail::VtkCodec::ZSTD))
                zarr_unsupported("'" + rWhere +
                                 "' is compressed with zstd, and this build has no Zstandard "
                                 "(MESHIOPLUSPLUS_WITH_ZSTD)");
            const std::vector<unsigned char> raw = detail::vtk_codec_decompress_block(
                detail::VtkCodec::ZSTD, reinterpret_cast<const unsigned char*>(Bytes.data()),
                Bytes.size(), inside);
            held.assign(raw.begin(), raw.end());
        } else {
            if (!detail::zlib_available())
                zarr_unsupported("'" + rWhere +
                                 "' is compressed with gzip, and this build has no zlib "
                                 "(MESHIOPLUSPLUS_WITH_ZLIB)");
            held = detail::zlib_inflate(Bytes, 31, nullptr, "zarr");
        }
        Bytes = held;
    }
    if (Bytes.size() != Expected)
        zarr_fail("a chunk of '" + rWhere + "' has " + std::to_string(Bytes.size()) +
                  " bytes, not " + std::to_string(Expected));
    return std::string(Bytes);
}

/// An array being read: its values as the store holds them, in this machine's order.
struct ZarrArray {
    std::string mWhere;
    std::vector<std::size_t> mShape;
    std::size_t mItem = 1;
    std::byte* mpOut = nullptr;
    /// One value, which a chunk that is not there is made of.
    std::array<std::byte, 8> mFill{};
};

/// Calls `f(index)` for every index of a grid of @p rCounts, the last dimension fastest.
template <class F>
void zarr_each(const std::vector<std::size_t>& rCounts, const F& rF) {
    std::size_t total = 1;
    for (const std::size_t n : rCounts)
        total *= n;
    std::vector<std::size_t> index(rCounts.size(), 0);
    for (std::size_t i = 0; i < total; ++i) {
        rF(index);
        for (std::size_t d = index.size(); d-- > 0;) {
            if (++index[d] < rCounts[d])
                break;
            index[d] = 0;
        }
    }
}

/// Copies the values of a chunk (null: the fill value) at @p rOrigin into the array,
/// without what is past its end.
void zarr_place(const ZarrArray& rArray, const std::vector<std::size_t>& rOrigin,
                const std::vector<std::size_t>& rChunk, const std::byte* pValues, bool Swap) {
    const std::size_t rank = rArray.mShape.size();
    std::vector<std::size_t> rows;  // what of the chunk is inside, but for the last dimension
    for (std::size_t d = 0; d < rank; ++d) {
        if (rOrigin[d] >= rArray.mShape[d])
            return;
        rows.push_back(std::min(rChunk[d], rArray.mShape[d] - rOrigin[d]));
    }
    std::size_t run = 1;
    if (rank != 0) {
        run = rows.back();
        rows.pop_back();
    }
    zarr_each(rows, [&](const std::vector<std::size_t>& rIndex) {
        std::size_t to = 0;
        std::size_t from = 0;
        for (std::size_t d = 0; d < rank; ++d) {
            const std::size_t i = d + 1 < rank ? rIndex[d] : 0;
            to = to * rArray.mShape[d] + rOrigin[d] + i;
            from = from * rChunk[d] + i;
        }
        std::byte* p_to = rArray.mpOut + to * rArray.mItem;
        if (pValues)
            std::memcpy(p_to, pValues + from * rArray.mItem, run * rArray.mItem);
        for (std::size_t i = 0; i < run; ++i, p_to += rArray.mItem) {
            if (!pValues)
                std::memcpy(p_to, rArray.mFill.data(), rArray.mItem);
            else if (Swap)
                detail::bswap_inplace(reinterpret_cast<char*>(p_to),
                                      static_cast<int>(rArray.mItem));
        }
    });
}

std::vector<std::size_t> zarr_grid(const std::vector<std::size_t>& rShape,
                                   const std::vector<std::size_t>& rChunk,
                                   const std::string& rWhere) {
    if (rShape.size() != rChunk.size())
        zarr_fail("the chunks of '" + rWhere + "' have another rank than the array");
    std::vector<std::size_t> out;
    for (std::size_t d = 0; d < rShape.size(); ++d) {
        if (rChunk[d] == 0)
            zarr_fail("'" + rWhere + "' has chunks of no size");
        out.push_back(rShape[d] / rChunk[d] + (rShape[d] % rChunk[d] != 0 ? 1 : 0));
    }
    return out;
}

void zarr_decode(const ZarrArray& rArray, const ZarrCodecs& rCodecs,
                 const std::vector<std::size_t>& rOrigin, const std::vector<std::size_t>& rChunk,
                 std::string_view Bytes) {
    if (!rCodecs.mSharded) {
        const std::string raw = zarr_decompress(
            rCodecs, Bytes, detail::store_nbytes(rChunk, rArray.mItem, "zarr"), rArray.mWhere);
        zarr_place(rArray, rOrigin, rChunk, reinterpret_cast<const std::byte*>(raw.data()),
                   rCodecs.mSwap);
        return;
    }
    // Sharding. `mBytes` would apply to the whole shard; zarr-python writes none there.
    if (!rCodecs.mBytes.empty())
        zarr_unsupported("'" + rArray.mWhere + "' compresses whole shards");
    const std::vector<std::size_t> grid = zarr_grid(rChunk, rCodecs.mInnerShape, rArray.mWhere);
    const ZarrCodecs& r_index = rCodecs.mIndex.front();
    std::size_t index_size = detail::store_nbytes(grid, 16, "zarr");
    const std::size_t raw_size = index_size;
    for (const std::string& r_name : r_index.mBytes) {
        if (r_name != "crc32c")
            zarr_unsupported("the shard index of '" + rArray.mWhere + "' is compressed");
        index_size += 4;
    }
    if (r_index.mSharded || index_size > Bytes.size())
        zarr_fail("a shard of '" + rArray.mWhere + "' is shorter than its index");
    std::string index = zarr_decompress(
        r_index, Bytes.substr(rCodecs.mIndexAtEnd ? Bytes.size() - index_size : 0, index_size),
        raw_size, rArray.mWhere);
    std::size_t at = 0;
    zarr_each(grid, [&](const std::vector<std::size_t>& rIndex) {
        std::array<std::uint64_t, 2> place{};
        std::memcpy(place.data(), index.data() + at, 16);
        at += 16;
        if (r_index.mSwap)
            for (std::uint64_t& r_value : place)
                r_value = detail::bswap64(r_value);
        std::vector<std::size_t> origin(rOrigin);
        for (std::size_t d = 0; d < origin.size(); ++d)
            origin[d] += rIndex[d] * rCodecs.mInnerShape[d];
        constexpr std::uint64_t kMissing = std::numeric_limits<std::uint64_t>::max();
        if (place[0] == kMissing && place[1] == kMissing) {
            zarr_place(rArray, origin, rCodecs.mInnerShape, nullptr, false);
            return;
        }
        if (place[0] > Bytes.size() || place[1] > Bytes.size() - place[0])
            zarr_fail("a shard of '" + rArray.mWhere + "' ends before one of its chunks");
        zarr_decode(
            rArray, rCodecs.mInner.front(), origin, rCodecs.mInnerShape,
            Bytes.substr(static_cast<std::size_t>(place[0]), static_cast<std::size_t>(place[1])));
    });
}

/// The fill value's bytes as the store would hold them, in this machine's order.
std::array<std::byte, 8> zarr_fill(const JsonValue* pValue, const ZarrType& rType,
                                   const std::string& rWhere) {
    std::array<std::byte, 8> out{};
    if (!pValue || pValue->IsNull())
        return out;
    const auto store = [&]<class T>(T Value) { std::memcpy(out.data(), &Value, sizeof(T)); };
    const std::string_view type(rType.mName);
    if (pValue->IsBool()) {
        store(static_cast<std::uint8_t>(pValue->mBool ? 1 : 0));
        return out;
    }
    double value = pValue->mNumber;
    if (pValue->IsString()) {
        const std::string& r_text = pValue->mString;
        if (r_text == "NaN")
            value = std::numeric_limits<double>::quiet_NaN();
        else if (r_text == "Infinity" || r_text == "-Infinity")
            value = (r_text[0] == '-' ? -1.0 : 1.0) * std::numeric_limits<double>::infinity();
        else
            zarr_unsupported("'" + rWhere + "' has the fill value '" + r_text + "'");
    } else if (!pValue->IsNumber()) {
        zarr_fail("'" + rWhere + "' has no usable fill value");
    }
    if (type == "float64") {
        store(value);
    } else if (type == "float32") {
        store(static_cast<float>(value));
    } else if (type == "float16") {
        if (value != 0.0)
            zarr_unsupported("'" + rWhere + "' is float16 with a fill value");
    } else if (!pValue->IsNumber() || !pValue->mIsInteger) {
        zarr_fail("'" + rWhere + "' has a fill value that is no integer");
    } else {
        // Two's complement: the low bytes are the value of any narrower type.
        const auto bits = static_cast<std::uint64_t>(pValue->mInteger);
        for (std::size_t i = 0; i < rType.mStored; ++i) {
            const std::size_t at =
                std::endian::native == std::endian::little ? i : rType.mStored - 1 - i;
            out[at] = static_cast<std::byte>((bits >> (8 * i)) & 0xFFU);
        }
    }
    return out;
}

/// The bytes of every file under a directory.
std::uint64_t zarr_size_on_disk(const fs::path& rDir) {
    std::uint64_t total = 0;
    std::error_code error;
    for (fs::recursive_directory_iterator it(rDir, error), end; !error && it != end;
         it.increment(error))
        if (it->is_regular_file(error))
            total += it->file_size(error);
    return total;
}

JsonValue zarr_node(const fs::path& rDir, const std::string& rWhere) {
    JsonValue node = detail::store_read_json(rDir / "zarr.json", "zarr");
    const JsonValue& r_format = zarr_member(node, "zarr_format", rWhere);
    if (!r_format.mIsInteger || r_format.mInteger != 3)
        zarr_unsupported("'" + rWhere + "' is not of Zarr version 3");
    return node;
}

NDArray zarr_read_array(const fs::path& rDir, const JsonValue& rNode, const std::string& rWhere,
                        bool& rIsBool, bool& rIsHalf) {
    const JsonValue& r_type = zarr_member(rNode, "data_type", rWhere);
    const ZarrType* p_type = nullptr;
    for (const ZarrType& r_known : kZarrTypes)
        if (r_type.IsString() && r_type.mString == r_known.mName)
            p_type = &r_known;
    if (!p_type)
        zarr_unsupported("'" + rWhere + "' has the data type " + detail::write_json(r_type, 0) +
                         ", which a mesh cannot hold");
    const std::string_view type(p_type->mName);
    rIsBool = type == "bool";
    rIsHalf = type == "float16";

    ZarrArray array;
    array.mWhere = rWhere;
    array.mShape = detail::store_shape(rNode.Find("shape"), "zarr", rWhere);
    array.mItem = p_type->mStored;
    array.mFill = zarr_fill(rNode.Find("fill_value"), *p_type, rWhere);

    const JsonValue& r_grid = zarr_member(rNode, "chunk_grid", rWhere);
    if (zarr_text(r_grid.Find("name")) != "regular")
        zarr_unsupported("'" + rWhere + "' has no regular chunk grid");
    const std::vector<std::size_t> chunk = detail::store_shape(
        zarr_member(r_grid, "configuration", rWhere).Find("chunk_shape"), "zarr", rWhere);
    const ZarrCodecs codecs = zarr_codecs(zarr_member(rNode, "codecs", rWhere), rWhere);

    const JsonValue& r_keys = zarr_member(rNode, "chunk_key_encoding", rWhere);
    const std::string encoding = zarr_text(r_keys.Find("name"));
    if (encoding != "default" && encoding != "v2")
        zarr_unsupported("'" + rWhere + "' has the chunk key encoding '" + encoding + "'");
    const JsonValue* p_keys = r_keys.Find("configuration");
    std::string separator =
        zarr_text(p_keys && p_keys->IsObject() ? p_keys->Find("separator") : nullptr);
    if (separator.empty())
        separator = encoding == "v2" ? "." : "/";
    if (separator != "." && separator != "/")
        zarr_fail("'" + rWhere + "' has the chunk key separator '" + separator + "'");

    // Chunks may be missing (they are the fill value), so the files do not bound the array.
    // What compression can reach does.
    const std::size_t nbytes = detail::store_nbytes(array.mShape, array.mItem, "zarr");
    if (nbytes > (std::size_t{1} << 28) && nbytes / 65536 > zarr_size_on_disk(rDir))
        zarr_fail("'" + rWhere + "' declares far more than its chunks can hold");
    const bool half = type == "float16";
    std::vector<std::byte> halves(half ? nbytes : 0);
    NDArray out = NDArray::Uninit(p_type->mDtype, array.mShape);
    array.mpOut = half ? halves.data() : out.Data();
    if (nbytes == 0)
        return out;

    const std::vector<std::size_t> grid = zarr_grid(array.mShape, chunk, rWhere);
    std::vector<std::vector<std::size_t>> chunks;
    zarr_each(grid, [&](const std::vector<std::size_t>& rIndex) { chunks.push_back(rIndex); });
    parallel_for(
        chunks.size(),
        [&](std::size_t c) {
            std::string key = encoding == "v2" ? "" : "c";
            std::vector<std::size_t> origin(chunks[c]);
            for (std::size_t d = 0; d < origin.size(); ++d) {
                key += (key.empty() ? "" : separator) + std::to_string(origin[d]);
                origin[d] *= chunk[d];
            }
            const fs::path path = rDir / (key.empty() ? "0" : key);
            std::error_code error;
            if (!fs::is_regular_file(path, error)) {
                zarr_place(array, origin, chunk, nullptr, false);
                return;
            }
            const detail::FileSource source = detail::open_source(
                path.string(), "meshio++: zarr: cannot open '" + path.string() + "'");
            zarr_decode(array, codecs, origin, chunk, source.View());
        },
        1);
    if (half)
        detail::store_half_to_float(reinterpret_cast<const unsigned char*>(halves.data()),
                                    out.Size(), out.As<float>());
    return out;
}

/// The names of a group's members, sorted.
std::vector<std::string> zarr_members(const fs::path& rDir) {
    std::vector<std::string> out;
    std::error_code error;
    for (fs::directory_iterator it(rDir, error), end; !error && it != end; it.increment(error))
        if (fs::is_regular_file(it->path() / "zarr.json", error))
            out.push_back(it->path().filename().string());
    std::sort(out.begin(), out.end());
    return out;
}

bool zarr_is_array(const JsonValue& rNode) {
    return zarr_text(rNode.Find("node_type")) == "array";
}

void zarr_check_root(const JsonValue& rRoot, const std::string& rPath) {
    const JsonValue* p_attributes = rRoot.Find("attributes");
    if (!p_attributes || !p_attributes->IsObject())
        return;
    if (p_attributes->Find(kZarrDataset))
        zarr_fail("'" + rPath +
                  "' is a write_dataset() training dataset (one subgroup per mesh, tabular "
                  "columns), not a single mesh; read it with the tooling in doc/ml.md instead");
    const JsonValue* p_type = p_attributes->Find(kZarrType);
    const std::string type = zarr_text(p_type);
    if (type == "DomainMesh")
        zarr_fail("'" + rPath +
                  "' holds a physicsnemo DomainMesh (an interior mesh plus named boundaries); "
                  "meshio++ reads a single Mesh store");
    if (p_type && type != "Mesh")
        zarr_fail("'" + rPath + "' declares " + kZarrType + "='" + type +
                  "'; only 'Mesh' is supported");
}

// --- writing -----------------------------------------------------------------------------

JsonValue zarr_named(const char* pName, JsonValue Configuration) {
    JsonValue out = JsonValue::Object();
    out.Add("name", JsonValue::String(pName));
    out.Add("configuration", std::move(Configuration));
    return out;
}

JsonValue zarr_integers(const std::vector<std::size_t>& rValues) {
    JsonValue out = JsonValue::Array();
    for (const std::size_t n : rValues)
        out.Push(JsonValue::Integer(static_cast<std::int64_t>(n)));
    return out;
}

/// A store being written: every node's metadata, which the root repeats.
struct ZarrWriter {
    fs::path mRoot;
    std::int64_t mChunkRows = 0;
    int mLevel = 0;
    std::vector<std::pair<std::string, JsonValue>> mNodes;

    void Node(const std::string& rPath, JsonValue Node) {
        detail::store_write_file(mRoot / rPath / "zarr.json", detail::write_json(Node, 2), "zarr");
        mNodes.emplace_back(rPath, std::move(Node));
    }

    void Chunk(const fs::path& rPath, std::string_view Bytes) const {
#ifdef MESHIOPLUSPLUS_HAS_ZSTD
        if (mLevel > 0) {
            std::string packed(ZSTD_compressBound(Bytes.size()), '\0');
            const std::size_t written =
                ZSTD_compress(packed.data(), packed.size(), Bytes.data(), Bytes.size(), mLevel);
            if (ZSTD_isError(written))
                throw WriteError(std::string("meshio++: zarr: zstd compression failed: ") +
                                 ZSTD_getErrorName(written));
            packed.resize(written);
            detail::store_write_file(rPath, packed, "zarr");
            return;
        }
#endif
        detail::store_write_file(rPath, Bytes, "zarr");
    }

    void Array(const std::string& rPath, const NDArray& rValues, bool IsBool = false) {
        const std::vector<std::size_t>& r_shape = rValues.Shape();
        const std::size_t rows = r_shape.empty() ? 1 : r_shape[0];
        std::vector<std::size_t> chunk(r_shape);
        if (!chunk.empty())
            chunk[0] = std::min<std::size_t>(static_cast<std::size_t>(mChunkRows),
                                             std::max<std::size_t>(rows, 1));
        const ZarrType* p_type = nullptr;
        for (const ZarrType& r_known : kZarrTypes)
            if (!p_type && r_known.mDtype == rValues.Dtype())
                p_type = &r_known;

        JsonValue grid = JsonValue::Object();
        // A chunk needs a size in every dimension, though an array may have none.
        std::vector<std::size_t> declared(chunk);
        for (std::size_t& r_extent : declared)
            r_extent = std::max<std::size_t>(r_extent, 1);
        grid.Add("chunk_shape", zarr_integers(declared));
        JsonValue keys = JsonValue::Object();
        keys.Add("separator", JsonValue::String("/"));
        JsonValue bytes = JsonValue::Object();
        bytes.Add("endian", JsonValue::String("little"));
        JsonValue codecs = JsonValue::Array();
        if (dtype_size(rValues.Dtype()) == 1) {
            JsonValue plain = JsonValue::Object();
            plain.Add("name", JsonValue::String("bytes"));
            codecs.Push(std::move(plain));
        } else {
            codecs.Push(zarr_named("bytes", std::move(bytes)));
        }
        if (mLevel > 0) {
            JsonValue zstd = JsonValue::Object();
            zstd.Add("level", JsonValue::Integer(mLevel));
            zstd.Add("checksum", JsonValue::Boolean(false));
            codecs.Push(zarr_named("zstd", std::move(zstd)));
        }
        const bool real = rValues.Dtype() == DType::Float32 || rValues.Dtype() == DType::Float64;
        JsonValue node = JsonValue::Object();
        node.Add("shape", zarr_integers(r_shape));
        node.Add("data_type", JsonValue::String(IsBool ? "bool" : p_type->mName));
        node.Add("chunk_grid", zarr_named("regular", std::move(grid)));
        node.Add("chunk_key_encoding", zarr_named("default", std::move(keys)));
        node.Add("fill_value", IsBool ? JsonValue::Boolean(false)
                               : real ? JsonValue::Number(0.0)
                                      : JsonValue::Integer(0));
        node.Add("codecs", std::move(codecs));
        node.Add("attributes", JsonValue::Object());
        node.Add("zarr_format", JsonValue::Integer(3));
        node.Add("node_type", JsonValue::String("array"));
        node.Add("storage_transformers", JsonValue::Array());
        Node(rPath, std::move(node));
        if (rValues.Size() == 0)
            return;

        const std::size_t item = dtype_size(rValues.Dtype());
        std::string swapped;
        const char* p_values = reinterpret_cast<const char*>(rValues.Data());
        if constexpr (std::endian::native == std::endian::big) {
            swapped.assign(p_values, rValues.Nbytes());
            for (std::size_t i = 0; i < rValues.Size(); ++i)
                detail::bswap_inplace(swapped.data() + i * item, static_cast<int>(item));
            p_values = swapped.data();
        }
        std::string key = "c";
        if (!r_shape.empty())
            key += "/";
        std::string tail;
        for (std::size_t d = 1; d < r_shape.size(); ++d)
            tail += "/0";
        const std::size_t row = rValues.Nbytes() / rows;
        const std::size_t step = chunk.empty() ? 1 : chunk[0];
        std::string padded;
        for (std::size_t r = 0, c = 0; r < rows; r += step, ++c) {
            std::string_view part(p_values + r * row, std::min(step, rows - r) * row);
            if (part.size() < step * row) {
                padded.assign(step * row, '\0');  // chunks are stored whole
                std::copy(part.begin(), part.end(), padded.begin());
                part = padded;
            }
            Chunk(mRoot / rPath / (r_shape.empty() ? key : key + std::to_string(c) + tail), part);
        }
    }

    /// The root's metadata, with every other node's in it (`consolidate_metadata`).
    void Root(JsonValue Attributes) {
        std::stable_sort(mNodes.begin(), mNodes.end(), [](const auto& rA, const auto& rB) {
            const auto depth = [](const std::string& r_path) {
                return std::count(r_path.begin(), r_path.end(), '/');
            };
            return depth(rA.first) < depth(rB.first);
        });
        JsonValue metadata = JsonValue::Object();
        for (auto& [path, node] : mNodes) {
            if (!zarr_is_array(node))
                node.Add("consolidated_metadata", Consolidated(JsonValue::Object()));
            metadata.Add(path, std::move(node));
        }
        JsonValue root = Group(std::move(Attributes));
        root.Add("consolidated_metadata", Consolidated(std::move(metadata)));
        detail::store_write_file(mRoot / "zarr.json", detail::write_json(root, 2), "zarr");
    }

    static JsonValue Consolidated(JsonValue Metadata) {
        JsonValue out = JsonValue::Object();
        out.Add("kind", JsonValue::String("inline"));
        out.Add("must_understand", JsonValue::Boolean(false));
        out.Add("metadata", std::move(Metadata));
        return out;
    }

    static JsonValue Group(JsonValue Attributes) {
        JsonValue out = JsonValue::Object();
        out.Add("attributes", std::move(Attributes));
        out.Add("zarr_format", JsonValue::Integer(3));
        out.Add("node_type", JsonValue::String("group"));
        return out;
    }
};

/// The sidecar attribute tensordict's own reader wants.
JsonValue zarr_tensordict(const std::vector<std::size_t>& rBatch) {
    JsonValue out = JsonValue::Object();
    out.Add("batch_size", zarr_integers(rBatch));
    out.Add("version", JsonValue::Integer(1));
    return out;
}

}  // namespace

Mesh read_zarr(const std::string& rPath, StoreReport* pReport) {
    const fs::path root(rPath);
    std::error_code error;
    if (!fs::is_directory(root, error))
        zarr_fail("'" + rPath +
                  "' is not a directory; a zarr store is a directory of chunked arrays, not a "
                  "single file");
    if (!fs::is_regular_file(root / "zarr.json", error)) {
        if (fs::is_regular_file(root / ".zgroup", error))
            zarr_unsupported("'" + rPath + "' is a Zarr v2 store; the native reader takes v3");
        zarr_fail("'" + rPath + "' has no zarr.json");
    }
    zarr_check_root(zarr_node(root, rPath), rPath);

    StoreReport report;
    detail::SimplexPayload payload;
    bool is_bool = false;
    bool is_half = false;
    const auto top = [&](const char* pName, NDArray& rOut) {
        if (!fs::is_regular_file(root / pName / "zarr.json", error))
            return false;
        const JsonValue node = zarr_node(root / pName, pName);
        if (!zarr_is_array(node))
            zarr_fail("'" + std::string(pName) + "' is not an array");
        rOut = zarr_read_array(root / pName, node, pName, is_bool, is_half);
        return true;
    };
    if (!top("points", payload.mPoints))
        zarr_fail("'" + rPath + "' has no points array");
    if (top("cells", payload.mCells) && payload.mCells.Dtype() != DType::Int64)
        zarr_unsupported("the cells of '" + rPath + "' are not of int64");

    for (std::size_t g = 0; g < 3; ++g) {
        const std::string group = detail::kStoreGroups[g];
        for (const std::string& r_name : zarr_members(root / group)) {
            const std::string where = group + "/" + r_name;
            const JsonValue node = zarr_node(root / group / r_name, where);
            if (!zarr_is_array(node)) {
                report.mNotes.push_back("'" + where +
                                        "' is a nested group; meshio++ data dictionaries are "
                                        "flat, so it was dropped");
                continue;
            }
            payload.mGroups[g].emplace_back(
                r_name, zarr_read_array(root / group / r_name, node, where, is_bool, is_half));
            if (is_bool)
                payload.mBools[g].insert(r_name);
            if (is_half)
                report.mRetyped.push_back({detail::kStoreGroups[g], r_name, "float16"});
        }
    }
    Mesh mesh = detail::simplex_payload_mesh(payload, "zarr");
    detail::store_tell(report.mNotes, pReport ? &pReport->mNotes : nullptr, "zarr");
    if (pReport)
        pReport->mRetyped = std::move(report.mRetyped);
    return mesh;
}

void write_zarr(const std::string& rPath, const Mesh& rMesh, const ZarrWriteOptions& rOptions,
                std::vector<std::string>* pNotes) {
    if (rOptions.mChunkRows < 1)
        throw WriteError("meshio++: zarr: chunk_rows must be at least 1");
    if (rOptions.mZstdLevel < 0 || rOptions.mZstdLevel > 22)
        throw WriteError("meshio++: zarr: zstd_level must be 0 to 22");
    detail::SimplexPayload payload =
        detail::simplex_payload(rMesh, rOptions.mManifoldDim, rOptions.mFloat32);
    detail::store_safe_names(payload, {"zarr.json"});

    const fs::path root(rPath);
    detail::store_prepare(root, "zarr.json", "zarr");
    ZarrWriter writer;
    writer.mRoot = root;
    writer.mChunkRows = rOptions.mChunkRows;
    writer.mLevel = detail::vtk_codec_available(detail::VtkCodec::ZSTD) ? rOptions.mZstdLevel : 0;
    const std::vector<std::size_t> batches[] = {
        {payload.mPoints.Shape()[0]}, {payload.mCells.Shape()[0]}, {}};
    for (std::size_t g = 0; g < 3; ++g) {
        JsonValue attributes = JsonValue::Object();
        attributes.Add("__tensordict__", zarr_tensordict(batches[g]));
        writer.Node(detail::kStoreGroups[g], ZarrWriter::Group(std::move(attributes)));
    }
    writer.Array("points", payload.mPoints);
    writer.Array("cells", payload.mCells);
    for (std::size_t g = 0; g < 3; ++g)
        for (const auto& [name, values] : payload.mGroups[g])
            writer.Array(std::string(detail::kStoreGroups[g]) + "/" + name, values,
                         payload.mBools[g].contains(name));

    JsonValue attributes = JsonValue::Object();
    attributes.Add(kZarrType, JsonValue::String("Mesh"));
    attributes.Add("__tensordict__", zarr_tensordict({}));
    JsonValue provenance = JsonValue::Array();
    for (const std::string& r_line : detail::provenance_lines(detail::SlotTier::Block))
        provenance.Push(JsonValue::String(r_line));
    attributes.Add(kZarrProvenance, std::move(provenance));
    writer.Root(std::move(attributes));
    detail::store_tell(payload.mNotes, pNotes, "zarr");
}

}  // namespace meshioplusplus
