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
// glTF 2.0 reader. See formats/gltf.hpp for the contract. The Python twin
// (src/python/meshioplusplus/gltf/_gltf_read.py) follows the same steps.

// System includes

#include <algorithm>
#include <array>
#include <bit>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <initializer_list>
#include <ios>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

// External includes
#ifdef MESHIOPLUSPLUS_HAS_DRACO
#include <draco/compression/decode.h>
#endif
#ifdef MESHIOPLUSPLUS_HAS_MESHOPT
#include <meshoptimizer.h>
#endif

// Project includes
#include "../detail/little_endian.hpp"
#include "meshioplusplus/detail/byteswap.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "../detail/text_utils.hpp"
#include "meshioplusplus/detail/parse_guard.hpp"
#include "meshioplusplus/detail/vtu_binary.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/gltf.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/ndarray.hpp"
#include "meshioplusplus/region.hpp"
#include "meshioplusplus/read_options.hpp"
#include "../detail/exact_weld.hpp"
#include "../detail/json_value.hpp"
#include "../detail/string_field.hpp"

namespace meshioplusplus {
namespace {

using detail::JsonValue;
using GltfrMat4 = std::array<double, 16>;  // column-major, as glTF writes `matrix`

constexpr std::uint64_t kGltfrMaxCount = 1ull << 27;
constexpr std::uint64_t kGltfrMaxZeros = 1ull << 26;
constexpr std::uint64_t kGltfrMaxInt = 1ull << 40;
constexpr double kGltfrHalfSqrt2 = 0.70710678118654757;

[[noreturn]] void gltfr_fail(const std::string& rMessage) {
    throw ReadError("gltf: " + rMessage);
}

// ---- the JSON accessors -------------------------------------------------- //

const JsonValue* gltfr_get(const JsonValue& rObject, const char* pKey) {
    return rObject.IsObject() ? rObject.Find(pKey) : nullptr;
}

const JsonValue& gltfr_object(const JsonValue* pValue, const std::string& rWhat) {
    if (pValue == nullptr || !pValue->IsObject())
        gltfr_fail(rWhat + " is not an object");
    return *pValue;
}

std::uint64_t gltfr_uint(const JsonValue& rValue, const std::string& rWhat) {
    if (!rValue.IsNumber() || !rValue.mIsInteger || rValue.mInteger < 0 ||
        static_cast<std::uint64_t>(rValue.mInteger) > kGltfrMaxInt)
        gltfr_fail(rWhat + " is not a non-negative integer");
    return static_cast<std::uint64_t>(rValue.mInteger);
}

std::uint64_t gltfr_uint_or(const JsonValue& rObject, const char* pKey, std::uint64_t Default,
                            const std::string& rWhat) {
    const JsonValue* v = gltfr_get(rObject, pKey);
    return v == nullptr ? Default : gltfr_uint(*v, rWhat + "." + pKey);
}

// The array under @p pKey, or an empty list.
const std::vector<JsonValue>& gltfr_list(const JsonValue& rObject, const char* pKey) {
    static const std::vector<JsonValue> kEmpty;
    const JsonValue* v = gltfr_get(rObject, pKey);
    if (v == nullptr)
        return kEmpty;
    if (!v->IsArray())
        gltfr_fail(std::string("'") + pKey + "' is not an array");
    return v->mItems;
}

std::vector<double> gltfr_numbers(const JsonValue& rValue, std::size_t Count,
                                  const std::string& rWhat) {
    if (!rValue.IsArray() || rValue.mItems.size() != Count)
        gltfr_fail(rWhat + " is not an array of " + std::to_string(Count) + " numbers");
    std::vector<double> out;
    out.reserve(Count);
    for (const JsonValue& v : rValue.mItems) {
        if (!v.IsNumber() || !std::isfinite(v.mNumber))
            gltfr_fail(rWhat + " holds a value that is not a finite number");
        out.push_back(v.mNumber);
    }
    return out;
}

// ---- the container ------------------------------------------------------- //

bool gltfr_has_suffix_ci(const std::string& rText, const char* pSuffix) {
    return meshioplusplus::detail::TextUtils::EndsWithLowered(rText, pSuffix);
}

std::string gltfr_read_file(const std::string& rPath) {
    auto f = detail::make_classic_ifstream(rPath, std::ios::in | std::ios::binary);
    if (!f)
        gltfr_fail("cannot open '" + rPath + "'");
    const std::size_t size = detail::file_bytes(rPath);
    std::string data(size, '\0');
    if (size > 0)
        f.read(data.data(), static_cast<std::streamsize>(size));
    data.resize(static_cast<std::size_t>(f.gcount()));
    return data;
}

std::uint32_t gltfr_u32(const std::string& rData, std::size_t Offset) {
    std::uint32_t v = 0;
    for (int k = 3; k >= 0; --k)
        v = (v << 8) | static_cast<unsigned char>(rData[Offset + static_cast<std::size_t>(k)]);
    return v;
}

struct GltfrFile {
    JsonValue mRoot;
    std::string mBin;
    bool mHasBin = false;
    std::string mDirectory;
};

GltfrFile gltfr_load(const std::string& rPath) {
    GltfrFile file;
    const std::size_t cut = rPath.find_last_of("/\\");
    file.mDirectory = cut == std::string::npos ? std::string() : rPath.substr(0, cut + 1);
    const std::string data = gltfr_read_file(rPath);

    std::string json_text;
    if (data.size() >= 4 && std::memcmp(data.data(), "glTF", 4) == 0) {
        if (data.size() < 20)
            gltfr_fail("the GLB is truncated");
        if (gltfr_u32(data, 4) != 2u)
            gltfr_fail("only GLB version 2 is supported");
        std::uint64_t total = gltfr_u32(data, 8);
        if (total > data.size())
            gltfr_fail("the GLB header declares more bytes than the file holds");
        std::size_t pos = 12;
        bool first = true;
        while (pos + 8 <= total) {
            const std::uint64_t len = gltfr_u32(data, pos);
            const std::uint32_t type = gltfr_u32(data, pos + 4);
            pos += 8;
            if (len > total - pos)
                gltfr_fail("a GLB chunk runs past the end of the file");
            if (first) {
                if (type != 0x4E4F534Au)
                    gltfr_fail("the first GLB chunk is not JSON");
                json_text.assign(data, pos, static_cast<std::size_t>(len));
                first = false;
            } else if (type == 0x004E4942u && !file.mHasBin) {
                file.mBin.assign(data, pos, static_cast<std::size_t>(len));
                file.mHasBin = true;
            }
            pos += static_cast<std::size_t>(len);
            if (len % 4 != 0)
                pos += static_cast<std::size_t>(4 - len % 4);
        }
        if (first)
            gltfr_fail("the GLB has no JSON chunk");
        while (!json_text.empty() && (json_text.back() == ' ' || json_text.back() == '\0'))
            json_text.pop_back();
    } else {
        if (gltfr_has_suffix_ci(rPath, ".glb"))
            gltfr_fail("'" + rPath + "' has the .glb suffix but not the GLB magic");
        json_text = data;
    }
    file.mRoot = detail::parse_json(json_text, "gltf");
    if (!file.mRoot.IsObject())
        gltfr_fail("the document is not a JSON object");
    const JsonValue* asset = gltfr_get(file.mRoot, "asset");
    const JsonValue* version = asset ? gltfr_get(*asset, "version") : nullptr;
    if (version == nullptr || !version->IsString() || !version->mString.starts_with("2."))
        gltfr_fail("not a glTF 2.x document (asset.version)");
    return file;
}

std::string gltfr_percent_decode(const std::string& rText) {
    std::string out;
    for (std::size_t i = 0; i < rText.size(); ++i) {
        if (rText[i] == '%' && i + 2 < rText.size() && std::isxdigit(static_cast<unsigned char>(rText[i + 1])) &&
            std::isxdigit(static_cast<unsigned char>(rText[i + 2]))) {
            out += static_cast<char>(std::stoi(rText.substr(i + 1, 2), nullptr, 16));
            i += 2;
        } else {
            out += rText[i];
        }
    }
    return out;
}

// The bytes a buffer's `uri` names.
std::string gltfr_uri_bytes(const GltfrFile& rFile, const std::string& rUri) {
    if (rUri.starts_with("data:")) {
        const std::size_t comma = rUri.find(',');
        const std::string header = comma == std::string::npos ? std::string() : rUri.substr(5, comma - 5);
        if (header.size() < 7 || header.compare(header.size() - 7, 7, ";base64") != 0)
            gltfr_fail("a data: URI that is not base64");
        const std::vector<unsigned char> bytes =
            detail::b64decode(rUri.data() + comma + 1, rUri.size() - comma - 1);
        return std::string(bytes.begin(), bytes.end());
    }
    const std::string path = gltfr_percent_decode(rUri);
    if (path.empty() || path[0] == '/' || path[0] == '\\' || path.find("://") != std::string::npos ||
        path.find('\\') != std::string::npos || path.find(':') != std::string::npos)
        gltfr_fail("the buffer URI '" + rUri + "' is not a relative file path");
    std::size_t from = 0;
    while (from <= path.size()) {
        std::size_t to = path.find('/', from);
        if (to == std::string::npos)
            to = path.size();
        if (path.compare(from, to - from, "..") == 0)
            gltfr_fail("the buffer URI '" + rUri + "' leaves the file's directory");
        from = to + 1;
    }
    return gltfr_read_file(rFile.mDirectory + path);
}

// ---- accessors ----------------------------------------------------------- //

struct GltfrBuffers {
    std::vector<std::string> mData;
    std::vector<char> mFallback;  // a meshopt fallback: no bytes
    // meshopt views, decoded once, by the one thread that reads a file
    mutable std::map<std::uint64_t, std::string> mDecoded;  // NOSONAR(cpp:S8379): see above
};

// The meshopt member of an `extensions` object: the ratified KHR extension, whose
// members are the EXT one's, or the EXT one itself.
const JsonValue* gltfr_meshopt_extension(const JsonValue* pExtensions) {
    if (pExtensions == nullptr)
        return nullptr;
    const JsonValue* khr = pExtensions->Find("KHR_meshopt_compression");
    return khr != nullptr ? khr : pExtensions->Find("EXT_meshopt_compression");
}

GltfrBuffers gltfr_buffers(const GltfrFile& rFile) {
    GltfrBuffers out;
    const auto& list = gltfr_list(rFile.mRoot, "buffers");
    for (std::size_t i = 0; i < list.size(); ++i) {
        const JsonValue& b = gltfr_object(&list[i], "buffers[" + std::to_string(i) + "]");
        const std::uint64_t length = gltfr_uint_or(b, "byteLength", 0, "buffer");
        const JsonValue* uri = gltfr_get(b, "uri");
        std::string bytes;
        const JsonValue* ext = gltfr_get(b, "extensions");
        const JsonValue* mx = gltfr_meshopt_extension(ext);
        const JsonValue* fallback = mx != nullptr ? mx->Find("fallback") : nullptr;
        if (uri == nullptr && fallback != nullptr && fallback->IsBool() && fallback->mBool) {
            out.mData.emplace_back();
            out.mFallback.push_back(1);
            continue;
        }
        if (uri == nullptr) {
            if (i != 0 || !rFile.mHasBin)
                gltfr_fail("buffer " + std::to_string(i) + " has no uri and no GLB BIN chunk");
            bytes = rFile.mBin;
        } else {
            if (!uri->IsString())
                gltfr_fail("a buffer uri is not a string");
            bytes = gltfr_uri_bytes(rFile, uri->mString);
        }
        if (bytes.size() < length)
            gltfr_fail("buffer " + std::to_string(i) + " is shorter than its byteLength");
        out.mData.push_back(std::move(bytes));
        out.mFallback.push_back(0);
    }
    return out;
}

// The bytes of a buffer view compressed with meshopt, in the extension @p rExt,
// decoded once: `count` elements of `byteStride` bytes.
const std::string& gltfr_meshopt_view(const GltfrBuffers& rBuffers, std::uint64_t View,
                                      const JsonValue& rExt) {
    auto it = rBuffers.mDecoded.find(View);
    if (it != rBuffers.mDecoded.end())
        return it->second;
#ifndef MESHIOPLUSPLUS_HAS_MESHOPT
    (void)rExt;
    gltfr_fail(
        "meshopt compression needs a build with meshoptimizer "
        "(MESHIOPLUSPLUS_WITH_MESHOPT)");
#else
    const std::uint64_t buffer = gltfr_uint_or(rExt, "buffer", std::uint64_t(-1), "meshopt view");
    if (buffer >= rBuffers.mData.size() || rBuffers.mFallback[buffer] != 0)
        gltfr_fail("a meshopt buffer view names no buffer with data");
    const std::uint64_t offset = gltfr_uint_or(rExt, "byteOffset", 0, "meshopt view");
    const std::uint64_t length = gltfr_uint_or(rExt, "byteLength", 0, "meshopt view");
    const std::uint64_t stride = gltfr_uint_or(rExt, "byteStride", 0, "meshopt view");
    const std::uint64_t count = gltfr_uint_or(rExt, "count", 0, "meshopt view");
    const std::string& src = rBuffers.mData[buffer];
    if (offset > src.size() || length > src.size() - offset)
        gltfr_fail("a meshopt buffer view runs past the end of its buffer");
    // The densest stream is a run of equal vertices, two bits for 256 bytes.
    if (count > kGltfrMaxCount || stride == 0 || stride > 256 ||
        count * stride > (length + 1) * 1024)
        gltfr_fail("a meshopt buffer view has a count or byteStride out of range");
    const JsonValue* mode_value = rExt.Find("mode");
    const JsonValue* filter_value = rExt.Find("filter");
    const std::string mode =
        mode_value != nullptr && mode_value->IsString() ? mode_value->mString : std::string();
    const std::string filter = filter_value != nullptr && filter_value->IsString()
                                   ? filter_value->mString
                                   : std::string("NONE");
    std::string out(static_cast<std::size_t>(count * stride), '\0');
    const auto* data = reinterpret_cast<const unsigned char*>(src.data()) + offset;
    const auto n = static_cast<std::size_t>(count);
    const auto size = static_cast<std::size_t>(stride);
    int rc = -1;
    if (mode == "ATTRIBUTES") {
        if (stride % 4 != 0)
            gltfr_fail("a meshopt ATTRIBUTES byteStride is not a multiple of 4");
        rc =
            meshopt_decodeVertexBuffer(out.data(), n, size, data, static_cast<std::size_t>(length));
    } else if (mode == "TRIANGLES" || mode == "INDICES") {
        if (stride != 2 && stride != 4)
            gltfr_fail("a meshopt index byteStride is not 2 or 4");
        if (mode == "TRIANGLES" && count % 3 != 0)
            gltfr_fail("a meshopt TRIANGLES count is not a multiple of 3");
        rc = mode == "TRIANGLES" ? meshopt_decodeIndexBuffer(out.data(), n, size, data,
                                                             static_cast<std::size_t>(length))
                                 : meshopt_decodeIndexSequence(out.data(), n, size, data,
                                                               static_cast<std::size_t>(length));
    } else {
        gltfr_fail("unknown meshopt mode '" + mode + "'");
    }
    if (rc != 0)
        gltfr_fail("a meshopt buffer view does not decode");
    if (filter != "NONE") {
        if (mode != "ATTRIBUTES")
            gltfr_fail("a meshopt filter on index data");
        if (filter == "OCTAHEDRAL" && (stride == 4 || stride == 8))
            meshopt_decodeFilterOct(out.data(), n, size);
        else if (filter == "QUATERNION" && stride == 8)
            meshopt_decodeFilterQuat(out.data(), n, size);
        else if (filter == "EXPONENTIAL")
            meshopt_decodeFilterExp(out.data(), n, size);
#if MESHOPTIMIZER_VERSION >= 1000
        else if (filter == "COLOR" && (stride == 4 || stride == 8))
            meshopt_decodeFilterColor(out.data(), n, size);
#endif
        else
            gltfr_fail("meshopt filter '" + filter + "' does not fit a byteStride of " +
                       std::to_string(stride));
    }
    return rBuffers.mDecoded.emplace(View, std::move(out)).first->second;
#endif
}

int gltfr_component_size(std::uint64_t Type) {
    switch (Type) {
        case 5120:
        case 5121:
            return 1;
        case 5122:
        case 5123:
            return 2;
        case 5125:
        case 5126:
            return 4;
        default:
            gltfr_fail("unknown componentType " + std::to_string(Type));
    }
}

std::size_t gltfr_type_components(const std::string& rType) {
    if (rType == "SCALAR")
        return 1;
    if (rType == "VEC2")
        return 2;
    if (rType == "VEC3")
        return 3;
    if (rType == "VEC4" || rType == "MAT2")
        return 4;
    if (rType == "MAT3")
        return 9;
    if (rType == "MAT4")
        return 16;
    gltfr_fail("unknown accessor type '" + rType + "'");
}

double gltfr_component(const unsigned char* pBytes, std::uint64_t Type, bool Normalized) {
    switch (Type) {
        case 5120: {
            const double v = static_cast<std::int8_t>(pBytes[0]);
            return Normalized ? std::max(v / 127.0, -1.0) : v;
        }
        case 5121:
            return Normalized ? pBytes[0] / 255.0 : static_cast<double>(pBytes[0]);
        case 5122: {
            const double v = static_cast<std::int16_t>(pBytes[0] | (pBytes[1] << 8));
            return Normalized ? std::max(v / 32767.0, -1.0) : v;
        }
        case 5123: {
            const double v = static_cast<double>(pBytes[0] | (pBytes[1] << 8));
            return Normalized ? v / 65535.0 : v;
        }
        case 5125: {
            std::uint32_t u = 0;
            for (int k = 3; k >= 0; --k)
                u = (u << 8) | pBytes[k];
            return static_cast<double>(u);
        }
        default: {
            std::uint32_t u = 0;
            for (int k = 3; k >= 0; --k)
                u = (u << 8) | pBytes[k];
            float f = NAN;
            std::memcpy(&f, &u, sizeof(f));
            return static_cast<double>(f);
        }
    }
}

struct GltfrAccessor {
    std::size_t mCount = 0;
    std::size_t mNumComp = 0;
    std::string mType;
    std::uint64_t mComponentType = 0;
    bool mNormalized = false;
    std::string mName;
    std::vector<double> mValues;  // mCount * mNumComp
};

// The first byte of @p Count elements of @p ElemSize bytes at @p Stride in a view.
const unsigned char* gltfr_span(const GltfrFile& rFile, const GltfrBuffers& rBuffers,
                                std::uint64_t View, std::uint64_t ByteOffset, std::uint64_t ElemSize,
                                std::uint64_t Count, std::uint64_t& rStride, bool UseViewStride) {
    const auto& views = gltfr_list(rFile.mRoot, "bufferViews");
    if (View >= views.size())
        gltfr_fail("a bufferView index is out of range");
    const JsonValue& v = gltfr_object(&views[View], "bufferViews[" + std::to_string(View) + "]");
    const JsonValue* ext = gltfr_get(v, "extensions");
    const JsonValue* mx = gltfr_meshopt_extension(ext);
    const std::string* bytes = nullptr;
    std::uint64_t offset = 0;
    std::uint64_t length = 0;
    if (mx != nullptr) {
        bytes = &gltfr_meshopt_view(rBuffers, View, *mx);
        length = bytes->size();
    } else {
        const std::uint64_t buffer = gltfr_uint_or(v, "buffer", std::uint64_t(-1), "bufferView");
        if (buffer >= rBuffers.mData.size())
            gltfr_fail("a bufferView names a buffer that does not exist");
        if (rBuffers.mFallback[buffer] != 0)
            gltfr_fail("a bufferView reads a meshopt fallback buffer, which holds no data");
        bytes = &rBuffers.mData[buffer];
        offset = gltfr_uint_or(v, "byteOffset", 0, "bufferView");
        length = gltfr_uint_or(v, "byteLength", 0, "bufferView");
        if (offset > bytes->size() || length > bytes->size() - offset)
            gltfr_fail("a bufferView runs past the end of its buffer");
    }
    rStride = ElemSize;
    if (UseViewStride) {
        const std::uint64_t s = gltfr_uint_or(v, "byteStride", 0, "bufferView");
        if (s != 0) {
            if (s < ElemSize || s > (1u << 20))
                gltfr_fail("a bufferView byteStride is out of range");
            rStride = s;
        }
    }
    if (Count > 0) {
        const std::uint64_t last = ByteOffset + (Count - 1) * rStride + ElemSize;
        if (last > length)
            gltfr_fail("an accessor runs past the end of its bufferView");
    }
    return reinterpret_cast<const unsigned char*>(bytes->data()) + offset + ByteOffset;
}

GltfrAccessor gltfr_read_accessor(const GltfrFile& rFile, const GltfrBuffers& rBuffers,
                                  std::uint64_t Index) {
    const auto& list = gltfr_list(rFile.mRoot, "accessors");
    if (Index >= list.size())
        gltfr_fail("an accessor index is out of range");
    const JsonValue& a = gltfr_object(&list[Index], "accessors[" + std::to_string(Index) + "]");
    GltfrAccessor out;
    const std::uint64_t count = gltfr_uint_or(a, "count", 0, "accessor");
    if (count > kGltfrMaxCount)
        gltfr_fail("an accessor count is too large");
    out.mCount = static_cast<std::size_t>(count);
    const JsonValue* type = gltfr_get(a, "type");
    if (type == nullptr || !type->IsString())
        gltfr_fail("an accessor has no type");
    out.mType = type->mString;
    out.mNumComp = gltfr_type_components(out.mType);
    out.mComponentType = gltfr_uint_or(a, "componentType", 0, "accessor");
    const int csize = gltfr_component_size(out.mComponentType);
    const JsonValue* norm = gltfr_get(a, "normalized");
    out.mNormalized = norm != nullptr && norm->IsBool() && norm->mBool;
    if (const JsonValue* name = gltfr_get(a, "name"))
        if (name->IsString())
            out.mName = name->mString;
    if (out.mType.starts_with("MAT"))
        gltfr_fail("matrix accessors are not supported as vertex data");

    const std::uint64_t n = count * out.mNumComp;
    const JsonValue* view = gltfr_get(a, "bufferView");
    if (view == nullptr && n > kGltfrMaxZeros)
        gltfr_fail("an accessor without a bufferView is too large");
    out.mValues.assign(static_cast<std::size_t>(n), 0.0);
    if (view != nullptr) {
        const std::uint64_t elem = static_cast<std::uint64_t>(csize) * out.mNumComp;
        std::uint64_t stride = 0;
        const unsigned char* base =
            gltfr_span(rFile, rBuffers, gltfr_uint(*view, "accessor.bufferView"),
                       gltfr_uint_or(a, "byteOffset", 0, "accessor"), elem, count, stride, true);
        for (std::size_t i = 0; i < out.mCount; ++i)
            for (std::size_t c = 0; c < out.mNumComp; ++c)
                out.mValues[i * out.mNumComp + c] = gltfr_component(
                    base + i * stride + c * static_cast<std::size_t>(csize), out.mComponentType,
                    out.mNormalized);
    }
    if (const JsonValue* sparse = gltfr_get(a, "sparse")) {
        const std::uint64_t scount = gltfr_uint_or(*sparse, "count", 0, "sparse");
        if (scount > count)
            gltfr_fail("a sparse accessor has more entries than elements");
        const JsonValue& idx = gltfr_object(gltfr_get(*sparse, "indices"), "sparse.indices");
        const JsonValue& val = gltfr_object(gltfr_get(*sparse, "values"), "sparse.values");
        const std::uint64_t itype = gltfr_uint_or(idx, "componentType", 0, "sparse.indices");
        if (itype != 5121 && itype != 5123 && itype != 5125)
            gltfr_fail("sparse indices must be unsigned");
        const std::uint64_t isize = static_cast<std::uint64_t>(gltfr_component_size(itype));
        std::uint64_t s1 = 0, s2 = 0;
        const unsigned char* ib = gltfr_span(
            rFile, rBuffers, gltfr_uint_or(idx, "bufferView", std::uint64_t(-1), "sparse.indices"),
            gltfr_uint_or(idx, "byteOffset", 0, "sparse.indices"), isize, scount, s1, false);
        const std::uint64_t elem = static_cast<std::uint64_t>(csize) * out.mNumComp;
        const unsigned char* vb = gltfr_span(
            rFile, rBuffers, gltfr_uint_or(val, "bufferView", std::uint64_t(-1), "sparse.values"),
            gltfr_uint_or(val, "byteOffset", 0, "sparse.values"), elem, scount, s2, false);
        for (std::size_t i = 0; i < scount; ++i) {
            const double at = gltfr_component(ib + i * isize, itype, false);
            if (at >= static_cast<double>(count))
                gltfr_fail("a sparse index is out of range");
            for (std::size_t c = 0; c < out.mNumComp; ++c)
                out.mValues[static_cast<std::size_t>(at) * out.mNumComp + c] = gltfr_component(
                    vb + i * elem + c * static_cast<std::size_t>(csize), out.mComponentType,
                    out.mNormalized);
        }
    }
    return out;
}

// ---- Draco ------------------------------------------------------------- //

// A primitive compressed with KHR_draco_mesh_compression, decoded: its points,
// its triangles (a list) when it is a mesh, and the attributes the extension
// names, each shaped by the primitive's accessor for that attribute.
struct GltfrDraco {
    std::size_t mPoints = 0;
    bool mHasFaces = false;
    std::vector<std::uint64_t> mIndex;
    std::map<std::string, GltfrAccessor> mAttrs;
};

#ifdef MESHIOPLUSPLUS_HAS_DRACO
// glTF's integer normalization (as gltfr_component applies it) of @p Value.
double gltfr_normalized(double Value, std::uint64_t Type) {
    switch (Type) {
        case 5120:
            return std::max(Value / 127.0, -1.0);
        case 5121:
            return Value / 255.0;
        case 5122:
            return std::max(Value / 32767.0, -1.0);
        case 5123:
            return Value / 65535.0;
        default:
            return Value;
    }
}

#endif  // MESHIOPLUSPLUS_HAS_DRACO

GltfrDraco gltfr_draco(const GltfrFile& rFile, const GltfrBuffers& rBuffers, const JsonValue& rExt,
                       const JsonValue& rAttrs) {
#ifndef MESHIOPLUSPLUS_HAS_DRACO
    (void)rFile;
    (void)rBuffers;
    (void)rExt;
    (void)rAttrs;
    gltfr_fail("KHR_draco_mesh_compression needs a build with Draco (MESHIOPLUSPLUS_WITH_DRACO)");
#else
    const JsonValue* view = rExt.Find("bufferView");
    if (view == nullptr)
        gltfr_fail("KHR_draco_mesh_compression has no bufferView");
    const std::uint64_t vi = gltfr_uint(*view, "KHR_draco_mesh_compression.bufferView");
    const auto& views = gltfr_list(rFile.mRoot, "bufferViews");
    if (vi >= views.size())
        gltfr_fail("a bufferView index is out of range");
    const std::uint64_t length =
        gltfr_uint_or(gltfr_object(&views[vi], "bufferView"), "byteLength", 0, "bufferView");
    std::uint64_t stride = 0;
    const unsigned char* bytes = gltfr_span(rFile, rBuffers, vi, 0, 1, length, stride, false);
    draco::DecoderBuffer buffer;
    buffer.Init(reinterpret_cast<const char*>(bytes), static_cast<std::size_t>(length));
    draco::Decoder decoder;
    auto decoded = decoder.DecodePointCloudFromBuffer(&buffer);
    if (!decoded.ok())
        gltfr_fail("a Draco buffer does not decode: " + decoded.status().error_msg_string());
    const std::unique_ptr<draco::PointCloud> cloud = std::move(decoded).value();
    GltfrDraco out;
    out.mPoints = cloud->num_points();
    if (out.mPoints > kGltfrMaxCount)
        gltfr_fail("a Draco buffer holds too many points");
    if (const auto* mesh = dynamic_cast<const draco::Mesh*>(cloud.get())) {
        out.mHasFaces = true;
        out.mIndex.reserve(static_cast<std::size_t>(mesh->num_faces()) * 3);
        for (draco::FaceIndex f(0); f < mesh->num_faces(); ++f)
            for (int k = 0; k < 3; ++k)
                out.mIndex.push_back(mesh->face(f)[k].value());
    }
    const JsonValue& ids =
        gltfr_object(rExt.Find("attributes"), "KHR_draco_mesh_compression.attributes");
    for (const auto& member : ids.mMembers) {
        const JsonValue* ref = rAttrs.Find(member.mKey);
        if (ref == nullptr)
            continue;
        const draco::PointAttribute* attr = cloud->GetAttributeByUniqueId(
            static_cast<std::uint32_t>(gltfr_uint(member.mValue, "Draco attribute id")));
        if (attr == nullptr)
            gltfr_fail("the Draco buffer has no attribute for " + member.mKey);
        // The accessor gives the type, the component type and `normalized`.
        const auto& list = gltfr_list(rFile.mRoot, "accessors");
        const std::uint64_t ai = gltfr_uint(*ref, member.mKey);
        if (ai >= list.size())
            gltfr_fail("an accessor index is out of range");
        const JsonValue& a = gltfr_object(&list[ai], "accessor");
        GltfrAccessor acc;
        const JsonValue* type = gltfr_get(a, "type");
        if (type == nullptr || !type->IsString())
            gltfr_fail("an accessor has no type");
        acc.mType = type->mString;
        acc.mNumComp = gltfr_type_components(acc.mType);
        acc.mComponentType = gltfr_uint_or(a, "componentType", 0, "accessor");
        (void)gltfr_component_size(acc.mComponentType);
        const JsonValue* norm = gltfr_get(a, "normalized");
        acc.mNormalized = norm != nullptr && norm->IsBool() && norm->mBool;
        if (const JsonValue* name = gltfr_get(a, "name"))
            if (name->IsString())
                acc.mName = name->mString;
        if (static_cast<std::size_t>(attr->num_components()) != acc.mNumComp)
            gltfr_fail("the Draco attribute for " + member.mKey + " has " +
                       std::to_string(attr->num_components()) + " components, its accessor " +
                       std::to_string(acc.mNumComp));
        acc.mCount = out.mPoints;
        acc.mValues.resize(out.mPoints * acc.mNumComp);
        const draco::DataType dt = attr->data_type();
        const auto csize = static_cast<std::size_t>(draco::DataTypeLength(dt));
        for (std::size_t i = 0; i < out.mPoints; ++i) {
            const std::uint8_t* src = attr->GetAddress(
                attr->mapped_index(draco::PointIndex(static_cast<std::uint32_t>(i))));
            for (std::size_t c = 0; c < acc.mNumComp; ++c) {
                const std::uint8_t* q = src + c * csize;
                double v = 0.0;
                switch (dt) {
                    case draco::DT_INT8: {
                        std::int8_t x;
                        std::memcpy(&x, q, 1);
                        v = x;
                        break;
                    }
                    case draco::DT_UINT8:
                        v = q[0];
                        break;
                    case draco::DT_INT16: {
                        std::int16_t x;
                        std::memcpy(&x, q, 2);
                        v = x;
                        break;
                    }
                    case draco::DT_UINT16: {
                        std::uint16_t x;
                        std::memcpy(&x, q, 2);
                        v = x;
                        break;
                    }
                    case draco::DT_INT32: {
                        std::int32_t x;
                        std::memcpy(&x, q, 4);
                        v = x;
                        break;
                    }
                    case draco::DT_UINT32: {
                        std::uint32_t x;
                        std::memcpy(&x, q, 4);
                        v = x;
                        break;
                    }
                    case draco::DT_FLOAT32: {
                        float x;
                        std::memcpy(&x, q, 4);
                        v = x;
                        break;
                    }
                    case draco::DT_FLOAT64: {
                        std::memcpy(&v, q, 8);
                        break;
                    }
                    default:
                        gltfr_fail("the Draco attribute for " + member.mKey +
                                   " has an unsupported data type");
                }
                acc.mValues[i * acc.mNumComp + c] =
                    acc.mNormalized && dt != draco::DT_FLOAT32 && dt != draco::DT_FLOAT64
                        ? gltfr_normalized(v, acc.mComponentType)
                        : v;
            }
        }
        out.mAttrs.emplace(member.mKey, std::move(acc));
    }
    return out;
#endif
}

// ---- transforms ---------------------------------------------------------- //

// The first image's bytes as `field_data["texture:png"]` (or `texture:jpeg`), from a
// buffer view or a `uri`, undecoded, so a round trip writes it back.
void gltfr_add_texture(const GltfrFile& rFile, const GltfrBuffers& rBuffers, Mesh& rMesh) {
    const auto& images = gltfr_list(rFile.mRoot, "images");
    if (images.empty())
        return;
    const JsonValue& image = gltfr_object(&images[0], "images[0]");
    std::string mime;
    if (const JsonValue* m = gltfr_get(image, "mimeType"); m && m->IsString())
        mime = m->mString;
    std::string bytes;
    if (const JsonValue* view = gltfr_get(image, "bufferView")) {
        const std::uint64_t index = gltfr_uint(*view, "image.bufferView");
        const auto& views = gltfr_list(rFile.mRoot, "bufferViews");
        if (index >= views.size())
            gltfr_fail("an image names a bufferView that does not exist");
        const std::uint64_t length =
            gltfr_uint_or(gltfr_object(&views[index], "bufferView"), "byteLength", 0, "bufferView");
        std::uint64_t stride = 1;
        const unsigned char* p =
            gltfr_span(rFile, rBuffers, index, 0, 1, length, stride, /*UseViewStride=*/false);
        bytes.assign(reinterpret_cast<const char*>(p), static_cast<std::size_t>(length));
    } else if (const JsonValue* uri = gltfr_get(image, "uri"); uri && uri->IsString()) {
        bytes = gltfr_uri_bytes(rFile, uri->mString);
    } else {
        return;
    }
    const bool jpeg = mime == "image/jpeg" ||
                      (bytes.size() >= 2 && static_cast<unsigned char>(bytes[0]) == 0xFF &&
                       static_cast<unsigned char>(bytes[1]) == 0xD8);
    NDArray out(DType::UInt8, {bytes.size()});
    if (!bytes.empty())
        std::memcpy(out.Data(), bytes.data(), bytes.size());
    rMesh.AddFieldData(jpeg ? "texture:jpeg" : "texture:png", std::move(out));
}

GltfrMat4 gltfr_identity() {
    GltfrMat4 m{};
    m[0] = m[5] = m[10] = m[15] = 1.0;
    return m;
}

GltfrMat4 gltfr_multiply(const GltfrMat4& rA, const GltfrMat4& rB) {
    GltfrMat4 m{};
    for (int col = 0; col < 4; ++col)
        for (int row = 0; row < 4; ++row) {
            double s = 0.0;
            for (int k = 0; k < 4; ++k)
                s += rA[static_cast<std::size_t>(k * 4 + row)] *
                     rB[static_cast<std::size_t>(col * 4 + k)];
            m[static_cast<std::size_t>(col * 4 + row)] = s;
        }
    return m;
}

GltfrMat4 gltfr_node_matrix(const JsonValue& rNode) {
    if (const JsonValue* m = gltfr_get(rNode, "matrix")) {
        const std::vector<double> v = gltfr_numbers(*m, 16, "node.matrix");
        GltfrMat4 out;
        std::copy(v.begin(), v.end(), out.begin());
        return out;
    }
    std::array<double, 3> t{0, 0, 0}, s{1, 1, 1};
    std::array<double, 4> q{0, 0, 0, 1};
    if (const JsonValue* v = gltfr_get(rNode, "translation")) {
        const auto n = gltfr_numbers(*v, 3, "node.translation");
        std::copy(n.begin(), n.end(), t.begin());
    }
    if (const JsonValue* v = gltfr_get(rNode, "scale")) {
        const auto n = gltfr_numbers(*v, 3, "node.scale");
        std::copy(n.begin(), n.end(), s.begin());
    }
    if (const JsonValue* v = gltfr_get(rNode, "rotation")) {
        const auto n = gltfr_numbers(*v, 4, "node.rotation");
        std::copy(n.begin(), n.end(), q.begin());
    }
    const double norm = std::sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3]);
    if (!(norm > 0.0))
        gltfr_fail("a node rotation is the zero quaternion");
    const double x = q[0] / norm, y = q[1] / norm, z = q[2] / norm, w = q[3] / norm;
    GltfrMat4 m = gltfr_identity();
    m[0] = (1 - 2 * (y * y + z * z)) * s[0];
    m[1] = (2 * (x * y + z * w)) * s[0];
    m[2] = (2 * (x * z - y * w)) * s[0];
    m[4] = (2 * (x * y - z * w)) * s[1];
    m[5] = (1 - 2 * (x * x + z * z)) * s[1];
    m[6] = (2 * (y * z + x * w)) * s[1];
    m[8] = (2 * (x * z + y * w)) * s[2];
    m[9] = (2 * (y * z - x * w)) * s[2];
    m[10] = (1 - 2 * (x * x + y * y)) * s[2];
    m[12] = t[0];
    m[13] = t[1];
    m[14] = t[2];
    return m;
}

// The source-space offset of a root node `meshio++` as the writer emits it
// (an up-axis rotation, a uniform scale and a translation), or false.
bool gltfr_writer_root(const JsonValue& rNode, std::array<double, 3>& rOffset) {
    const JsonValue* name = gltfr_get(rNode, "name");
    if (name == nullptr || !name->IsString() || name->mString != "meshio++" ||
        gltfr_get(rNode, "mesh") != nullptr || gltfr_get(rNode, "matrix") != nullptr)
        return false;
    std::array<double, 3> t{0, 0, 0};
    double s = 1.0;
    int up = 2;  // 0 = Z up, 1 = X up, 2 = Y up (no rotation)
    if (const JsonValue* v = gltfr_get(rNode, "rotation")) {
        const auto q = gltfr_numbers(*v, 4, "node.rotation");
        auto close = [&](double a, double b, double c, double d) {
            const double tol = 1e-9;
            const bool same = std::abs(q[0] - a) < tol && std::abs(q[1] - b) < tol &&
                              std::abs(q[2] - c) < tol && std::abs(q[3] - d) < tol;
            const bool flip = std::abs(q[0] + a) < tol && std::abs(q[1] + b) < tol &&
                              std::abs(q[2] + c) < tol && std::abs(q[3] + d) < tol;
            return same || flip;
        };
        if (close(-kGltfrHalfSqrt2, 0, 0, kGltfrHalfSqrt2))
            up = 0;
        else if (close(0, 0, kGltfrHalfSqrt2, kGltfrHalfSqrt2))
            up = 1;
        else if (!close(0, 0, 0, 1))
            return false;
    }
    if (const JsonValue* v = gltfr_get(rNode, "scale")) {
        const auto n = gltfr_numbers(*v, 3, "node.scale");
        if (!(n[0] > 0.0) || n[1] != n[0] || n[2] != n[0])
            return false;
        s = n[0];
    }
    if (const JsonValue* v = gltfr_get(rNode, "translation")) {
        const auto n = gltfr_numbers(*v, 3, "node.translation");
        std::copy(n.begin(), n.end(), t.begin());
    }
    // center = R^-1 t / s (the writer's translation is R * (s * center)).
    if (up == 0)
        rOffset = {t[0] / s, -t[2] / s, t[1] / s};
    else if (up == 1)
        rOffset = {t[1] / s, -t[0] / s, t[2] / s};
    else
        rOffset = {t[0] / s, t[1] / s, t[2] / s};
    for (double& o : rOffset)
        o += 0.0;
    return true;
}

// ---- the mesh ------------------------------------------------------------ //

enum GltfrKind { kGltfrTri = 0, kGltfrLine = 1, kGltfrVertex = 2 };

struct GltfrField {
    std::size_t mNumComp = 0;
    std::vector<double> mData;
    bool mDropped = false;
};

struct GltfrState {
    std::vector<double> mPoints;  // 3 per vertex
    std::vector<std::int64_t> mCells[3];
    std::map<std::string, std::array<std::vector<std::int64_t>, 3>> mRegions;
    std::map<std::string, GltfrField> mFields;
    std::map<std::string, std::int64_t> mFeatureMeta;
    std::set<std::string> mWarned;
    std::vector<double> mMorphWeights;  // the first morphed mesh's default weights
    std::set<std::size_t> mMorphNodes;  // the nodes whose mesh has that many targets
    bool mWantData = true;
    const ReadOptions* mpRead = nullptr;
};

std::string gltfr_field_name(const std::string& rAttr, const GltfrAccessor& rAcc, int Mode) {
    if (rAttr == "COLOR_0")
        return "gltf:color";
    if (rAttr == "NORMAL")
        return Mode == 0 ? "normals" : std::string();
    if (rAttr == "TEXCOORD_0")
        return rAcc.mNumComp == 2 ? "uv" : std::string();
    if (rAttr.size() > 1 && rAttr[0] == '_')
        return rAcc.mName.empty() ? rAttr.substr(1) : rAcc.mName;
    return std::string();
}

void gltfr_primitive(const GltfrFile& rFile, const GltfrBuffers& rBuffers, const JsonValue& rPrim,
                     const GltfrMat4& rWorld, const std::array<double, 3>& rOffset,
                     const std::string& rRegion, GltfrState& rState) {
    std::uint64_t mode = gltfr_uint_or(rPrim, "mode", 4, "primitive");
    if (mode > 6)
        gltfr_fail("unknown primitive mode " + std::to_string(mode));
    const JsonValue& attrs = gltfr_object(gltfr_get(rPrim, "attributes"), "primitive.attributes");
    const JsonValue* position = attrs.Find("POSITION");
    if (position == nullptr) {
        if (rState.mWarned.insert("noposition").second)
            log::warn("gltf: a primitive without POSITION is skipped.");
        return;
    }
    // A Draco primitive decodes its own points, triangles and attributes.
    std::unique_ptr<GltfrDraco> draco;
    if (const JsonValue* ext = gltfr_get(rPrim, "extensions"))
        if (const JsonValue* dx = ext->Find("KHR_draco_mesh_compression")) {
            if (mode != 0 && mode != 4 && mode != 5)
                gltfr_fail("a Draco primitive is not POINTS, TRIANGLES or TRIANGLE_STRIP");
            draco = std::make_unique<GltfrDraco>(gltfr_draco(rFile, rBuffers, *dx, attrs));
        }
    auto accessor = [&](const std::string& rKey, const JsonValue& rRef) {
        if (draco) {
            auto it = draco->mAttrs.find(rKey);
            if (it != draco->mAttrs.end())
                return it->second;
        }
        return gltfr_read_accessor(rFile, rBuffers, gltfr_uint(rRef, rKey));
    };
    const GltfrAccessor pos = accessor("POSITION", *position);
    if (pos.mNumComp != 3)
        gltfr_fail("POSITION is not VEC3");
    const std::size_t nv = pos.mCount;
    const std::size_t base = rState.mPoints.size() / 3;
    if (base + nv > kGltfrMaxCount)
        gltfr_fail("the file holds too many vertices");

    // indices
    std::vector<std::uint64_t> index;
    if (draco && mode != 0) {
        if (!draco->mHasFaces)
            gltfr_fail("a Draco TRIANGLES primitive decodes to a point cloud");
        for (std::uint64_t v : draco->mIndex)
            if (v >= nv)
                gltfr_fail("an index is out of range");
        index = std::move(draco->mIndex);
        mode = 4;  // Draco gives a triangle list
    } else if (draco) {
        index.resize(nv);
        for (std::size_t i = 0; i < nv; ++i)
            index[i] = i;
    } else if (const JsonValue* ii = gltfr_get(rPrim, "indices")) {
        const GltfrAccessor acc = gltfr_read_accessor(rFile, rBuffers, gltfr_uint(*ii, "indices"));
        if (acc.mNumComp != 1 || (acc.mComponentType != 5121 && acc.mComponentType != 5123 &&
                                  acc.mComponentType != 5125))
            gltfr_fail("indices must be unsigned SCALAR");
        index.reserve(acc.mCount);
        for (double v : acc.mValues) {
            if (v >= static_cast<double>(nv))
                gltfr_fail("an index is out of range");
            index.push_back(static_cast<std::uint64_t>(v));
        }
    } else {
        index.resize(nv);
        for (std::size_t i = 0; i < nv; ++i)
            index[i] = i;
    }

    // vertices, in world space
    for (std::size_t i = 0; i < nv; ++i) {
        const double x = pos.mValues[i * 3], y = pos.mValues[i * 3 + 1], z = pos.mValues[i * 3 + 2];
        for (int r = 0; r < 3; ++r) {
            const double w = rWorld[static_cast<std::size_t>(r)] * x +
                             rWorld[static_cast<std::size_t>(4 + r)] * y +
                             rWorld[static_cast<std::size_t>(8 + r)] * z +
                             rWorld[static_cast<std::size_t>(12 + r)] + rOffset[static_cast<std::size_t>(r)];
            if (!std::isfinite(w))
                gltfr_fail("a vertex position is not finite");
            rState.mPoints.push_back(w + 0.0);
        }
    }

    // EXT_mesh_features: map feature IDs to point_data["gltf:feature_id:<label_or_idx>"]
    std::map<std::string, GltfrField> local;
    std::set<std::string> consumed_attrs;
    if (rState.mWantData) {
        if (const JsonValue* pext = gltfr_get(rPrim, "extensions")) {
            if (const JsonValue* mf = pext->Find("EXT_mesh_features")) {
                const JsonValue& mf_obj = gltfr_object(mf, "EXT_mesh_features");
                const auto& fids = gltfr_list(mf_obj, "featureIds");
                for (std::size_t fi = 0; fi < fids.size(); ++fi) {
                    const JsonValue& fid = gltfr_object(&fids[fi], "EXT_mesh_features.featureIds");
                    const JsonValue* fc = gltfr_get(fid, "featureCount");
                    if (fc == nullptr)
                        gltfr_fail("EXT_mesh_features.featureIds entry has no featureCount");
                    (void)gltfr_uint(*fc, "featureId.featureCount");
                    std::string label;
                    if (const JsonValue* lb = gltfr_get(fid, "label"))
                        if (lb->IsString() && !lb->mString.empty())
                            label = lb->mString;
                    if (label.empty())
                        label = std::to_string(fi);
                    const std::string name = "gltf:feature_id:" + label;
                    if (const JsonValue* attr = gltfr_get(fid, "attribute")) {
                        const std::string akey =
                            "_FEATURE_ID_" +
                            std::to_string(gltfr_uint(*attr, "featureId.attribute"));
                        consumed_attrs.insert(akey);
                        const JsonValue* aref = attrs.Find(akey);
                        if (aref == nullptr)
                            gltfr_fail("EXT_mesh_features names missing attribute " + akey);
                        if (rState.mpRead->WantsArray(name)) {
                            const GltfrAccessor acc = accessor(akey, *aref);
                            if (acc.mCount != nv || acc.mNumComp != 1)
                                gltfr_fail("EXT_mesh_features attribute " + akey +
                                           " must be one SCALAR per vertex");
                            local.emplace(name, GltfrField{1, acc.mValues, false});
                        }
                    } else if (gltfr_get(fid, "texture") != nullptr) {
                        if (rState.mWarned.insert("ext_mf_tex").second)
                            log::warn("gltf: EXT_mesh_features texture feature IDs are skipped.");
                        continue;
                    } else {
                        if (rState.mpRead->WantsArray(name)) {
                            std::vector<double> implicit(nv);
                            for (std::size_t i = 0; i < nv; ++i)
                                implicit[i] = static_cast<double>(i);
                            local.emplace(name, GltfrField{1, std::move(implicit), false});
                        }
                    }
                    if (const JsonValue* pt = gltfr_get(fid, "propertyTable"))
                        rState.mFeatureMeta.emplace(
                            name + ":property_table",
                            static_cast<std::int64_t>(gltfr_uint(*pt, "featureId.propertyTable")));
                    if (const JsonValue* nf = gltfr_get(fid, "nullFeatureId"))
                        rState.mFeatureMeta.emplace(
                            name + ":null",
                            static_cast<std::int64_t>(gltfr_uint(*nf, "featureId.nullFeatureId")));
                }
            }
        }
    }

    // attributes
    if (rState.mWantData) {
        for (const auto& member : attrs.mMembers) {
            if (member.mKey == "POSITION" || consumed_attrs.count(member.mKey) > 0)
                continue;
            if (!member.mValue.IsNumber())
                continue;
            if (member.mKey.empty() || (member.mKey[0] != '_' && member.mKey != "COLOR_0" &&
                                        member.mKey != "NORMAL" && member.mKey != "TEXCOORD_0"))
                continue;
            const GltfrAccessor acc = accessor(member.mKey, member.mValue);
            if (acc.mCount != nv)
                gltfr_fail("attribute " + member.mKey + " does not have one value per vertex");
            const std::string name = gltfr_field_name(member.mKey, acc, static_cast<int>(mode));
            if (name.empty() || acc.mNumComp > 4 || !rState.mpRead->WantsArray(name))
                continue;
            std::vector<double> values = acc.mValues;
            if (member.mKey == "TEXCOORD_0")  // back to a bottom-left origin
                for (std::size_t i = 1; i < values.size(); i += 2)
                    values[i] = 1.0 - values[i];
            if (!local.emplace(name, GltfrField{acc.mNumComp, std::move(values), false}).second &&
                rState.mWarned.insert("dup:" + name).second)
                log::warn("gltf: two attributes map to '{}'; the first is kept.", name);
        }
    }
    // morph targets: POSITION displacements, turned like directions
    if (rState.mWantData) {
        const JsonValue* targets = gltfr_get(rPrim, "targets");
        if (targets != nullptr && !targets->IsArray())
            gltfr_fail("primitive.targets is not an array");
        for (std::size_t k = 0; targets != nullptr && k < targets->mItems.size(); ++k) {
            const JsonValue& target = gltfr_object(&targets->mItems[k], "primitive.targets");
            const std::string name = "gltf:morph:" + std::to_string(k);
            const JsonValue* tp = target.Find("POSITION");
            if (tp == nullptr || !rState.mpRead->WantsArray(name))
                continue;
            const GltfrAccessor acc =
                gltfr_read_accessor(rFile, rBuffers, gltfr_uint(*tp, "targets.POSITION"));
            if (acc.mNumComp != 3 || acc.mCount != nv)
                gltfr_fail("a morph target's POSITION is not one VEC3 per vertex");
            std::vector<double> delta(nv * 3);
            for (std::size_t i = 0; i < nv; ++i)
                for (std::size_t r = 0; r < 3; ++r)
                    delta[i * 3 + r] = rWorld[r] * acc.mValues[i * 3] +
                                       rWorld[4 + r] * acc.mValues[i * 3 + 1] +
                                       rWorld[8 + r] * acc.mValues[i * 3 + 2] + 0.0;
            local.emplace(name, GltfrField{3, std::move(delta), false});
        }
    }
    for (auto& [name, field] : local) {
        auto it = rState.mFields.find(name);
        if (it == rState.mFields.end()) {
            GltfrField f;
            f.mNumComp = field.mNumComp;
            f.mData.assign(base * field.mNumComp, std::nan(""));
            it = rState.mFields.emplace(name, std::move(f)).first;
        } else if (it->second.mNumComp != field.mNumComp && !it->second.mDropped) {
            it->second.mDropped = true;
            log::warn(
                "gltf: attribute '{}' changes its component count between primitives; dropped.",
                name);
        }
    }
    for (auto& [name, f] : rState.mFields) {
        f.mData.resize((base + nv) * f.mNumComp, std::nan(""));
        auto it = local.find(name);
        if (it != local.end() && it->second.mNumComp == f.mNumComp)
            std::copy(it->second.mData.begin(), it->second.mData.end(),
                      f.mData.begin() + static_cast<std::ptrdiff_t>(base * f.mNumComp));
    }

    // cells
    auto add = [&](GltfrKind kind, std::initializer_list<std::uint64_t> verts) {
        for (std::uint64_t v : verts)
            rState.mCells[kind].push_back(static_cast<std::int64_t>(base + v));
    };
    const std::size_t before[3] = {rState.mCells[0].size() / 3, rState.mCells[1].size() / 2,
                                   rState.mCells[2].size()};
    const std::size_t n = index.size();
    switch (mode) {
        case 0:
            for (std::size_t i = 0; i < n; ++i)
                add(kGltfrVertex, {index[i]});
            break;
        case 1:
            if (n % 2 != 0)
                gltfr_fail("a LINES primitive has an odd number of indices");
            for (std::size_t i = 0; i + 1 < n; i += 2)
                add(kGltfrLine, {index[i], index[i + 1]});
            break;
        case 2:
        case 3:
            for (std::size_t i = 0; i + 1 < n; ++i)
                add(kGltfrLine, {index[i], index[i + 1]});
            if (mode == 2 && n > 2)
                add(kGltfrLine, {index[n - 1], index[0]});
            break;
        case 4:
            if (n % 3 != 0)
                gltfr_fail("a TRIANGLES primitive has a count that is not a multiple of 3");
            for (std::size_t i = 0; i + 2 < n; i += 3)
                add(kGltfrTri, {index[i], index[i + 1], index[i + 2]});
            break;
        case 5:
            for (std::size_t i = 0; i + 2 < n; ++i) {
                const std::uint64_t a = index[i], b = index[i + 1], c = index[i + 2];
                if (a == b || b == c || a == c)
                    continue;  // degenerate joins
                if (i % 2 == 0)
                    add(kGltfrTri, {a, b, c});
                else
                    add(kGltfrTri, {b, a, c});
            }
            break;
        default:
            for (std::size_t i = 1; i + 1 < n; ++i) {
                const std::uint64_t a = index[0], b = index[i], c = index[i + 1];
                if (a == b || b == c || a == c)
                    continue;
                add(kGltfrTri, {a, b, c});
            }
            break;
    }
    if (!rRegion.empty() && rRegion != "unassigned" && rRegion != "mesh") {
        auto& entry = rState.mRegions[rRegion];
        const std::size_t after[3] = {rState.mCells[0].size() / 3, rState.mCells[1].size() / 2,
                                      rState.mCells[2].size()};
        for (int k = 0; k < 3; ++k)
            for (std::size_t c = before[k]; c < after[k]; ++c)
                entry[static_cast<std::size_t>(k)].push_back(static_cast<std::int64_t>(c));
    }
}

void gltfr_walk(const GltfrFile& rFile, const GltfrBuffers& rBuffers, std::size_t NodeIndex,
                const GltfrMat4& rParent, const std::array<double, 3>& rOffset,
                std::vector<char>& rVisited, GltfrState& rState) {
    const auto& nodes = gltfr_list(rFile.mRoot, "nodes");
    if (NodeIndex >= nodes.size())
        gltfr_fail("a node index is out of range");
    if (rVisited[NodeIndex])
        gltfr_fail("the node graph is not a forest (a node is reached twice)");
    rVisited[NodeIndex] = 1;
    const JsonValue& node = gltfr_object(&nodes[NodeIndex], "nodes[" + std::to_string(NodeIndex) + "]");
    const GltfrMat4 world = gltfr_multiply(rParent, gltfr_node_matrix(node));
    if (const JsonValue* mesh = gltfr_get(node, "mesh")) {
        const auto& meshes = gltfr_list(rFile.mRoot, "meshes");
        const std::uint64_t mi = gltfr_uint(*mesh, "node.mesh");
        if (mi >= meshes.size())
            gltfr_fail("a mesh index is out of range");
        const JsonValue& m = gltfr_object(&meshes[mi], "meshes[" + std::to_string(mi) + "]");
        const JsonValue* name = gltfr_get(node, "name");
        const std::string region = name && name->IsString() ? name->mString : std::string();
        std::size_t targets = 0;
        for (const JsonValue& prim : gltfr_list(m, "primitives")) {
            targets = std::max(targets, gltfr_list(prim, "targets").size());
            gltfr_primitive(rFile, rBuffers, gltfr_object(&prim, "primitive"), world, rOffset,
                            region, rState);
        }
        if (targets > 0 && (rState.mMorphNodes.empty() || rState.mMorphWeights.size() == targets)) {
            // The node's weights override the mesh's; both default to zero.
            const JsonValue* w = gltfr_get(node, "weights");
            if (w == nullptr)
                w = gltfr_get(m, "weights");
            std::vector<double> weights(targets, 0.0);
            if (w != nullptr)
                weights = gltfr_numbers(*w, targets, "mesh.weights");
            if (rState.mMorphNodes.empty())
                rState.mMorphWeights = weights;
            else if (weights != rState.mMorphWeights && rState.mWarned.insert("weights").second)
                log::warn("gltf: meshes disagree on their morph weights; the first are kept.");
            rState.mMorphNodes.insert(NodeIndex);
        } else if (targets > 0 && rState.mWarned.insert("ntargets").second) {
            log::warn("gltf: meshes disagree on their number of morph targets.");
        }
    }
    if (const JsonValue* children = gltfr_get(node, "children")) {
        if (!children->IsArray())
            gltfr_fail("node.children is not an array");
        for (const JsonValue& c : children->mItems)
            gltfr_walk(rFile, rBuffers, static_cast<std::size_t>(gltfr_uint(c, "node.children")),
                       world, rOffset, rVisited, rState);
    }
}

struct GltfrSmComp {
    DType mDtype = DType::Float64;
    std::size_t mSize = 0;
    bool mSigned = false;
    bool mFloat = false;
};

bool gltfr_sm_comp_info(const std::string& rCompType, GltfrSmComp& rOut) {
    if (rCompType == "INT8") {
        rOut = {DType::Int8, 1, true, false};
        return true;
    }
    if (rCompType == "UINT8") {
        rOut = {DType::UInt8, 1, false, false};
        return true;
    }
    if (rCompType == "INT16") {
        rOut = {DType::Int16, 2, true, false};
        return true;
    }
    if (rCompType == "UINT16") {
        rOut = {DType::UInt16, 2, false, false};
        return true;
    }
    if (rCompType == "INT32") {
        rOut = {DType::Int32, 4, true, false};
        return true;
    }
    if (rCompType == "UINT32") {
        rOut = {DType::UInt32, 4, false, false};
        return true;
    }
    if (rCompType == "INT64") {
        rOut = {DType::Int64, 8, true, false};
        return true;
    }
    if (rCompType == "UINT64") {
        rOut = {DType::UInt64, 8, false, false};
        return true;
    }
    if (rCompType == "FLOAT32") {
        rOut = {DType::Float32, 4, true, true};
        return true;
    }
    if (rCompType == "FLOAT64") {
        rOut = {DType::Float64, 8, true, true};
        return true;
    }
    return false;
}

std::size_t gltfr_sm_type_components(const std::string& rType) {
    if (rType == "SCALAR")
        return 1;
    if (rType == "VEC2")
        return 2;
    if (rType == "VEC3")
        return 3;
    if (rType == "VEC4" || rType == "MAT2")
        return 4;
    if (rType == "MAT3")
        return 9;
    if (rType == "MAT4")
        return 16;
    return 0;
}

double gltfr_sm_read_scalar(const unsigned char* pSrc, const GltfrSmComp& rInfo, bool Normalized) {
    auto load = [&](auto Dummy) {
        return detail::load_le<decltype(Dummy)>(reinterpret_cast<const char*>(pSrc));
    };
    double v = 0.0;
    double norm_denom = 1.0;
    switch (rInfo.mDtype) {
        case DType::Int8:
            v = static_cast<double>(load(std::int8_t{}));
            norm_denom = 127.0;
            break;
        case DType::UInt8:
            v = static_cast<double>(load(std::uint8_t{}));
            norm_denom = 255.0;
            break;
        case DType::Int16:
            v = static_cast<double>(load(std::int16_t{}));
            norm_denom = 32767.0;
            break;
        case DType::UInt16:
            v = static_cast<double>(load(std::uint16_t{}));
            norm_denom = 65535.0;
            break;
        case DType::Int32:
            v = static_cast<double>(load(std::int32_t{}));
            norm_denom = 2147483647.0;
            break;
        case DType::UInt32:
            v = static_cast<double>(load(std::uint32_t{}));
            norm_denom = 4294967295.0;
            break;
        case DType::Int64:
            v = static_cast<double>(load(std::int64_t{}));
            norm_denom = 9223372036854775807.0;
            break;
        case DType::UInt64:
            v = static_cast<double>(load(std::uint64_t{}));
            norm_denom = 18446744073709551615.0;
            break;
        case DType::Float32:
            v = static_cast<double>(load(float{}));
            break;
        case DType::Float64:
            v = load(double{});
            break;
        default:
            break;
    }
    if (Normalized && !rInfo.mFloat) {
        v /= norm_denom;
        if (rInfo.mSigned && v < -1.0)
            v = -1.0;
    }
    return v;
}

std::vector<double> gltfr_sm_read_transform(const JsonValue* pProp, const JsonValue& rDef,
                                            const char* pKey, std::size_t TotalComp,
                                            double DefaultVal, bool& rHasAny) {
    const JsonValue* v = pProp != nullptr ? gltfr_get(*pProp, pKey) : nullptr;
    if (v == nullptr)
        v = gltfr_get(rDef, pKey);
    if (v == nullptr)
        return std::vector<double>(TotalComp, DefaultVal);
    rHasAny = true;
    if (v->IsNumber())
        return std::vector<double>(TotalComp, v->mNumber);
    if (v->IsArray()) {
        const auto nums =
            gltfr_numbers(*v, TotalComp, std::string("EXT_structural_metadata.") + pKey);
        return nums;
    }
    gltfr_fail(std::string("EXT_structural_metadata ") + pKey + " must be a number or array");
}

void gltfr_add_structural_metadata(const GltfrFile& rFile, const GltfrBuffers& rBuffers,
                                   const ReadOptions& rReadOptions, std::set<std::string>& rWarned,
                                   Mesh& rMesh) {
    const JsonValue* root_ext = gltfr_get(rFile.mRoot, "extensions");
    if (root_ext == nullptr)
        return;
    const JsonValue* sm = root_ext->Find("EXT_structural_metadata");
    if (sm == nullptr)
        return;
    const JsonValue& sm_obj = gltfr_object(sm, "EXT_structural_metadata");
    const JsonValue* schema_val = gltfr_get(sm_obj, "schema");
    if (schema_val == nullptr) {
        if (gltfr_get(sm_obj, "schemaUri") != nullptr && rWarned.insert("ext_sm_uri").second)
            log::warn("gltf: EXT_structural_metadata external schemaUri is skipped.");
        return;
    }
    const JsonValue& schema = gltfr_object(schema_val, "EXT_structural_metadata.schema");
    const JsonValue* classes_val = gltfr_get(schema, "classes");
    const JsonValue* enums_val = gltfr_get(schema, "enums");
    const auto& tables = gltfr_list(sm_obj, "propertyTables");
    if (tables.empty() || classes_val == nullptr)
        return;
    const JsonValue& classes = gltfr_object(classes_val, "schema.classes");

    for (std::size_t ti = 0; ti < tables.size(); ++ti) {
        const JsonValue& table =
            gltfr_object(&tables[ti], "EXT_structural_metadata.propertyTables");
        const JsonValue* cls_val = gltfr_get(table, "class");
        if (cls_val == nullptr || !cls_val->IsString())
            gltfr_fail("EXT_structural_metadata propertyTable has no class");
        const JsonValue* cnt_val = gltfr_get(table, "count");
        if (cnt_val == nullptr)
            gltfr_fail("EXT_structural_metadata propertyTable has no count");
        const std::uint64_t count_u = gltfr_uint(*cnt_val, "propertyTable.count");
        if (count_u > kGltfrMaxCount)
            gltfr_fail("EXT_structural_metadata propertyTable count is too large");
        const std::size_t count = static_cast<std::size_t>(count_u);
        const JsonValue* cls_def_val = classes.Find(cls_val->mString);
        if (cls_def_val == nullptr)
            gltfr_fail("EXT_structural_metadata propertyTable references unknown class '" +
                       cls_val->mString + "'");
        const JsonValue& cls_def = gltfr_object(cls_def_val, "schema.classes." + cls_val->mString);
        const JsonValue* cls_props_val = gltfr_get(cls_def, "properties");
        const JsonValue* tbl_props_val = gltfr_get(table, "properties");
        if (cls_props_val == nullptr || tbl_props_val == nullptr)
            continue;
        const JsonValue& cls_props = gltfr_object(cls_props_val, "class.properties");
        const JsonValue& tbl_props = gltfr_object(tbl_props_val, "propertyTable.properties");

        std::string table_label;
        if (const JsonValue* nm = gltfr_get(table, "name"))
            if (nm->IsString() && !nm->mString.empty())
                table_label = nm->mString;
        if (table_label.empty())
            table_label = std::to_string(ti);

        for (const auto& member : tbl_props.mMembers) {
            const std::string& prop_name = member.mKey;
            std::string field_key = "gltf:metadata:";
            field_key.append(table_label).append(":").append(prop_name);
            if (!rReadOptions.WantsArray(field_key))
                continue;
            const JsonValue* pdef_val = cls_props.Find(prop_name);
            if (pdef_val == nullptr)
                continue;
            const JsonValue& pdef = gltfr_object(pdef_val, "class.properties." + prop_name);
            const JsonValue& pval =
                gltfr_object(&member.mValue, "propertyTable.properties." + prop_name);
            const JsonValue* type_val = gltfr_get(pdef, "type");
            if (type_val == nullptr || !type_val->IsString())
                gltfr_fail("EXT_structural_metadata property '" + prop_name + "' has no type");
            const std::string& ptype = type_val->mString;
            const JsonValue* arr_flag = gltfr_get(pdef, "array");
            const bool is_array = arr_flag != nullptr && arr_flag->IsBool() && arr_flag->mBool;
            std::size_t arr_len = 1;
            if (is_array) {
                const JsonValue* acnt = gltfr_get(pdef, "count");
                if (acnt == nullptr) {
                    if (rWarned.insert("ext_sm_vararr").second)
                        log::warn(
                            "gltf: EXT_structural_metadata variable-length array properties are "
                            "skipped.");
                    continue;
                }
                const std::uint64_t al = gltfr_uint(*acnt, "property.count");
                if (al == 0 || al > 1024)
                    gltfr_fail("EXT_structural_metadata fixed array count is out of range");
                arr_len = static_cast<std::size_t>(al);
            }
            const JsonValue* val_view_j = gltfr_get(pval, "values");
            if (val_view_j == nullptr)
                gltfr_fail("EXT_structural_metadata property '" + prop_name + "' has no values");
            const std::uint64_t val_view = gltfr_uint(*val_view_j, "property.values");

            if (ptype == "BOOLEAN") {
                const std::size_t total = count * arr_len;
                const std::size_t nbytes = (total + 7) / 8;
                std::uint64_t stride = 0;
                const unsigned char* src =
                    gltfr_span(rFile, rBuffers, val_view, 0, 1, nbytes, stride, false);
                std::vector<std::size_t> shape = arr_len == 1
                                                     ? std::vector<std::size_t>{count}
                                                     : std::vector<std::size_t>{count, arr_len};
                NDArray out(DType::UInt8, shape);
                auto* dst = out.As<std::uint8_t>();
                for (std::size_t i = 0; i < total; ++i)
                    dst[i] = static_cast<std::uint8_t>((src[i / 8] >> (i % 8)) & 1u);
                rMesh.AddFieldData(field_key, std::move(out));
                detail::set_bool_marker(rMesh, "field", field_key);
                continue;
            }
            if (ptype == "STRING") {
                if (is_array) {
                    if (rWarned.insert("ext_sm_strarr").second)
                        log::warn(
                            "gltf: EXT_structural_metadata string-array properties are skipped.");
                    continue;
                }
                const JsonValue* off_view_j = gltfr_get(pval, "stringOffsets");
                if (off_view_j == nullptr)
                    gltfr_fail("EXT_structural_metadata STRING property '" + prop_name +
                               "' has no stringOffsets");
                const std::uint64_t off_view = gltfr_uint(*off_view_j, "property.stringOffsets");
                std::string off_type = "UINT32";
                if (const JsonValue* ot = gltfr_get(pval, "stringOffsetType"))
                    if (ot->IsString())
                        off_type = ot->mString;
                GltfrSmComp off_info;
                if (!gltfr_sm_comp_info(off_type, off_info) || off_info.mSigned || off_info.mFloat)
                    gltfr_fail("EXT_structural_metadata unsupported stringOffsetType '" + off_type +
                               "'");
                std::uint64_t ostride = 0;
                const unsigned char* osrc = gltfr_span(rFile, rBuffers, off_view, 0, off_info.mSize,
                                                       count + 1, ostride, false);
                std::vector<std::uint64_t> offsets(count + 1);
                for (std::size_t i = 0; i <= count; ++i) {
                    const char* p = reinterpret_cast<const char*>(osrc + i * off_info.mSize);
                    std::uint64_t v = 0;
                    if (off_info.mSize == 1)
                        v = static_cast<unsigned char>(*p);
                    else if (off_info.mSize == 2)
                        v = detail::load_le<std::uint16_t>(p);
                    else if (off_info.mSize == 4)
                        v = detail::load_le<std::uint32_t>(p);
                    else
                        v = detail::load_le<std::uint64_t>(p);
                    if (i > 0 && v < offsets[i - 1])
                        gltfr_fail("EXT_structural_metadata stringOffsets are not monotonic");
                    offsets[i] = v;
                }
                const std::uint64_t total_bytes = offsets.back();
                std::uint64_t vstride = 0;
                const unsigned char* vsrc =
                    gltfr_span(rFile, rBuffers, val_view, 0, 1, total_bytes, vstride, false);
                std::vector<std::string> strings;
                strings.reserve(count);
                for (std::size_t i = 0; i < count; ++i)
                    strings.emplace_back(reinterpret_cast<const char*>(vsrc + offsets[i]),
                                         static_cast<std::size_t>(offsets[i + 1] - offsets[i]));
                detail::set_field_strings(rMesh, field_key, strings);
                continue;
            }

            std::size_t ncomp = 0;
            std::string comp_type;
            if (ptype == "ENUM") {
                ncomp = 1;
                comp_type = "UINT16";
                const JsonValue* et = gltfr_get(pdef, "enumType");
                if (et != nullptr && et->IsString() && enums_val != nullptr &&
                    enums_val->IsObject()) {
                    if (const JsonValue* edef = enums_val->Find(et->mString))
                        if (const JsonValue* vt = gltfr_get(*edef, "valueType"))
                            if (vt->IsString())
                                comp_type = vt->mString;
                }
            } else {
                ncomp = gltfr_sm_type_components(ptype);
                if (ncomp == 0)
                    gltfr_fail("EXT_structural_metadata unsupported property type '" + ptype + "'");
                const JsonValue* ct = gltfr_get(pdef, "componentType");
                if (ct == nullptr || !ct->IsString())
                    gltfr_fail("EXT_structural_metadata property '" + prop_name +
                               "' has no componentType");
                comp_type = ct->mString;
            }
            GltfrSmComp info;
            if (!gltfr_sm_comp_info(comp_type, info))
                gltfr_fail("EXT_structural_metadata unsupported componentType '" + comp_type + "'");
            const std::size_t total_comp = ncomp * arr_len;
            const std::size_t elem_bytes = total_comp * info.mSize;
            std::uint64_t stride = 0;
            const unsigned char* src =
                gltfr_span(rFile, rBuffers, val_view, 0, elem_bytes, count, stride, false);
            std::vector<std::size_t> shape = total_comp == 1
                                                 ? std::vector<std::size_t>{count}
                                                 : std::vector<std::size_t>{count, total_comp};
            const JsonValue* norm_j = gltfr_get(pdef, "normalized");
            const bool normalized =
                norm_j != nullptr && norm_j->IsBool() && norm_j->mBool && !info.mFloat;
            bool has_scale = false;
            bool has_offset = false;
            const std::vector<double> scale =
                gltfr_sm_read_transform(&pval, pdef, "scale", total_comp, 1.0, has_scale);
            const std::vector<double> offset =
                gltfr_sm_read_transform(&pval, pdef, "offset", total_comp, 0.0, has_offset);
            if (!normalized && !has_scale && !has_offset) {
                NDArray out(info.mDtype, shape);
                if (count * elem_bytes > 0)
                    std::memcpy(out.Data(), src, count * elem_bytes);
                if constexpr (std::endian::native == std::endian::big) {
                    auto* bytes = static_cast<char*>(static_cast<void*>(out.Data()));
                    for (std::size_t i = 0; i < count * total_comp; ++i)
                        detail::bswap_inplace(bytes + i * info.mSize, static_cast<int>(info.mSize));
                }
                rMesh.AddFieldData(field_key, std::move(out));
            } else {
                NDArray out(DType::Float64, shape);
                auto* dst = out.As<double>();
                for (std::size_t i = 0; i < count; ++i)
                    for (std::size_t c = 0; c < total_comp; ++c) {
                        const double v = gltfr_sm_read_scalar(
                            src + (i * total_comp + c) * info.mSize, info, normalized);
                        dst[i * total_comp + c] = v * scale[c] + offset[c];
                    }
                rMesh.AddFieldData(field_key, std::move(out));
            }
        }
    }
}

}  // namespace

Mesh read_gltf(const std::string& rPath, const GltfReadOptions& rOptions,
               const ReadOptions& rReadOptions) {
    const GltfrFile file = gltfr_load(rPath);
    for (const JsonValue& ext : gltfr_list(file.mRoot, "extensionsRequired")) {
        if (!ext.IsString())
            continue;
#ifndef MESHIOPLUSPLUS_HAS_DRACO
        if (ext.mString == "KHR_draco_mesh_compression")
            gltfr_fail(
                "KHR_draco_mesh_compression needs a build with Draco (MESHIOPLUSPLUS_WITH_DRACO)");
#endif
#ifndef MESHIOPLUSPLUS_HAS_MESHOPT
        if (ext.mString == "EXT_meshopt_compression" || ext.mString == "KHR_meshopt_compression")
            gltfr_fail(ext.mString +
                       " needs a build with meshoptimizer "
                       "(MESHIOPLUSPLUS_WITH_MESHOPT)");
#endif
    }
    const GltfrBuffers buffers = gltfr_buffers(file);

    GltfrState state;
    state.mWantData = rReadOptions.WantsAnyData();
    state.mpRead = &rReadOptions;

    // The scene's roots.
    const auto& nodes = gltfr_list(file.mRoot, "nodes");
    std::vector<std::size_t> roots;
    const auto& scenes = gltfr_list(file.mRoot, "scenes");
    if (!scenes.empty()) {
        const std::uint64_t si = gltfr_uint_or(file.mRoot, "scene", 0, "document");
        if (si >= scenes.size())
            gltfr_fail("the default scene index is out of range");
        for (const JsonValue& n : gltfr_list(gltfr_object(&scenes[si], "scene"), "nodes"))
            roots.push_back(static_cast<std::size_t>(gltfr_uint(n, "scene.nodes")));
    } else {
        std::vector<char> is_child(nodes.size(), 0);
        for (const JsonValue& n : nodes)
            for (const JsonValue& c : gltfr_list(n, "children")) {
                const std::uint64_t ci = gltfr_uint(c, "node.children");
                if (ci < nodes.size())
                    is_child[static_cast<std::size_t>(ci)] = 1;
            }
        for (std::size_t i = 0; i < nodes.size(); ++i)
            if (!is_child[i])
                roots.push_back(i);
    }

    std::vector<char> visited(nodes.size(), 0);
    for (std::size_t root : roots) {
        if (root >= nodes.size())
            gltfr_fail("a scene names a node that does not exist");
        std::array<double, 3> offset{0, 0, 0};
        const JsonValue& root_node = gltfr_object(&nodes[root], "node");
        if (roots.size() == 1 && gltfr_writer_root(root_node, offset)) {
            visited[root] = 1;
            GltfrMat4 shift = gltfr_identity();
            for (const JsonValue& c : gltfr_list(root_node, "children"))
                gltfr_walk(file, buffers, static_cast<std::size_t>(gltfr_uint(c, "node.children")),
                           shift, offset, visited, state);
        } else {
            gltfr_walk(file, buffers, root, gltfr_identity(), offset, visited, state);
        }
    }

    // The morph weights animation: the first sampler driving a morphed node's
    // weights; every other channel (node transforms, skins) is skipped.
    std::vector<double> anim_times, anim_weights;
    bool other_channels = false;
    for (const JsonValue& anim : gltfr_list(file.mRoot, "animations")) {
        const JsonValue& a = gltfr_object(&anim, "animation");
        for (const JsonValue& ch : gltfr_list(a, "channels")) {
            const JsonValue& channel = gltfr_object(&ch, "animation.channel");
            const JsonValue& target = gltfr_object(gltfr_get(channel, "target"), "channel.target");
            const JsonValue* path = gltfr_get(target, "path");
            const JsonValue* node = gltfr_get(target, "node");
            const bool weights = path != nullptr && path->IsString() &&
                                 path->mString == "weights" && node != nullptr &&
                                 state.mMorphNodes.count(static_cast<std::size_t>(
                                     gltfr_uint(*node, "channel.target.node"))) > 0;
            if (!weights || !state.mWantData) {
                other_channels = true;
                continue;
            }
            if (!anim_times.empty())
                continue;
            const JsonValue* sv = gltfr_get(channel, "sampler");
            if (sv == nullptr)
                gltfr_fail("an animation channel has no sampler");
            const auto& samplers = gltfr_list(a, "samplers");
            const std::uint64_t si = gltfr_uint(*sv, "channel.sampler");
            if (si >= samplers.size())
                gltfr_fail("an animation sampler index is out of range");
            const JsonValue& sampler = gltfr_object(&samplers[si], "animation.sampler");
            const JsonValue* in = gltfr_get(sampler, "input");
            const JsonValue* out = gltfr_get(sampler, "output");
            if (in == nullptr || out == nullptr)
                gltfr_fail("an animation sampler has no input or output");
            const JsonValue* interp = gltfr_get(sampler, "interpolation");
            const std::string how =
                interp != nullptr && interp->IsString() ? interp->mString : std::string("LINEAR");
            const GltfrAccessor ti =
                gltfr_read_accessor(file, buffers, gltfr_uint(*in, "sampler.input"));
            const GltfrAccessor to =
                gltfr_read_accessor(file, buffers, gltfr_uint(*out, "sampler.output"));
            const std::size_t nk = state.mMorphWeights.size();
            const std::size_t per = how == "CUBICSPLINE" ? 3 : 1;
            if (ti.mNumComp != 1 || to.mNumComp != 1 || to.mCount != ti.mCount * nk * per)
                gltfr_fail("a weights animation does not hold one weight per target and key time");
            if (how != "LINEAR")
                log::warn("gltf: a {} weights animation is read as its key values.", how);
            anim_times = ti.mValues;
            for (std::size_t i = 0; i < ti.mCount; ++i)
                for (std::size_t k = 0; k < nk; ++k)
                    anim_weights.push_back(to.mValues[(i * per + (per == 3 ? 1 : 0)) * nk + k]);
        }
    }
    std::vector<std::string> skipped;
    if (other_channels)
        skipped.emplace_back("animations");
    if (!gltfr_list(file.mRoot, "skins").empty())
        skipped.emplace_back("skins");
    if (gltfr_list(file.mRoot, "images").size() > 1)
        skipped.emplace_back("images beyond the first");
    if (!skipped.empty()) {
        std::string joined;
        for (std::size_t i = 0; i < skipped.size(); ++i)
            joined += (i ? ", " : "") + skipped[i];
        log::warn("gltf: {} are skipped.", joined);
    }

    // Evaluate morph animation weights for the requested time_step (if any).
    std::size_t active_step = 0;
    if (!anim_times.empty()) {
        active_step = rReadOptions.ResolveTimeStep(anim_times.size());
        const std::size_t nk = state.mMorphWeights.size();
        const std::size_t nverts = state.mPoints.size() / 3;
        for (std::size_t k = 0; k < nk; ++k) {
            const double w = anim_weights[active_step * nk + k];
            if (w == 0.0)
                continue;
            const auto it = state.mFields.find("gltf:morph:" + std::to_string(k));
            if (it == state.mFields.end() || it->second.mDropped || it->second.mNumComp != 3)
                continue;
            for (std::size_t i = 0; i < nverts * 3; ++i) {
                const double d = it->second.mData[i];
                if (std::isfinite(d))
                    state.mPoints[i] = (state.mPoints[i] + w * d) + 0.0;
            }
        }
    }

    // Welding.
    std::size_t n = state.mPoints.size() / 3;
    if (rOptions.mWeld && n > 0) {
        // Equal positions compare `==` (the Python reader's `points + 0.0`
        // and `np.unique`): -0.0 and +0.0 are one vertex. The hash map this
        // replaces hashed the bits, so the two zeros only met by chance.
        const detail::ExactWeld weld =
            detail::exact_weld(state.mPoints.data(), n, 3, detail::ExactWeldMode::Values);
        const std::vector<std::int64_t>& remap = weld.mIdOfRow;
        const std::vector<std::size_t>& first = weld.mFirstRow;
        std::vector<double> points;
        points.reserve(first.size() * 3);
        for (std::size_t i : first)
            points.insert(points.end(), state.mPoints.begin() + static_cast<std::ptrdiff_t>(i * 3),
                          state.mPoints.begin() + static_cast<std::ptrdiff_t>(i * 3 + 3));
        for (auto& [name, f] : state.mFields) {
            std::vector<double> data;
            data.reserve(first.size() * f.mNumComp);
            for (std::size_t i : first)
                data.insert(data.end(), f.mData.begin() + static_cast<std::ptrdiff_t>(i * f.mNumComp),
                            f.mData.begin() + static_cast<std::ptrdiff_t>((i + 1) * f.mNumComp));
            f.mData = std::move(data);
        }
        for (auto& cells : state.mCells)
            for (std::int64_t& v : cells)
                v = remap[static_cast<std::size_t>(v)];
        state.mPoints = std::move(points);
        n = first.size();
    }

    Mesh mesh;
    NDArray pts(DType::Float64, {n, static_cast<std::size_t>(3)});
    std::copy(state.mPoints.begin(), state.mPoints.end(), pts.As<double>());
    mesh.AssignPoints(std::move(pts));

    static const char* const kTypes[3] = {"triangle", "line", "vertex"};
    static const std::size_t kWidth[3] = {3, 2, 1};
    std::int64_t offsets[3] = {0, 0, 0};
    std::int64_t total = 0;
    for (int k = 0; k < 3; ++k) {
        const std::size_t cells = state.mCells[k].size() / kWidth[k];
        offsets[k] = total;
        if (cells == 0)
            continue;
        total += static_cast<std::int64_t>(cells);
        NDArray conn(DType::Int64, {cells, kWidth[k]});
        std::copy(state.mCells[k].begin(), state.mCells[k].end(), conn.As<std::int64_t>());
        mesh.AddCellBlock(kTypes[k], std::move(conn));
    }

    for (auto& [name, f] : state.mFields) {
        if (f.mDropped)
            continue;
        NDArray arr = f.mNumComp == 1 ? NDArray(DType::Float64, {n})
                                      : NDArray(DType::Float64, {n, f.mNumComp});
        std::copy(f.mData.begin(), f.mData.end(), arr.As<double>());
        mesh.AddPointData(name, std::move(arr));
    }

    for (auto& [name, entry] : state.mRegions) {
        std::vector<std::int64_t> ids;
        for (int k = 0; k < 3; ++k)
            for (std::int64_t c : entry[static_cast<std::size_t>(k)])
                ids.push_back(offsets[k] + c);
        NDArray arr(DType::Int64, {ids.size()});
        std::copy(ids.begin(), ids.end(), arr.As<std::int64_t>());
        mesh.AddRegion(Region(name, RegionKind::Cell, std::move(arr)));
    }
    if (state.mWantData) {
        gltfr_add_texture(file, buffers, mesh);
        for (const auto& [k, v] : state.mFeatureMeta) {
            if (!rReadOptions.WantsArray(k))
                continue;
            NDArray arr(DType::Int64, {1});
            arr.As<std::int64_t>()[0] = v;
            mesh.AddFieldData(k, std::move(arr));
        }
        gltfr_add_structural_metadata(file, buffers, rReadOptions, state.mWarned, mesh);
    }
    if (state.mWantData && !state.mMorphNodes.empty()) {
        const std::size_t nk = state.mMorphWeights.size();
        NDArray weights(DType::Float64, {nk});
        std::copy(state.mMorphWeights.begin(), state.mMorphWeights.end(), weights.As<double>());
        mesh.AddFieldData("gltf:morph:weights", std::move(weights));
        if (!anim_times.empty()) {
            NDArray times(DType::Float64, {anim_times.size()});
            std::copy(anim_times.begin(), anim_times.end(), times.As<double>());
            mesh.AddFieldData("gltf:morph:times", std::move(times));
            NDArray table(DType::Float64, {anim_times.size(), nk});
            std::copy(anim_weights.begin(), anim_weights.end(), table.As<double>());
            mesh.AddFieldData("gltf:morph:animation", std::move(table));
            if (rReadOptions.WantsArray("meshio:time")) {
                NDArray t(DType::Float64, {1});
                t.As<double>()[0] = anim_times[active_step];
                mesh.AddFieldData("meshio:time", std::move(t));
            }
        }
    }
    return mesh;
}

MeshMetadata read_gltf_metadata(const std::string& rPath, const ReadOptions& rOptions) {
    ReadOptions full = rOptions;
    full.mMetadataOnly = false;
    const Mesh mesh = read_gltf(rPath, GltfReadOptions{}, full);
    MeshMetadata meta = metadata_from_mesh(mesh);
    meta.mFormat = "gltf";
    meta.mFellBackToFullRead = true;
    if (mesh.HasFieldData("gltf:morph:times")) {
        const NDArray& times = mesh.FieldData("gltf:morph:times");
        const auto* p = times.As<double>();
        meta.mTimeValues.assign(p, p + times.Size());
    }
    return meta;
}

}  // namespace meshioplusplus
