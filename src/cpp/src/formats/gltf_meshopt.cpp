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

// System includes
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <mutex>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "gltf_meshopt.hpp"
#include "meshioplusplus/exceptions.hpp"

#ifdef MESHIOPLUSPLUS_HAS_MESHOPT
#include <meshoptimizer.h>

#include "../detail/json_value.hpp"
#endif

namespace meshioplusplus::detail {

#ifndef MESHIOPLUSPLUS_HAS_MESHOPT

bool has_meshopt() noexcept { return false; }

void gltf_compress_meshopt(std::string&, std::string&) {
    throw Unsupported(
        "meshio++: gltf: meshopt compression needs a build with meshoptimizer "
        "(MESHIOPLUSPLUS_WITH_MESHOPT)");
}

#else

namespace {

constexpr const char* kGmoExtension = "EXT_meshopt_compression";

// What a buffer view holds, by the accessors and primitives that use it.
enum class GmoRole : std::uint8_t { Other, Attributes, Triangles, Indices };

struct GmoView {
    GmoRole mRole = GmoRole::Other;
    std::size_t mStride = 0;
};

const std::vector<JsonValue>& gmo_items(const JsonValue& rOwner, const char* pKey) {
    static const std::vector<JsonValue> none;
    const JsonValue* v = rOwner.Find(pKey);
    return v != nullptr && v->IsArray() ? v->mItems : none;
}

std::size_t gmo_size(const JsonValue& rOwner, const char* pKey, std::size_t Fallback) {
    const JsonValue* v = rOwner.Find(pKey);
    return v != nullptr && v->mIsInteger && v->mInteger >= 0
               ? static_cast<std::size_t>(v->mInteger)
               : Fallback;
}

JsonValue* gmo_member(JsonValue& rOwner, const char* pKey) {
    for (JsonMember& r_member : rOwner.mMembers)
        if (r_member.mKey == pKey)
            return &r_member.mValue;
    return nullptr;
}

JsonValue gmo_integer(std::size_t Value) {
    return JsonValue::Integer(static_cast<std::int64_t>(Value));
}

// The size in bytes of one element of an accessor.
std::size_t gmo_element(const JsonValue& rAccessor) {
    const std::size_t type = gmo_size(rAccessor, "componentType", 0);
    const std::size_t bytes = type == 5120 || type == 5121   ? 1
                              : type == 5122 || type == 5123 ? 2
                                                             : 4;
    const JsonValue* shape = rAccessor.Find("type");
    const std::string name = shape != nullptr && shape->IsString() ? shape->mString : "";
    const std::size_t count = name == "SCALAR" ? 1
                              : name == "VEC2" ? 2
                              : name == "VEC3" ? 3
                              : name == "VEC4" ? 4
                                               : 0;
    return bytes * count;
}

// The roles of the views, from the primitives of the file. Only a view one kind
// of accessor uses, from its first byte, has one.
std::vector<GmoView> gmo_views(const JsonValue& rRoot) {
    const std::vector<JsonValue>& accessors = gmo_items(rRoot, "accessors");
    std::vector<GmoView> out(gmo_items(rRoot, "bufferViews").size());
    std::vector<std::uint8_t> shared(out.size(), 0);
    auto use = [&](const JsonValue& rIndex, GmoRole Role) {
        const auto a = static_cast<std::size_t>(rIndex.mInteger);
        if (!rIndex.mIsInteger || a >= accessors.size())
            return;
        const std::size_t v = gmo_size(accessors[a], "bufferView", out.size());
        if (v >= out.size())
            return;
        const std::size_t size = gmo_element(accessors[a]);
        if (gmo_size(accessors[a], "byteOffset", 0) != 0 ||
            (out[v].mRole != GmoRole::Other && (out[v].mRole != Role || out[v].mStride != size)))
            shared[v] = 1;
        out[v] = {Role, size};
    };
    for (const JsonValue& r_mesh : gmo_items(rRoot, "meshes"))
        for (const JsonValue& r_primitive : gmo_items(r_mesh, "primitives")) {
            if (const JsonValue* p = r_primitive.Find("indices"))
                use(*p, gmo_size(r_primitive, "mode", 4) == 4 ? GmoRole::Triangles
                                                              : GmoRole::Indices);
            if (const JsonValue* p = r_primitive.Find("attributes"))
                for (const JsonMember& r_attribute : p->mMembers)
                    use(r_attribute.mValue, GmoRole::Attributes);
            for (const JsonValue& r_target : gmo_items(r_primitive, "targets"))
                for (const JsonMember& r_attribute : r_target.mMembers)
                    use(r_attribute.mValue, GmoRole::Attributes);
        }
    for (std::size_t v = 0; v < out.size(); ++v)
        if (shared[v] != 0)
            out[v].mRole = GmoRole::Other;
    return out;
}

std::string gmo_encode_vertices(const char* pData, std::size_t Count, std::size_t Stride) {
    std::string out(meshopt_encodeVertexBufferBound(Count, Stride), '\0');
    auto* p = reinterpret_cast<unsigned char*>(out.data());
    // The extension takes version 0 of the vertex codec only, the default before 1.0.
#if MESHOPTIMIZER_VERSION >= 1000
    out.resize(meshopt_encodeVertexBufferLevel(p, out.size(), pData, Count, Stride, 2, 0));
#else
    out.resize(meshopt_encodeVertexBuffer(p, out.size(), pData, Count, Stride));
#endif
    return out;
}

std::string gmo_encode_indices(const char* pData, std::size_t Count, std::size_t Stride,
                               bool Triangles) {
    // Version 1 of the index codecs is the one the extension takes.
    static std::once_flag once;
    std::call_once(once, [] { meshopt_encodeIndexVersion(1); });
    std::vector<unsigned int> indices(Count);
    unsigned int largest = 0;
    for (std::size_t i = 0; i < Count; ++i) {
        if (Stride == 2) {
            std::uint16_t v = 0;
            std::memcpy(&v, pData + 2 * i, 2);
            indices[i] = v;
        } else {
            std::memcpy(&indices[i], pData + 4 * i, 4);
        }
        largest = indices[i] > largest ? indices[i] : largest;
    }
    const std::size_t points = static_cast<std::size_t>(largest) + 1;
    std::string out(Triangles ? meshopt_encodeIndexBufferBound(Count, points)
                              : meshopt_encodeIndexSequenceBound(Count, points),
                    '\0');
    auto* p = reinterpret_cast<unsigned char*>(out.data());
    out.resize(Triangles
                   ? meshopt_encodeIndexBuffer(p, out.size(), indices.data(), Count)
                   : meshopt_encodeIndexSequence(p, out.size(), indices.data(), Count));
    return out;
}

// Appends the bytes and returns where they start: a multiple of 8, which the
// property tables of a tile ask for.
std::size_t gmo_append(std::string& rTo, const char* pData, std::size_t Size) {
    rTo.resize((rTo.size() + 7) / 8 * 8, '\0');
    const std::size_t at = rTo.size();
    rTo.append(pData, Size);
    return at;
}

JsonValue gmo_extension(JsonValue Content) {
    JsonValue out = JsonValue::Object();
    out.Add(kGmoExtension, std::move(Content));
    return out;
}

void gmo_name_extension(JsonValue& rRoot, const char* pList) {
    JsonValue* p_list = gmo_member(rRoot, pList);
    if (p_list == nullptr) {
        rRoot.Add(pList, JsonValue::Array());
        p_list = gmo_member(rRoot, pList);
    }
    p_list->Push(JsonValue::String(kGmoExtension));
}

}  // namespace

bool has_meshopt() noexcept { return true; }

void gltf_compress_meshopt(std::string& rJson, std::string& rBin) {
    JsonValue root = parse_json(rJson, "gltf");
    JsonValue* p_views = gmo_member(root, "bufferViews");
    JsonValue* p_buffers = gmo_member(root, "buffers");
    if (p_views == nullptr || p_buffers == nullptr || p_buffers->mItems.size() != 1)
        return;
    const std::vector<GmoView> roles = gmo_views(root);
    std::string bin;
    std::size_t fallback = 0;  // the bytes the compressed views decode to
    for (std::size_t v = 0; v < roles.size(); ++v) {
        JsonValue& r_view = p_views->mItems[v];
        const std::size_t offset = gmo_size(r_view, "byteOffset", 0);
        const std::size_t length = gmo_size(r_view, "byteLength", 0);
        const std::size_t stride = gmo_size(r_view, "byteStride", roles[v].mStride);
        const char* p_data = rBin.data() + offset;
        const GmoRole role = roles[v].mRole;
        std::string packed;
        if (role == GmoRole::Attributes && stride != 0 && stride % 4 == 0 && stride <= 256 &&
            length % stride == 0) {
            packed = gmo_encode_vertices(p_data, length / stride, stride);
        } else if (role == GmoRole::Triangles || role == GmoRole::Indices) {
            if ((stride == 2 || stride == 4) && length % stride == 0 &&
                (role == GmoRole::Indices || length / stride % 3 == 0))
                packed = gmo_encode_indices(p_data, length / stride, stride,
                                            role == GmoRole::Triangles);
        }
        JsonValue* p_offset = gmo_member(r_view, "byteOffset");
        if (p_offset == nullptr) {
            r_view.Add("byteOffset", gmo_integer(0));
            p_offset = gmo_member(r_view, "byteOffset");
        }
        if (packed.empty() || packed.size() >= length) {
            *p_offset = gmo_integer(gmo_append(bin, p_data, length));
            continue;
        }
        JsonValue content = JsonValue::Object();
        content.Add("buffer", JsonValue::Integer(0));
        content.Add("byteOffset", gmo_integer(gmo_append(bin, packed.data(), packed.size())));
        content.Add("byteLength", gmo_integer(packed.size()));
        content.Add("byteStride", gmo_integer(stride));
        content.Add("count", gmo_integer(length / stride));
        content.Add("mode", JsonValue::String(role == GmoRole::Attributes  ? "ATTRIBUTES"
                                              : role == GmoRole::Triangles ? "TRIANGLES"
                                                                           : "INDICES"));
        fallback = (fallback + 7) / 8 * 8;
        *gmo_member(r_view, "buffer") = JsonValue::Integer(1);
        *p_offset = gmo_integer(fallback);
        fallback += length;
        r_view.Add("extensions", gmo_extension(std::move(content)));
    }
    if (fallback == 0)
        return;  // nothing got smaller: the file stays as it was
    if (JsonValue* p_length = gmo_member(p_buffers->mItems[0], "byteLength"))
        *p_length = gmo_integer(bin.size());
    JsonValue placeholder = JsonValue::Object(), content = JsonValue::Object();
    content.Add("fallback", JsonValue::Boolean(true));
    placeholder.Add("byteLength", gmo_integer(fallback));
    placeholder.Add("extensions", gmo_extension(std::move(content)));
    p_buffers->Push(std::move(placeholder));
    gmo_name_extension(root, "extensionsUsed");
    gmo_name_extension(root, "extensionsRequired");
    rJson = write_json(root, 0);
    rBin = std::move(bin);
}

#endif

}  // namespace meshioplusplus::detail
