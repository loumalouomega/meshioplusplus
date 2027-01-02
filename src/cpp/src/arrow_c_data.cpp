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

// System includes
#include <cerrno>
#include <charconv>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

// Project includes
#include "detail/dtype_table.hpp"
#include "meshioplusplus/arrow_c_data.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/ndarray.hpp"

namespace meshioplusplus {

namespace {

[[noreturn]] void arrow_fail(const std::string& rWhat) {
    throw std::invalid_argument("meshio++: Arrow: " + rWhat);
}

const char* arrow_format(DType Dt) {
    static constexpr detail::DTypeUtils::Table<const char*> kFormats = {"f", "g", "c", "s", "i",
                                                                        "l", "C", "S", "I", "L"};
    return detail::DTypeUtils::Pick(Dt, kFormats);
}

// A structure of length 0 may have null buffers, but consumers disagree about
// it: point them here instead. Also the offsets of a list without rows.
const std::int64_t kArrowZeros[2] = {0, 0};

const void* arrow_buffer(const void* pData) {
    return pData != nullptr ? pData : static_cast<const void*>(kArrowZeros);
}

// ------------------------------------------------------------------ export

struct ArrowSchemaHolder {
    std::string mFormat, mName, mMetadata;
    std::vector<ArrowSchema> mChildren;
    std::vector<ArrowSchema*> mChildPointers;
};

struct ArrowArrayHolder {
    ArrowOwner mOwner;
    std::vector<const void*> mBuffers;
    std::vector<ArrowArray> mChildren;
    std::vector<ArrowArray*> mChildPointers;
};

// Both structures release alike. A consumer may have moved a child out, which
// leaves that child's `release` null.
template <class TStruct, class THolder>
void arrow_release(TStruct* pStruct) {
    if (pStruct == nullptr || pStruct->release == nullptr)
        return;
    const std::unique_ptr<THolder> p_holder(static_cast<THolder*>(pStruct->private_data));
    for (TStruct& r_child : p_holder->mChildren)
        if (r_child.release != nullptr)
            r_child.release(&r_child);
    pStruct->release = nullptr;
    pStruct->private_data = nullptr;
}

template <class THolder>
void arrow_children(THolder& rHolder, std::size_t Num) {
    rHolder.mChildren.resize(Num);  // value-initialized: released
    rHolder.mChildPointers.reserve(Num);
    for (auto& r_child : rHolder.mChildren)
        rHolder.mChildPointers.push_back(&r_child);
}

void arrow_set_schema(ArrowSchema& rOut, std::unique_ptr<ArrowSchemaHolder> pHolder) {
    const std::size_t num_children = pHolder->mChildren.size();
    rOut = ArrowSchema{};
    rOut.format = pHolder->mFormat.c_str();
    rOut.name = pHolder->mName.c_str();
    rOut.metadata = pHolder->mMetadata.empty() ? nullptr : pHolder->mMetadata.data();
    // There are never nulls, but a schema that rules them out does not match the
    // one other libraries give the same data.
    rOut.flags = ARROW_FLAG_NULLABLE;
    rOut.n_children = static_cast<std::int64_t>(num_children);
    rOut.children = num_children == 0 ? nullptr : pHolder->mChildPointers.data();
    rOut.private_data = pHolder.release();
    rOut.release = &arrow_release<ArrowSchema, ArrowSchemaHolder>;
}

/// A schema and an array under construction: released unless handed over.
class ArrowPair {
public:
    ArrowPair() = default;
    ArrowPair(const ArrowPair&) = delete;
    ArrowPair& operator=(const ArrowPair&) = delete;
    ~ArrowPair() {
        if (mSchema.release != nullptr)
            mSchema.release(&mSchema);
        if (mArray.release != nullptr)
            mArray.release(&mArray);
    }

    void Set(std::string Format, std::string Name, std::size_t Length,
             std::vector<const void*> Buffers, ArrowOwner pOwner, std::size_t NumChildren = 0,
             std::string Metadata = {}) {
        auto p_schema = std::make_unique<ArrowSchemaHolder>();
        auto p_array = std::make_unique<ArrowArrayHolder>();
        p_schema->mFormat = std::move(Format);
        p_schema->mName = std::move(Name);
        p_schema->mMetadata = std::move(Metadata);
        p_array->mOwner = std::move(pOwner);
        p_array->mBuffers = std::move(Buffers);
        arrow_children(*p_schema, NumChildren);
        arrow_children(*p_array, NumChildren);
        arrow_set_schema(mSchema, std::move(p_schema));

        mArray.length = static_cast<std::int64_t>(Length);
        mArray.n_buffers = static_cast<std::int64_t>(p_array->mBuffers.size());
        mArray.buffers = p_array->mBuffers.data();
        mArray.n_children = static_cast<std::int64_t>(NumChildren);
        mArray.children = NumChildren == 0 ? nullptr : p_array->mChildPointers.data();
        mArray.private_data = p_array.release();
        mArray.release = &arrow_release<ArrowArray, ArrowArrayHolder>;
    }

    void SetChild(std::size_t Index, ArrowPair& rChild) {
        rChild.MoveTo(mSchema.children[Index], mArray.children[Index]);
    }

    void MoveTo(ArrowSchema* pSchema, ArrowArray* pArray) {
        *pSchema = mSchema;
        *pArray = mArray;
        mSchema.release = nullptr;
        mArray.release = nullptr;
    }

private:
    ArrowSchema mSchema{};
    ArrowArray mArray{};
};

// Axes `Axis..` of an array: the primitive values for the last one, a
// fixed-size list of the axes after it before that.
void arrow_axes(ArrowPair& rOut, std::string Name, DType Dt, const std::vector<std::size_t>& rShape,
                std::size_t Axis, std::size_t Length, const void* pData, const ArrowOwner& rOwner) {
    if (Axis + 1 >= rShape.size()) {
        rOut.Set(arrow_format(Dt), std::move(Name), Length, {nullptr, arrow_buffer(pData)}, rOwner);
        return;
    }
    const std::size_t width = rShape[Axis + 1];
    if (width > static_cast<std::size_t>(std::numeric_limits<std::int32_t>::max()))
        arrow_fail("a row of " + std::to_string(width) + " values is too long for a list");
    ArrowPair child;
    arrow_axes(child, "item", Dt, rShape, Axis + 1, Length * width, pData, rOwner);
    rOut.Set("+w:" + std::to_string(width), std::move(Name), Length, {nullptr}, rOwner, 1);
    rOut.SetChild(0, child);
}

void arrow_ndarray(ArrowPair& rOut, std::string Name, const NDArray& rArray,
                   const ArrowOwner& rOwner) {
    const std::size_t length = rArray.Ndim() == 0 ? rArray.Size() : rArray.Shape()[0];
    arrow_axes(rOut, std::move(Name), rArray.Dtype(), rArray.Shape(), 0, length, rArray.Data(),
               rOwner);
}

void arrow_node_ids(ArrowPair& rOut, const std::vector<std::int64_t>& rIds,
                    const ArrowOwner& rOwner) {
    rOut.Set("l", "item", rIds.size(), {nullptr, arrow_buffer(rIds.data())}, rOwner);
}

// A large list over `rChild`, whose rows start at `rOffsets` (n + 1 of them, or
// none for a list without rows).
void arrow_large_list(ArrowPair& rOut, std::string Name, const std::vector<std::int64_t>& rOffsets,
                      ArrowPair& rChild, const ArrowOwner& rOwner) {
    rOut.Set("+L", std::move(Name), rOffsets.empty() ? 0 : rOffsets.size() - 1,
             {nullptr, arrow_buffer(rOffsets.data())}, rOwner, 1);
    rOut.SetChild(0, rChild);
}

void arrow_put_int32(std::string& rOut, std::size_t Value) {
    if (Value > static_cast<std::size_t>(std::numeric_limits<std::int32_t>::max()))
        arrow_fail("the metadata are too long");
    const auto v = static_cast<std::int32_t>(Value);
    char bytes[sizeof(v)];
    std::memcpy(bytes, &v, sizeof(v));
    rOut.append(bytes, sizeof(v));
}

std::string arrow_metadata(const ArrowMetadata& rMetadata) {
    std::string out;
    if (rMetadata.empty())
        return out;
    arrow_put_int32(out, rMetadata.size());
    for (const auto& [r_key, r_value] : rMetadata) {
        arrow_put_int32(out, r_key.size());
        out += r_key;
        arrow_put_int32(out, r_value.size());
        out += r_value;
    }
    return out;
}

// ------------------------------------------------------------------ stream

std::string arrow_metadata_bytes(const char* pMetadata) {
    if (pMetadata == nullptr)
        return {};
    std::size_t size = 0;
    const auto next = [&]() {
        std::int32_t v = 0;
        std::memcpy(&v, pMetadata + size, sizeof(v));
        size += sizeof(v);
        return v;
    };
    const std::int32_t pairs = next();
    for (std::int32_t i = 0; i < pairs; ++i)
        for (int part = 0; part < 2; ++part) {
            const std::int32_t length = next();
            size += static_cast<std::size_t>(length);
        }
    return {pMetadata, size};
}

// A copy of a schema: a stream gives a new one at every call of `get_schema`.
void arrow_copy_schema(const ArrowSchema& rFrom, ArrowSchema& rTo) {
    if (rFrom.dictionary != nullptr)
        arrow_fail("a stream of dictionary-encoded columns is not supported");
    auto p_holder = std::make_unique<ArrowSchemaHolder>();
    p_holder->mFormat = rFrom.format;
    p_holder->mName = rFrom.name != nullptr ? rFrom.name : "";
    p_holder->mMetadata = arrow_metadata_bytes(rFrom.metadata);
    arrow_children(*p_holder, static_cast<std::size_t>(rFrom.n_children));
    auto* p_raw = p_holder.get();
    arrow_set_schema(rTo, std::move(p_holder));  // from here on `rTo` can be released
    rTo.flags = rFrom.flags;
    try {
        for (std::size_t i = 0; i < p_raw->mChildren.size(); ++i)
            arrow_copy_schema(*rFrom.children[i], p_raw->mChildren[i]);
    } catch (...) {
        rTo.release(&rTo);
        throw;
    }
}

struct ArrowStreamHolder {
    ArrowSchema mSchema{};
    ArrowArray mArray{};
    ArrowStreamHolder() = default;
    ArrowStreamHolder(const ArrowStreamHolder&) = delete;
    ArrowStreamHolder& operator=(const ArrowStreamHolder&) = delete;
    ~ArrowStreamHolder() {
        if (mSchema.release != nullptr)
            mSchema.release(&mSchema);
        if (mArray.release != nullptr)
            mArray.release(&mArray);
    }
};

int arrow_stream_schema(ArrowArrayStream* pStream, ArrowSchema* pOut) {
    try {
        arrow_copy_schema(static_cast<ArrowStreamHolder*>(pStream->private_data)->mSchema, *pOut);
        return 0;
    } catch (...) {
        return ENOMEM;  // export_arrow_stream refused everything else
    }
}

int arrow_stream_next(ArrowArrayStream* pStream, ArrowArray* pOut) {
    // The array the first time, then a released one: the end of the stream.
    ArrowArray& r_array = static_cast<ArrowStreamHolder*>(pStream->private_data)->mArray;
    *pOut = r_array;
    r_array = ArrowArray{};
    return 0;
}

const char* arrow_stream_error(ArrowArrayStream*) {
    return nullptr;
}

void arrow_stream_release(ArrowArrayStream* pStream) {
    delete static_cast<ArrowStreamHolder*>(pStream->private_data);
    pStream->release = nullptr;
    pStream->private_data = nullptr;
}

// ------------------------------------------------------------------ import

std::size_t arrow_size(std::int64_t Value, const char* pWhat) {
    if (Value < 0)
        arrow_fail(std::string("negative ") + pWhat);
    return static_cast<std::size_t>(Value);
}

std::size_t arrow_product(std::size_t A, std::size_t B) {
    if (B != 0 && A > static_cast<std::size_t>(std::numeric_limits<std::int64_t>::max()) / B)
        arrow_fail("the array is too long");
    return A * B;
}

bool arrow_bit(const void* pBits, std::size_t Index) {
    return ((static_cast<const unsigned char*>(pBits)[Index / 8] >> (Index % 8)) & 1U) != 0;
}

// Rows `[First, First + Length)` of @p rArray, `First` counting its own offset,
// must be there and hold no nulls.
void arrow_check_rows(const ArrowArray& rArray, std::size_t First, std::size_t Length,
                      const std::string& rName) {
    const std::size_t offset = arrow_size(rArray.offset, "offset");
    const std::size_t length = arrow_size(rArray.length, "length");
    if (First < offset || First - offset > length || length - (First - offset) < Length)
        arrow_fail("'" + rName + "' has " + std::to_string(length) +
                   " rows, fewer than its parent");
    if (rArray.null_count == 0 || rArray.n_buffers < 1 || rArray.buffers[0] == nullptr)
        return;
    for (std::size_t i = First; i < First + Length; ++i)
        if (!arrow_bit(rArray.buffers[0], i))
            arrow_fail("'" + rName + "' has nulls, which a mesh array cannot hold");
}

NDArray arrow_import(const ArrowSchema& rSchema, const ArrowArray& rArray, std::size_t First,
                     std::size_t Length, const std::string& rName) {
    arrow_check_rows(rArray, First, Length, rName);
    if (rSchema.dictionary != nullptr)
        arrow_fail("'" + rName + "' is dictionary-encoded, which is not supported");
    const std::string_view format = rSchema.format != nullptr ? rSchema.format : "";

    if (format.substr(0, 3) == "+w:") {
        std::size_t width = 0;
        const char* p_end = format.data() + format.size();
        const auto parsed = std::from_chars(format.data() + 3, p_end, width);
        if (parsed.ec != std::errc() || parsed.ptr != p_end)
            arrow_fail("'" + rName + "' has the format '" + std::string(format) + "'");
        if (rSchema.n_children != 1 || rArray.n_children != 1)
            arrow_fail("'" + rName + "' is a list without its one child");
        const ArrowArray& r_child = *rArray.children[0];
        const std::size_t first =
            arrow_product(First, width) + arrow_size(r_child.offset, "offset");
        NDArray values =
            arrow_import(*rSchema.children[0], r_child, first, arrow_product(Length, width), rName);
        std::vector<std::size_t> shape = values.Shape();
        shape[0] = width;
        shape.insert(shape.begin(), Length);
        values.Reshape(std::move(shape));
        return values;
    }

    if (rArray.n_buffers != 2)
        arrow_fail("'" + rName + "' has the Arrow format '" + std::string(format) +
                   "', not numbers or fixed-size lists of them");
    const void* p_values = rArray.buffers[1];
    if (p_values == nullptr && Length != 0)
        arrow_fail("'" + rName + "' has no values");
    if (format == "b") {
        NDArray out = NDArray::Uninit(DType::UInt8, {Length});
        for (std::size_t i = 0; i < Length; ++i)
            out.As<std::uint8_t>()[i] = arrow_bit(p_values, First + i) ? 1 : 0;
        return out;
    }
    for (std::size_t i = 0; i < detail::DTypeUtils::kNumDTypes; ++i) {
        const auto dtype = static_cast<DType>(i);
        if (format != arrow_format(dtype))
            continue;
        NDArray out = NDArray::Uninit(dtype, {Length});
        if (Length != 0)
            std::memcpy(out.Data(),
                        static_cast<const std::byte*>(p_values) + First * dtype_size(dtype),
                        out.Nbytes());
        return out;
    }
    arrow_fail("'" + rName + "' has the Arrow format '" + std::string(format) +
               "', not numbers or fixed-size lists of them");
}

void arrow_check_import(const ArrowSchema* pSchema, const ArrowArray* pArray) {
    if (pSchema == nullptr || pArray == nullptr)
        arrow_fail("the schema or the array is null");
    if (pSchema->release == nullptr || pArray->release == nullptr)
        arrow_fail("the schema or the array has already been released");
}

}  // namespace

void export_ndarray_to_arrow(const NDArray& rArray, const ArrowOwner& rOwner, ArrowSchema* pSchema,
                             ArrowArray* pArray) {
    ArrowPair out;
    arrow_ndarray(out, "", rArray, rOwner);
    out.MoveTo(pSchema, pArray);
}

void export_cells_to_arrow(const Mesh& rMesh, std::size_t Block, const ArrowOwner& rOwner,
                           ArrowSchema* pSchema, ArrowArray* pArray) {
    if (Block >= rMesh.NumCellBlocks())
        throw std::out_of_range("meshio++: Arrow: no cell block " + std::to_string(Block));
    const auto cells = rMesh.Cells(Block);
    std::string name(cells.Type());
    ArrowPair out;
    if (!cells.IsRagged() && cells.Conn().Ndim() >= 2) {
        arrow_ndarray(out, std::move(name), cells.Conn(), rOwner);
    } else {
        ArrowPair nodes;
        arrow_node_ids(nodes, cells.Flat(), rOwner);
        if (cells.IsPolyhedron()) {
            ArrowPair faces;
            arrow_large_list(faces, "item", cells.RowOffsets(), nodes, rOwner);
            arrow_large_list(out, std::move(name), cells.FaceOffsets(), faces, rOwner);
        } else {
            arrow_large_list(out, std::move(name), cells.RowOffsets(), nodes, rOwner);
        }
    }
    out.MoveTo(pSchema, pArray);
}

void export_columns_to_arrow(std::vector<ArrowColumn> Columns, const ArrowMetadata& rMetadata,
                             ArrowOwner pOwner, ArrowSchema* pSchema, ArrowArray* pArray) {
    // The columns that own their buffers live as long as the export does.
    struct Kept {
        std::vector<ArrowColumn> mColumns;
        ArrowOwner mOwner;
    };
    const auto p_kept = std::make_shared<const Kept>(Kept{std::move(Columns), std::move(pOwner)});
    const std::vector<ArrowColumn>& r_columns = p_kept->mColumns;
    const auto rows = [](const ArrowColumn& rColumn) {
        const NDArray& r_array = rColumn.mOffsets.Size() != 0 ? rColumn.mOffsets : rColumn.mValues;
        const std::size_t n = r_array.Ndim() == 0 ? r_array.Size() : r_array.Shape()[0];
        return rColumn.mOffsets.Size() != 0 ? n - 1 : n;
    };
    const std::size_t length = r_columns.empty() ? 0 : rows(r_columns.front());

    ArrowPair out;
    out.Set("+s", "", length, {nullptr}, p_kept, r_columns.size(), arrow_metadata(rMetadata));
    for (std::size_t i = 0; i < r_columns.size(); ++i) {
        const ArrowColumn& r_column = r_columns[i];
        if (rows(r_column) != length)
            arrow_fail("column '" + r_column.mName + "' has " + std::to_string(rows(r_column)) +
                       " rows, not the " + std::to_string(length) + " of '" +
                       r_columns.front().mName + "'");
        ArrowPair child;
        if (r_column.mOffsets.Size() == 0) {
            arrow_ndarray(child, r_column.mName, r_column.mValues, p_kept);
        } else {
            const DType offsets = r_column.mOffsets.Dtype();
            if (offsets != DType::Int32 && offsets != DType::Int64)
                arrow_fail("the offsets of '" + r_column.mName + "' are neither Int32 nor Int64");
            child.Set(offsets == DType::Int32 ? "u" : "U", r_column.mName, length,
                      {nullptr, r_column.mOffsets.Data(), arrow_buffer(r_column.mValues.Data())},
                      p_kept);
        }
        out.SetChild(i, child);
    }
    out.MoveTo(pSchema, pArray);
}

void export_arrow_stream(ArrowSchema* pSchema, ArrowArray* pArray, ArrowArrayStream* pStream) {
    arrow_check_import(pSchema, pArray);
    auto p_holder = std::make_unique<ArrowStreamHolder>();
    arrow_copy_schema(*pSchema, p_holder->mSchema);
    pSchema->release(pSchema);
    p_holder->mArray = *pArray;
    pArray->release = nullptr;
    pStream->get_schema = &arrow_stream_schema;
    pStream->get_next = &arrow_stream_next;
    pStream->get_last_error = &arrow_stream_error;
    pStream->release = &arrow_stream_release;
    pStream->private_data = p_holder.release();
}

NDArray import_ndarray_from_arrow(ArrowSchema* pSchema, ArrowArray* pArray) {
    arrow_check_import(pSchema, pArray);
    const std::string name =
        pSchema->name != nullptr && *pSchema->name != '\0' ? pSchema->name : "array";
    NDArray out = arrow_import(*pSchema, *pArray, arrow_size(pArray->offset, "offset"),
                               arrow_size(pArray->length, "length"), name);
    pSchema->release(pSchema);
    pArray->release(pArray);
    return out;
}

std::vector<std::pair<std::string, NDArray>> import_columns_from_arrow(ArrowSchema* pSchema,
                                                                       ArrowArray* pArray) {
    arrow_check_import(pSchema, pArray);
    if (pSchema->format == nullptr || std::string_view(pSchema->format) != "+s" ||
        pSchema->n_children != pArray->n_children)
        arrow_fail("expected a struct array (a record batch)");
    const std::size_t first = arrow_size(pArray->offset, "offset");
    const std::size_t length = arrow_size(pArray->length, "length");
    arrow_check_rows(*pArray, first, length, "the record batch");
    std::vector<std::pair<std::string, NDArray>> out;
    for (std::int64_t i = 0; i < pSchema->n_children; ++i) {
        const ArrowSchema& r_schema = *pSchema->children[i];
        const ArrowArray& r_array = *pArray->children[i];
        std::string name = r_schema.name != nullptr ? r_schema.name : "";
        // A slice of a batch leaves its children whole and moves its own offset.
        NDArray values = arrow_import(r_schema, r_array,
                                      first + arrow_size(r_array.offset, "offset"), length, name);
        out.emplace_back(std::move(name), std::move(values));
    }
    pSchema->release(pSchema);
    pArray->release(pArray);
    return out;
}

}  // namespace meshioplusplus
