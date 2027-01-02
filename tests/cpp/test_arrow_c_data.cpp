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

// The Arrow C Data Interface export and import (arrow_c_data.hpp), read back
// here through nothing but the specification's structures.

// System includes
#include <cstdint>
#include <cstring>
#include <memory>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "meshioplusplus/arrow_c_data.hpp"
#include "meshioplusplus/mesh.hpp"

namespace meshioplusplus {
namespace {

// A schema and an array that are released, as a consumer does.
struct Exported {
    ArrowSchema mSchema{};
    ArrowArray mArray{};
    ~Exported() {
        if (mSchema.release)
            mSchema.release(&mSchema);
        if (mArray.release)
            mArray.release(&mArray);
    }
};

template <class T>
NDArray arrow_test_array(DType Dt, std::vector<std::size_t> Shape, const std::vector<T>& rValues) {
    NDArray out(Dt, std::move(Shape));
    std::memcpy(out.Data(), rValues.data(), out.Nbytes());
    return out;
}

TEST(ArrowCData, ArraysAreNotCopied) {
    const NDArray points =
        arrow_test_array<double>(DType::Float64, {2, 3}, {0.0, 1.0, 2.0, 3.0, 4.0, 5.0});
    const auto p_owner = std::make_shared<int>(0);
    {
        Exported out;
        export_ndarray_to_arrow(points, p_owner, &out.mSchema, &out.mArray);
        EXPECT_GT(p_owner.use_count(), 1);
        EXPECT_STREQ(out.mSchema.format, "+w:3");
        ASSERT_EQ(out.mSchema.n_children, 1);
        EXPECT_STREQ(out.mSchema.children[0]->format, "g");
        EXPECT_EQ(out.mArray.length, 2);
        EXPECT_EQ(out.mArray.n_buffers, 1);
        EXPECT_EQ(out.mArray.null_count, 0);
        EXPECT_EQ(out.mArray.children[0]->length, 6);
        EXPECT_EQ(out.mArray.children[0]->buffers[1], points.Data());

        // A consumer may take a child and release it on its own, later.
        ArrowArray child = *out.mArray.children[0];
        out.mArray.children[0]->release = nullptr;
        out.mArray.release(&out.mArray);
        EXPECT_GT(p_owner.use_count(), 1);
        child.release(&child);
        EXPECT_EQ(child.release, nullptr);
    }
    EXPECT_EQ(p_owner.use_count(), 1);
}

TEST(ArrowCData, EveryDtypeAndRankRoundTrips) {
    const DType dtypes[] = {DType::Float32, DType::Float64, DType::Int8,  DType::Int16,
                            DType::Int32,   DType::Int64,   DType::UInt8, DType::UInt16,
                            DType::UInt32,  DType::UInt64};
    const char* formats[] = {"f", "g", "c", "s", "i", "l", "C", "S", "I", "L"};
    const std::vector<std::vector<std::size_t>> shapes = {{12}, {4, 3}, {2, 2, 3}, {0}, {0, 3}};
    for (std::size_t d = 0; d < 10; ++d)
        for (const auto& r_shape : shapes) {
            NDArray in(dtypes[d], r_shape);
            for (std::size_t i = 0; i < in.Nbytes(); ++i)
                in.Data()[i] = static_cast<std::byte>(i % 63);
            Exported out;
            export_ndarray_to_arrow(in, nullptr, &out.mSchema, &out.mArray);
            const ArrowSchema* p_leaf = &out.mSchema;
            while (p_leaf->n_children == 1)
                p_leaf = p_leaf->children[0];
            EXPECT_STREQ(p_leaf->format, formats[d]);
            const NDArray back = import_ndarray_from_arrow(&out.mSchema, &out.mArray);
            EXPECT_EQ(out.mSchema.release, nullptr);
            EXPECT_EQ(out.mArray.release, nullptr);
            ASSERT_EQ(back.Dtype(), in.Dtype());
            ASSERT_EQ(back.Shape(), in.Shape());
            if (in.Nbytes() != 0) {
                EXPECT_EQ(std::memcmp(back.Data(), in.Data(), in.Nbytes()), 0);
            }
        }
}

TEST(ArrowCData, CellBlocksOfEveryKind) {
    Mesh mesh;
    mesh.AssignPoints(NDArray(DType::Float64, {5, 3}));
    mesh.AddCellBlock("triangle",
                      arrow_test_array<std::int64_t>(DType::Int64, {2, 3}, {0, 1, 2, 1, 2, 3}));
    mesh.AddPolygonBlock("polygon",
                         std::vector<std::vector<std::int64_t>>{{0, 1, 2}, {0, 1, 2, 3}});
    mesh.AddPolyhedronBlock("polyhedron4", std::vector<std::vector<std::vector<std::int64_t>>>{
                                               {{0, 1, 2}, {0, 1, 3}, {1, 2, 3}, {0, 2, 3}}});
    {
        Exported out;
        export_cells_to_arrow(mesh, 0, nullptr, &out.mSchema, &out.mArray);
        EXPECT_STREQ(out.mSchema.format, "+w:3");
        EXPECT_STREQ(out.mSchema.name, "triangle");
        EXPECT_EQ(out.mArray.children[0]->buffers[1], mesh.Cells(0).Conn().Data());
    }
    {
        Exported out;
        export_cells_to_arrow(mesh, 1, nullptr, &out.mSchema, &out.mArray);
        EXPECT_STREQ(out.mSchema.format, "+L");
        EXPECT_EQ(out.mArray.length, 2);
        ASSERT_EQ(out.mArray.n_buffers, 2);
        const auto* p_offsets = static_cast<const std::int64_t*>(out.mArray.buffers[1]);
        EXPECT_EQ(std::vector<std::int64_t>(p_offsets, p_offsets + 3),
                  (std::vector<std::int64_t>{0, 3, 7}));
        EXPECT_EQ(out.mArray.children[0]->length, 7);
        EXPECT_EQ(out.mArray.children[0]->buffers[1], mesh.Cells(1).Row(0));
    }
    {
        Exported out;
        export_cells_to_arrow(mesh, 2, nullptr, &out.mSchema, &out.mArray);
        EXPECT_STREQ(out.mSchema.format, "+L");
        EXPECT_STREQ(out.mSchema.children[0]->format, "+L");
        EXPECT_STREQ(out.mSchema.children[0]->children[0]->format, "l");
        EXPECT_EQ(out.mArray.length, 1);
        EXPECT_EQ(out.mArray.children[0]->length, 4);
        EXPECT_EQ(out.mArray.children[0]->children[0]->length, 12);
        EXPECT_EQ(out.mArray.children[0]->children[0]->buffers[1], mesh.Cells(2).Face(0, 0).first);
    }
    Exported out;
    EXPECT_THROW(export_cells_to_arrow(mesh, 3, nullptr, &out.mSchema, &out.mArray),
                 std::out_of_range);
    EXPECT_EQ(out.mArray.release, nullptr);
}

std::vector<ArrowColumn> arrow_test_columns(std::size_t Rows) {
    std::vector<ArrowColumn> columns;
    columns.push_back({"t", arrow_test_array<float>(DType::Float32, {3}, {1.0F, 2.0F, 3.0F}), {}});
    columns.push_back({"v", NDArray(DType::Float64, {Rows, 3}), {}});
    return columns;
}

TEST(ArrowCData, ColumnsTextAndMetadata) {
    const auto p_owner = std::make_shared<int>(0);
    {
        std::vector<ArrowColumn> columns = arrow_test_columns(3);
        const char text[] = "quadtriangle";
        NDArray bytes(DType::UInt8, {12});
        std::memcpy(bytes.Data(), text, 12);
        columns.push_back({"type", std::move(bytes),
                           arrow_test_array<std::int32_t>(DType::Int32, {4}, {0, 4, 4, 12})});
        Exported out;
        export_columns_to_arrow(std::move(columns), {{"key", "value"}}, p_owner, &out.mSchema,
                                &out.mArray);
        EXPECT_STREQ(out.mSchema.format, "+s");
        ASSERT_EQ(out.mSchema.n_children, 3);
        EXPECT_EQ(out.mArray.length, 3);
        EXPECT_STREQ(out.mSchema.children[1]->name, "v");
        EXPECT_STREQ(out.mSchema.children[2]->format, "u");
        ASSERT_EQ(out.mArray.children[2]->n_buffers, 3);
        EXPECT_EQ(std::string(static_cast<const char*>(out.mArray.children[2]->buffers[2]), 12),
                  text);
        const std::int32_t sizes[] = {1, 3};
        ASSERT_NE(out.mSchema.metadata, nullptr);
        EXPECT_EQ(std::memcmp(out.mSchema.metadata, sizes, 8), 0);
        EXPECT_EQ(std::string_view(out.mSchema.metadata + 8, 3), "key");
        // Text is not something a mesh array can hold; nothing is consumed.
        EXPECT_THROW(import_columns_from_arrow(&out.mSchema, &out.mArray), std::invalid_argument);
        EXPECT_NE(out.mArray.release, nullptr);
    }
    EXPECT_EQ(p_owner.use_count(), 1);

    Exported out;
    EXPECT_THROW(
        export_columns_to_arrow(arrow_test_columns(4), {}, p_owner, &out.mSchema, &out.mArray),
        std::invalid_argument);
    EXPECT_EQ(p_owner.use_count(), 1);
}

TEST(ArrowCData, Stream) {
    const auto p_owner = std::make_shared<int>(0);
    for (const bool take : {true, false}) {
        Exported batch;
        export_columns_to_arrow(arrow_test_columns(3), {{"key", "value"}}, p_owner, &batch.mSchema,
                                &batch.mArray);
        ArrowArrayStream stream{};
        export_arrow_stream(&batch.mSchema, &batch.mArray, &stream);
        EXPECT_EQ(batch.mSchema.release, nullptr);
        EXPECT_EQ(batch.mArray.release, nullptr);
        if (take) {
            Exported first, second;
            ASSERT_EQ(stream.get_schema(&stream, &first.mSchema), 0);
            ASSERT_EQ(stream.get_schema(&stream, &second.mSchema), 0);
            EXPECT_STREQ(second.mSchema.children[1]->children[0]->format, "g");
            EXPECT_EQ(std::memcmp(first.mSchema.metadata, second.mSchema.metadata, 20), 0);
            ASSERT_EQ(stream.get_next(&stream, &first.mArray), 0);
            EXPECT_NE(first.mArray.release, nullptr);
            ASSERT_EQ(stream.get_next(&stream, &second.mArray), 0);
            EXPECT_EQ(second.mArray.release, nullptr);  // the end
            stream.release(&stream);
            const auto columns = import_columns_from_arrow(&first.mSchema, &first.mArray);
            ASSERT_EQ(columns.size(), 2U);
            EXPECT_EQ(columns[0].first, "t");
            EXPECT_EQ(columns[0].second.As<float>()[2], 3.0F);
            EXPECT_EQ(columns[1].second.Shape(), (std::vector<std::size_t>{3, 3}));
        } else {
            stream.release(&stream);
        }
        EXPECT_EQ(stream.release, nullptr);
        EXPECT_EQ(p_owner.use_count(), 1);
    }
}

TEST(ArrowCData, ImportOfSlicesBooleansAndNulls) {
    // A slice: consumers move `offset`, and leave the children of a list whole.
    NDArray in(DType::Int32, {6, 2});
    for (int i = 0; i < 12; ++i)
        in.As<std::int32_t>()[i] = i;
    {
        Exported out;
        export_ndarray_to_arrow(in, nullptr, &out.mSchema, &out.mArray);
        out.mArray.offset = 2;
        out.mArray.length = 3;
        out.mArray.children[0]->offset = 1;
        out.mArray.children[0]->length = 11;
        const NDArray back = import_ndarray_from_arrow(&out.mSchema, &out.mArray);
        ASSERT_EQ(back.Shape(), (std::vector<std::size_t>{3, 2}));
        EXPECT_EQ(back.As<std::int32_t>()[0], 5);
        EXPECT_EQ(back.As<std::int32_t>()[5], 10);
    }
    {
        Exported out;  // rows its child does not have
        export_ndarray_to_arrow(in, nullptr, &out.mSchema, &out.mArray);
        out.mArray.offset = 4;
        out.mArray.length = 3;
        EXPECT_THROW(import_ndarray_from_arrow(&out.mSchema, &out.mArray), std::invalid_argument);
        EXPECT_NE(out.mArray.release, nullptr);
    }
    const NDArray bits =
        arrow_test_array<std::uint8_t>(DType::UInt8, {2}, {0b10110100, 0b00000011});
    {
        Exported out;
        export_ndarray_to_arrow(bits, nullptr, &out.mSchema, &out.mArray);
        out.mSchema.format = "b";
        out.mArray.offset = 5;
        out.mArray.length = 5;
        const NDArray back = import_ndarray_from_arrow(&out.mSchema, &out.mArray);
        EXPECT_EQ(std::vector<int>(back.As<std::uint8_t>(), back.As<std::uint8_t>() + 5),
                  (std::vector<int>{1, 0, 1, 1, 1}));
    }
    for (const std::int64_t offset : {0, 4}) {
        Exported out;  // validity bits 0b10110100: only rows 4 and 5 are both set
        export_ndarray_to_arrow(in, nullptr, &out.mSchema, &out.mArray);
        out.mArray.null_count = -1;
        out.mArray.buffers[0] = bits.Data();
        out.mArray.offset = offset;
        out.mArray.length = 2;
        if (offset == 0) {
            EXPECT_THROW(import_ndarray_from_arrow(&out.mSchema, &out.mArray),
                         std::invalid_argument);
        } else {
            EXPECT_EQ(import_ndarray_from_arrow(&out.mSchema, &out.mArray).As<std::int32_t>()[0],
                      8);
        }
    }
}

}  // namespace
}  // namespace meshioplusplus
