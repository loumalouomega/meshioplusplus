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
//                   meshio++ default license: LICENSE
//
//  Main authors:    Vicente Mataix Ferrandiz
//
//

// External includes
#include <gtest/gtest.h>

// System includes
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/operations/merge_partitions.hpp"
#include "meshioplusplus/operations/partition.hpp"
#include "meshioplusplus/operations/primitives.hpp"
#include "../../src/cpp/src/detail/typed_view.hpp"

using namespace meshioplusplus;

namespace {

Mesh mpart_test_hex_grid() {
    return box({{6, 5, 4}}, {{6.0, 5.0, 4.0}});
}

std::vector<const Mesh*> mpart_test_pointers(const PartitionResult& rParts) {
    std::vector<const Mesh*> out;
    for (const auto& r_piece : rParts.mPieces)
        out.push_back(&r_piece.mMesh);
    return out;
}

void mpart_test_expect_same_geometry(const Mesh& rA, const Mesh& rB) {
    ASSERT_EQ(rA.NumPoints(), rB.NumPoints());
    ASSERT_EQ(rA.NumCellBlocks(), rB.NumCellBlocks());
    const NDArray& r_pa = rA.Points();
    const NDArray& r_pb = rB.Points();
    for (std::size_t i = 0; i < r_pa.Size(); ++i)
        ASSERT_EQ(r_pa.As<double>()[i], r_pb.As<double>()[i]) << "coordinate " << i;
    for (std::size_t b = 0; b < rA.NumCellBlocks(); ++b) {
        ASSERT_EQ(rA.Cells(b).Type(), rB.Cells(b).Type());
        ASSERT_EQ(rA.Cells(b).NumCells(), rB.Cells(b).NumCells());
        const detail::Int64View r_ca(rA.Cells(b).Conn());
        const detail::Int64View r_cb(rB.Cells(b).Conn());
        for (std::size_t i = 0; i < rA.Cells(b).Conn().Size(); ++i)
            ASSERT_EQ(r_ca[i], r_cb[i]) << "connectivity entry " << i;
    }
}

}  // namespace

// Roadmap 10.4: the reassembly that was a test is an operation. A ghosted
// partition with its original ids comes back as the mesh it was cut from.
TEST(MergePartitions, AGhostedPartitionGivesTheSerialMeshBack) {
    const Mesh serial = mpart_test_hex_grid();
    PartitionOptions o;
    o.mNParts = 4;
    o.mGhostLayers = 2;
    o.mRecordIds = true;
    const PartitionResult parts = partition(serial, o);

    const MergePartitionsResult merged = merge_partitions(mpart_test_pointers(parts));
    EXPECT_EQ(merged.mNumPieces, 4);
    EXPECT_GT(merged.mNumGhostCells, 0);
    mpart_test_expect_same_geometry(merged.mMesh, serial);

    // The per-piece arrays are gone; partition:part names the owning piece.
    const Mesh& r_out = merged.mMesh;
    EXPECT_FALSE(r_out.HasCellData("partition:ghost"));
    EXPECT_FALSE(r_out.HasCellData("partition:owner"));
    EXPECT_FALSE(r_out.HasCellData("partition:original_cell_id"));
    EXPECT_FALSE(r_out.HasPointData("partition:original_point_id"));
    EXPECT_FALSE(r_out.HasPointData("global:node_id"));  // the identity is not kept
    ASSERT_TRUE(r_out.HasCellData("partition:part"));
    PartitionOptions plain;
    plain.mNParts = 4;
    const NDArray labels = partition_labels(serial, plain)[0];
    const detail::Int64View r_expected(labels);
    const detail::Int64View r_part(r_out.CellData("partition:part", 0));
    ASSERT_EQ(r_out.CellData("partition:part", 0).Size(), labels.Size());
    for (std::size_t c = 0; c < labels.Size(); ++c)
        EXPECT_EQ(r_part[c], r_expected[c]) << "cell " << c;
}

TEST(MergePartitions, KeepingTheHaloKeepsEachSharedCellOnce) {
    const Mesh serial = mpart_test_hex_grid();
    PartitionOptions o;
    o.mNParts = 3;
    o.mGhostLayers = 1;
    o.mRecordIds = true;
    const PartitionResult parts = partition(serial, o);
    MergePartitionsOptions keep;
    keep.mDropGhosts = false;
    const MergePartitionsResult merged = merge_partitions(mpart_test_pointers(parts), keep);
    EXPECT_EQ(merged.mNumGhostCells, 0);
    // Cells shared through the halo are deduplicated by their global id.
    mpart_test_expect_same_geometry(merged.mMesh, serial);
}

// partition:original_cell_id counts within each block: two blocks of one type
// must be offset rather than collide, and come back as one block in order.
TEST(MergePartitions, BlockLocalOriginalIdsAreMadeGlobal) {
    const Mesh one = mpart_test_hex_grid();
    const NDArray& r_conn = one.Cells(0).Conn();
    const std::size_t ncells = one.Cells(0).NumCells();
    const std::size_t nodes = r_conn.Size() / ncells;
    const std::size_t split = ncells / 3;
    const detail::Int64View conn(r_conn);
    Mesh two;
    two.AssignPoints(NDArray(one.Points()));
    for (const auto& [first, last] : {std::pair{std::size_t{0}, split}, std::pair{split, ncells}}) {
        NDArray block(DType::Int64, {last - first, nodes});
        for (std::size_t i = 0; i < (last - first) * nodes; ++i)
            block.As<std::int64_t>()[i] = conn[first * nodes + i];
        two.AddCellBlock(std::string(one.Cells(0).Type()), std::move(block));
    }
    PartitionOptions o;
    o.mNParts = 3;
    o.mGhostLayers = 1;
    o.mRecordIds = true;
    const PartitionResult parts = partition(two, o);
    const MergePartitionsResult merged = merge_partitions(mpart_test_pointers(parts));
    mpart_test_expect_same_geometry(merged.mMesh, one);
}

TEST(MergePartitions, RefusesAnEmptyListAndANullPiece) {
    EXPECT_THROW((void)merge_partitions({}), std::invalid_argument);
    const Mesh one = mpart_test_hex_grid();
    EXPECT_THROW((void)merge_partitions({&one, nullptr}), std::invalid_argument);
    // One piece with no ids and no halo is itself.
    mpart_test_expect_same_geometry(merge_partitions({&one}).mMesh, one);
}
