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
// The VTK XML PartitionedDataSetCollection (roadmap 2.4.10.2), and `merge`'s block
// groups, which its reader keeps the datasets apart with.

// System includes
#include <filesystem>
#include <map>
#include <string>
#include <vector>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/vtpc.hpp"
#include "meshioplusplus/operations/merge.hpp"
#include "meshioplusplus/operations/primitives.hpp"
#include "meshioplusplus/registry.hpp"

using namespace meshioplusplus;

namespace {

/// A unique directory, removed with the object.
struct VtpcDir {
    std::filesystem::path mPath;
    explicit VtpcDir(const std::string& rName)
        : mPath(std::filesystem::temp_directory_path() / ("mio_vtpc_" + rName)) {
        std::filesystem::remove_all(mPath);
        std::filesystem::create_directories(mPath);
    }
    ~VtpcDir() { std::filesystem::remove_all(mPath); }
    std::string File(const std::string& rName) const { return (mPath / rName).string(); }
};

Region vtpc_cells(const std::string& rName, const std::vector<std::int64_t>& rCells) {
    NDArray e(DType::Int64, {rCells.size()});
    std::copy(rCells.begin(), rCells.end(), e.As<std::int64_t>());
    return Region(rName, RegionKind::Cell, std::move(e));
}

std::map<std::string, std::size_t> vtpc_sizes(const Mesh& rMesh) {
    std::map<std::string, std::size_t> out;
    for (std::size_t i = 0; i < rMesh.NumRegions(); ++i)
        if (rMesh.Region(i).mKind == RegionKind::Cell)
            out[rMesh.Region(i).mName] = rMesh.Region(i).NumEntries();
    return out;
}

}  // namespace

TEST(Vtpc, OverlappingRegionsComeBackAndNoCellTwice) {
    const VtpcDir dir("overlap");
    Mesh mesh = box({4, 1, 1});
    mesh.AddRegion(vtpc_cells("a/b", {0, 1, 2}));
    mesh.AddRegion(vtpc_cells("c", {2, 3}));
    mesh.AddRegion(vtpc_cells("none", {}));
    write_vtpc(dir.File("m.vtpc"), mesh, /*binary=*/true, /*zlib=*/false);
    const Mesh back = read_vtpc(dir.File("m.vtpc"));
    const std::map<std::string, std::size_t> expected{{"a/b", 3}, {"c", 2}, {"none", 0}};
    EXPECT_EQ(vtpc_sizes(back), expected);
    std::size_t cells = 0;
    for (const auto cb : back.CellRange())
        cells += cb.NumCells();
    EXPECT_EQ(cells, 4u);
    EXPECT_EQ(back.NumCellBlocks(), 3u);  // {a/b}, {a/b, c}, {c}

    const MeshMetadata meta = read_vtpc_metadata(dir.File("m.vtpc"));
    std::map<std::string, std::size_t> listed;
    for (const RegionSummary& r : meta.mRegions)
        if (r.mKind == RegionKind::Cell)
            listed[r.mName] = r.mNumEntries;
    EXPECT_EQ(listed, expected);

    ReadOptions one;
    one.mPiece = -1;
    one.mPieceSet = true;
    EXPECT_EQ(read_vtpc(dir.File("m.vtpc"), one).Cells(0).NumCells(), 1u);
}

TEST(Vtpc, IsRegistered) {
    const VtpcDir dir("registry");
    registry_writers().at("vtpc")(dir.File("m.vtpc"), box({1, 1, 1}));
    EXPECT_EQ(registry_readers().at("vtpc")(dir.File("m.vtpc")).NumPoints(), 8u);
}

TEST(Vtpc, MergeKeepsTheBlocksOfDifferentGroupsApart) {
    const Mesh mesh = box({2, 1, 1});
    MergeOptions opts;
    EXPECT_EQ(merge({&mesh, &mesh, &mesh}, opts).mMesh.NumCellBlocks(), 1u);
    opts.block_groups = {4, 4, 7};
    const MergeResult out = merge({&mesh, &mesh, &mesh}, opts);
    ASSERT_EQ(out.mMesh.NumCellBlocks(), 2u);
    EXPECT_EQ(out.mMesh.Cells(0).NumCells(), 4u);
    EXPECT_EQ(out.mMesh.Cells(1).NumCells(), 2u);
}
