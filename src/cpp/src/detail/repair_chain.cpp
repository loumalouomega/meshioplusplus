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
// Repair operations in sequence; see repair_chain.hpp.

// System includes
#include <cstddef>
#include <string>
#include <utility>

// Project includes
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/detail/value_io.hpp"

// Project includes (private, not installed)
#include "repair_chain.hpp"
#include "surface_edit.hpp"
#include "surface_rings.hpp"

namespace meshioplusplus::detail {

namespace {

constexpr const char* kRchTag = "repair:chain_id";

NDArray rch_int64(const std::vector<std::int64_t>& rIds) {
    NDArray a = NDArray::Uninit(DType::Int64, {rIds.size()});
    for (std::size_t i = 0; i < rIds.size(); ++i)
        a.As<std::int64_t>()[i] = rIds[i];
    return a;
}

void rch_attach_ids(Mesh& rMesh, const char* pPoint, const char* pCell) {
    rMesh.AddPointData(pPoint, identity_map(rMesh.NumPoints()));
    std::vector<NDArray> blocks;
    std::int64_t base = 0;
    for (const auto cb : rMesh.CellRange()) {
        NDArray a = identity_map(cb.NumCells());
        for (std::size_t c = 0; c < cb.NumCells(); ++c)
            a.As<std::int64_t>()[c] += base;
        base += static_cast<std::int64_t>(cb.NumCells());
        blocks.push_back(std::move(a));
    }
    rMesh.AddCellData(pCell, std::move(blocks));
}

}  // namespace

RepairChain::RepairChain(const Mesh& rInput) : mpInput(&rInput), mPoint(rInput.NumPoints()) {
    for (std::size_t i = 0; i < mPoint.size(); ++i)
        mPoint[i] = static_cast<std::int64_t>(i);
    for (const auto cb : rInput.CellRange()) {
        std::vector<std::int64_t> ids(cb.NumCells());
        for (std::size_t c = 0; c < ids.size(); ++c)
            ids[c] = static_cast<std::int64_t>(c);
        mCell.push_back(std::move(ids));
    }
}

void RepairChain::Take(Mesh Next, const NDArray& rPointMap, const std::vector<NDArray>& rCellMaps) {
    for (std::int64_t& r_p : mPoint)
        if (r_p >= 0)
            r_p = read_int(rPointMap, static_cast<std::size_t>(r_p));
    for (std::size_t b = 0; b < mCell.size(); ++b)
        for (std::int64_t& r_c : mCell[b])
            if (r_c >= 0)
                r_c = read_int(rCellMaps[b], static_cast<std::size_t>(r_c));
    mMesh = std::move(Next);
    mTaken = true;
}

void RepairChain::Take(RepairStepResult&& rResult) {
    if (!rResult.mUnchanged)
        Take(std::move(rResult.mMesh), rResult.mPointMap, rResult.mCellMaps);
}

void seed_parent_ids(Mesh& rMesh) {
    rch_attach_ids(rMesh, kRepairSourcePointName, kRepairParentCellName);
}

void RepairChain::Finish(RepairStepResult& rResult, bool RecordParentIds) {
    if (!mTaken)
        mMesh = clone_mesh(*mpInput);
    rResult.mPointMap = rch_int64(mPoint);
    rResult.mCellMaps.clear();
    for (const auto& r_ids : mCell)
        rResult.mCellMaps.push_back(rch_int64(r_ids));
    if (RecordParentIds) {
        // The ids travelled with the data, so a new cell has its donor's and a
        // blended point its heaviest source's: neither came from the input.
        const std::vector<double> in = surface_xyz(*mpInput), now = surface_xyz(mMesh);
        std::vector<std::uint8_t> kept(mMesh.NumPoints(), 0);
        for (const std::int64_t p : mPoint)
            if (p >= 0)
                kept[static_cast<std::size_t>(p)] = 1;
        std::vector<std::int64_t> source(mMesh.NumPoints());
        for (std::size_t i = 0; i < source.size(); ++i) {
            source[i] = read_int(mMesh.PointData(kRepairSourcePointName), i);
            if (source[i] < 0)
                continue;
            const auto s = 3 * static_cast<std::size_t>(source[i]);
            if (!kept[i] &&
                (in[s] != now[3 * i] || in[s + 1] != now[3 * i + 1] || in[s + 2] != now[3 * i + 2]))
                source[i] = -1;
        }
        std::vector<NDArray> blocks;
        for (std::size_t b = 0; b < mMesh.NumCellBlocks(); ++b) {
            NDArray ids = data_owned_copy(mMesh.CellData(kRepairParentCellName, b));
            for (std::size_t c = 0; c < ids.Size(); ++c)
                if (b >= mCell.size())
                    write_int(ids, c, -1);
            blocks.push_back(std::move(ids));
        }
        mMesh.AddPointData(kRepairSourcePointName, rch_int64(source));
        mMesh.AddCellData(kRepairParentCellName, std::move(blocks));
    }
    rResult.mUnchanged = !mTaken;
    rResult.mMesh = std::move(mMesh);
}

Mesh RepairIdTags::Tagged(const Mesh& rMesh) {
    Mesh out = clone_mesh(rMesh);
    rch_attach_ids(out, kRchTag, kRchTag);
    return out;
}

Mesh RepairIdTags::Untagged(const Mesh& rTagged, std::size_t NumPointsIn,
                            const std::vector<std::size_t>& rCellsIn, NDArray& rPointMap,
                            std::vector<NDArray>& rCellMaps) {
    std::vector<std::int64_t> points(NumPointsIn, -1);
    const NDArray& point_ids = rTagged.PointData(kRchTag);
    for (std::size_t i = 0; i < rTagged.NumPoints(); ++i)
        points[static_cast<std::size_t>(read_int(point_ids, i))] = static_cast<std::int64_t>(i);
    rPointMap = rch_int64(points);
    rCellMaps.clear();
    std::int64_t base = 0;
    for (std::size_t b = 0; b < rCellsIn.size(); ++b) {
        std::vector<std::int64_t> cells(rCellsIn[b], -1);
        const NDArray& ids = rTagged.CellData(kRchTag, b);
        for (std::size_t c = 0; c < ids.Size(); ++c)
            cells[static_cast<std::size_t>(read_int(ids, c) - base)] = static_cast<std::int64_t>(c);
        base += static_cast<std::int64_t>(rCellsIn[b]);
        rCellMaps.push_back(rch_int64(cells));
    }
    return clone_mesh(rTagged, [](DataLocation, const std::string& rName, std::string&) {
        return rName != kRchTag;
    });
}

}  // namespace meshioplusplus::detail
