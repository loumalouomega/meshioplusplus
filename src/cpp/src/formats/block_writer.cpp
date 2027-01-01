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
#include <algorithm>
#include <cstddef>
#include <memory>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/formats/block_writer.hpp"
#include "meshioplusplus/detail/provenance.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/registry.hpp"
#include "meshioplusplus/types.hpp"
#include "../detail/block_sink.hpp"

namespace meshioplusplus {

namespace {

[[noreturn]] void bw_fail(const std::string& rWhat) {
    throw WriteError("meshio++: block writer: " + rWhat);
}

std::string bw_shape(const std::vector<std::size_t>& rShape) {
    std::string out = "(";
    for (std::size_t i = 0; i < rShape.size(); ++i)
        out += (i ? ", " : "") + std::to_string(rShape[i]);
    return out + ")";
}

bool bw_is_float(DType Dt) {
    return Dt == DType::Float32 || Dt == DType::Float64;
}

template <class T>
void bw_sort_by_name(std::vector<T>& rItems, const char* pWhat) {
    const auto name = [](const T& rItem) -> const std::string& {
        if constexpr (std::is_same_v<T, BlockWriterArray>)
            return rItem.mName;
        else
            return rItem.first;
    };
    std::sort(rItems.begin(), rItems.end(),
              [&](const T& rA, const T& rB) { return name(rA) < name(rB); });
    for (std::size_t i = 0; i < rItems.size(); ++i) {
        if (name(rItems[i]).empty())
            bw_fail(std::string(pWhat) + " with no name");
        if (i > 0 && name(rItems[i]) == name(rItems[i - 1]))
            bw_fail(std::string(pWhat) + " '" + name(rItems[i]) + "' is declared twice");
    }
}

}  // namespace

namespace detail {

BlockShell::BlockShell(BlockWriterHeader Header) : mHeader(std::move(Header)) {
    BlockWriterHeader& h = mHeader;
    if (h.mPointDim < 1 || h.mPointDim > 3)
        bw_fail("points have 1 to 3 coordinates, not " + std::to_string(h.mPointDim));
    if (!bw_is_float(h.mPointDtype))
        bw_fail("points are float32 or float64");
    mPoints = declared_array(h.mPointDtype, {h.mNumPoints, h.mPointDim});
    for (const BlockWriterBlock& r_block : h.mBlocks) {
        const auto found = num_nodes_per_cell().find(r_block.mType);
        if (found == num_nodes_per_cell().end())
            bw_fail("cell type '" + r_block.mType +
                    "' has no fixed node count, so its cells cannot be written in slices");
        if (bw_is_float(r_block.mDtype))
            bw_fail("the connectivity of a block is of an integer dtype");
        mConn.push_back(declared_array(
            r_block.mDtype, {r_block.mNumCells, static_cast<std::size_t>(found->second)}));
    }
    bw_sort_by_name(h.mPointData, "point_data");
    bw_sort_by_name(h.mCellData, "cell_data");
    bw_sort_by_name(h.mFieldData, "field_data");
    for (const auto* p_arrays : {&h.mPointData, &h.mCellData})
        for (const BlockWriterArray& r_array : *p_arrays)
            if (std::find(r_array.mRowShape.begin(), r_array.mRowShape.end(), 0u) !=
                r_array.mRowShape.end())
                bw_fail("a row of '" + r_array.mName + "' holds no value");
    if (h.mBlocks.empty() && !h.mCellData.empty())
        bw_fail("cell_data without a cell block");
    for (const BlockWriterArray& r_array : h.mPointData)
        mPointData.push_back(
            declared_array(r_array.mDtype, with_rows(h.mNumPoints, r_array.mRowShape)));
    for (const BlockWriterArray& r_array : h.mCellData) {
        mCellData.emplace_back();
        for (const BlockWriterBlock& r_block : h.mBlocks)
            mCellData.back().push_back(
                declared_array(r_array.mDtype, with_rows(r_block.mNumCells, r_array.mRowShape)));
    }
    std::size_t n_cells = 0;
    for (const BlockWriterBlock& r_block : h.mBlocks)
        n_cells += r_block.mNumCells;
    for (meshioplusplus::Region& r_region : h.mRegions) {
        const std::string name = r_region.mName;
        const bool points = r_region.mKind == RegionKind::Point;
        r_region.Canonicalize();
        const std::size_t limit = points ? h.mNumPoints : n_cells;
        for (std::size_t i = 0; i < r_region.NumEntries(); ++i) {
            const std::int64_t e = r_region.Entries()[i * r_region.Stride()];
            if (e < 0 || static_cast<std::size_t>(e) >= limit)
                bw_fail("region '" + name + "' names " + (points ? "point " : "cell ") +
                        std::to_string(e) + " of " + std::to_string(limit));
        }
        mRegions.Add(std::move(r_region));
    }
    h.mRegions.clear();
}

std::vector<BlockShell::CellView> BlockShell::CellRange() const {
    std::vector<CellView> out;
    for (std::size_t b = 0; b < NumCellBlocks(); ++b)
        out.push_back(Cells(b));
    return out;
}

namespace {

std::vector<std::string> bw_names(const std::vector<BlockWriterArray>& rArrays) {
    std::vector<std::string> out;
    out.reserve(rArrays.size());
    for (const BlockWriterArray& r_array : rArrays)
        out.push_back(r_array.mName);
    return out;
}

/// The index of an array by name, or the count when there is none.
std::size_t bw_find(const std::vector<BlockWriterArray>& rArrays, const std::string& rName) {
    std::size_t i = 0;
    while (i < rArrays.size() && rArrays[i].mName != rName)
        ++i;
    return i;
}

}  // namespace

std::vector<std::string> BlockShell::PointDataNames() const {
    return bw_names(mHeader.mPointData);
}
bool BlockShell::HasPointData(const std::string& rName) const {
    return bw_find(mHeader.mPointData, rName) < mHeader.mPointData.size();
}
const NDArray& BlockShell::PointData(const std::string& rName) const {
    return mPointData.at(bw_find(mHeader.mPointData, rName));
}
std::vector<std::string> BlockShell::CellDataNames() const {
    return bw_names(mHeader.mCellData);
}
bool BlockShell::HasCellData(const std::string& rName) const {
    return bw_find(mHeader.mCellData, rName) < mHeader.mCellData.size();
}
const NDArray& BlockShell::CellData(const std::string& rName, std::size_t Block) const {
    return mCellData.at(bw_find(mHeader.mCellData, rName)).at(Block);
}
std::vector<std::string> BlockShell::FieldDataNames() const {
    std::vector<std::string> out;
    out.reserve(mHeader.mFieldData.size());
    for (const auto& [name, r_array] : mHeader.mFieldData)
        out.push_back(name);
    return out;
}
bool BlockShell::HasFieldData(const std::string& rName) const {
    return std::any_of(mHeader.mFieldData.begin(), mHeader.mFieldData.end(),
                       [&](const auto& rItem) { return rItem.first == rName; });
}
const NDArray& BlockShell::FieldData(const std::string& rName) const {
    for (const auto& [name, r_array] : mHeader.mFieldData)
        if (name == rName)
            return r_array;
    bw_fail("no field_data '" + rName + "'");
}

}  // namespace detail

namespace {

using detail::BlockShell;
using detail::BlockSink;
using detail::BlockSlot;

std::string bw_slot_name(const BlockShell& rShell, const BlockSlot& rSlot) {
    const std::string block =
        " of block " + std::to_string(rSlot.mBlock) + " ('" +
        (rSlot.mBlock < rShell.NumCellBlocks() ? rShell.Header().mBlocks[rSlot.mBlock].mType
                                               : std::string("?")) +
        "')";
    switch (rSlot.mKind) {
        case BlockSlot::Kind::Points:
            return "the points";
        case BlockSlot::Kind::Cells:
            return "the cells" + block;
        case BlockSlot::Kind::PointData:
            return "point_data '" + rShell.Header().mPointData[rSlot.mArray].mName + "'";
        default:
            return "cell_data '" + rShell.Header().mCellData[rSlot.mArray].mName + "'" + block;
    }
}

const NDArray& bw_declared(const BlockShell& rShell, const BlockSlot& rSlot) {
    const BlockWriterHeader& h = rShell.Header();
    switch (rSlot.mKind) {
        case BlockSlot::Kind::Points:
            return rShell.Points();
        case BlockSlot::Kind::Cells:
            return rShell.Cells(rSlot.mBlock).Conn();
        case BlockSlot::Kind::PointData:
            return rShell.PointData(h.mPointData[rSlot.mArray].mName);
        default:
            return rShell.CellData(h.mCellData[rSlot.mArray].mName, rSlot.mBlock);
    }
}

std::vector<BlockSlot> bw_slots(const BlockShell& rShell) {
    using Kind = BlockSlot::Kind;
    const BlockWriterHeader& h = rShell.Header();
    std::vector<BlockSlot> out{{Kind::Points, 0, 0, h.mNumPoints}};
    for (std::size_t b = 0; b < h.mBlocks.size(); ++b)
        out.push_back({Kind::Cells, 0, b, h.mBlocks[b].mNumCells});
    for (std::size_t a = 0; a < h.mPointData.size(); ++a)
        out.push_back({Kind::PointData, a, 0, h.mNumPoints});
    for (std::size_t a = 0; a < h.mCellData.size(); ++a)
        for (std::size_t b = 0; b < h.mBlocks.size(); ++b)
            out.push_back({Kind::CellData, a, b, h.mBlocks[b].mNumCells});
    return out;
}

std::unique_ptr<BlockSink> bw_make_sink(const std::string& rPath, const std::string& rFormat,
                                        const BlockShell& rShell,
                                        const BlockWriterOptions& rOptions) {
    const bool gzip = rOptions.mGzipLevel != BlockWriterOptions::kDefaultGzip;
    if (rOptions.mGzipLevel < BlockWriterOptions::kDefaultGzip || rOptions.mGzipLevel > 9)
        bw_fail("the gzip level is 0 to 9, or -1 for none");
    if (rOptions.mCodec != detail::VtkCodec::None && rFormat != "vtu")
        bw_fail("format '" + rFormat + "' has no VTK block compression codec");
    if (gzip && rFormat != "vtkhdf" && rFormat != "xdmf")
        bw_fail("format '" + rFormat + "' has no gzip level");
    if (!rOptions.mDataFormat.empty() && rFormat != "xdmf")
        bw_fail("format '" + rFormat + "' has no heavy data format");
    if (rFormat == "vtu")
        return detail::make_vtu_block_sink(rPath, rShell, rOptions.mCodec);
    if (rFormat == "xdmf")
        return detail::make_xdmf_block_sink(
            rPath, rShell, rOptions.mDataFormat.empty() ? "HDF" : rOptions.mDataFormat,
            gzip ? rOptions.mGzipLevel : -1);
#ifdef MESHIOPLUSPLUS_HAS_HDF5
    if (rFormat == "vtkhdf")
        return detail::make_vtkhdf_block_sink(rPath, rShell, gzip ? rOptions.mGzipLevel : 4);
#endif
#ifdef MESHIOPLUSPLUS_HAS_NETCDF
    if (rFormat == "exodus")
        return detail::make_exodus_block_sink(rPath, rShell);
#endif
    if (BlockWriter::Supports(rFormat))
        if (const char* p_missing = registry_compiled_out(rFormat))
            bw_fail("cannot write '" + rFormat + "': " + p_missing);
    bw_fail("format '" + rFormat +
            "' cannot be written in slices (vtkhdf, vtu, xdmf and exodus can)");
}

}  // namespace

struct BlockWriter::Impl {
    BlockShell mShell;
    std::vector<BlockSlot> mSlots;
    std::unique_ptr<BlockSink> mpSink;
    std::size_t mSlot = 0;  ///< the slot being written
    std::size_t mRow = 0;   ///< its rows already written
    bool mFinished = false;
    bool mBroken = false;  ///< the sink threw: the file is lost

    explicit Impl(BlockWriterHeader Header) : mShell(std::move(Header)), mSlots(bw_slots(mShell)) {}
    ~Impl() { Abandon(); }

    void Abandon() noexcept {
        if (mpSink && !mFinished)
            mpSink->Abandon();
        mpSink.reset();
    }

    /// Runs a step of the sink; one that throws leaves no file behind.
    template <class F>
    void Step(const F& rStep) {
        try {
            rStep();
        } catch (...) {
            mBroken = true;
            Abandon();
            throw;
        }
    }

    /// Ends the slots that are full and begins the next one that is not.
    void Advance() {
        while (mSlot < mSlots.size() && mRow == mSlots[mSlot].mNumRows) {
            mpSink->End(mSlots[mSlot]);
            mRow = 0;
            if (++mSlot < mSlots.size())
                mpSink->Begin(mSlots[mSlot]);
        }
    }

    void Check() const {
        if (mBroken)
            bw_fail("an earlier write failed, and the file was removed");
        if (mFinished)
            bw_fail("the file is already finished");
        if (!mpSink)
            bw_fail("the file was given up");
    }

    void Write(BlockSlot::Kind Kind, std::size_t Array, std::size_t Block, const NDArray& rRows) {
        Check();
        const BlockSlot asked{Kind, Array, Block, 0};
        const auto same = [&](const BlockSlot& rSlot) {
            return rSlot.mKind == Kind && rSlot.mArray == Array && rSlot.mBlock == Block;
        };
        const NDArray& declared = bw_declared(mShell, asked);
        const std::string name = bw_slot_name(mShell, asked);
        std::vector<std::size_t> want = declared.Shape();
        const std::vector<std::size_t>& got = rRows.Shape();
        const std::size_t n = got.empty() ? 0 : got[0];
        want[0] = n;
        if (got.empty() || got != want)
            bw_fail("a slice of " + name + " has shape " + bw_shape(got) + ", not (n" +
                    bw_shape(want).substr(1 + std::to_string(n).size()));
        if (rRows.Dtype() != declared.Dtype())
            bw_fail("a slice of " + name + " is not of the declared dtype");
        if (n == 0)
            return;
        if (mSlot == mSlots.size() || !same(mSlots[mSlot]))
            bw_fail("got rows of " + name + ", but " +
                    (mSlot == mSlots.size() ? std::string("every array is complete")
                                            : bw_slot_name(mShell, mSlots[mSlot]) +
                                                  " come next, from row " + std::to_string(mRow) +
                                                  " of " + std::to_string(mSlots[mSlot].mNumRows)));
        if (n > mSlots[mSlot].mNumRows - mRow)
            bw_fail(std::to_string(n) + " rows of " + name + " after " + std::to_string(mRow) +
                    " are more than the " + std::to_string(mSlots[mSlot].mNumRows) + " declared");
        // Rows of no components take no bytes.
        const std::size_t row_bytes = std::max<std::size_t>(1, rRows.Nbytes() / n);
        const std::size_t window = std::max<std::size_t>(1, detail::kBlockWindowBytes / row_bytes);
        Step([&] {
            for (std::size_t r = 0; r < n; r += window) {
                want[0] = std::min(window, n - r);
                mpSink->Write(
                    mSlots[mSlot],
                    NDArray::MakeView(rRows.Dtype(), want,
                                      const_cast<std::byte*>(rRows.Data()) + r * row_bytes));
                mRow += want[0];
            }
            Advance();
        });
    }
};

BlockWriter::BlockWriter(const std::string& rPath, const std::string& rFormat,
                         BlockWriterHeader Header, const BlockWriterOptions& rOptions)
    : mImpl(std::make_unique<Impl>(std::move(Header))) {
    const std::string format = resolve_write_format(rPath, rFormat);
    detail::provenance_begin_write();
    mImpl->mpSink = bw_make_sink(rPath, format, mImpl->mShell, rOptions);
    mImpl->Step([&] {
        mImpl->mpSink->Begin(mImpl->mSlots[0]);
        mImpl->Advance();
    });
}

BlockWriter::~BlockWriter() = default;
BlockWriter::BlockWriter(BlockWriter&&) noexcept = default;
BlockWriter& BlockWriter::operator=(BlockWriter&&) noexcept = default;

void BlockWriter::WritePoints(const NDArray& rRows) {
    mImpl->Write(BlockSlot::Kind::Points, 0, 0, rRows);
}

void BlockWriter::WriteCells(std::size_t Block, const NDArray& rRows) {
    if (Block >= mImpl->mShell.NumCellBlocks())
        bw_fail("no cell block " + std::to_string(Block) + " is declared");
    mImpl->Write(BlockSlot::Kind::Cells, 0, Block, rRows);
}

void BlockWriter::WritePointData(const std::string& rName, const NDArray& rRows) {
    const auto& arrays = mImpl->mShell.Header().mPointData;
    const std::size_t a = detail::bw_find(arrays, rName);
    if (a == arrays.size())
        bw_fail("no point_data '" + rName + "' is declared");
    mImpl->Write(BlockSlot::Kind::PointData, a, 0, rRows);
}

void BlockWriter::WriteCellData(const std::string& rName, std::size_t Block, const NDArray& rRows) {
    const auto& arrays = mImpl->mShell.Header().mCellData;
    const std::size_t a = detail::bw_find(arrays, rName);
    if (a == arrays.size())
        bw_fail("no cell_data '" + rName + "' is declared");
    if (Block >= mImpl->mShell.NumCellBlocks())
        bw_fail("no cell block " + std::to_string(Block) + " is declared");
    mImpl->Write(BlockSlot::Kind::CellData, a, Block, rRows);
}

void BlockWriter::Finish() {
    if (mImpl->mFinished)
        return;
    mImpl->Check();
    if (mImpl->mSlot < mImpl->mSlots.size()) {
        const BlockSlot& slot = mImpl->mSlots[mImpl->mSlot];
        bw_fail("not complete: " + bw_slot_name(mImpl->mShell, slot) + " stop at row " +
                std::to_string(mImpl->mRow) + " of " + std::to_string(slot.mNumRows));
    }
    mImpl->Step([&] { mImpl->mpSink->Finish(); });
    mImpl->mFinished = true;
    mImpl->mpSink.reset();
}

bool BlockWriter::Finished() const {
    return mImpl && mImpl->mFinished;
}

void BlockWriter::Abandon() noexcept {
    if (mImpl)
        mImpl->Abandon();
}

bool BlockWriter::Supports(const std::string& rFormat) {
    return rFormat == "vtkhdf" || rFormat == "vtu" || rFormat == "xdmf" || rFormat == "exodus";
}

}  // namespace meshioplusplus
