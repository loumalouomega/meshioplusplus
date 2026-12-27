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

#pragma once

/**
 * @file detail/block_sink.hpp
 * @brief What `BlockWriter` and the formats behind it share: the declared
 * mesh as a shell, and the sink that takes its rows.
 *
 * A **core-private** header (the `slot_runs.hpp` precedent).
 *
 * `BlockShell` answers what a format writer asks of a `Mesh` while it writes
 * everything but the values: counts, types, names, dtypes and shapes, regions
 * and field data. The writers are templates over the mesh they are given, so
 * one body emits the XML of a VTU or the variables of an Exodus file for both,
 * and the two cannot drift. The arrays a shell hands out are views of the right
 * shape on no values: `is_declared_only` tells them from real ones, and nothing
 * may read them.
 */

// System includes
#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/detail/cell_index.hpp"
#include "meshioplusplus/formats/block_writer.hpp"
#include "meshioplusplus/ndarray.hpp"
#include "meshioplusplus/region.hpp"

namespace meshioplusplus::detail {

/// What every declared array points at.
inline std::byte* declared_only_tag() {
    static std::byte tag{0};
    return &tag;
}

/// An array of a dtype and shape whose values are still to come.
inline NDArray declared_array(DType Dt, std::vector<std::size_t> Shape) {
    return NDArray::MakeView(Dt, std::move(Shape), declared_only_tag());
}

inline bool is_declared_only(const NDArray& rArray) {
    return rArray.Data() == declared_only_tag();
}

/// `{Rows, rRow...}`.
inline std::vector<std::size_t> with_rows(std::size_t Rows, const std::vector<std::size_t>& rRow) {
    std::vector<std::size_t> shape{Rows};
    shape.insert(shape.end(), rRow.begin(), rRow.end());
    return shape;
}

/// The mesh a checked `BlockWriterHeader` declares: names sorted, regions
/// canonical and ordered, every block of a fixed node count.
class BlockShell {
public:
    /// One block, with the members of the backends' cell views that a writer
    /// names; a declared block is never ragged.
    struct CellView {
        const BlockWriterBlock* mpBlock;
        const NDArray* mpConn;
        const std::string& Type() const { return mpBlock->mType; }
        std::size_t NumCells() const { return mpBlock->mNumCells; }
        std::size_t NodesPerCell() const { return mpConn->Shape()[1]; }
        const NDArray& Conn() const { return *mpConn; }
        bool IsRagged() const { return false; }
        bool IsPolyhedron() const { return false; }
        std::size_t RowSize(std::size_t) const { return 0; }
        const std::int64_t* Row(std::size_t) const { return nullptr; }
        std::size_t NumFaces(std::size_t) const { return 0; }
        std::pair<const std::int64_t*, std::size_t> Face(std::size_t, std::size_t) const {
            return {nullptr, 0};
        }
    };

    /// Checks and orders @p Header; throws a `WriteError` naming what is wrong.
    explicit BlockShell(BlockWriterHeader Header);

    const BlockWriterHeader& Header() const { return mHeader; }

    std::size_t NumPoints() const { return mHeader.mNumPoints; }
    std::size_t PointDim() const { return mHeader.mPointDim; }
    const NDArray& Points() const { return mPoints; }

    std::size_t NumCellBlocks() const { return mHeader.mBlocks.size(); }
    CellView Cells(std::size_t Block) const { return {&mHeader.mBlocks[Block], &mConn[Block]}; }
    std::vector<CellView> CellRange() const;

    std::size_t NumPointData() const { return mHeader.mPointData.size(); }
    std::vector<std::string> PointDataNames() const;
    bool HasPointData(const std::string& rName) const;
    const NDArray& PointData(const std::string& rName) const;

    std::size_t NumCellData() const { return mHeader.mCellData.size(); }
    std::vector<std::string> CellDataNames() const;
    bool HasCellData(const std::string& rName) const;
    std::size_t CellDataNumBlocks(const std::string&) const { return NumCellBlocks(); }
    const NDArray& CellData(const std::string& rName, std::size_t Block) const;

    std::vector<std::string> FieldDataNames() const;
    bool HasFieldData(const std::string& rName) const;
    const NDArray& FieldData(const std::string& rName) const;

    std::size_t NumRegions() const { return mRegions.Size(); }
    const meshioplusplus::Region& Region(std::size_t Index) const { return mRegions.At(Index); }

private:
    BlockWriterHeader mHeader;
    RegionList mRegions;
    NDArray mPoints;
    std::vector<NDArray> mConn, mPointData;
    std::vector<std::vector<NDArray>> mCellData;  ///< by array, then block
};

inline std::vector<std::int64_t> block_bases(const BlockShell& rShell) {
    std::vector<std::int64_t> bases{0};
    for (const BlockWriterBlock& r_block : rShell.Header().mBlocks)
        bases.push_back(bases.back() + static_cast<std::int64_t>(r_block.mNumCells));
    return bases;
}

/// `vtk_xml_header_bytes(const Mesh&)` of a declared mesh.
std::size_t vtk_xml_header_bytes(const BlockShell& rShell);

/// `regions_to_field_arrays(const Mesh&, nullptr)` of a declared mesh.
std::vector<std::pair<std::string, NDArray>> regions_to_field_arrays(const BlockShell& rShell);

/// A run of rows `BlockWriter` asks for: the points, one block's cells, a point
/// data array, or a cell data array on one block.
struct BlockSlot {
    enum class Kind { Points, Cells, PointData, CellData };
    Kind mKind = Kind::Points;
    std::size_t mArray = 0;  ///< into the shell's point or cell data
    std::size_t mBlock = 0;
    std::size_t mNumRows = 0;
};

/**
 * @brief The format behind a `BlockWriter`.
 *
 * Every slot is begun, written and ended once, in order; one without rows is
 * begun and ended all the same. `Write` gets rows already checked against the
 * shell and cut to `kBlockWindowBytes`, but for a single row larger than that.
 */
class BlockSink {
public:
    virtual ~BlockSink() = default;
    virtual void Begin(const BlockSlot&) {}
    virtual void Write(const BlockSlot& rSlot, const NDArray& rRows) = 0;
    virtual void End(const BlockSlot&) {}
    /// Completes and closes the file.
    virtual void Finish() = 0;
    /// Closes every file and removes them.
    virtual void Abandon() noexcept = 0;
};

inline constexpr std::size_t kBlockWindowBytes = std::size_t{8} << 20;

std::unique_ptr<BlockSink> make_vtu_block_sink(const std::string& rPath, const BlockShell& rShell,
                                               VtkCodec Codec);
std::unique_ptr<BlockSink> make_xdmf_block_sink(const std::string& rPath, const BlockShell& rShell,
                                                const std::string& rDataFormat, int GzipLevel);
#ifdef MESHIOPLUSPLUS_HAS_HDF5
std::unique_ptr<BlockSink> make_vtkhdf_block_sink(const std::string& rPath,
                                                  const BlockShell& rShell, int GzipLevel);
#endif
#ifdef MESHIOPLUSPLUS_HAS_NETCDF
std::unique_ptr<BlockSink> make_exodus_block_sink(const std::string& rPath,
                                                  const BlockShell& rShell);
#endif

}  // namespace meshioplusplus::detail
