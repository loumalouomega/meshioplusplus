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
 * @file formats/block_writer.hpp
 * @brief Writes one mesh a slice at a time, without ever holding it whole.
 *
 * Every other writer takes a finished `Mesh`. `BlockWriter` takes the counts,
 * types and dtypes first (`BlockWriterHeader`) and the values afterwards, in
 * slices of any size, so a generator, an out-of-core builder or a rank gathering
 * a distributed mesh writes a file far larger than its memory. The formats are
 * `vtkhdf`, `vtu` (raw appended data), `xdmf` and `exodus`.
 *
 * ### The order
 *
 * The slices come in the file's order: the points, the cells block by block, the
 * point data name by name, then the cell data name by name, each name's blocks in
 * turn. Names go in sorted order whatever order the header lists them in, the
 * order in which a `Mesh` iterates its data. Any other call throws a `WriteError`
 * that says what comes next, and changes nothing.
 *
 * ### The bytes
 *
 * A `vtkhdf`, `vtu` or `xdmf` file is byte for byte the one the whole-mesh
 * writer makes of the same mesh (`write_vtkhdf`, `write_vtu_appended`,
 * `write_xdmf`), however it was sliced. An `exodus` file holds the same
 * dimensions, attributes and variables as `write_exodus`'s, but netCDF places
 * them in the file in another order, since all of them are defined first.
 *
 * ### Memory
 *
 * Beside the slice it is given, a writer holds conversion windows of 8 MiB, the
 * compressed blocks of the slice, and the header's regions and field data. A
 * compressed `vtu` first spools its payload to `<path>.appended`, because the XML
 * that comes before it names every array's offset; nothing else uses a temporary.
 */

// System includes
#include <cstddef>
#include <memory>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/detail/vtu_binary.hpp"
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/ndarray.hpp"
#include "meshioplusplus/region.hpp"

namespace meshioplusplus {

/// One cell block of a `BlockWriterHeader`.
struct BlockWriterBlock {
    /// A cell type with a fixed node count (`"tetra"`, `"hexahedron20"`, ...).
    std::string mType;
    std::size_t mNumCells = 0;
    /// The integer dtype of the connectivity slices.
    DType mDtype = DType::Int64;
};

/// One point or cell data array of a `BlockWriterHeader`.
struct BlockWriterArray {
    std::string mName;
    DType mDtype = DType::Float64;
    /// The shape of one row: empty for a scalar, `{3}` for a vector.
    std::vector<std::size_t> mRowShape;
};

/// What a file will hold, declared before any of it is written.
struct BlockWriterHeader {
    std::size_t mNumPoints = 0;
    /// Coordinates per point, 1 to 3.
    std::size_t mPointDim = 3;
    /// `Float32` or `Float64`.
    DType mPointDtype = DType::Float64;
    std::vector<BlockWriterBlock> mBlocks;
    std::vector<BlockWriterArray> mPointData;
    /// Every array covers every block.
    std::vector<BlockWriterArray> mCellData;
    /// Named groups, their entries numbered as `Region` numbers them.
    std::vector<Region> mRegions;
    std::vector<std::pair<std::string, NDArray>> mFieldData;
};

/// How a `BlockWriter` stores the values. An option another format than the
/// one written takes is refused, never ignored.
struct BlockWriterOptions {
    /// `mGzipLevel`'s "whatever the format's own writer does by default".
    static constexpr int kDefaultGzip = -2;

    /// `vtu` only: the block compression of the appended arrays.
    detail::VtkCodec mCodec = detail::VtkCodec::None;
    /// `vtkhdf` and `xdmf` (HDF) only: a deflate level of 0 to 9, or -1 for none.
    int mGzipLevel = kDefaultGzip;
    /// `xdmf` only: `"HDF"` (the default when empty) or `"Binary"`.
    std::string mDataFormat;
};

/**
 * @brief Writes a mesh whose arrays arrive in slices (see the file comment).
 *
 * @code
 * BlockWriterHeader header;
 * header.mNumPoints = n_points;
 * header.mBlocks = {{"tetra", n_cells}};
 * BlockWriter writer("large.vtkhdf", "", header);
 * while (points_left())
 *     writer.WritePoints(next_points());
 * while (cells_left())
 *     writer.WriteCells(0, next_cells());
 * writer.Finish();
 * @endcode
 *
 * Move-only. Destroying a writer that was not finished removes the partial files.
 */
class MESHIOPLUSPLUS_API BlockWriter {
public:
    /**
     * @brief Checks the header and creates the file.
     * @param rPath the file to write.
     * @param rFormat `vtkhdf`, `vtu`, `xdmf` or `exodus`; empty for the
     *        extension's.
     * @throws WriteError if the format cannot be written in slices, the header
     *         or an option is not valid for it, or the file cannot be created.
     */
    BlockWriter(const std::string& rPath, const std::string& rFormat, BlockWriterHeader Header,
                const BlockWriterOptions& rOptions = {});
    ~BlockWriter();
    BlockWriter(BlockWriter&&) noexcept;
    BlockWriter& operator=(BlockWriter&&) noexcept;

    /// The next points: `(n, mPointDim)` of the declared dtype.
    void WritePoints(const NDArray& rRows);
    /// The next cells of a block: `(n, nodes per cell)` point indices.
    void WriteCells(std::size_t Block, const NDArray& rRows);
    /// The next rows of a point data array.
    void WritePointData(const std::string& rName, const NDArray& rRows);
    /// The next rows of a cell data array on one block.
    void WriteCellData(const std::string& rName, std::size_t Block, const NDArray& rRows);

    /// Completes the file. Throws a `WriteError` naming what is still missing,
    /// after which the missing rows can be written and `Finish` called again.
    void Finish();
    bool Finished() const;
    /// Gives the file up now, removing what was written of it. Safe to repeat.
    void Abandon() noexcept;

    /// Whether @p rFormat (a resolved name) is one this class writes.
    static bool Supports(const std::string& rFormat);

private:
    struct Impl;
    std::unique_ptr<Impl> mImpl;
};

}  // namespace meshioplusplus
