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
 * @file detail/hdf5_row_stream.hpp
 * @brief One HDF5 dataset of a known shape, written a slice of rows at a time.
 *
 * A **core-private** header (the `slot_runs.hpp` precedent).
 */

#ifdef MESHIOPLUSPLUS_HAS_HDF5

// System includes
#include <cstddef>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/detail/hdf5_util.hpp"
#include "meshioplusplus/ndarray.hpp"

namespace meshioplusplus::h5 {

/**
 * @brief `write_dataset` for an array that is never whole: the dataset has the
 * layout `write_dataset` gives it, and holds the same bytes at the same place
 * whatever the slices. A gzip dataset keeps the rows of a chunk that is not
 * full yet (about 1 MiB) and compresses the full ones in parallel.
 */
class RowStream {
public:
    RowStream() = default;
    /// Creates the dataset; `GzipLevel` as `write_dataset`'s.
    RowStream(hid_t Loc, const std::string& rName, DType Dt, const std::vector<std::size_t>& rShape,
              int GzipLevel);
    /// The next rows, as contiguous values of the dataset's dtype.
    void Append(const void* pRows, std::size_t NumRows);
    /// Writes what is pending and closes the dataset. Every row must be in.
    void Finish();

private:
    void WriteRows(const void* pRows, hsize_t NumRows);

    Hid mDataset;
    std::string mName;
    DType mDtype = DType::Float64;
    std::vector<hsize_t> mDims;
    std::size_t mRowBytes = 0;
    hsize_t mChunkRows = 0;           ///< 0: not chunked
    [[maybe_unused]] int mGzip = -1;  ///< read only with parallel deflate
    hsize_t mRow = 0;                 ///< rows in the dataset
    std::vector<std::byte> mPending;
};

}  // namespace meshioplusplus::h5

#endif  // MESHIOPLUSPLUS_HAS_HDF5
