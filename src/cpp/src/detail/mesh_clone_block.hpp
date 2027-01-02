#pragma once

/**
 * @file detail/mesh_clone_block.hpp
 * @brief Core-private helpers to copy one cell block (including ragged
 * polygons/polyhedra) and remap a point region through an inverse index map
 * (roadmap 3.31).
 */

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/detail/subset.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/region.hpp"

namespace meshioplusplus::detail {

/// Append an owned copy of one cell block (dense, ragged polygon, or ragged
/// polyhedron) to ``rOut``, preserving row order and face winding.
template <typename TBlockView>
inline void append_cell_block_copy(Mesh& rOut, const TBlockView& rBlock) {
    if (rBlock.IsRagged()) {
        if (rBlock.IsPolyhedron()) {
            std::vector<std::vector<std::vector<std::int64_t>>> cells(rBlock.NumCells());
            for (std::size_t r = 0; r < rBlock.NumCells(); ++r) {
                cells[r].resize(rBlock.NumFaces(r));
                for (std::size_t f = 0; f < rBlock.NumFaces(r); ++f) {
                    const auto face = rBlock.Face(r, f);
                    cells[r][f].assign(face.first, face.first + face.second);
                }
            }
            rOut.AddPolyhedronBlock(rBlock.Type(), cells);
        } else {
            std::vector<std::vector<std::int64_t>> rows(rBlock.NumCells());
            for (std::size_t r = 0; r < rBlock.NumCells(); ++r) {
                const auto* row = rBlock.Row(r);
                rows[r].assign(row, row + rBlock.RowSize(r));
            }
            rOut.AddPolygonBlock(rBlock.Type(), rows);
        }
    } else {
        rOut.AddCellBlock(rBlock.Type(), data_owned_copy(rBlock.Conn()));
    }
}

/// Append the cells @p rRows of one cell block (dense, ragged polygon, or ragged polyhedron) to
/// ``rOut`` as a block of its own, in that order.
template <typename TBlockView>
inline void append_cell_block_rows(Mesh& rOut, const TBlockView& rBlock,
                                   const std::vector<std::int64_t>& rRows) {
    if (!rBlock.IsRagged()) {
        rOut.AddCellBlock(rBlock.Type(), subset_gather_rows(rBlock.Conn(), rRows));
        return;
    }
    std::vector<std::int64_t> flat, row_offsets{0}, face_offsets{0};
    const auto append = [&](const std::int64_t* pNodes, std::size_t Count) {
        flat.insert(flat.end(), pNodes, pNodes + Count);
        row_offsets.push_back(static_cast<std::int64_t>(flat.size()));
    };
    for (const std::int64_t r : rRows) {
        const auto cell = static_cast<std::size_t>(r);
        if (!rBlock.IsPolyhedron()) {
            append(rBlock.Row(cell), rBlock.RowSize(cell));
            continue;
        }
        for (std::size_t f = 0; f < rBlock.NumFaces(cell); ++f) {
            const auto [p_nodes, count] = rBlock.Face(cell, f);
            append(p_nodes, count);
        }
        face_offsets.push_back(static_cast<std::int64_t>(row_offsets.size()) - 1);
    }
    if (rBlock.IsPolyhedron())
        rOut.AddPolyhedronBlock(rBlock.Type(), std::move(flat), std::move(row_offsets),
                                std::move(face_offsets));
    else
        rOut.AddPolygonBlock(rBlock.Type(), std::move(flat), std::move(row_offsets));
}

/// Remap a ``RegionKind::Point`` region through ``rInverse`` (old point index
/// -> new index, or -1 if dropped), preserving name, dim, tag, entry order,
/// and empty regions.
inline Region remap_point_region_inverse(const Region& rRegion,
                                         const std::vector<std::int64_t>& rInverse) {
    const std::size_t n = rInverse.size();
    std::vector<std::int64_t> mapped;
    const std::int64_t* entries = rRegion.Entries();
    for (std::size_t e = 0; e < rRegion.NumEntries(); ++e) {
        const std::int64_t p = entries[e];
        if (p >= 0 && static_cast<std::size_t>(p) < n &&
            rInverse[static_cast<std::size_t>(p)] >= 0) {
            mapped.push_back(rInverse[static_cast<std::size_t>(p)]);
        }
    }
    NDArray arr = NDArray::Uninit(DType::Int64, {mapped.size()});
    std::copy(mapped.begin(), mapped.end(), arr.As<std::int64_t>());
    return {rRegion.mName, RegionKind::Point, rRegion.mDim, rRegion.mTag, std::move(arr)};
}

}  // namespace meshioplusplus::detail
