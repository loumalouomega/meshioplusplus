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
#include <vector>

#include "meshioplusplus/detail/data_ops.hpp"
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
                const auto* pRow = rBlock.Row(r);
                rows[r].assign(pRow, pRow + rBlock.RowSize(r));
            }
            rOut.AddPolygonBlock(rBlock.Type(), rows);
        }
    } else {
        rOut.AddCellBlock(rBlock.Type(), data_owned_copy(rBlock.Conn()));
    }
}

/// Remap a ``RegionKind::Point`` region through ``rInverse`` (old point index
/// -> new index, or -1 if dropped), preserving name, dim, tag, entry order,
/// and empty regions.
inline Region remap_point_region_inverse(const Region& rRegion,
                                         const std::vector<std::int64_t>& rInverse) {
    const std::size_t n = rInverse.size();
    std::vector<std::int64_t> mapped;
    const std::int64_t* pEntries = rRegion.Entries();
    for (std::size_t e = 0; e < rRegion.NumEntries(); ++e) {
        const std::int64_t p = pEntries[e];
        if (p >= 0 && static_cast<std::size_t>(p) < n &&
            rInverse[static_cast<std::size_t>(p)] >= 0) {
            mapped.push_back(rInverse[static_cast<std::size_t>(p)]);
        }
    }
    NDArray arr = NDArray::Uninit(DType::Int64, {mapped.size()});
    std::copy(mapped.begin(), mapped.end(), arr.As<std::int64_t>());
    return Region(rRegion.mName, RegionKind::Point, rRegion.mDim, rRegion.mTag, std::move(arr));
}

}  // namespace meshioplusplus::detail
