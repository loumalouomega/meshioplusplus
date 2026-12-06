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

// System includes
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/operations/merge_partitions.hpp"
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/detail/subset.hpp"
#include "../detail/ghost_names.hpp"
#include "../detail/merge_by_global_id.hpp"
#include "../detail/typed_view.hpp"

namespace meshioplusplus {

namespace {

/** @brief Whether a cell array is one block-aligned row per cell. */
bool mpart_cell_aligned(const Mesh& rMesh, const char* pName) {
    if (!rMesh.HasCellData(pName) || rMesh.CellDataNumBlocks(pName) != rMesh.NumCellBlocks())
        return false;
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b)
        if (rMesh.CellData(pName, b).Size() != rMesh.Cells(b).NumCells())
            return false;
    return true;
}

/** @brief Per block, the rows a piece owns (all of them without a ghost tag). */
std::vector<std::vector<std::int64_t>> mpart_owned_rows(const Mesh& rPiece, bool DropGhosts,
                                                        std::int64_t& rNumGhost) {
    const std::size_t nblocks = rPiece.NumCellBlocks();
    std::vector<std::vector<std::int64_t>> kept(nblocks);
    const bool by_depth = DropGhosts && mpart_cell_aligned(rPiece, detail::kPartitionGhost);
    const bool by_vtk =
        DropGhosts && !by_depth && mpart_cell_aligned(rPiece, detail::kVtkGhostType);
    for (std::size_t b = 0; b < nblocks; ++b) {
        const std::size_t n = rPiece.Cells(b).NumCells();
        kept[b].reserve(n);
        if (by_depth) {
            const detail::Int64View depth(rPiece.CellData(detail::kPartitionGhost, b));
            for (std::size_t r = 0; r < n; ++r)
                if (depth[r] == 0)
                    kept[b].push_back(static_cast<std::int64_t>(r));
        } else if (by_vtk) {
            const detail::Int64View flags(rPiece.CellData(detail::kVtkGhostType, b));
            for (std::size_t r = 0; r < n; ++r)
                if ((flags[r] & detail::kVtkDuplicateCell) == 0)
                    kept[b].push_back(static_cast<std::int64_t>(r));
        } else {
            for (std::size_t r = 0; r < n; ++r)
                kept[b].push_back(static_cast<std::int64_t>(r));
        }
        rNumGhost += static_cast<std::int64_t>(n - kept[b].size());
    }
    return kept;
}

/** @brief A 0-based original-id array as the 1-based global ids it stands
 *         for, shifted by `Base` (a block's first global cell index). */
NDArray mpart_plus_one(const NDArray& rIds, std::int64_t Base = 0) {
    const detail::Int64View v(rIds);
    NDArray out(DType::Int64, {rIds.Size()});
    std::int64_t* dst = out.As<std::int64_t>();
    for (std::size_t i = 0; i < rIds.Size(); ++i)
        dst[i] = Base + v[i] + 1;
    return out;
}

/** @brief Whether a piece falls back on `partition:original_cell_id`. */
bool mpart_uses_original_cells(const Mesh& rPiece) {
    return !rPiece.HasCellData(detail::kGlobalCellId) &&
           mpart_cell_aligned(rPiece, detail::kPartitionOriginalCellId);
}

/**
 * @brief The block bases that make `partition:original_cell_id` global.
 *
 * Those ids are local to their block (`partition` keeps the input's blocks 1:1
 * in every piece), so block `b`'s ids are offset by the cells of the blocks
 * before it: block `b` of the source held the largest id any piece holds in
 * it, plus one, since every source cell lands in some piece. Empty when no
 * piece falls back on them; the pieces that do must share one block structure.
 */
std::vector<std::int64_t> mpart_cell_bases(const std::vector<const Mesh*>& rPieces) {
    const Mesh* p_first = nullptr;
    std::vector<std::int64_t> sizes;
    for (const Mesh* p_piece : rPieces) {
        if (!mpart_uses_original_cells(*p_piece))
            continue;
        const std::size_t nblocks = p_piece->NumCellBlocks();
        if (p_first == nullptr) {
            p_first = p_piece;
            sizes.assign(nblocks, 0);
        } else {
            bool same = nblocks == p_first->NumCellBlocks();
            for (std::size_t b = 0; same && b < nblocks; ++b)
                same = p_piece->Cells(b).Type() == p_first->Cells(b).Type();
            if (!same)
                throw std::invalid_argument(
                    "merge_partitions: the pieces' partition:original_cell_id are local to "
                    "their cell blocks, so the pieces need one block structure (the one "
                    "partition gives them); give them global:cell_id instead");
        }
        for (std::size_t b = 0; b < nblocks; ++b) {
            const NDArray& r_ids = p_piece->CellData(detail::kPartitionOriginalCellId, b);
            const detail::Int64View ids(r_ids);
            for (std::size_t r = 0; r < r_ids.Size(); ++r)
                sizes[b] = std::max(sizes[b], ids[r] + 1);
        }
    }
    std::vector<std::int64_t> bases(sizes.size(), 0);
    for (std::size_t b = 1; b < sizes.size(); ++b)
        bases[b] = bases[b - 1] + sizes[b - 1];
    return bases;
}

/** @brief The arrays that describe one piece and mean nothing once merged. */
bool mpart_is_per_piece(const std::string& rName) {
    return rName == detail::kPartitionGhost || rName == detail::kPartitionOwner ||
           rName == detail::kPartitionPart || rName == detail::kVtkGhostType ||
           rName == detail::kPartitionOriginalPointId || rName == detail::kPartitionOriginalCellId;
}

/** @brief One piece ready for `merge_by_global_id`: owned cells, global ids,
 *         no per-piece arrays. */
Mesh mpart_prepare(const Mesh& rPiece, bool DropGhosts, const std::vector<std::int64_t>& rCellBases,
                   std::int64_t& rNumGhost) {
    std::int64_t ghosts = 0;
    const auto kept = mpart_owned_rows(rPiece, DropGhosts, ghosts);
    rNumGhost += ghosts;
    detail::SubsetResult sub;
    if (ghosts > 0)
        sub = detail::build_cell_subset(rPiece, kept, "", "", false, "merge_partitions");
    const Mesh& r_base = ghosts > 0 ? sub.mMesh : rPiece;

    // partition(..., record_ids=True)'s 0-based ids stand in for the global ids
    // a file would carry, read before the per-piece arrays are dropped.
    const bool point_ids =
        !r_base.HasPointData(detail::kGlobalNodeId) &&
        r_base.HasPointData(detail::kPartitionOriginalPointId) &&
        r_base.PointData(detail::kPartitionOriginalPointId).Size() == r_base.NumPoints();
    const bool cell_ids = mpart_uses_original_cells(r_base);

    Mesh out =
        detail::clone_mesh(r_base, [](DataLocation Where, const std::string& rName, std::string&) {
            return Where == DataLocation::Field || !mpart_is_per_piece(rName);
        });
    if (point_ids)
        out.AddPointData(detail::kGlobalNodeId,
                         mpart_plus_one(r_base.PointData(detail::kPartitionOriginalPointId)));
    if (cell_ids) {
        std::vector<NDArray> blocks;
        blocks.reserve(r_base.NumCellBlocks());
        for (std::size_t b = 0; b < r_base.NumCellBlocks(); ++b)
            blocks.push_back(mpart_plus_one(r_base.CellData(detail::kPartitionOriginalCellId, b),
                                            rCellBases[b]));
        out.AddCellData(detail::kGlobalCellId, std::move(blocks));
    }
    return out;
}

}  // namespace

MergePartitionsResult merge_partitions(const std::vector<const Mesh*>& rPieces,
                                       const MergePartitionsOptions& rOptions) {
    if (rPieces.empty())
        throw std::invalid_argument("merge_partitions: need at least one piece");
    for (std::size_t p = 0; p < rPieces.size(); ++p)
        if (rPieces[p] == nullptr)
            throw std::invalid_argument("merge_partitions: piece " + std::to_string(p) +
                                        " is null");
    const std::vector<std::int64_t> cell_bases = mpart_cell_bases(rPieces);
    MergePartitionsResult result;
    std::vector<Mesh> prepared;
    prepared.reserve(rPieces.size());
    for (const Mesh* p_piece : rPieces)
        prepared.push_back(
            mpart_prepare(*p_piece, rOptions.mDropGhosts, cell_bases, result.mNumGhostCells));
    result.mNumPieces = static_cast<std::int64_t>(rPieces.size());
    result.mMesh = detail::merge_by_global_id(prepared, "merge_partitions");
    return result;
}

}  // namespace meshioplusplus
