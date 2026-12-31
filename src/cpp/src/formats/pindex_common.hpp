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
//
#pragma once

/**
 * @file formats/pindex_common.hpp
 * @brief Machinery shared by the ParaView index formats `.pvtu`, `.pvtp` and
 * `.pvd`: resolving a piece path, reading and merging pieces, dropping ghost
 * cells, and summarizing pieces' metadata.
 *
 * A **format-private** header (the `formats/gid_common.hpp` precedent): it sits
 * beside the `.cpp` files because nothing outside these formats needs it and no
 * installed header may name it. Its functions are in a *named* namespace
 * (`pidx`), not an anonymous one, because the amalgamation concatenates every
 * `.cpp` under `src/cpp/src` into one translation unit, and the amalgamator
 * inlines a quoted include exactly once.
 */

// System includes
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <map>
#include <tuple>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "../detail/text_utils.hpp"
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/detail/vtk_xml.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/pvtp.hpp"
#include "meshioplusplus/formats/pvtu.hpp"
#include "meshioplusplus/formats/vti.hpp"
#include "meshioplusplus/formats/vtm.hpp"
#include "meshioplusplus/formats/vtp.hpp"
#include "meshioplusplus/formats/vtpc.hpp"
#include "meshioplusplus/formats/vtpd.hpp"
#include "meshioplusplus/formats/vtr.hpp"
#include "meshioplusplus/formats/vts.hpp"
#include "meshioplusplus/formats/vtu.hpp"
#include "meshioplusplus/operations/crop.hpp"
#include "meshioplusplus/detail/region_remap.hpp"
#include "meshioplusplus/operations/merge.hpp"
#include "meshioplusplus/region.hpp"
#include "../detail/ghost_names.hpp"

namespace meshioplusplus {
namespace pidx {

namespace fs = std::filesystem;

/// VTK's ghost vocabulary (`vtkDataSetAttributes`) and the name `partition`
/// tags its halo layers with; the names live in `detail/ghost_names.hpp`.
inline constexpr const char* kGhostName = detail::kVtkGhostType;
inline constexpr const char* kPartitionGhost = detail::kPartitionGhost;

/**
 * Where a piece named by @p rFile lives: resolved against the index's own
 * directory; an absolute path is used as written. There is deliberately no
 * search for the file elsewhere -- an absolute path from another machine that
 * does not exist here is an error naming the attribute and the index, because a
 * fallback could read the wrong file.
 */
inline fs::path resolve_path(const std::string& rIndexPath, const std::string& rFile,
                             const std::string& rFormat, const char* pAttr) {
    if (rFile.empty())
        throw ReadError("meshio++: " + rFormat + ": an entry is missing its '" + pAttr +
                        "' attribute: " + rIndexPath);
    const fs::path file(rFile);
    const fs::path base = fs::path(rIndexPath).parent_path();
    const fs::path path = file.is_absolute() || base.empty() ? file : base / file;
    std::error_code ec;
    if (!fs::exists(path, ec))
        throw ReadError("meshio++: " + rFormat + ": piece file '" + rFile + "' (" + pAttr +
                        "=) named by " + rIndexPath + " does not exist (looked for " +
                        path.string() +
                        "); a relative path is resolved against the index's own directory and an "
                        "absolute path is not searched for elsewhere");
    return path;
}

/// `<stem>_0000<ext>` ... zero-padded to `max(4, digits(count - 1))`, the width
/// `{step}` patterns use.
inline std::vector<std::string> piece_names(const std::string& rStem, std::size_t Count,
                                            const std::string& rExt) {
    std::size_t width = 4;
    if (Count > 1)
        width = std::max<std::size_t>(width, std::to_string(Count - 1).size());
    std::vector<std::string> names;
    names.reserve(Count);
    for (std::size_t i = 0; i < Count; ++i) {
        std::string idx = std::to_string(i);
        names.push_back(rStem + "_" + std::string(width - idx.size(), '0') + idx + rExt);
    }
    return names;
}

/// The options handed to a piece's own reader: the narrowing options apply, but
/// the index's step and piece selectors were consumed by the index itself.
inline ReadOptions child_options(const ReadOptions& rOpts) {
    ReadOptions child = rOpts;
    child.mTimeStep = 0;
    child.mPiece = 0;
    child.mPieceSet = false;
    return child;
}

/// A mesh with no points and no cells: what an index naming no piece reads as.
inline Mesh empty_mesh() {
    Mesh empty;
    empty.AssignPoints(NDArray::Uninit(DType::Float64, {0, 3}));
    return empty;
}

/// What an index may name. Only a `.pvd` names another index, and no index names a
/// `.pvd`, so no cycle is expressible.
enum class Children {
    Unstructured,  ///< `.pvtu`, `.pvtp`: `.vtu` and `.vtp`
    Serial,        ///< `.vtpd`, `.vtpc`: every serial VTK XML file
    Any            ///< `.pvd`: those and every other index
};

[[noreturn]] inline void refuse_child(const fs::path& rPath, Children Allowed) {
    const std::string serial = Allowed == Children::Unstructured ? "" : "/.vti/.vtr/.vts";
    const std::string any = Allowed == Children::Any ? "/.vtm/.vtpd/.vtpc/.pvtu/.pvtp" : "";
    throw ReadError("meshio++: unsupported piece '" + rPath.string() + "': only .vtu/.vtp" +
                    serial + any + " pieces are read");
}

/// Read one piece with the reader for its extension.
inline Mesh read_child(const fs::path& rPath, const ReadOptions& rOpts, Children Allowed) {
    const std::string ext = rPath.extension().string();
    const ReadOptions child = child_options(rOpts);
    if (ext == ".vtu")
        return read_vtu(rPath.string(), child);
    if (ext == ".vtp")
        return read_vtp(rPath.string(), child);
    if (Allowed != Children::Unstructured) {
        if (ext == ".vti")
            return read_vti(rPath.string(), child);
        if (ext == ".vtr")
            return read_vtr(rPath.string(), child);
        if (ext == ".vts")
            return read_vts(rPath.string(), child);
    }
    if (Allowed == Children::Any) {
        if (ext == ".vtm")
            return read_vtm(rPath.string(), child);
        if (ext == ".vtpd")
            return read_vtpd(rPath.string(), child);
        if (ext == ".vtpc")
            return read_vtpc(rPath.string(), child);
        if (ext == ".pvtu")
            return read_pvtu(rPath.string(), child);
        if (ext == ".pvtp")
            return read_pvtp(rPath.string(), child);
    }
    refuse_child(rPath, Allowed);
}

inline MeshMetadata read_child_metadata(const fs::path& rPath, const ReadOptions& rOpts,
                                        Children Allowed) {
    const std::string ext = rPath.extension().string();
    const ReadOptions child = child_options(rOpts);
    if (ext == ".vtp")
        return read_vtp_metadata(rPath.string(), child);
    if (ext == ".vtu")
        return read_vtu_metadata(rPath.string(), child);
    if (Allowed != Children::Unstructured) {
        if (ext == ".vti")
            return read_vti_metadata(rPath.string(), child);
        if (ext == ".vtr")
            return read_vtr_metadata(rPath.string(), child);
        if (ext == ".vts")
            return read_vts_metadata(rPath.string(), child);
    }
    if (Allowed == Children::Any) {
        if (ext == ".vtm")
            return read_vtm_metadata(rPath.string(), child);
        if (ext == ".vtpd")
            return read_vtpd_metadata(rPath.string(), child);
        if (ext == ".vtpc")
            return read_vtpc_metadata(rPath.string(), child);
        if (ext == ".pvtu")
            return read_pvtu_metadata(rPath.string(), child);
        if (ext == ".pvtp")
            return read_pvtp_metadata(rPath.string(), child);
    }
    refuse_child(rPath, Allowed);
}

/// Whether every entry of @p rArray is zero (any integer dtype).
inline bool all_zero(const NDArray& rArray) {
    for (const std::int64_t v : detail::vtu_to_int64(rArray))
        if (v != 0)
            return false;
    return true;
}

/**
 * Drop ghost cells (any `vtkGhostType` bit set) and the points only they used,
 * then the now meaningless ghost arrays. A piece with no `vtkGhostType` array is
 * returned unchanged; one with the array but no flagged cell keeps its points
 * and loses only the array. `partition:ghost` and `partition:owner` go too, when
 * the former is all zero.
 */
inline Mesh drop_ghosts(Mesh Piece) {
    if (!Piece.HasCellData(kGhostName))
        return Piece;
    bool any_flagged = false;
    for (std::size_t b = 0; b < Piece.CellDataNumBlocks(kGhostName) && !any_flagged; ++b)
        any_flagged = !all_zero(Piece.CellData(kGhostName, b));

    Mesh kept;
    if (any_flagged)
        kept = crop_predicate(Piece, kGhostName, RefineCompare::Equal, 0.0).mMesh;
    else
        kept = std::move(Piece);

    bool drop_layers = kept.HasCellData(kPartitionGhost);
    for (std::size_t b = 0; drop_layers && b < kept.CellDataNumBlocks(kPartitionGhost); ++b)
        drop_layers = all_zero(kept.CellData(kPartitionGhost, b));
    return detail::clone_mesh(
        kept, [drop_layers](DataLocation Where, const std::string& rName, std::string&) {
            if (Where == DataLocation::Field)
                return true;
            if (rName == kGhostName)
                return false;
            // With the halo gone, partition:owner says only what partition:part
            // does, so it goes with partition:ghost.
            return !(drop_layers && Where == DataLocation::Cell &&
                     (rName == kPartitionGhost || rName == detail::kPartitionOwner));
        });
}

/**
 * `merge()`, except that field data is the union across the inputs instead of being
 * namespaced.
 *
 * Field data belongs to the dataset, not to a piece: a parallel writer repeats it in
 * every piece (or writes it once), so the copies are the same value. `merge` cannot
 * know that -- it renames any key present in more than one input to `0:name`,
 * `1:name` -- which would turn a `TimeValue` every piece carries into keys nothing
 * looks up, and make the metadata (a union of names) disagree with the read. The
 * first piece to carry a name wins.
 */
inline MergeResult merge_keeping_field_data(const std::vector<const Mesh*>& rPieces,
                                            const MergeOptions& rOpts) {
    MergeResult result = merge(rPieces, rOpts);
    bool any_field = false;
    for (const Mesh* pPiece : rPieces)
        any_field = any_field || pPiece->NumFieldData() > 0;
    if (!any_field)
        return result;
    result.mMesh =
        detail::clone_mesh(result.mMesh, [](DataLocation Where, const std::string&, std::string&) {
            return Where != DataLocation::Field;
        });
    for (const Mesh* pPiece : rPieces)
        for (const std::string& name : pPiece->FieldDataNames())
            if (!result.mMesh.HasFieldData(name))
                result.mMesh.AddFieldData(name, detail::data_owned_copy(pPiece->FieldData(name)));
    return result;
}

/// Give the cells of each piece its partition number as `partition:part`, unless a piece
/// brings the array.
inline void tag_partitions(std::vector<Mesh>& rPieces, const std::vector<std::int64_t>& rParts) {
    for (const Mesh& piece : rPieces)
        if (piece.HasCellData(detail::kPartitionPart))
            return;
    for (std::size_t i = 0; i < rPieces.size(); ++i) {
        std::vector<NDArray> part;
        for (const auto cb : rPieces[i].CellRange()) {
            part.emplace_back(DType::Int64, std::vector<std::size_t>{cb.NumCells()});
            std::fill_n(part.back().As<std::int64_t>(), cb.NumCells(), rParts[i]);
        }
        if (!part.empty())
            rPieces[i].AddCellData(detail::kPartitionPart, std::move(part));
    }
}

/// Merge the pieces of one dataset without welding: a region several of them have is one,
/// and a block holds the cells of one of @p BlockGroups (one per piece; default: any).
inline MergeResult merge_shared(std::vector<Mesh> Pieces,
                                std::vector<std::int64_t> BlockGroups = {}) {
    // The pieces of ONE dataset share their named regions (a partitioned
    // "wall" is one wall), so they are carried here and unioned by name
    // rather than left to merge(), which keeps two inputs' same-named regions
    // apart as "0:wall", "1:wall" (v16.27.0).
    std::vector<std::vector<Region>> piece_regions(Pieces.size());
    for (std::size_t m = 0; m < Pieces.size(); ++m) {
        for (std::size_t i = 0; i < Pieces[m].NumRegions(); ++i)
            piece_regions[m].push_back(Pieces[m].Region(i));
        while (Pieces[m].NumRegions() > 0)
            Pieces[m].RemoveRegion(Pieces[m].NumRegions() - 1);
    }

    std::vector<const Mesh*> ptrs;
    ptrs.reserve(Pieces.size());
    for (const Mesh& m : Pieces)
        ptrs.push_back(&m);

    MergeOptions mopts;
    mopts.weld = false;
    mopts.source_tag = false;
    mopts.data_policy = MergeDataPolicy::Fill;
    mopts.block_groups = std::move(BlockGroups);
    MergeResult result = merge_keeping_field_data(ptrs, mopts);

    std::map<std::tuple<int, std::string, int, std::int64_t>, std::vector<std::int64_t>> unions;
    for (std::size_t m = 0; m < Pieces.size(); ++m) {
        detail::RegionRemap rmap;
        rmap.pPointMap = &result.mPointMaps[m];
        rmap.mCellMapKind = detail::CellMapKind::Global;
        rmap.pGlobalCellMap = &result.mCellMaps[m];
        rmap.mOpName = "merge";
        for (const Region& r_src : piece_regions[m]) {
            Region carried;
            if (!detail::remap_region(Pieces[m], result.mMesh, r_src, rmap, carried))
                continue;
            std::vector<std::int64_t>& r_all = unions[{static_cast<int>(carried.mKind),
                                                       carried.mName, carried.mDim, carried.mTag}];
            const std::int64_t* e = carried.Entries();
            r_all.insert(r_all.end(), e, e + carried.NumEntries() * carried.Stride());
        }
    }
    for (auto& [key, flat] : unions) {
        const auto kind = static_cast<RegionKind>(std::get<0>(key));
        const std::size_t stride = kind == RegionKind::Side ? 2 : 1;
        NDArray entries = stride == 1 ? NDArray(DType::Int64, {flat.size()})
                                      : NDArray(DType::Int64, {flat.size() / 2, 2});
        std::copy(flat.begin(), flat.end(), entries.As<std::int64_t>());
        result.mMesh.AddRegion(
            Region(std::get<1>(key), kind, std::get<2>(key), std::get<3>(key), std::move(entries)));
    }
    return result;
}

/**
 * `merge_shared`, and one `Cell` region per piece, named `rNames[i]`. A single piece
 * is returned as read: wrapping it in one all-cells region would hide the regions it
 * already has (a `.pvd` step that is one `.pvtu`).
 */
inline Mesh merge_pieces(std::vector<Mesh> Pieces, const std::vector<std::string>& rNames,
                         bool AddPartitionPart = false) {
    if (Pieces.size() == 1)
        return std::move(Pieces.front());
    const std::size_t num_pieces = Pieces.size();
    MergeResult result = merge_shared(std::move(Pieces));

    if (AddPartitionPart && !result.mMesh.HasCellData(detail::kPartitionPart) &&
        result.mMesh.NumCellBlocks() > 0) {
        const std::size_t nb = result.mMesh.NumCellBlocks();
        std::vector<std::size_t> bases(nb + 1, 0);
        std::vector<NDArray> parts;
        parts.reserve(nb);
        for (std::size_t b = 0; b < nb; ++b) {
            const std::size_t nc = result.mMesh.Cells(b).NumCells();
            bases[b + 1] = bases[b] + nc;
            parts.emplace_back(DType::Int64, std::vector<std::size_t>{nc});
        }
        for (std::size_t i = 0; i < num_pieces; ++i) {
            const NDArray& cmap = result.mCellMaps[i];
            const std::int64_t* gids = cmap.As<std::int64_t>();
            for (std::size_t k = 0; k < cmap.Size(); ++k) {
                const auto g = static_cast<std::size_t>(gids[k]);
                const auto it = std::upper_bound(bases.begin() + 1, bases.end(), g);
                if (it != bases.end()) {
                    const auto b = static_cast<std::size_t>(it - bases.begin() - 1);
                    parts[b].As<std::int64_t>()[g - bases[b]] = static_cast<std::int64_t>(i);
                }
            }
        }
        result.mMesh.AddCellData(detail::kPartitionPart, std::move(parts));
    }

    for (std::size_t i = 0; i < num_pieces; ++i)
        result.mMesh.AddRegion(Region(rNames[i], RegionKind::Cell, std::move(result.mCellMaps[i])));
    return std::move(result.mMesh);
}

/// The sum of the pieces' own metadata, in the same first-seen, same-type
/// consolidation order `merge_pieces` would produce.
inline MeshMetadata aggregate_metadata(const std::vector<MeshMetadata>& rParts,
                                       const std::string& rFormat) {
    MeshMetadata meta;
    meta.mFormat = rFormat;
    std::vector<CellBlockInfo> blocks;
    std::vector<std::string> point_names, cell_names, field_names;
    auto merge_names = [](std::vector<std::string>& rInto, const std::vector<std::string>& rFrom) {
        for (const std::string& n : rFrom)
            if (std::find(rInto.begin(), rInto.end(), n) == rInto.end())
                rInto.push_back(n);
    };
    for (const MeshMetadata& pm : rParts) {
        meta.mNumPoints += pm.mNumPoints;
        meta.mPointDim = std::max(meta.mPointDim, pm.mPointDim);
        meta.mFellBackToFullRead = meta.mFellBackToFullRead || pm.mFellBackToFullRead;
        merge_names(point_names, pm.mPointDataNames);
        merge_names(cell_names, pm.mCellDataNames);
        merge_names(field_names, pm.mFieldDataNames);
        // The pieces' named regions are one region each (merge_pieces unions them).
        for (const RegionSummary& rs : pm.mRegions) {
            auto it = std::find_if(meta.mRegions.begin(), meta.mRegions.end(),
                                   [&](const RegionSummary& rR) {
                                       return rR.mKind == rs.mKind && rR.mName == rs.mName;
                                   });
            if (it == meta.mRegions.end())
                meta.mRegions.push_back(rs);
            else
                it->mNumEntries += rs.mNumEntries;
        }
        for (const CellBlockInfo& cb : pm.mCellBlocks) {
            auto it = std::find_if(blocks.begin(), blocks.end(),
                                   [&](const CellBlockInfo& rB) { return rB.mType == cb.mType; });
            if (it == blocks.end()) {
                blocks.push_back(cb);
            } else {
                it->mNumCells += cb.mNumCells;
                it->mRagged = it->mRagged || cb.mRagged;
                if (it->mNodesPerCell != cb.mNodesPerCell)
                    it->mNodesPerCell = 0;
            }
        }
    }
    meta.mCellBlocks = std::move(blocks);
    std::sort(point_names.begin(), point_names.end());
    std::sort(cell_names.begin(), cell_names.end());
    std::sort(field_names.begin(), field_names.end());
    meta.mPointDataNames = std::move(point_names);
    meta.mCellDataNames = std::move(cell_names);
    meta.mFieldDataNames = std::move(field_names);
    return meta;
}

}  // namespace pidx
}  // namespace meshioplusplus
