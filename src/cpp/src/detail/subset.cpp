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

// System includes
#include <cstring>

// Project includes
#include "meshioplusplus/detail/subset.hpp"
#include "meshioplusplus/detail/region_remap.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/parallel.hpp"

#include "subset_gather.hpp"

namespace meshioplusplus::detail {

NDArray subset_gather_rows(const NDArray& rSrc, const std::vector<std::int64_t>& rIdx) {
    const std::vector<std::size_t>& shp = rSrc.Shape();
    std::size_t cols = 1;
    for (std::size_t d = 1; d < shp.size(); ++d)
        cols *= shp[d];
    std::vector<std::size_t> out_shape = shp;
    if (out_shape.empty())
        out_shape = {rIdx.size()};
    else
        out_shape[0] = rIdx.size();
    NDArray out = NDArray::Uninit(rSrc.Dtype(), out_shape);
    const std::size_t rb = cols * dtype_size(rSrc.Dtype());
    if (rb == 0)
        return out;
    const std::byte* s = rSrc.Data();
    std::byte* d = out.Data();
    parallel_for_bw(rIdx.size(), [&](std::size_t j) {
        std::memcpy(d + j * rb, s + static_cast<std::size_t>(rIdx[j]) * rb, rb);
    });
    return out;
}

SubsetResult build_cell_subset(const Mesh& rMesh,
                               const std::vector<std::vector<std::int64_t>>& rKeptCellsPerBlock,
                               const std::string& rPointIdName, const std::string& rCellIdName,
                               bool drop_empty_blocks, const std::string& rOpName, bool is_piece) {
    SubsetResult res;
    const std::size_t n = rMesh.NumPoints();

    // 1) mark used points across all kept cells. Serial: parallel iterations
    // would store the same value 1 to shared slots — benign in practice but a
    // formal data race (std::atomic_ref needs libc++ 19, above the macOS floor).
    std::vector<char> used(n, 0);
    std::size_t b = 0;
    for (const auto cb : rMesh.CellRange()) {
        const std::vector<std::int64_t>& kept = rKeptCellsPerBlock[b];
        if (cb.IsPolyhedron()) {
            for (std::int64_t c : kept)
                for (std::size_t f = 0; f < cb.NumFaces(static_cast<std::size_t>(c)); ++f) {
                    auto face = cb.Face(static_cast<std::size_t>(c), f);
                    for (std::size_t k = 0; k < face.second; ++k)
                        used[static_cast<std::size_t>(face.first[k])] = 1;
                }
        } else if (cb.IsRagged()) {
            for (std::int64_t c : kept)
                for (std::size_t k = 0; k < cb.RowSize(static_cast<std::size_t>(c)); ++k)
                    used[static_cast<std::size_t>(cb.Row(static_cast<std::size_t>(c))[k])] = 1;
        } else {
            const NDArray& conn = cb.Conn();
            const std::size_t npc = cb.NodesPerCell();
            for (std::int64_t c : kept)
                for (std::size_t k = 0; k < npc; ++k)
                    used[static_cast<std::size_t>(
                        read_int(conn, static_cast<std::size_t>(c) * npc + k))] = 1;
        }
        ++b;
    }

    // 2) compact used points -> new index; build gather list.
    std::vector<std::int64_t> new_point(n, -1);
    std::vector<std::int64_t> point_src;
    for (std::size_t g = 0; g < n; ++g)
        if (used[g]) {
            new_point[g] = static_cast<std::int64_t>(point_src.size());
            point_src.push_back(static_cast<std::int64_t>(g));
        }

    Mesh& out = res.mMesh;

    // 3) points and 4) point_data (gathered by point_src when full-length).
    subset_gather_points(rMesh, point_src, out);

    if (!rPointIdName.empty()) {
        NDArray ids = NDArray::Uninit(DType::Int64, {point_src.size()});
        std::memcpy(ids.As<std::int64_t>(), point_src.data(),
                    point_src.size() * sizeof(std::int64_t));
        out.AddPointData(rPointIdName, std::move(ids));
    }

    // 5) cells (remap connectivity to new point indices).
    b = 0;
    for (const auto cb : rMesh.CellRange()) {
        const std::vector<std::int64_t>& kept = rKeptCellsPerBlock[b];
        if (drop_empty_blocks && kept.empty()) {
            ++b;
            continue;
        }
        const std::string type(cb.Type());
        if (cb.IsPolyhedron()) {
            std::vector<std::int64_t> cell_offsets(kept.size() + 1, 0);
            for (std::size_t i = 0; i < kept.size(); ++i)
                cell_offsets[i + 1] =
                    cell_offsets[i] +
                    static_cast<std::int64_t>(cb.NumFaces(static_cast<std::size_t>(kept[i])));
            std::vector<std::int64_t> face_offsets(
                static_cast<std::size_t>(cell_offsets.back()) + 1, 0);
            for (std::size_t i = 0; i < kept.size(); ++i) {
                const std::size_t c = static_cast<std::size_t>(kept[i]);
                const std::size_t nf = cb.NumFaces(c);
                const std::size_t fbase = static_cast<std::size_t>(cell_offsets[i]);
                for (std::size_t f = 0; f < nf; ++f)
                    face_offsets[fbase + f + 1] = static_cast<std::int64_t>(cb.Face(c, f).second);
            }
            for (std::size_t f = 0; f + 1 < face_offsets.size(); ++f)
                face_offsets[f + 1] += face_offsets[f];
            std::vector<std::int64_t> flat(static_cast<std::size_t>(face_offsets.back()));
            parallel_for_bw(kept.size(), [&](std::size_t i) {
                const std::size_t c = static_cast<std::size_t>(kept[i]);
                const std::size_t nf = cb.NumFaces(c);
                const std::size_t fbase = static_cast<std::size_t>(cell_offsets[i]);
                for (std::size_t f = 0; f < nf; ++f) {
                    const auto face = cb.Face(c, f);
                    std::size_t dst = static_cast<std::size_t>(face_offsets[fbase + f]);
                    for (std::size_t k = 0; k < face.second; ++k)
                        flat[dst++] = new_point[static_cast<std::size_t>(face.first[k])];
                }
            });
            out.AddPolyhedronBlock(type, std::move(flat), std::move(face_offsets),
                                   std::move(cell_offsets));
        } else if (cb.IsRagged()) {
            std::vector<std::int64_t> row_offsets(kept.size() + 1, 0);
            for (std::size_t i = 0; i < kept.size(); ++i)
                row_offsets[i + 1] =
                    row_offsets[i] +
                    static_cast<std::int64_t>(cb.RowSize(static_cast<std::size_t>(kept[i])));
            std::vector<std::int64_t> flat(static_cast<std::size_t>(row_offsets.back()));
            parallel_for_bw(kept.size(), [&](std::size_t i) {
                const std::size_t c = static_cast<std::size_t>(kept[i]);
                const std::size_t rs = cb.RowSize(c);
                const std::int64_t* row = cb.Row(c);
                std::size_t dst = static_cast<std::size_t>(row_offsets[i]);
                for (std::size_t k = 0; k < rs; ++k)
                    flat[dst++] = new_point[static_cast<std::size_t>(row[k])];
            });
            out.AddPolygonBlock(type, std::move(flat), std::move(row_offsets));
        } else {
            const NDArray& conn = cb.Conn();
            const std::size_t npc = cb.NodesPerCell();
            NDArray outconn = NDArray::Uninit(DType::Int64, {kept.size(), npc});
            std::int64_t* cd = outconn.As<std::int64_t>();
            parallel_for_bw(kept.size(), [&](std::size_t i) {
                const std::size_t c = static_cast<std::size_t>(kept[i]);
                for (std::size_t k = 0; k < npc; ++k)
                    cd[i * npc + k] =
                        new_point[static_cast<std::size_t>(read_int(conn, c * npc + k))];
            });
            out.AddCellBlock(type, std::move(outconn));
        }
        ++b;
    }

    // 6) cell_data (gather kept cells per block) + optional original cell ids.
    for (const std::string& name : rMesh.CellDataNames()) {
        std::vector<NDArray> outblocks;
        b = 0;
        for (const auto cb : rMesh.CellRange()) {
            if (drop_empty_blocks && rKeptCellsPerBlock[b].empty()) {
                ++b;
                continue;
            }
            const NDArray& src = rMesh.CellData(name, b);
            const std::size_t rows = src.Shape().empty() ? 0 : src.Shape()[0];
            if (rows == cb.NumCells())
                outblocks.push_back(subset_gather_rows(src, rKeptCellsPerBlock[b]));
            else {
                NDArray c = src;
                c.MakeOwned();
                outblocks.push_back(std::move(c));
            }
            ++b;
        }
        out.AddCellData(name, std::move(outblocks));
    }
    if (!rCellIdName.empty()) {
        std::vector<NDArray> idblocks;
        for (const std::vector<std::int64_t>& kept : rKeptCellsPerBlock) {
            if (drop_empty_blocks && kept.empty())
                continue;
            NDArray ids = NDArray::Uninit(DType::Int64, {kept.size()});
            if (!kept.empty())
                std::memcpy(ids.As<std::int64_t>(), kept.data(),
                            kept.size() * sizeof(std::int64_t));
            idblocks.push_back(std::move(ids));
        }
        out.AddCellData(rCellIdName, std::move(idblocks));
    }
    for (const std::string& name : rMesh.FieldDataNames()) {
        NDArray c = rMesh.FieldData(name);
        c.MakeOwned();
        out.AddFieldData(name, std::move(c));
    }

    // 7) index maps.
    res.mPointMap = NDArray::Uninit(DType::Int64, {n});
    if (n > 0)
        std::memcpy(res.mPointMap.As<std::int64_t>(), new_point.data(), n * sizeof(std::int64_t));

    b = 0;
    for (const auto cb : rMesh.CellRange()) {
        NDArray cmap = NDArray::Uninit(DType::Int64, {cb.NumCells()});
        std::int64_t* cm = cmap.As<std::int64_t>();
        const std::size_t nc = cb.NumCells();
        parallel_for_bw(nc, [&](std::size_t c) { cm[c] = -1; });
        const std::vector<std::int64_t>& kept = rKeptCellsPerBlock[b];
        parallel_for_bw(kept.size(), [&](std::size_t i) {
            cm[static_cast<std::size_t>(kept[i])] = static_cast<std::int64_t>(i);
        });
        res.mCellMaps.push_back(std::move(cmap));
        ++b;
    }

    // 8) named regions. Doing this here rather than in each caller is what makes
    // crop, split and partition agree: they all subset through this function, and
    // the input -> output block mapping (which `drop_empty_blocks` perturbs) is
    // only known here.
    RegionRemap rmap;
    rmap.pPointMap = &res.mPointMap;
    rmap.mCellMapKind = CellMapKind::Direct;
    rmap.pCellMaps = &res.mCellMaps;
    rmap.mOpName = rOpName.empty() ? "subset" : rOpName;
    rmap.mIsPiece = is_piece;
    if (drop_empty_blocks) {
        rmap.mBlockMap.reserve(rKeptCellsPerBlock.size());
        std::size_t out_block = 0;
        for (const std::vector<std::int64_t>& kept : rKeptCellsPerBlock)
            rmap.mBlockMap.push_back(kept.empty() ? kBlockDropped : out_block++);
    }
    remap_regions(rMesh, res.mMesh, rmap);

    return res;
}

}  // namespace meshioplusplus::detail
