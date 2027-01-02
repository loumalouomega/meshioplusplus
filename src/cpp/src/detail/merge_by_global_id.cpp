// SPDX-License-Identifier: MIT

// System includes
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <deque>
#include <map>
#include <numeric>
#include <set>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

// Project includes
#include "merge_by_global_id.hpp"
#include "ghost_names.hpp"
#include "typed_view.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"

namespace meshioplusplus::detail {

namespace {

/// A piece's global node ids (`global:node_id`, else `1..n`).
std::vector<std::int64_t> mgi_node_ids(const Mesh& rMesh) {
    std::vector<std::int64_t> ids(rMesh.NumPoints());
    if (rMesh.HasPointData(kGlobalNodeId) && rMesh.PointData(kGlobalNodeId).Size() == ids.size()) {
        const Int64View v(rMesh.PointData(kGlobalNodeId));
        for (std::size_t i = 0; i < ids.size(); ++i)
            ids[i] = v[i];
    } else {
        std::iota(ids.begin(), ids.end(), std::int64_t{1});
    }
    return ids;
}

/// A piece's global cell ids, block-major (`global:cell_id`, else `1..n`).
std::vector<std::int64_t> mgi_cell_ids(const Mesh& rMesh) {
    std::size_t total = 0;
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b)
        total += rMesh.Cells(b).NumCells();
    std::vector<std::int64_t> ids(total);
    std::iota(ids.begin(), ids.end(), std::int64_t{1});
    if (!rMesh.HasCellData(kGlobalCellId) ||
        rMesh.CellDataNumBlocks(kGlobalCellId) != rMesh.NumCellBlocks())
        return ids;
    std::size_t at = 0;
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const NDArray& a = rMesh.CellData(kGlobalCellId, b);
        if (a.Size() != rMesh.Cells(b).NumCells()) {
            std::iota(ids.begin(), ids.end(), std::int64_t{1});
            return ids;
        }
        const Int64View v(a);
        for (std::size_t r = 0; r < a.Size(); ++r)
            ids[at++] = v[r];
    }
    return ids;
}

std::vector<std::size_t> mgi_row_shape(const NDArray& rA) {
    return {rA.Shape().begin() + (rA.Shape().empty() ? 0 : 1), rA.Shape().end()};
}

/// An output array of @p Rows rows shaped and typed as @p rLike's rows, with
/// row `r` copied from `rSources[r]` = (array, row).
NDArray mgi_gather(const NDArray& rLike,
                   const std::vector<std::pair<const NDArray*, std::size_t>>& rSources) {
    std::vector<std::size_t> shape = {rSources.size()};
    for (const std::size_t d : mgi_row_shape(rLike))
        shape.push_back(d);
    NDArray out(rLike.Dtype(), shape);
    const std::size_t rows = rLike.Shape().empty() ? 0 : rLike.Shape()[0];
    const std::size_t width = rows ? rLike.Nbytes() / rows : 0;
    for (std::size_t r = 0; r < rSources.size(); ++r)
        std::memcpy(out.Data() + (r * width),
                    rSources[r].first->Data() + (rSources[r].second * width), width);
    return out;
}

/// The names every piece carries with one dtype and row shape; the rest are
/// reported in @p rDropped. @p Get returns the piece's array, or null.
template <class TNames, class TGet>
std::vector<std::string> mgi_common(const std::vector<Mesh>& rPieces, TNames Names, TGet Get,
                                    const std::set<std::string>& rSkip,
                                    std::vector<std::string>& rDropped) {
    std::set<std::string> all;
    for (const Mesh& m : rPieces)
        for (const std::string& n : Names(m))
            if (!rSkip.count(n))
                all.insert(n);
    std::vector<std::string> keep;
    for (const std::string& name : all) {
        bool ok = true;
        const NDArray* first = nullptr;
        for (std::size_t p = 0; p < rPieces.size() && ok; ++p) {
            const std::vector<const NDArray*> arrays = Get(rPieces[p], name);
            for (const NDArray* a : arrays) {
                if (!a) {
                    ok = false;
                    break;
                }
                if (!first)
                    first = a;
                else if (a->Dtype() != first->Dtype() || mgi_row_shape(*a) != mgi_row_shape(*first))
                    ok = false;
            }
            if (arrays.empty())
                ok = false;
        }
        (ok && first ? keep : rDropped).push_back(name);
    }
    return keep;
}

}  // namespace

Mesh merge_by_global_id(const std::vector<Mesh>& rPieces, const char* pWho) {
    Mesh out;
    if (rPieces.empty())
        return out;
    const std::size_t np = rPieces.size();

    // --- points: one per distinct global node id, ascending -------------------
    std::vector<std::vector<std::int64_t>> node_ids(np);
    std::map<std::int64_t, std::pair<std::size_t, std::size_t>> first_node;
    std::size_t dim = 0;
    for (std::size_t p = 0; p < np; ++p) {
        node_ids[p] = mgi_node_ids(rPieces[p]);
        dim = std::max(dim, rPieces[p].PointDim());
        for (std::size_t i = 0; i < node_ids[p].size(); ++i)
            first_node.emplace(node_ids[p][i], std::make_pair(p, i));
    }
    std::unordered_map<std::int64_t, std::int64_t> node_index;
    node_index.reserve(first_node.size());
    std::vector<std::pair<std::size_t, std::size_t>> node_src;
    std::vector<std::int64_t> node_gids;
    for (const auto& [gid, src] : first_node) {
        node_index.emplace(gid, static_cast<std::int64_t>(node_src.size()));
        node_src.push_back(src);
        node_gids.push_back(gid);
    }
    {
        NDArray pts(DType::Float64, {node_src.size(), dim});
        double* pp = pts.As<double>();
        std::deque<DoubleView> views;  // not movable: a deque never relocates them
        for (const Mesh& m : rPieces)
            views.emplace_back(m.Points());
        for (std::size_t r = 0; r < node_src.size(); ++r) {
            const auto [p, i] = node_src[r];
            const std::size_t d = rPieces[p].PointDim();
            for (std::size_t c = 0; c < d; ++c)
                pp[(r * dim) + c] = views[p][(i * d) + c];
        }
        out.AssignPoints(std::move(pts));
    }
    std::vector<std::string> dropped;
    const std::vector<std::string> point_names = mgi_common(
        rPieces, [](const Mesh& m) { return m.PointDataNames(); },
        [](const Mesh& m, const std::string& n) {
            return std::vector<const NDArray*>{m.HasPointData(n) ? &m.PointData(n) : nullptr};
        },
        {kGlobalNodeId}, dropped);
    for (const std::string& name : point_names) {
        std::vector<std::pair<const NDArray*, std::size_t>> src;
        src.reserve(node_src.size());
        for (const auto& [p, i] : node_src)
            src.emplace_back(&rPieces[p].PointData(name), i);
        out.AddPointData(name, mgi_gather(*src.front().first, src));
    }
    bool identity = true;
    for (std::size_t r = 0; r < node_gids.size() && identity; ++r)
        identity = node_gids[r] == static_cast<std::int64_t>(r) + 1;
    if (!identity) {
        NDArray ids(DType::Int64, {node_gids.size()});
        std::memcpy(ids.Data(), node_gids.data(), node_gids.size() * sizeof(std::int64_t));
        out.AddPointData(kGlobalNodeId, std::move(ids));
    }

    // --- cells: grouped by (type, first cell region), ascending global id -------
    struct Row {
        std::size_t mPiece, mBlock, mRow, mCell;  // mCell: piece-global, block-major
        std::int64_t mGid;
    };
    std::vector<std::pair<std::string, std::string>> group_keys;
    std::vector<std::vector<Row>> groups;
    std::vector<std::vector<std::int64_t>> cell_ids(np);
    for (std::size_t p = 0; p < np; ++p) {
        const Mesh& m = rPieces[p];
        cell_ids[p] = mgi_cell_ids(m);
        std::unordered_map<std::int64_t, std::string> region_of;  // first cell region per cell
        for (std::size_t k = 0; k < m.NumRegions(); ++k) {
            const Region& reg = m.Region(k);
            if (reg.mKind != RegionKind::Cell)
                continue;
            for (std::size_t e = 0; e < reg.NumEntries(); ++e)
                region_of.emplace(reg.Entries()[e], reg.mName);
        }
        std::size_t base = 0;
        for (std::size_t b = 0; b < m.NumCellBlocks(); ++b) {
            const auto cb = m.Cells(b);
            if (cb.IsRagged())
                throw ReadError(std::string(pWho) + ": a piece's " + std::string(cb.Type()) +
                                " block is ragged, which the merge by global id does not take");
            const auto it = region_of.find(static_cast<std::int64_t>(base));
            const std::pair<std::string, std::string> key{std::string(cb.Type()),
                                                          it == region_of.end() ? "" : it->second};
            auto g = std::find(group_keys.begin(), group_keys.end(), key);
            if (g == group_keys.end()) {
                group_keys.push_back(key);
                groups.emplace_back();
                g = group_keys.end() - 1;
            }
            auto& rows = groups[static_cast<std::size_t>(g - group_keys.begin())];
            for (std::size_t r = 0; r < cb.NumCells(); ++r)
                rows.push_back({p, b, r, base + r, cell_ids[p][base + r]});
            base += cb.NumCells();
        }
    }
    std::vector<std::string> cell_names = mgi_common(
        rPieces, [](const Mesh& m) { return m.CellDataNames(); },
        [](const Mesh& m, const std::string& n) {
            std::vector<const NDArray*> v;
            if (!m.HasCellData(n) || m.CellDataNumBlocks(n) != m.NumCellBlocks()) {
                v.push_back(nullptr);
                return v;
            }
            for (std::size_t b = 0; b < m.NumCellBlocks(); ++b)
                v.push_back(&m.CellData(n, b));
            return v;
        },
        {kGlobalCellId, kPartitionPart}, dropped);
    std::unordered_map<std::int64_t, std::int64_t> cell_index;  // global id -> output cell
    std::vector<std::vector<std::int64_t>> cell_new(np);
    for (std::size_t p = 0; p < np; ++p)
        cell_new[p].assign(cell_ids[p].size(), -1);
    std::map<std::string, std::vector<NDArray>> out_cell_data;
    std::vector<NDArray> parts, gids_out;
    bool cell_identity = true;
    std::int64_t next = 0;
    // Groups by their smallest global id, so that their order is not that in which
    // the pieces happen to hold them.
    std::vector<std::size_t> group_order(groups.size());
    std::iota(group_order.begin(), group_order.end(), std::size_t{0});
    for (auto& rows : groups)
        std::stable_sort(rows.begin(), rows.end(),
                         [](const Row& a, const Row& b) { return a.mGid < b.mGid; });
    std::stable_sort(group_order.begin(), group_order.end(), [&](std::size_t a, std::size_t b) {
        const auto first = [&](std::size_t g) { return groups[g].empty() ? 0 : groups[g][0].mGid; };
        return first(a) < first(b);
    });
    for (const std::size_t g : group_order) {
        auto& rows = groups[g];
        std::vector<Row> kept;
        for (const Row& r : rows) {
            const auto [it, fresh] = cell_index.emplace(r.mGid, next);
            cell_new[r.mPiece][r.mCell] = it->second;
            if (fresh) {
                kept.push_back(r);
                ++next;
            }
        }
        if (kept.empty())
            continue;
        const std::size_t k =
            rPieces[kept.front().mPiece].Cells(kept.front().mBlock).NodesPerCell();
        NDArray conn(DType::Int64, {kept.size(), k});
        NDArray part(DType::Int64, {kept.size()});
        NDArray gid(DType::Int64, {kept.size()});
        for (std::size_t r = 0; r < kept.size(); ++r) {
            const Row& row = kept[r];
            const auto cb = rPieces[row.mPiece].Cells(row.mBlock);
            if (cb.NodesPerCell() != k)
                throw ReadError(std::string(pWho) + ": two pieces' " + group_keys[g].first +
                                " blocks have different node counts");
            const Int64View c(cb.Conn());
            for (std::size_t j = 0; j < k; ++j) {
                const auto node = static_cast<std::size_t>(c[(row.mRow * k) + j]);
                conn.As<std::int64_t>()[(r * k) + j] = node_index.at(node_ids[row.mPiece].at(node));
            }
            part.As<std::int64_t>()[r] = static_cast<std::int64_t>(row.mPiece);
            gid.As<std::int64_t>()[r] = row.mGid;
            cell_identity =
                cell_identity && row.mGid == static_cast<std::int64_t>(cell_index.at(row.mGid)) + 1;
        }
        out.AddCellBlock(group_keys[g].first, std::move(conn));
        for (const std::string& name : cell_names) {
            std::vector<std::pair<const NDArray*, std::size_t>> src;
            src.reserve(kept.size());
            for (const Row& row : kept)
                src.emplace_back(&rPieces[row.mPiece].CellData(name, row.mBlock), row.mRow);
            out_cell_data[name].push_back(mgi_gather(*src.front().first, src));
        }
        parts.push_back(std::move(part));
        gids_out.push_back(std::move(gid));
    }
    for (auto& [name, blocks] : out_cell_data)
        out.AddCellData(name, std::move(blocks));
    if (out.NumCellBlocks() > 0) {
        out.AddCellData(kPartitionPart, std::move(parts));
        if (!cell_identity)
            out.AddCellData(kGlobalCellId, std::move(gids_out));
    }
    for (const std::string& name : dropped)
        log::warn("{}: '{}' is not on every piece with one type and shape; dropped", pWho, name);

    // --- regions: remapped and unioned ----------------------------------------
    std::map<std::tuple<int, std::string, int, std::int64_t>, std::vector<std::int64_t>> regions;
    for (std::size_t p = 0; p < np; ++p) {
        const Mesh& m = rPieces[p];
        for (std::size_t k = 0; k < m.NumRegions(); ++k) {
            const Region& reg = m.Region(k);
            auto& entries = regions[{static_cast<int>(reg.mKind), reg.mName, reg.mDim, reg.mTag}];
            const std::int64_t* e = reg.Entries();
            for (std::size_t i = 0; i < reg.NumEntries(); ++i) {
                if (reg.mKind == RegionKind::Point) {
                    entries.push_back(
                        node_index.at(node_ids[p].at(static_cast<std::size_t>(e[i]))));
                } else {
                    const std::size_t c = static_cast<std::size_t>(e[i * reg.Stride()]);
                    entries.push_back(cell_new[p].at(c));
                    if (reg.mKind == RegionKind::Side)
                        entries.push_back(e[(i * 2) + 1]);
                }
            }
        }
    }
    for (auto& [key, entries] : regions) {
        const auto kind = static_cast<RegionKind>(std::get<0>(key));
        const std::size_t stride = kind == RegionKind::Side ? 2 : 1;
        std::vector<std::size_t> shape = {entries.size() / stride};
        if (stride == 2)
            shape.push_back(2);
        NDArray arr(DType::Int64, shape);
        if (!entries.empty())
            std::memcpy(arr.Data(), entries.data(), entries.size() * sizeof(std::int64_t));
        out.AddRegion(
            Region(std::get<1>(key), kind, std::get<2>(key), std::get<3>(key), std::move(arr)));
    }
    for (const std::string& name : rPieces.front().FieldDataNames())
        out.AddFieldData(name, NDArray(rPieces.front().FieldData(name)));
    return out;
}

}  // namespace meshioplusplus::detail
