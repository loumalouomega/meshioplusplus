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
// Mesh merge/weld: concatenate (append points, offset connectivity, merge cell
// blocks by type, concatenate data, tag provenance) with optional welding of
// coincident nodes via a spatial-hash bucket grid (never O(N^2)). Built entirely
// through the uniform mesh API so it compiles under every mesh backend. See
// operations/merge.hpp for the contract.

// System includes
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/operations/merge.hpp"
#include "meshioplusplus/detail/region_remap.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/parallel.hpp"

// Project includes (private, not installed)
#include "../detail/always_inline.hpp"
#include "../detail/slot_runs.hpp"
#include "../detail/transfer_names.hpp"
#include "../detail/weld.hpp"

namespace meshioplusplus {

namespace {

// A deep copy of an NDArray that always owns its buffer (the source may be a
// view over foreign memory, e.g. numpy memory on the write path).
NDArray merge_owned_copy(const NDArray& rArr) {
    NDArray c = rArr;
    c.MakeOwned();
    return c;
}

// Copy `nrows` rows (`ncols` wide) from `rSrc` (starting at `srcRow0`) into
// `rOut` (starting at `outRow0`), memcpy when the dtypes match, else casting
// element-wise. `rOut`/`rSrc` are treated as row-major (ncols columns).
void merge_copy_rows(NDArray& rOut, std::size_t outRow0, const NDArray& rSrc, std::size_t srcRow0,
                     std::size_t nrows, std::size_t ncols) {
    if (nrows == 0 || ncols == 0)
        return;
    if (rOut.Dtype() == rSrc.Dtype()) {
        const std::size_t rb = ncols * dtype_size(rOut.Dtype());
        std::memcpy(rOut.Data() + outRow0 * rb, rSrc.Data() + srcRow0 * rb, nrows * rb);
    } else {
        parallel_for(nrows, [&](std::size_t r) {
            for (std::size_t k = 0; k < ncols; ++k)
                detail::store_double_truncating(
                    rOut, (outRow0 + r) * ncols + k,
                    detail::read_double(rSrc, (srcRow0 + r) * ncols + k));
        });
    }
}

// The shape of `Rows` merged rows of `Cols` values: that of the arrays' own rows
// (a tensor stays one), or flat where they differ. Null arrays do not count.
std::vector<std::size_t> merge_shape(const std::vector<const NDArray*>& rArrays, std::size_t Rows,
                                     std::size_t Cols, bool OneD) {
    if (OneD && Cols == 1)
        return {Rows};
    const std::vector<std::size_t>* p_row = nullptr;
    for (const NDArray* a : rArrays) {
        if (a == nullptr)
            continue;
        const std::vector<std::size_t>& r_shape = a->Shape();
        if (p_row != nullptr &&
            (r_shape.size() != p_row->size() ||
             !std::equal(r_shape.begin() + 1, r_shape.end(), p_row->begin() + 1)))
            return {Rows, Cols};
        p_row = &r_shape;
    }
    std::vector<std::size_t> out = *p_row;
    out[0] = Rows;
    return out;
}

// Fill `nrows` rows (`ncols` wide) of `rOut` starting at `outRow0` with NaN.
void merge_fill_nan(NDArray& rOut, std::size_t outRow0, std::size_t nrows, std::size_t ncols) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    parallel_for(nrows, [&](std::size_t r) {
        for (std::size_t k = 0; k < ncols; ++k)
            detail::store_double_truncating(rOut, (outRow0 + r) * ncols + k, nan);
    });
}

// --- weld ---------------------------------------------------------------------
// Grid cells of size atol, so points within atol of each other fall in the
// same or an adjacent cell (the 3x3x3 neighbourhood searched during dedup);
// the keep-first loop is detail/weld.hpp's, shared with clean.

// Build the weld remap over the (Float64, global-order) `rPoints`: fills
// `rRemap` (global point index -> output point index) and returns, per output
// point, the global index of its representative (first contributing point,
// keep-first). `dim` is the coordinate dimension (<= 3 used for distance).
std::vector<std::int64_t> merge_build_weld_map(const NDArray& rPoints, std::size_t total,
                                               std::size_t dim, double atol,
                                               std::vector<std::int64_t>& rRemap) {
    // Keep-first weld (detail/weld.hpp): a point within atol of an existing
    // representative in the 3x3x3 cell neighbourhood welds onto the first one
    // found; otherwise it becomes one. Same visiting order, same ids.
    const double* pts = rPoints.As<double>();
    const std::size_t ddim = std::min<std::size_t>(dim, 3);
    std::vector<double> xyz(total * 3, 0.0);
    parallel_for_bw(total, [&](std::size_t g) {
        for (std::size_t d = 0; d < ddim; ++d)
            xyz[g * 3 + d] = pts[g * dim + d];
    });
    detail::WeldMap weld = detail::weld_keep_first(xyz, total, ddim, atol);
    rRemap = std::move(weld.mRepOf);
    return std::move(weld.mRepSource);
}

// Gather `new_count` rows from `rSrc` by `rRepGlobal[n]` -> output row n (a
// bandwidth-bound byte gather). The output mirrors `rSrc`'s shape with the
// first dimension replaced by `new_count` (so 1-D scalar data stays 1-D).
NDArray merge_gather_rows(const NDArray& rSrc, const std::vector<std::int64_t>& rRepGlobal,
                          std::size_t new_count) {
    std::vector<std::size_t> shape = rSrc.Shape();
    if (shape.empty())
        shape = {new_count};
    else
        shape[0] = new_count;
    NDArray dst = NDArray::Uninit(rSrc.Dtype(), shape);
    const std::size_t src_rows = detail::rows(rSrc);
    if (new_count == 0 || src_rows == 0)
        return dst;
    const std::size_t rb = rSrc.Nbytes() / src_rows;
    const std::byte* src = rSrc.Data();
    std::byte* out = dst.Data();
    parallel_for_bw(new_count, [&](std::size_t n) {
        std::memcpy(out + n * rb, src + static_cast<std::size_t>(rRepGlobal[n]) * rb, rb);
    });
    return dst;
}

// --- data-key planning ------------------------------------------------------

// Resolve the output dtype for a key: the common dtype if every contributing
// array shares it (and no NaN fill is needed), else Float64.
DType merge_common_dtype(const std::vector<const NDArray*>& rArrays, bool any_missing) {
    if (any_missing)
        return DType::Float64;
    DType dt = DType::Float64;
    bool first = true;
    for (const NDArray* a : rArrays) {
        if (!a)
            continue;
        if (first) {
            dt = a->Dtype();
            first = false;
        } else if (a->Dtype() != dt) {
            return DType::Float64;
        }
    }
    return dt;
}

}  // namespace

// --- public API -------------------------------------------------------------

MergeResult merge(const std::vector<const Mesh*>& rMeshes, const MergeOptions& rOpts) {
    if (rMeshes.empty())
        throw std::invalid_argument("merge: at least one input mesh is required");
    for (const Mesh* m : rMeshes)
        if (m == nullptr)
            throw std::invalid_argument("merge: input mesh pointer is null");

    const std::size_t nm = rMeshes.size();
    MergeResult res;
    Mesh& out = res.mMesh;

    // --- point offsets + output dimension -----------------------------------
    std::vector<std::size_t> np(nm), poff(nm + 1, 0);
    std::size_t dim = 0;
    for (std::size_t m = 0; m < nm; ++m) {
        np[m] = rMeshes[m]->NumPoints();
        poff[m + 1] = poff[m] + np[m];
        dim = std::max(dim, rMeshes[m]->PointDim());
    }
    const std::size_t total_pts = poff[nm];

    // --- concatenated points (global order, Float64) ------------------------
    NDArray concat_pts;
    if (total_pts > 0 && dim > 0) {
        concat_pts = NDArray::Uninit(DType::Float64, {total_pts, dim});
        double* dst = concat_pts.As<double>();
        for (std::size_t m = 0; m < nm; ++m) {
            const NDArray& src = rMeshes[m]->Points();
            const std::size_t pdim = rMeshes[m]->PointDim();
            const std::size_t base = poff[m];
            parallel_for(np[m], [&](std::size_t i) {
                for (std::size_t d = 0; d < dim; ++d)
                    dst[(base + i) * dim + d] =
                        (d < pdim) ? detail::read_double(src, i * pdim + d) : 0.0;
            });
        }
    }

    // --- weld remap (or identity) -------------------------------------------
    const bool do_weld = rOpts.weld && total_pts > 0 && dim > 0 && rOpts.atol > 0.0;
    std::vector<std::int64_t> remap;       // global point index -> output point index
    std::vector<std::int64_t> rep_global;  // output point index -> representative global index
    std::size_t out_pts = total_pts;
    if (do_weld) {
        rep_global = merge_build_weld_map(concat_pts, total_pts, dim, rOpts.atol, remap);
        out_pts = rep_global.size();
    }
    auto new_index = [&](std::size_t global) -> std::int64_t {
        return do_weld ? remap[global] : static_cast<std::int64_t>(global);
    };

    // Output points: gather representatives when welding, else the concatenation.
    if (total_pts > 0 && dim > 0) {
        if (do_weld)
            out.AssignPoints(merge_gather_rows(concat_pts, rep_global, out_pts));
        else
            out.AssignPoints(std::move(concat_pts));
    }

    // Per-input point map (local point index -> output point index).
    res.mPointMaps.reserve(nm);
    for (std::size_t m = 0; m < nm; ++m) {
        NDArray pm = NDArray::Uninit(DType::Int64, {np[m]});
        std::int64_t* d = pm.As<std::int64_t>();
        parallel_for_bw(np[m], [&](std::size_t i) { d[i] = new_index(poff[m] + i); });
        res.mPointMaps.push_back(std::move(pm));
    }

    // --- point_data ---------------------------------------------------------
    {
        // Union of names, sorted (each mesh already returns sorted names).
        std::map<std::string, std::vector<const NDArray*>>
            by_name;  // name -> per-mesh array/nullptr
        for (std::size_t m = 0; m < nm; ++m) {
            for (const std::string& name : rMeshes[m]->PointDataNames()) {
                auto& v = by_name[name];
                if (v.empty())
                    v.assign(nm, nullptr);
                v[m] = &rMeshes[m]->PointData(name);
            }
        }
        for (auto& [name, arrays] : by_name) {
            // Decide cols from the first present, valid (rows == np[m]) mesh.
            std::size_t cols = 0;
            bool cols_set = false, cols_ok = true, any_missing = false;
            for (std::size_t m = 0; m < nm; ++m) {
                const NDArray* a = arrays[m];
                if (!a || detail::rows(*a) != np[m]) {
                    if (a && detail::rows(*a) != np[m])
                        cols_ok = false;  // present but misaligned -> cannot merge
                    arrays[m] = nullptr;
                    any_missing = true;
                    continue;
                }
                const std::size_t c = detail::cols(*a);
                if (!cols_set) {
                    cols = c;
                    cols_set = true;
                } else if (c != cols) {
                    cols_ok = false;
                }
            }
            if (!cols_set || !cols_ok) {
                log::warn("merge: dropping point_data '{}' (missing/misaligned/shape mismatch)",
                          name);
                continue;
            }
            if (any_missing && rOpts.data_policy == MergeDataPolicy::Intersection) {
                log::warn("merge: dropping partial point_data '{}' (intersection policy)", name);
                continue;
            }
            // Emit 1-D scalar data as 1-D (mirror the inputs), 2-D otherwise.
            bool one_d = true;
            for (std::size_t m = 0; m < nm; ++m)
                if (arrays[m] && arrays[m]->Ndim() > 1)
                    one_d = false;
            const DType dt = merge_common_dtype(arrays, any_missing);
            const std::vector<std::size_t> shape = merge_shape(arrays, total_pts, cols, one_d);
            NDArray concat = NDArray::Uninit(dt, shape);
            for (std::size_t m = 0; m < nm; ++m) {
                if (arrays[m])
                    merge_copy_rows(concat, poff[m], *arrays[m], 0, np[m], cols);
                else
                    merge_fill_nan(concat, poff[m], np[m], cols);
            }
            if (do_weld)
                out.AddPointData(name, merge_gather_rows(concat, rep_global, out_pts));
            else
                out.AddPointData(name, std::move(concat));
        }
    }

    // --- cell blocks: group by type, record contributions -------------------
    struct Contribution {
        std::size_t mesh;
        std::size_t in_block;
        std::size_t ncells;
        std::size_t start;  // pre-dedup start row within the output block
    };
    struct OutBlock {
        std::string type;
        bool poly = false;
        bool ragged = false;
        std::size_t npc = 0;
        std::vector<Contribution> contribs;
        std::size_t pre_count = 0;
    };
    std::vector<OutBlock> blocks;
    // Per group (`block_groups`), its output block of each type.
    std::map<std::pair<std::int64_t, std::string>, std::size_t> type_index;
    // Per-mesh input-global-cell base per block (for the cell maps).
    std::vector<std::vector<std::size_t>> in_block_base(nm);
    std::vector<std::size_t> in_ncells(nm, 0);
    for (std::size_t m = 0; m < nm; ++m) {
        const std::size_t nb = rMeshes[m]->NumCellBlocks();
        in_block_base[m].resize(nb + 1, 0);
        for (std::size_t b = 0; b < nb; ++b) {
            Mesh::CellView cv = rMeshes[m]->Cells(b);
            in_block_base[m][b + 1] = in_block_base[m][b] + cv.NumCells();
            const std::string& type(cv.Type());
            std::size_t oi = 0;
            const std::pair<std::int64_t, std::string> key(
                rOpts.block_groups.empty() ? 0 : rOpts.block_groups[m], type);
            auto it = type_index.find(key);
            if (it == type_index.end()) {
                oi = blocks.size();
                type_index.emplace(key, oi);
                OutBlock ob;
                ob.type = type;
                ob.poly = cv.IsPolyhedron();
                ob.ragged = !ob.poly && cv.IsRagged();
                ob.npc = cv.NodesPerCell();
                blocks.push_back(std::move(ob));
            } else {
                oi = it->second;
            }
            OutBlock& ob = blocks[oi];
            if (ob.pre_count == 0)
                ob.npc = cv.NodesPerCell();
            // Polygons of one size are stored rectangular, so a group's blocks of the
            // type may differ in size or in storage: the output is then ragged.
            ob.ragged =
                ob.ragged ||
                (!ob.poly && (cv.IsRagged() || (cv.NumCells() > 0 && cv.NodesPerCell() != ob.npc)));
            Contribution con{m, b, cv.NumCells(), ob.pre_count};
            ob.pre_count += cv.NumCells();
            ob.contribs.push_back(con);
        }
        in_ncells[m] = in_block_base[m][nb];
    }

    // --- build each output block's remapped connectivity + source ids -------
    struct BuiltBlock {
        NDArray conn;  // rectangular
        // Ragged blocks (roadmap 5.18), one CSR per block: cell p's nodes are
        // `pflat[pnode[p] .. pnode[p+1])`, its rows (polygon: one; polyhedron:
        // its faces) `prow[pcell[p] .. pcell[p+1])` into `pflat`.
        std::vector<std::int64_t> pflat;
        std::vector<std::uint64_t> prow, pcell, pnode;
        std::vector<std::int64_t> source_ids;    // pre-dedup, size pre_count
        std::vector<std::int64_t> finalpos;      // pre-local -> final-local or -1
        std::vector<std::int64_t> final_to_pre;  // final-local -> kept pre-local
        std::size_t final_count = 0;
    };
    std::vector<BuiltBlock> built(blocks.size());

    for (std::size_t oi = 0; oi < blocks.size(); ++oi) {
        const OutBlock& ob = blocks[oi];
        BuiltBlock& bb = built[oi];
        bb.source_ids.resize(ob.pre_count);

        auto remap_node = [&](std::size_t mesh, std::int64_t local) -> std::int64_t {
            if (local < 0 || static_cast<std::size_t>(local) >= np[mesh])
                return local;
            return new_index(poff[mesh] + static_cast<std::size_t>(local));
        };

        if (ob.poly || ob.ragged) {
            const std::size_t pc = ob.pre_count;
            std::vector<std::uint64_t> nfaces(pc), nnodes(pc);
            for (const Contribution& con : ob.contribs) {
                Mesh::CellView cv = rMeshes[con.mesh]->Cells(con.in_block);
                parallel_for_bw(con.ncells, [&](std::size_t c) {
                    const std::size_t p = con.start + c;
                    bb.source_ids[p] = static_cast<std::int64_t>(con.mesh);
                    if (ob.poly) {
                        std::uint64_t total = 0;
                        const std::size_t nf = cv.NumFaces(c);
                        for (std::size_t f = 0; f < nf; ++f)
                            total += cv.Face(c, f).second;
                        nfaces[p] = nf;
                        nnodes[p] = total;
                    } else {
                        nfaces[p] = 1;
                        nnodes[p] = cv.IsRagged() ? cv.RowSize(c) : cv.NodesPerCell();
                    }
                });
            }
            bb.pnode.resize(pc + 1);
            bb.pnode[pc] =
                parallel_exclusive_scan(nnodes.data(), pc, bb.pnode.data(), std::uint64_t{0});
            bb.pcell.resize(pc + 1);
            bb.pcell[pc] =
                parallel_exclusive_scan(nfaces.data(), pc, bb.pcell.data(), std::uint64_t{0});
            bb.pflat.resize(bb.pnode[pc]);
            bb.prow.resize(bb.pcell[pc] + 1);
            bb.prow[bb.pcell[pc]] = bb.pnode[pc];
            for (const Contribution& con : ob.contribs) {
                Mesh::CellView cv = rMeshes[con.mesh]->Cells(con.in_block);
                parallel_for_bw(con.ncells, [&](std::size_t c) {
                    const std::size_t p = con.start + c;
                    std::uint64_t pos = bb.pnode[p];
                    if (ob.poly) {
                        for (std::size_t f = 0; f < nfaces[p]; ++f) {
                            auto face = cv.Face(c, f);
                            bb.prow[bb.pcell[p] + f] = pos;
                            for (std::size_t k = 0; k < face.second; ++k)
                                bb.pflat[pos++] = remap_node(con.mesh, face.first[k]);
                        }
                    } else {
                        bb.prow[p] = pos;
                        const std::int64_t* row = cv.IsRagged() ? cv.Row(c) : nullptr;
                        for (std::size_t k = 0; k < nnodes[p]; ++k)
                            bb.pflat[pos++] = remap_node(
                                con.mesh,
                                row ? row[k] : detail::read_int(cv.Conn(), c * nnodes[p] + k));
                    }
                });
            }
        } else {
            const std::size_t npc = ob.npc;
            bb.conn = NDArray::Uninit(DType::Int64, {ob.pre_count, npc});
            std::int64_t* dst = bb.conn.As<std::int64_t>();
            for (const Contribution& con : ob.contribs) {
                Mesh::CellView cv = rMeshes[con.mesh]->Cells(con.in_block);
                const NDArray& conn = cv.Conn();
                const std::size_t start = con.start;
                const std::size_t mesh = con.mesh;
                // Forced inline: ABI 41's header changes moved GCC's size-driven
                // inlining so this body became a call per cell (merge +5.8%).
                parallel_for_bw(con.ncells, [&](std::size_t c) MIO_ALWAYS_INLINE_LAMBDA {
                    const std::size_t p = start + c;
                    bb.source_ids[p] = static_cast<std::int64_t>(mesh);
                    for (std::size_t k = 0; k < npc; ++k)
                        dst[p * npc + k] = remap_node(mesh, detail::read_int(conn, c * npc + k));
                });
            }
        }

        // Dedup (keep-first) if requested; else identity.
        bb.finalpos.assign(ob.pre_count, 0);
        if (rOpts.weld && rOpts.drop_duplicate_cells) {
            // Each cell's key -- the sorted multiset of all its nodes (every
            // face's, for a polyhedron) -- built in parallel as CSR and
            // grouped by the sort-based table (detail/slot_runs.hpp); every
            // member of a run but its first is a duplicate, the cells a
            // serial sweep through a map of keys drops.
            const std::size_t pc = ob.pre_count;
            const std::int64_t* rect = ob.poly || ob.ragged ? nullptr : bb.conn.As<std::int64_t>();
            std::vector<std::uint64_t> length(pc);
            parallel_for_bw(pc, [&](std::size_t p) {
                length[p] = ob.poly || ob.ragged ? bb.pnode[p + 1] - bb.pnode[p] : ob.npc;
            });
            std::vector<std::uint64_t> offset(pc + 1);
            offset[pc] =
                parallel_exclusive_scan(length.data(), pc, offset.data(), std::uint64_t{0});
            std::vector<std::int64_t> keys(offset[pc]);
            parallel_for(pc, [&](std::size_t p) {
                std::int64_t* key = keys.data() + offset[p];
                std::int64_t* out_k = key;
                if (ob.poly || ob.ragged) {
                    out_k = std::copy(
                        bb.pflat.begin() + static_cast<std::ptrdiff_t>(bb.pnode[p]),
                        bb.pflat.begin() + static_cast<std::ptrdiff_t>(bb.pnode[p + 1]), out_k);
                } else {
                    out_k = std::copy(rect + p * ob.npc, rect + (p + 1) * ob.npc, out_k);
                }
                std::sort(key, out_k);
            });
            const detail::SlotRuns runs = detail::group_int_rows(keys, offset, out_pts);
            const std::vector<std::uint8_t> duplicate = detail::later_duplicates(runs, pc);
            for (std::size_t p = 0; p < pc; ++p) {
                if (duplicate[p]) {
                    bb.finalpos[p] = -1;  // dropped duplicate
                } else {
                    bb.finalpos[p] = static_cast<std::int64_t>(bb.final_to_pre.size());
                    bb.final_to_pre.push_back(static_cast<std::int64_t>(p));
                }
            }
        } else {
            bb.final_to_pre.resize(ob.pre_count);
            for (std::size_t p = 0; p < ob.pre_count; ++p) {
                bb.finalpos[p] = static_cast<std::int64_t>(p);
                bb.final_to_pre[p] = static_cast<std::int64_t>(p);
            }
        }
        bb.final_count = bb.final_to_pre.size();
    }

    // Output block base offsets (global output cell index).
    std::vector<std::size_t> out_block_base(blocks.size() + 1, 0);
    for (std::size_t oi = 0; oi < blocks.size(); ++oi)
        out_block_base[oi + 1] = out_block_base[oi] + built[oi].final_count;

    // --- emit cell blocks (filtered by dedup) -------------------------------
    for (std::size_t oi = 0; oi < blocks.size(); ++oi) {
        const OutBlock& ob = blocks[oi];
        BuiltBlock& bb = built[oi];
        const std::size_t fc = bb.final_count;
        if (ob.poly || ob.ragged) {
            // Gather the kept cells' CSR rows in final order: a count pass,
            // a scan, a copy pass.
            std::vector<std::uint64_t> nfaces(fc), nnodes(fc);
            parallel_for_bw(fc, [&](std::size_t f) {
                const std::size_t p = static_cast<std::size_t>(bb.final_to_pre[f]);
                nfaces[f] = bb.pcell[p + 1] - bb.pcell[p];
                nnodes[f] = bb.pnode[p + 1] - bb.pnode[p];
            });
            std::vector<std::uint64_t> face_at(fc + 1), node_at(fc + 1);
            face_at[fc] =
                parallel_exclusive_scan(nfaces.data(), fc, face_at.data(), std::uint64_t{0});
            node_at[fc] =
                parallel_exclusive_scan(nnodes.data(), fc, node_at.data(), std::uint64_t{0});
            std::vector<std::int64_t> flat(node_at[fc]);
            std::vector<std::int64_t> rows(face_at[fc] + 1, static_cast<std::int64_t>(node_at[fc]));
            std::vector<std::int64_t> faces(ob.poly ? fc + 1 : 0, 0);
            parallel_for_bw(fc, [&](std::size_t f) {
                const std::size_t p = static_cast<std::size_t>(bb.final_to_pre[f]);
                std::copy(bb.pflat.begin() + static_cast<std::ptrdiff_t>(bb.pnode[p]),
                          bb.pflat.begin() + static_cast<std::ptrdiff_t>(bb.pnode[p + 1]),
                          flat.begin() + static_cast<std::ptrdiff_t>(node_at[f]));
                for (std::uint64_t r = 0; r < nfaces[f]; ++r)
                    rows[face_at[f] + r] = static_cast<std::int64_t>(
                        node_at[f] + (bb.prow[bb.pcell[p] + r] - bb.pnode[p]));
                if (ob.poly)
                    faces[f] = static_cast<std::int64_t>(face_at[f]);
            });
            if (ob.poly) {
                faces[fc] = static_cast<std::int64_t>(face_at[fc]);
                out.AddPolyhedronBlock(ob.type, std::move(flat), std::move(rows), std::move(faces));
            } else {
                out.AddPolygonBlock(ob.type, std::move(flat), std::move(rows));
            }
        } else {
            NDArray conn = NDArray::Uninit(DType::Int64, {fc, ob.npc});
            std::int64_t* dst = conn.As<std::int64_t>();
            const std::int64_t* src = bb.conn.As<std::int64_t>();
            parallel_for_bw(fc, [&](std::size_t f) {
                std::memcpy(dst + f * ob.npc,
                            src + static_cast<std::size_t>(bb.final_to_pre[f]) * ob.npc,
                            ob.npc * sizeof(std::int64_t));
            });
            out.AddCellBlock(ob.type, std::move(conn));
        }
    }

    // --- source_mesh_id cell_data -------------------------------------------
    if (rOpts.source_tag && !blocks.empty()) {
        std::vector<NDArray> sblocks;
        sblocks.reserve(blocks.size());
        for (std::size_t oi = 0; oi < blocks.size(); ++oi) {
            BuiltBlock& bb = built[oi];
            const std::size_t fc = bb.final_count;
            NDArray a = NDArray::Uninit(DType::Int64, {fc});
            std::int64_t* d = a.As<std::int64_t>();
            parallel_for_bw(fc, [&](std::size_t f) {
                d[f] = bb.source_ids[static_cast<std::size_t>(bb.final_to_pre[f])];
            });
            sblocks.push_back(std::move(a));
        }
        out.AddCellData("source_mesh_id", std::move(sblocks));
    }

    // --- cell_data ----------------------------------------------------------
    {
        std::map<std::string, char> names;  // union of cell_data names
        for (std::size_t m = 0; m < nm; ++m)
            for (const std::string& name : rMeshes[m]->CellDataNames())
                names[name] = 1;
        for (const auto& [name, _] : names) {
            // Per contribution (in emit order = block-major, contrib order), the
            // source array (or nullptr) for this key, plus its cols check.
            bool any_missing = false, cols_ok = true, cols_set = false;
            std::size_t cols = 0;
            std::vector<const NDArray*> present;  // for common-dtype resolution
            for (auto& block : blocks) {
                for (const Contribution& con : block.contribs) {
                    const Mesh* mesh = rMeshes[con.mesh];
                    const NDArray* a = nullptr;
                    if (mesh->HasCellData(name) && con.in_block < mesh->CellDataNumBlocks(name)) {
                        const NDArray& cand = mesh->CellData(name, con.in_block);
                        if (detail::rows(cand) == con.ncells)
                            a = &cand;
                    }
                    if (!a) {
                        any_missing = true;
                        continue;
                    }
                    present.push_back(a);
                    const std::size_t c = detail::cols(*a);
                    if (!cols_set) {
                        cols = c;
                        cols_set = true;
                    } else if (c != cols) {
                        cols_ok = false;
                    }
                }
            }
            if (!cols_set || !cols_ok) {
                log::warn("merge: dropping cell_data '{}' (missing/misaligned/shape mismatch)",
                          name);
                continue;
            }
            if (any_missing && rOpts.data_policy == MergeDataPolicy::Intersection) {
                log::warn("merge: dropping partial cell_data '{}' (intersection policy)", name);
                continue;
            }
            bool one_d = true;
            for (const NDArray* a : present)
                if (a->Ndim() > 1)
                    one_d = false;
            const DType dt = merge_common_dtype(present, any_missing);
            auto make_shape = [&](std::size_t n) { return merge_shape(present, n, cols, one_d); };

            std::vector<NDArray> outblocks;
            outblocks.reserve(blocks.size());
            for (std::size_t oi = 0; oi < blocks.size(); ++oi) {
                const OutBlock& ob = blocks[oi];
                BuiltBlock& bb = built[oi];
                NDArray pre = NDArray::Uninit(dt, make_shape(ob.pre_count));
                for (const Contribution& con : ob.contribs) {
                    const Mesh* mesh = rMeshes[con.mesh];
                    const NDArray* a = nullptr;
                    if (mesh->HasCellData(name) && con.in_block < mesh->CellDataNumBlocks(name)) {
                        const NDArray& cand = mesh->CellData(name, con.in_block);
                        if (detail::rows(cand) == con.ncells)
                            a = &cand;
                    }
                    if (a)
                        merge_copy_rows(pre, con.start, *a, 0, con.ncells, cols);
                    else
                        merge_fill_nan(pre, con.start, con.ncells, cols);
                }
                // Filter by dedup keep-first.
                NDArray fin = NDArray::Uninit(dt, make_shape(bb.final_count));
                parallel_for_bw(bb.final_count, [&](std::size_t f) {
                    merge_copy_rows(fin, f, pre, static_cast<std::size_t>(bb.final_to_pre[f]), 1,
                                    cols);
                });
                outblocks.push_back(std::move(fin));
            }
            out.AddCellData(name, std::move(outblocks));
        }
    }

    // --- field_data: namespace on collision ---------------------------------
    {
        std::map<std::string, int> counts;
        for (std::size_t m = 0; m < nm; ++m)
            for (const std::string& name : rMeshes[m]->FieldDataNames())
                counts[name] += 1;
        for (std::size_t m = 0; m < nm; ++m) {
            for (const std::string& name : rMeshes[m]->FieldDataNames()) {
                const std::string key = counts[name] > 1 ? (std::to_string(m) + ":" + name) : name;
                out.AddFieldData(key, merge_owned_copy(rMeshes[m]->FieldData(name)));
            }
        }
    }

    // --- per-input cell maps (input global cell -> output global cell) ------
    res.mCellMaps.reserve(nm);
    for (std::size_t m = 0; m < nm; ++m)
        res.mCellMaps.emplace_back(NDArray::Uninit(DType::Int64, {in_ncells[m]}));
    for (std::size_t m = 0; m < nm; ++m) {
        std::int64_t* d = res.mCellMaps[m].As<std::int64_t>();
        parallel_for_bw(in_ncells[m], [&](std::size_t i) { d[i] = -1; });
    }
    for (std::size_t oi = 0; oi < blocks.size(); ++oi) {
        const OutBlock& ob = blocks[oi];
        const BuiltBlock& bb = built[oi];
        for (const Contribution& con : ob.contribs) {
            std::int64_t* d = res.mCellMaps[con.mesh].As<std::int64_t>();
            const std::size_t gbase = in_block_base[con.mesh][con.in_block];
            parallel_for_bw(con.ncells, [&](std::size_t c) {
                const std::int64_t fl = bb.finalpos[con.start + c];
                d[gbase + c] = (fl < 0) ? -1 : static_cast<std::int64_t>(out_block_base[oi]) + fl;
            });
        }
    }

    // --- named regions: remap per input, namespacing on collision -----------
    // Same rule as field_data above: a name carried by more than one input is
    // prefixed with its source index, so "0:wall" and "1:wall" stay distinct
    // groups instead of the second silently replacing the first (they would
    // share a `(kind, name, dim, tag)` region key). Renaming has to happen
    // between remapping and storing, which is why this uses the per-region
    // `remap_region` rather than the whole-mesh `remap_regions`. The map is
    // Global: merge numbers cells across each whole input mesh, not per block.
    {
        std::map<std::string, int> region_counts;
        for (std::size_t m = 0; m < nm; ++m)
            for (const std::string& name : rMeshes[m]->RegionNames())
                region_counts[name] += 1;
        for (std::size_t m = 0; m < nm; ++m) {
            detail::RegionRemap rmap;
            rmap.pPointMap = &res.mPointMaps[m];
            rmap.mCellMapKind = detail::CellMapKind::Global;
            rmap.pGlobalCellMap = &res.mCellMaps[m];
            rmap.mOpName = "merge";
            for (std::size_t i = 0; i < rMeshes[m]->NumRegions(); ++i) {
                const Region& r_src = rMeshes[m]->Region(i);
                Region carried;
                if (!detail::remap_region(*rMeshes[m], out, r_src, rmap, carried))
                    continue;
                if (region_counts[r_src.mName] > 1)
                    carried.mName = std::to_string(m) + ":" + r_src.mName;
                out.AddRegion(std::move(carried));
            }
        }
    }

    return res;
}

}  // namespace meshioplusplus
