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
// One-pass mesh cleanup: weld coincident points (spatial-hash bucket grid, never
// O(N^2)), drop degenerate/duplicate cells, remove orphaned points, remapping
// connectivity and data. Built entirely through the uniform mesh API so it
// compiles under every mesh backend. See operations/clean.hpp for the contract.

// System includes
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/operations/clean.hpp"
#include "meshioplusplus/detail/region_remap.hpp"
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/cell_faces.hpp"
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/detail/polyhedron.hpp"
#include "meshioplusplus/detail/subset.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/parallel.hpp"

// Project includes (private, not installed)
#include "../detail/always_inline.hpp"
#include "../detail/bounding_box_utils.hpp"
#include "../detail/slot_runs.hpp"
#include "../detail/subset_gather.hpp"
#include "../detail/weld.hpp"

namespace meshioplusplus {

namespace {

using detail::Vec3;

// Keep-first weld (deterministic; detail/weld.hpp). Fills rWeldRep[g] in
// [0, W) and rRepSource[r] = the first global point that created
// representative r; returns W.
std::int64_t clean_build_weld_map(const NDArray& rPts, std::size_t n, std::size_t dim, double atol,
                                  std::vector<std::int64_t>& rWeldRep,
                                  std::vector<std::int64_t>& rRepSource) {
    const std::size_t ddim = std::min<std::size_t>(dim, 3);
    std::vector<double> xyz(n * 3, 0.0);
    detail::dispatch_dtype(rPts.Dtype(), [&]<class T>() {
        const T* src = rPts.As<T>();
        parallel_for_bw(n, [&](std::size_t g) {
            for (std::size_t d = 0; d < ddim; ++d)
                xyz[g * 3 + d] = static_cast<double>(src[g * dim + d]);
        });
    });
    detail::WeldMap weld = detail::weld_keep_first(xyz, n, ddim, atol);
    rWeldRep = std::move(weld.mRepOf);
    rRepSource = std::move(weld.mRepSource);
    return static_cast<std::int64_t>(rRepSource.size());
}

// Keep-first duplicate flags per cell: the non-degenerate cells' keys (cell
// c's is `rKeys[rKeyStart[c] .. rKeyStart[c] + rKeyLen[c])`; `rKeyStart` is
// empty when duplicates are kept) grouped by the sort-based table
// (detail/slot_runs.hpp), every member of a run but its first flagged. The
// same cells a serial sweep through a hash set of keys drops.
std::vector<std::uint8_t> clean_later_duplicates(const std::vector<std::int64_t>& rKeys,
                                                 const std::vector<std::uint64_t>& rKeyStart,
                                                 const std::vector<std::uint64_t>& rKeyLen,
                                                 const std::vector<std::uint8_t>& rDegenerate,
                                                 std::size_t NumIds) {
    const std::size_t nc = rDegenerate.size();
    std::vector<std::uint8_t> duplicate(nc, 0);
    if (rKeyStart.empty())
        return duplicate;
    std::vector<std::uint64_t> live;
    live.reserve(nc);
    for (std::size_t c = 0; c < nc; ++c)
        if (!rDegenerate[c])
            live.push_back(c);
    const std::size_t nl = live.size();
    std::vector<std::uint64_t> length(nl);
    parallel_for_bw(nl, [&](std::size_t j) { length[j] = rKeyLen[live[j]]; });
    std::vector<std::uint64_t> offset(nl + 1);
    offset[nl] = parallel_exclusive_scan(length.data(), nl, offset.data(), std::uint64_t{0});
    std::vector<std::int64_t> values(offset[nl]);
    parallel_for(nl, [&](std::size_t j) {
        const std::int64_t* src = rKeys.data() + rKeyStart[live[j]];
        std::copy(src, src + static_cast<std::ptrdiff_t>(length[j]),
                  values.begin() + static_cast<std::ptrdiff_t>(offset[j]));
    });
    const detail::SlotRuns runs = detail::group_int_rows(values, offset, NumIds);
    const std::vector<std::uint8_t> later = detail::later_duplicates(runs, nl);
    parallel_for_bw(nl, [&](std::size_t j) { duplicate[live[j]] = later[j]; });
    return duplicate;
}

// Welded ragged staging (roadmap 5.18): the cells' welded node ids in one
// flat buffer, `mRow` the per-row (polygon, or polyhedron face) offsets into
// it and, for a polyhedron block, `mCell` each cell's first row. A cell's
// slice is written by one task only.
struct CleanStaged {
    std::vector<std::int64_t> mFlat;
    std::vector<std::uint64_t> mRow;   // rows + 1
    std::vector<std::uint64_t> mCell;  // cells + 1 (polyhedra), else empty
    std::vector<std::uint64_t> mNode;  // cells + 1, each cell's first node in mFlat
};

/// The welded point of point @p Point; a cell can name one the mesh does not have.
MIO_ALWAYS_INLINE std::int64_t clean_rep(const std::vector<std::int64_t>& rRep,
                                         std::int64_t Point) {
    if (static_cast<std::uint64_t>(Point) >= rRep.size())
        throw std::invalid_argument("clean: a cell names a point the mesh does not have");
    return rRep[static_cast<std::size_t>(Point)];
}

CleanStaged clean_stage_ragged(const Mesh::CellView& rCells,
                               const std::vector<std::int64_t>& rRep) {
    CleanStaged st;
    const std::size_t nc = rCells.NumCells();
    const bool poly = rCells.IsPolyhedron();
    std::vector<std::uint64_t> nfaces(nc), nnodes(nc);
    parallel_for_bw(nc, [&](std::size_t c) {
        if (poly) {
            std::uint64_t total = 0;
            const std::size_t nf = rCells.NumFaces(c);
            for (std::size_t f = 0; f < nf; ++f)
                total += rCells.Face(c, f).second;
            nfaces[c] = nf;
            nnodes[c] = total;
        } else {
            nfaces[c] = 1;
            nnodes[c] = rCells.RowSize(c);
        }
    });
    st.mNode.resize(nc + 1);
    st.mNode[nc] = parallel_exclusive_scan(nnodes.data(), nc, st.mNode.data(), std::uint64_t{0});
    st.mCell.resize(nc + 1);
    st.mCell[nc] = parallel_exclusive_scan(nfaces.data(), nc, st.mCell.data(), std::uint64_t{0});
    st.mFlat.resize(st.mNode[nc]);
    st.mRow.resize(st.mCell[nc] + 1);
    st.mRow[st.mCell[nc]] = st.mNode[nc];
    parallel_for(nc, [&](std::size_t c) {
        std::uint64_t pos = st.mNode[c];
        if (poly) {
            for (std::size_t f = 0; f < nfaces[c]; ++f) {
                const auto face = rCells.Face(c, f);
                st.mRow[st.mCell[c] + f] = pos;
                for (std::size_t k = 0; k < face.second; ++k)
                    st.mFlat[pos++] = clean_rep(rRep, face.first[k]);
            }
        } else {
            st.mRow[c] = pos;
            const std::int64_t* row = rCells.Row(c);
            for (std::size_t k = 0; k < nnodes[c]; ++k)
                st.mFlat[pos++] = clean_rep(rRep, row[k]);
        }
    });
    return st;
}

// The distance `rtol` stands for: that fraction of the bounding-box diagonal.
double clean_relative_tolerance(const Mesh& rMesh, double RelativeTolerance) {
    const std::size_t n = rMesh.NumPoints();
    const std::size_t dim = rMesh.PointDim();
    const NDArray& points = rMesh.Points();
    if (n == 0)
        return 0.0;
    Vec3 lo{}, hi{};
    detail::BoundingBoxUtils::FromCoords(
        n,
        [&](std::size_t g) {
            return detail::read_point(points, dim, static_cast<std::int64_t>(g));
        },
        lo.data(), hi.data());
    return RelativeTolerance * detail::vec3_norm(detail::vec3_sub(hi, lo));
}

// The mean over each welded group of a floating-point array whose rows are the
// points, written over the first point's rows `rOut` already holds. Serial and
// in ascending point order, so the sums do not depend on the thread count.
void clean_mean_point_data(const NDArray& rSource, const std::vector<std::int64_t>& rWeldRep,
                           const std::vector<std::int64_t>& rNewPoint, std::int64_t NumOut,
                           NDArray& rOut) {
    const std::size_t n = rWeldRep.size();
    const std::size_t comps = n == 0 ? 0 : rSource.Size() / n;
    const std::size_t rows = static_cast<std::size_t>(NumOut);
    detail::dispatch_dtype(rSource.Dtype(), [&]<class T>() {
        if constexpr (std::is_floating_point_v<T>) {
            const T* src = rSource.As<T>();
            std::vector<double> sum(rows * comps, 0.0);
            std::vector<std::int64_t> count(rows, 0);
            for (std::size_t g = 0; g < n; ++g) {
                const std::int64_t to = rNewPoint[static_cast<std::size_t>(rWeldRep[g])];
                if (to < 0)
                    continue;
                const std::size_t row = static_cast<std::size_t>(to);
                ++count[row];
                for (std::size_t k = 0; k < comps; ++k)
                    sum[row * comps + k] += static_cast<double>(src[g * comps + k]);
            }
            T* dst = rOut.As<T>();
            for (std::size_t row = 0; row < rows; ++row)
                if (count[row] > 1)
                    for (std::size_t k = 0; k < comps; ++k)
                        dst[row * comps + k] =
                            static_cast<T>(sum[row * comps + k] / static_cast<double>(count[row]));
        }
    });
}

}  // namespace

CleanResult clean(const Mesh& rMesh, const CleanOptions& rOpts) {
    if (!std::isfinite(rOpts.rtol) || rOpts.rtol < 0.0)
        throw std::invalid_argument("clean: rtol must be a finite number >= 0");
    if (std::isnan(rOpts.degenerate_area))
        throw std::invalid_argument("clean: degenerate_area must not be NaN");
    const bool merge_mean = rOpts.point_data_merge == "mean";
    if (!merge_mean && rOpts.point_data_merge != "first")
        throw std::invalid_argument(R"(clean: point_data_merge must be "first" or "mean", not ")" +
                                    rOpts.point_data_merge + "\"");
    const double eps = 1e-14;
    // The caller's own limit on a measure; without one the built-in rules apply.
    const bool own_limit = rOpts.degenerate_area >= 0.0;
    const double limit = rOpts.degenerate_area;
    CleanResult res;

    const NDArray& points = rMesh.Points();
    const std::size_t n = rMesh.NumPoints();
    const std::size_t dim = rMesh.PointDim();

    // --- weld (or identity) -> welded representatives -----------------------
    std::vector<std::int64_t> weld_rep;    // global point -> rep in [0, W)
    std::vector<std::int64_t> rep_source;  // rep -> first contributing global point
    std::int64_t W = 0;
    const double weld_tol = !rOpts.weld        ? 0.0
                            : rOpts.rtol > 0.0 ? clean_relative_tolerance(rMesh, rOpts.rtol)
                                               : rOpts.atol;
    if (rOpts.weld && n > 0 && dim > 0 && weld_tol > 0) {
        W = clean_build_weld_map(points, n, dim, weld_tol, weld_rep, rep_source);
        res.mWeldTolerance = weld_tol;
    } else {
        weld_rep.resize(n);
        rep_source.resize(n);
        for (std::size_t g = 0; g < n; ++g) {
            weld_rep[g] = static_cast<std::int64_t>(g);
            rep_source[g] = static_cast<std::int64_t>(g);
        }
        W = static_cast<std::int64_t>(n);
    }
    res.mPointsWelded = static_cast<std::int64_t>(n) - W;

    // --- per-block cell filtering (rep-space connectivity) ------------------
    struct BlockOut {
        std::string type;
        int kind{};  // 0 rect, 1 polygon, 2 polyhedron
        std::size_t npc = 0;
        std::vector<std::int64_t> rect_conn;      // kind 0, flat (kept*npc)
        std::vector<std::int64_t> poly_flat;      // kinds 1 and 2: CSR nodes
        std::vector<std::int64_t> poly_rows{0};   // row (face) offsets
        std::vector<std::int64_t> poly_faces{0};  // kind 2: cell offsets
        std::vector<std::int64_t> kept_cells;     // old local indices kept
    };
    std::vector<BlockOut> blocks;
    std::vector<char> rep_used(static_cast<std::size_t>(W), 0);

    for (const auto cb : rMesh.CellRange()) {
        BlockOut bo;
        bo.type = std::string(cb.Type());
        const CellType ct = cell_type_from_name(bo.type);
        const std::size_t nc = cb.NumCells();

        if (cb.IsPolyhedron()) {
            bo.kind = 2;
            // Degenerate/duplicate detection for polyhedra (v9.16.1). Before
            // that these branches kept every cell unconditionally, so a welded
            // polyhedron that had collapsed to nothing survived `clean` while
            // the equivalent hexahedron did not.
            //
            // "Degenerate" here is: a face that lost corners to the weld and is
            // no longer a polygon, a face set that is no longer a closed
            // orientable surface, or a volume that is negligible next to the
            // cell's own size. "Duplicate" keys on the SET OF FACES (each face
            // a sorted node set, the whole cell then sorted), so two cells that
            // list the same faces in a different order or with different
            // per-face rotations still collide -- a plain sorted node list
            // could not tell a cube from a differently-connected solid on the
            // same eight nodes.
            //
            // Phase A (parallel): each cell's welded faces, its degenerate
            // test and its duplicate key -- the smallest id, the face count,
            // then every face's length and sorted distinct ids, faces sorted.
            const CleanStaged st = clean_stage_ragged(cb, weld_rep);
            std::vector<std::uint8_t> degenerate(nc, 0);
            // A key is at most 2 + faces + nodes long (distinct ids only
            // shrink it); cell c's starts at its first node plus two words
            // and one per face before it.
            std::vector<std::uint64_t> key_start, key_len;
            std::vector<std::int64_t> key_flat;
            if (rOpts.drop_duplicate_cells) {
                key_start.resize(nc);
                key_len.assign(nc, 0);
                for (std::size_t c = 0; c < nc; ++c)
                    key_start[c] = st.mNode[c] + st.mCell[c] + 2 * c;
                key_flat.resize(st.mNode[nc] + st.mCell[nc] + 2 * nc);
            }
            parallel_for(nc, [&](std::size_t c) {
                const std::uint64_t f0 = st.mCell[c], f1 = st.mCell[c + 1];
                const auto face_begin = [&](std::uint64_t f) {
                    return st.mFlat.begin() + static_cast<std::ptrdiff_t>(st.mRow[f]);
                };
                const auto face_end = [&](std::uint64_t f) {
                    return st.mFlat.begin() + static_cast<std::ptrdiff_t>(st.mRow[f + 1]);
                };
                bool degen = false;
                if (rOpts.drop_degenerate) {
                    for (std::uint64_t f = f0; f < f1; ++f) {
                        // Per-thread scratch: a sorted copy to count distinct nodes.
                        static thread_local std::vector<std::int64_t> u;
                        u.assign(face_begin(f), face_end(f));
                        std::sort(u.begin(), u.end());
                        if (static_cast<std::size_t>(std::unique(u.begin(), u.end()) - u.begin()) <
                            3)
                            degen = true;  // the face collapsed below a triangle
                    }
                }
                if (rOpts.drop_degenerate && !degen) {
                    // Measure it through the shared kernel, on the WELDED nodes.
                    static thread_local detail::CellRings rings;
                    static thread_local std::vector<Vec3> coords;
                    rings.Clear();
                    coords.clear();
                    rings.mFaceStart.push_back(0);
                    for (std::uint64_t f = f0; f < f1; ++f) {
                        for (auto it = face_begin(f); it != face_end(f); ++it) {
                            const std::int64_t id = *it;
                            std::uint32_t local = 0;
                            while (local < rings.mNodes.size() && rings.mNodes[local] != id)
                                ++local;
                            if (local == rings.mNodes.size()) {
                                rings.mNodes.push_back(id);
                                coords.push_back(detail::read_point(
                                    points, dim, rep_source[static_cast<std::size_t>(id)]));
                            }
                            rings.mFaceNodes.push_back(local);
                        }
                        rings.mFaceStart.push_back(
                            static_cast<std::uint32_t>(rings.mFaceNodes.size()));
                    }
                    if (detail::orient_rings(rings, coords.data()) ==
                        detail::RingOrientation::Unorientable) {
                        degen = true;
                    } else {
                        const detail::PolyMeasure pm = detail::poly_measure(rings, coords.data());
                        const double scale = pm.mSurfaceArea * std::sqrt(pm.mSurfaceArea);
                        if (!(std::abs(pm.mVolume) > (own_limit ? limit : eps * scale)))
                            degen = true;
                    }
                }
                degenerate[c] = degen ? 1 : 0;
                if (degen || !rOpts.drop_duplicate_cells)
                    return;
                // Duplicate key: the smallest id, the face count, then every
                // face's length and sorted distinct ids, the faces sorted.
                // Per-thread scratch: the sorted faces back to back, and
                // their order.
                static thread_local std::vector<std::int64_t> sorted;
                static thread_local std::vector<std::uint64_t> first, last, order;
                sorted.clear();
                first.clear();
                last.clear();
                std::int64_t smallest = std::numeric_limits<std::int64_t>::max();
                for (std::uint64_t f = f0; f < f1; ++f) {
                    const std::size_t begin = sorted.size();
                    sorted.insert(sorted.end(), face_begin(f), face_end(f));
                    std::sort(sorted.begin() + static_cast<std::ptrdiff_t>(begin), sorted.end());
                    sorted.erase(std::unique(sorted.begin() + static_cast<std::ptrdiff_t>(begin),
                                             sorted.end()),
                                 sorted.end());
                    first.push_back(begin);
                    last.push_back(sorted.size());
                    if (sorted.size() > begin)
                        smallest = std::min(smallest, sorted[begin]);
                }
                order.resize(f1 - f0);
                for (std::size_t i = 0; i < order.size(); ++i)
                    order[i] = i;
                const auto face_less = [&](std::uint64_t x, std::uint64_t y) {
                    return std::lexicographical_compare(
                        sorted.begin() + static_cast<std::ptrdiff_t>(first[x]),
                        sorted.begin() + static_cast<std::ptrdiff_t>(last[x]),
                        sorted.begin() + static_cast<std::ptrdiff_t>(first[y]),
                        sorted.begin() + static_cast<std::ptrdiff_t>(last[y]));
                };
                std::sort(order.begin(), order.end(), face_less);
                std::int64_t* key = key_flat.data() + key_start[c];
                std::int64_t* out_k = key;
                *out_k++ = smallest;
                *out_k++ = static_cast<std::int64_t>(order.size());
                for (const std::uint64_t i : order) {
                    *out_k++ = static_cast<std::int64_t>(last[i] - first[i]);
                    out_k = std::copy(sorted.begin() + static_cast<std::ptrdiff_t>(first[i]),
                                      sorted.begin() + static_cast<std::ptrdiff_t>(last[i]), out_k);
                }
                key_len[c] = static_cast<std::uint64_t>(out_k - key);
            });
            // Phase B: keep-first duplicates among the non-degenerate cells.
            const std::vector<std::uint8_t> duplicate = clean_later_duplicates(
                key_flat, key_start, key_len, degenerate, static_cast<std::size_t>(W));
            // Phase C (serial, stored order): counts and the kept cells.
            for (std::size_t c = 0; c < nc; ++c) {
                if (degenerate[c]) {
                    ++res.mCellsDroppedDegenerate;
                    continue;
                }
                if (duplicate[c]) {
                    ++res.mCellsDroppedDuplicate;
                    continue;
                }
                for (std::uint64_t f = st.mCell[c]; f < st.mCell[c + 1]; ++f) {
                    for (std::uint64_t i = st.mRow[f]; i < st.mRow[f + 1]; ++i) {
                        rep_used[static_cast<std::size_t>(st.mFlat[i])] = 1;
                        bo.poly_flat.push_back(st.mFlat[i]);
                    }
                    bo.poly_rows.push_back(static_cast<std::int64_t>(bo.poly_flat.size()));
                }
                bo.poly_faces.push_back(static_cast<std::int64_t>(bo.poly_rows.size() - 1));
                bo.kept_cells.push_back(static_cast<std::int64_t>(c));
            }
        } else if (cb.IsRagged()) {
            bo.kind = 1;
            // Phase A (parallel): welded rows, the degenerate test and the
            // duplicate key (the sorted row).
            const CleanStaged st = clean_stage_ragged(cb, weld_rep);
            std::vector<std::uint8_t> degenerate(nc, 0);
            // The key is the sorted row, as long as the row.
            std::vector<std::uint64_t> key_start, key_len;
            std::vector<std::int64_t> key_flat;
            if (rOpts.drop_duplicate_cells) {
                key_start.assign(st.mNode.begin(), st.mNode.end() - 1);
                key_len.assign(nc, 0);
                key_flat.resize(st.mNode[nc]);
            }
            parallel_for(nc, [&](std::size_t c) {
                const std::int64_t* row = st.mFlat.data() + st.mNode[c];
                const std::size_t sz = st.mNode[c + 1] - st.mNode[c];
                if (rOpts.drop_degenerate) {
                    static thread_local std::vector<std::int64_t> u;
                    u.assign(row, row + sz);
                    std::sort(u.begin(), u.end());
                    if (static_cast<std::size_t>(std::unique(u.begin(), u.end()) - u.begin()) < 3) {
                        degenerate[c] = 1;  // fewer than three distinct nodes is not a polygon
                        return;
                    }
                    static thread_local std::vector<Vec3> coords;
                    coords.resize(sz);
                    for (std::size_t k = 0; k < sz; ++k)
                        coords[k] = detail::read_point(
                            points, dim, rep_source[static_cast<std::size_t>(row[k])]);
                    if (!(detail::polygon_area(coords.data(), coords.size()) >
                          (own_limit ? limit : eps))) {
                        degenerate[c] = 1;
                        return;
                    }
                }
                if (rOpts.drop_duplicate_cells) {
                    std::int64_t* key = key_flat.data() + key_start[c];
                    std::copy(row, row + sz, key);
                    std::sort(key, key + sz);
                    key_len[c] = sz;
                }
            });
            const std::vector<std::uint8_t> duplicate = clean_later_duplicates(
                key_flat, key_start, key_len, degenerate, static_cast<std::size_t>(W));
            for (std::size_t c = 0; c < nc; ++c) {
                if (degenerate[c]) {
                    ++res.mCellsDroppedDegenerate;
                    continue;
                }
                if (duplicate[c]) {
                    ++res.mCellsDroppedDuplicate;
                    continue;
                }
                for (std::uint64_t i = st.mNode[c]; i < st.mNode[c + 1]; ++i) {
                    rep_used[static_cast<std::size_t>(st.mFlat[i])] = 1;
                    bo.poly_flat.push_back(st.mFlat[i]);
                }
                bo.poly_rows.push_back(static_cast<std::int64_t>(bo.poly_flat.size()));
                bo.kept_cells.push_back(static_cast<std::int64_t>(c));
            }
        } else {
            bo.kind = 0;
            const NDArray& conn = cb.Conn();
            const std::size_t npc = cb.NodesPerCell();
            bo.npc = npc;
            const int corner_count = detail::cell_corner_count(ct);
            const int cdim = cell_type_dimension(ct);

            // Phase A (parallel): welded rows and the degenerate test, per cell.
            std::vector<std::int64_t> rows(nc * npc);
            std::vector<std::uint8_t> degenerate(nc, 0);
            parallel_for(nc, [&](std::size_t c) {
                std::int64_t* row = rows.data() + c * npc;
                for (std::size_t k = 0; k < npc; ++k)
                    row[k] = clean_rep(weld_rep, detail::read_int(conn, c * npc + k));
                if (!rOpts.drop_degenerate)
                    return;
                // degenerate: repeated corner node, or near-zero measure.
                const int cc = corner_count > 0 ? corner_count : static_cast<int>(npc);
                for (int i = 0; i < cc; ++i)
                    for (int j = i + 1; j < cc; ++j)
                        if (row[i] == row[j]) {
                            degenerate[c] = 1;
                            return;
                        }
                if (corner_count > 0) {
                    static thread_local std::vector<Vec3> coords;
                    coords.resize(static_cast<std::size_t>(corner_count));
                    for (int i = 0; i < corner_count; ++i)
                        coords[static_cast<std::size_t>(i)] = detail::read_point(
                            points, dim, rep_source[static_cast<std::size_t>(row[i])]);
                    double measure = std::nan("");
                    if (cdim == 2)
                        measure = detail::polygon_area(coords.data(),
                                                       static_cast<std::size_t>(corner_count));
                    else if (cdim == 3)
                        measure = std::abs(detail::cell_volume_from_corners(coords.data(), ct));
                    if (!std::isnan(measure) && (own_limit ? measure <= limit : measure < eps))
                        degenerate[c] = 1;
                }
            });

            // Phase B: exact duplicates, keep-first. A kept cell is a
            // duplicate when an earlier non-degenerate cell has the same
            // sorted connectivity: group those cells' sorted rows
            // (detail/slot_runs.hpp) and drop every member of a run but its
            // first.
            std::vector<std::uint8_t> duplicate(nc, 0);
            if (rOpts.drop_duplicate_cells && npc > 0) {
                std::vector<std::uint64_t> live;
                live.reserve(nc);
                for (std::size_t c = 0; c < nc; ++c)
                    if (!degenerate[c])
                        live.push_back(c);
                std::vector<std::int64_t> sorted(live.size() * npc);
                parallel_for(live.size(), [&](std::size_t j) {
                    const std::int64_t* row = rows.data() + live[j] * npc;
                    std::int64_t* out = sorted.data() + j * npc;
                    std::copy(row, row + npc, out);
                    std::sort(out, out + npc);
                });
                std::vector<std::uint64_t> slots(live.size());
                for (std::size_t j = 0; j < live.size(); ++j)
                    slots[j] = j;
                const std::size_t nreps = rep_source.size();
                const detail::SlotRuns runs = detail::group_slots(
                    slots, nreps + 1,
                    [&](std::uint64_t j) {
                        const std::int64_t lo = sorted[j * npc];
                        return lo >= 0 && static_cast<std::size_t>(lo) < nreps
                                   ? static_cast<std::size_t>(lo)
                                   : nreps;
                    },
                    [&](std::uint64_t x, std::uint64_t y) {
                        return std::lexicographical_compare(
                            sorted.data() + x * npc, sorted.data() + (x + 1) * npc,
                            sorted.data() + y * npc, sorted.data() + (y + 1) * npc);
                    });
                parallel_for(runs.NumRuns(), [&](std::size_t r) {
                    for (const std::uint64_t* q = runs.Begin(r) + 1; q < runs.End(r); ++q)
                        duplicate[live[*q]] = 1;
                });
            }

            // Phase C (serial, stored order): counts and the kept rows.
            for (std::size_t c = 0; c < nc; ++c) {
                if (degenerate[c]) {
                    ++res.mCellsDroppedDegenerate;
                    continue;
                }
                if (duplicate[c]) {
                    ++res.mCellsDroppedDuplicate;
                    continue;
                }
                const std::int64_t* row = rows.data() + c * npc;
                for (std::size_t k = 0; k < npc; ++k) {
                    bo.rect_conn.push_back(row[k]);
                    rep_used[static_cast<std::size_t>(row[k])] = 1;
                }
                bo.kept_cells.push_back(static_cast<std::int64_t>(c));
            }
        }
        blocks.push_back(std::move(bo));
    }

    // --- point compaction (orphan removal) ----------------------------------
    std::vector<std::int64_t> new_point(static_cast<std::size_t>(W), -1);
    std::vector<std::int64_t> kept_reps;  // reps surviving, ascending
    for (std::int64_t r = 0; r < W; ++r) {
        if (!rOpts.remove_orphans || rep_used[static_cast<std::size_t>(r)]) {
            new_point[static_cast<std::size_t>(r)] = static_cast<std::int64_t>(kept_reps.size());
            kept_reps.push_back(r);
        }
    }
    const std::int64_t P = static_cast<std::int64_t>(kept_reps.size());
    res.mPointsRemovedOrphan = W - P;

    // point gather indices (output row -> source global point, keep-first).
    std::vector<std::int64_t> point_src(kept_reps.size());
    for (std::size_t j = 0; j < kept_reps.size(); ++j)
        point_src[j] = rep_source[static_cast<std::size_t>(kept_reps[j])];

    // --- emit points + point_data ------------------------------------------
    Mesh& out = res.mMesh;
    detail::subset_gather_points(rMesh, point_src, out);
    if (merge_mean && res.mPointsWelded > 0) {
        for (const std::string& name : rMesh.PointDataNames()) {
            const NDArray& src = rMesh.PointData(name);
            if (src.Shape().empty() || src.Shape()[0] != n)
                continue;
            NDArray merged = out.PointData(name);
            merged.MakeOwned();
            clean_mean_point_data(src, weld_rep, new_point, P, merged);
            out.AddPointData(name, std::move(merged));
        }
    }

    // --- emit cells (remap rep-space -> final point index) ------------------
    res.mCellMaps.clear();
    std::size_t bi = 0;
    for (const auto cb : rMesh.CellRange()) {
        BlockOut& bo = blocks[bi];
        // cell map: old local -> new local (or -1).
        NDArray cmap = NDArray::Uninit(DType::Int64, {cb.NumCells()});
        std::int64_t* cm = cmap.As<std::int64_t>();
        parallel_for_bw(cb.NumCells(), [&](std::size_t c) { cm[c] = -1; });
        parallel_for_bw(bo.kept_cells.size(), [&](std::size_t j) {
            cm[static_cast<std::size_t>(bo.kept_cells[j])] = static_cast<std::int64_t>(j);
        });
        res.mCellMaps.push_back(std::move(cmap));

        if (bo.kind == 0) {
            const std::size_t kept = bo.kept_cells.size();
            NDArray conn = NDArray::Uninit(DType::Int64, {kept, bo.npc});
            std::int64_t* cd = conn.As<std::int64_t>();
            parallel_for_bw(bo.rect_conn.size(), [&](std::size_t i) {
                cd[i] = new_point[static_cast<std::size_t>(bo.rect_conn[i])];
            });
            out.AddCellBlock(bo.type, std::move(conn));
        } else {
            parallel_for_bw(bo.poly_flat.size(), [&](std::size_t i) {
                bo.poly_flat[i] = new_point[static_cast<std::size_t>(bo.poly_flat[i])];
            });
            if (bo.kind == 1)
                out.AddPolygonBlock(bo.type, std::move(bo.poly_flat), std::move(bo.poly_rows));
            else
                out.AddPolyhedronBlock(bo.type, std::move(bo.poly_flat), std::move(bo.poly_rows),
                                       std::move(bo.poly_faces));
        }
        ++bi;
    }

    // --- emit cell_data (gather surviving cells per block) ------------------
    for (const std::string& name : rMesh.CellDataNames()) {
        std::vector<NDArray> outblocks;
        std::size_t b = 0;
        for (const auto cb : rMesh.CellRange()) {
            const NDArray& src = rMesh.CellData(name, b);
            const std::size_t rows = src.Shape().empty() ? 0 : src.Shape()[0];
            if (rows == cb.NumCells())
                outblocks.push_back(detail::subset_gather_rows(src, blocks[b].kept_cells));
            else {
                NDArray c = src;
                c.MakeOwned();
                outblocks.push_back(std::move(c));
            }
            ++b;
        }
        out.AddCellData(name, std::move(outblocks));
    }
    for (const std::string& name : rMesh.FieldDataNames()) {
        NDArray c = rMesh.FieldData(name);
        c.MakeOwned();
        out.AddFieldData(name, std::move(c));
    }

    // --- point map (input global -> output point, or -1) --------------------
    res.mPointMap = NDArray::Uninit(DType::Int64, {n});
    std::int64_t* pm = res.mPointMap.As<std::int64_t>();
    parallel_for_bw(
        n, [&](std::size_t g) { pm[g] = new_point[static_cast<std::size_t>(weld_rep[g])]; });

    // --- named regions ------------------------------------------------------
    // Block structure is 1:1 and cell types are unchanged, so this is a Direct
    // map and side-set facets survive along with their cells.
    {
        detail::RegionRemap rmap;
        rmap.pPointMap = &res.mPointMap;
        rmap.mCellMapKind = detail::CellMapKind::Direct;
        rmap.pCellMaps = &res.mCellMaps;
        rmap.mOpName = "clean";
        detail::remap_regions(rMesh, out, rmap);
    }

    return res;
}

}  // namespace meshioplusplus
