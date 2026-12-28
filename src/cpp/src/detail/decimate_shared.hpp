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
 * @file detail/decimate_shared.hpp
 * @brief The collapse-loop and emission plumbing surface `decimate` and volume
 * `decimate_volume` share, beyond the installed `decimate_common.hpp`.
 *
 * A **core-private** header (the `slot_runs.hpp` precedent): no installed
 * header names it, and it adds nothing to the API or the ABI. Every body was
 * moved verbatim out of the two operations -- same floating-point expressions,
 * same evaluation order, same iteration order -- so their outputs (pinned by
 * the determinism digests) are unchanged. Where the two copies differed only
 * in corners per cell (3 for a triangle, 4 for a tet), the helper is a
 * template on that count.
 */

// System includes
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/decimate_common.hpp"
#include "meshioplusplus/detail/region_remap.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/ndarray.hpp"
#include "meshioplusplus/operations/decimate.hpp"

namespace meshioplusplus {
namespace detail {

/// `decimate` without the warning when pinning stops a run short of its
/// target: `tile` runs one per tile and counts those itself.
DecimateResult decimate_quiet(const Mesh& rMesh, const DecimateOptions& rOptions);

/// The resolved stopping criterion of either decimation. `mTarget` (a face
/// or cell count) only means something when `mUseTarget` is set; a ratio is
/// turned into a count (`decim_ratio_target`) once the count is known.
struct DecimStop {
    bool mUseTarget = false;
    bool mUseMaxError = false;
    std::int64_t mTarget = -1;
    double mMaxError = -1.0;
};

/**
 * @brief Exactly one of `target_ratio` (in (0, 1]), the absolute count and
 * `max_error`, each negative when unset; std::invalid_argument otherwise.
 * @param rPrefix Each message's start (`"meshio++: decimate: "`).
 * @param pCountName The count's keyword (`target_faces`, `target_cells`).
 */
DecimStop decim_resolve_stop(double TargetRatio, std::int64_t TargetCount, double MaxError,
                             const std::string& rPrefix, const char* pCountName);

/// A `frozen` mask is empty or has one entry per point; std::invalid_argument otherwise.
void decim_check_frozen(std::size_t FrozenSize, std::size_t NumPoints, const std::string& rPrefix);

/// The count a ratio keeps of @p Count: `max(1, int64(Ratio * Count + 0.5))`,
/// truncation rather than `llround`, whose tie rule the numpy twin cannot
/// reproduce with `int(x + 0.5)`.
std::int64_t decim_ratio_target(double Ratio, std::size_t Count);

/// A Float64 working copy of a float-kind point_data array, blended in place
/// at each collapse commit.
struct DecimFloatData {
    std::string mName;
    std::size_t mNumComponents = 0;
    std::vector<double> mValues;  // n * mNumComponents
};

/// Float64 working copies of `rMesh`'s float-kind point_data with `n` rows,
/// in point-data name order.
std::vector<DecimFloatData> decim_float_working_copies(const Mesh& rMesh, std::size_t n);

/// The pin mask: caller's `rFrozen` | `rBoundary` (under `PreserveBoundary`)
/// | crease endpoints of the triangle mesh `rCorners`/`rNormals` (under
/// `PreserveFeatures`).
std::vector<std::uint8_t> decim_pin_mask(const std::vector<std::uint8_t>& rFrozen,
                                         const std::vector<std::uint8_t>& rBoundary,
                                         bool PreserveBoundary, bool PreserveFeatures,
                                         double FeatureAngleDeg,
                                         const std::vector<std::int64_t>& rCorners,
                                         const std::vector<double>& rNormals, std::size_t n);

/**
 * @brief The normal-flip / degenerate-survivor sweep over the faces incident
 * to `a` or `b` (the sorted rows `rFa`, `rFb`), in ascending face index.
 *
 * Faces in the sorted `rShared` die in the collapse and impose no constraint;
 * an already degenerate face (zero normal) imposes none either. `rMerged` is
 * scratch storage. Returns `true` when some surviving face would flip.
 */
bool decim_any_normal_flip(const std::vector<double>& rXyz,
                           const std::vector<std::int64_t>& rCorners,
                           const std::vector<std::int64_t>& rFa,
                           const std::vector<std::int64_t>& rFb,
                           const std::vector<std::int64_t>& rShared, std::int64_t a, std::int64_t b,
                           const double* pPlaced, std::vector<std::int64_t>& rMerged);

/// Commit's FP part: blends the float data of survivor `s` toward removed `r`
/// by the placed point's projection onto the edge, moves `s` to `pPlaced`,
/// and adds `r`'s quadric into `s`'s.
void decim_commit_blend(std::vector<double>& rXyz, std::vector<double>& rQuads,
                        std::vector<DecimFloatData>& rFloatData, const double* pPlaced,
                        std::int64_t s, std::int64_t r);

/// The used input points' working coordinates, cast back once to `rPoints`'
/// dtype.
NDArray decim_emit_points(const NDArray& rPoints, const std::vector<double>& rXyz,
                          const std::vector<char>& rUsed, std::size_t n, std::size_t num_used,
                          std::size_t dim);

/// Copies `rSrc`'s cell_data (alive rows only, `rBlockBase` giving each
/// block's first global cell id; `pSkipName`, when non-null, is not
/// forwarded), point_data (float-kind from `rFloatData`, others as the used
/// rows) and field_data into `rOut`.
void decim_emit_data(const Mesh& rSrc, const std::vector<std::uint8_t>& rAlive,
                     const std::vector<std::int64_t>& rBlockBase, const char* pSkipName,
                     const std::vector<DecimFloatData>& rFloatData, const std::vector<char>& rUsed,
                     std::size_t n, std::size_t num_used, Mesh& rOut);

/// Every input point's survivor's output index (follows `rSuccessor` chains).
NDArray decim_point_map(const std::vector<std::int64_t>& rSuccessor,
                        const std::vector<std::int64_t>& rRemap, std::size_t n);

/// Sorted unique corners of the cells `rRows` (indices into the flat
/// `K`-per-cell `rConn`), minus `v` itself.
template <int K>
void decim_corner_ring_into(const std::vector<std::int64_t>& rRows,
                            const std::vector<std::int64_t>& rConn, std::int64_t v,
                            std::vector<std::int64_t>& rRing) {
    rRing.clear();
    rRing.reserve(rRows.size() * (K - 1));
    for (std::int64_t f : rRows) {
        const std::int64_t* c = rConn.data() + static_cast<std::size_t>(f) * K;
        for (int k = 0; k < K; ++k)
            if (c[k] != v)
                rRing.push_back(c[k]);
    }
    std::sort(rRing.begin(), rRing.end());
    rRing.erase(std::unique(rRing.begin(), rRing.end()), rRing.end());
}

/// The same ring, returned by value.
template <int K>
std::vector<std::int64_t> decim_corner_ring(const std::vector<std::int64_t>& rRows,
                                            const std::vector<std::int64_t>& rConn,
                                            std::int64_t v) {
    std::vector<std::int64_t> ring;
    decim_corner_ring_into<K>(rRows, rConn, v, ring);
    return ring;
}

/// Kill the `rShared` cells (removing them from every corner's row), then
/// migrate removed vertex `r`'s remaining alive cells onto survivor `s` and
/// clear `r`'s row. `rConn` is flat `K`-per-cell.
template <int K>
void decim_kill_and_migrate(std::vector<std::int64_t>& rConn,
                            std::vector<std::vector<std::int64_t>>& rRows,
                            std::vector<std::uint8_t>& rAlive,
                            const std::vector<std::int64_t>& rShared, std::int64_t s,
                            std::int64_t r) {
    for (const std::int64_t f : rShared) {
        rAlive[static_cast<std::size_t>(f)] = 0;
        const std::int64_t* c = rConn.data() + static_cast<std::size_t>(f) * K;
        for (int k = 0; k < K; ++k)
            if (c[k] != s && c[k] != r)
                decim_sorted_erase(rRows[static_cast<std::size_t>(c[k])], f);
        decim_sorted_erase(rRows[static_cast<std::size_t>(s)], f);
    }
    std::vector<std::int64_t>& src = rRows[static_cast<std::size_t>(r)];
    std::size_t write = 0;
    for (const std::int64_t f : src) {
        if (!rAlive[static_cast<std::size_t>(f)])
            continue;  // was in shared
        std::int64_t* c = rConn.data() + static_cast<std::size_t>(f) * K;
        for (int k = 0; k < K; ++k)
            if (c[k] == r)
                c[k] = s;
        src[write++] = f;
    }
    if (write > 0) {
        std::vector<std::int64_t>& dst = rRows[static_cast<std::size_t>(s)];
        // Both dst and src[0..write) are strictly sorted and disjoint (shared
        // cells were already erased from dst and skipped in src).
        static thread_local std::vector<std::int64_t> merged;
        merged.clear();
        merged.reserve(dst.size() + write);
        std::size_t i = 0;
        std::size_t j = 0;
        while (i < dst.size() && j < write) {
            if (dst[i] < src[j])
                merged.push_back(dst[i++]);
            else
                merged.push_back(src[j++]);
        }
        while (i < dst.size())
            merged.push_back(dst[i++]);
        while (j < write)
            merged.push_back(src[j++]);
        dst.swap(merged);
    }
    src.clear();
}

/// Emits one `K`-corner block of type `Type` per block of `rSrc` (1:1, possibly
/// empty): the alive cells of the flat `rConn` in their original order, their
/// corners renumbered through `rRemap`, and per block the cell map from
/// `rIn`'s cells (input cell -> output row, -1 for a removed cell) into
/// `rCellMaps`. `pParentName` names an int cell_data of `rSrc` mapping each of
/// its cells to the `rIn` cell it came from (decimate's `convert:parent_cell`,
/// which simplexify adds), whose first surviving child is its entry; nullptr
/// (decimate_volume, which works on its input) is the identity.
template <int K>
void decim_emit_blocks(const Mesh& rIn, const Mesh& rSrc, const char* pParentName,
                       const std::vector<std::uint8_t>& rAlive,
                       const std::vector<std::int64_t>& rConn,
                       const std::vector<std::int64_t>& rBases,
                       const std::vector<std::int64_t>& rRemap, CellType Type, Mesh& rOut,
                       std::vector<NDArray>& rCellMaps);

/// Carries `rIn`'s named regions onto the decimated `rOut` through its point
/// map and per-block cell maps (`FirstChild` for decimate, `Direct` for
/// decimate_volume); see detail/region_remap.hpp.
void decim_remap_regions(const Mesh& rIn, Mesh& rOut, const NDArray& rPointMap,
                         const std::vector<NDArray>& rCellMaps, CellMapKind Kind,
                         const char* pOpName);

/// Marks in `rUsed` every corner of an alive cell of the flat `K`-per-cell
/// `rConn`, numbers the used points ascending into `rRemap` (-1 elsewhere),
/// and returns how many are used.
template <int K>
std::size_t decim_compact_points(const std::vector<std::uint8_t>& rAlive,
                                 const std::vector<std::int64_t>& rConn, std::size_t n,
                                 std::vector<char>& rUsed, std::vector<std::int64_t>& rRemap) {
    rUsed.assign(n, 0);
    for (std::size_t f = 0; f < rAlive.size(); ++f)
        if (rAlive[f])
            for (int k = 0; k < K; ++k)
                rUsed[static_cast<std::size_t>(rConn[f * K + static_cast<std::size_t>(k)])] = 1;
    rRemap.assign(n, -1);
    std::size_t num_used = 0;
    for (std::size_t i = 0; i < n; ++i)
        if (rUsed[i])
            rRemap[i] = static_cast<std::int64_t>(num_used++);
    return num_used;
}

}  // namespace detail
}  // namespace meshioplusplus
