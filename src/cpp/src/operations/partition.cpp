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
// Mesh partitioning into N balanced parts: Hilbert space-filling-curve cut
// (always available) or KaHIP kaffpa() on the shared-face dual graph (optional,
// -DMESHIOPLUSPLUS_WITH_KAHIP=ON; the KaHIP wrapper is ported from the Kratos
// KaHIPApplication). Built entirely through the uniform mesh API so it compiles
// under every mesh backend. See operations/partition.hpp for the contract.

// System includes
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/operations/partition.hpp"
#include "meshioplusplus/providers.hpp"
#include "meshioplusplus/operations/data_common.hpp"
#include "meshioplusplus/detail/cell_adjacency.hpp"
#include "meshioplusplus/detail/cell_index.hpp"
#include "meshioplusplus/detail/space_filling.hpp"
#include "meshioplusplus/detail/subset.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/parallel.hpp"

// Project includes (private, not installed)
#include "../detail/cell_centroids.hpp"
#include "../detail/dual_graph.hpp"
#include "../detail/ghost_names.hpp"
#include "../detail/sfc_quantize.hpp"

#ifdef MESHIOPLUSPLUS_HAS_KAHIP
// External includes
#include <kaHIP_interface.h>  // IWYU pragma: keep
#endif

namespace meshioplusplus {

namespace {

// --- shared helpers ----------------------------------------------------------

// Total cell count across all blocks (the global cell numbering size).
std::size_t partition_total_cells(const Mesh& rMesh) {
    std::size_t total = 0;
    for (const auto cb : rMesh.CellRange())
        total += cb.NumCells();
    return total;
}

// The validated per-cell weights (global cell order) from a scalar numeric
// cell_data array.
std::vector<double> partition_weights(const Mesh& rMesh, const std::string& rKey,
                                      std::size_t total) {
    const std::size_t nblocks = rMesh.NumCellBlocks();
    if (!rMesh.HasCellData(rKey))
        throw std::invalid_argument("partition: " +
                                    data_unknown_key_message(rMesh, DataLocation::Cell, rKey));
    if (rMesh.CellDataNumBlocks(rKey) != nblocks)
        throw std::invalid_argument("partition: weights cell_data '" + rKey +
                                    "' does not cover every cell block");

    std::vector<double> weights;
    weights.reserve(total);
    double sum = 0.0;
    std::size_t b = 0;
    for (const auto cb : rMesh.CellRange()) {
        const NDArray& a = rMesh.CellData(rKey, b);
        const std::size_t rows = a.Shape().empty() ? 0 : a.Shape()[0];
        if (rows != cb.NumCells())
            throw std::invalid_argument("partition: weights cell_data '" + rKey + "' has " +
                                        std::to_string(rows) + " rows on a block of " +
                                        std::to_string(cb.NumCells()) + " cells");
        if (data_num_components(a) != 1)
            throw std::invalid_argument("partition: weights cell_data '" + rKey +
                                        "' must be scalar (one component per cell)");
        for (std::size_t c = 0; c < rows; ++c) {
            const double w = detail::read_double(a, c);
            if (!std::isfinite(w))
                throw std::invalid_argument("partition: weights cell_data '" + rKey +
                                            "' contains a non-finite value");
            if (w < 0.0)
                throw std::invalid_argument("partition: weights cell_data '" + rKey +
                                            "' contains a negative value");
            weights.push_back(w);
            sum += w;
        }
        ++b;
    }
    if (!(sum > 0.0))
        throw std::invalid_argument("partition: weights cell_data '" + rKey +
                                    "' has zero total weight");
    return weights;
}

// --- SFC method --------------------------------------------------------------

// Hilbert-curve cut of the cell centroids. Deterministic by construction: the
// keys are filled into disjoint slots in parallel, the argsort is a serial
// stable radix sort (ties broken by cell index) and the cut is a serial integer /
// prefix-sum rule, so the assignment is byte-identical across mesh backends
// and thread counts.
std::vector<int> partition_sfc_parts(const Mesh& rMesh, const PartitionOptions& rOptions,
                                     const std::vector<double>& rWeights, std::size_t total) {
    const int nparts = rOptions.mNParts;
    std::vector<int> parts(total, 0);
    if (total == 0 || nparts == 1)
        return parts;

    const std::vector<double> cent = detail::cell_centroids(rMesh, total);
    const std::size_t dim = std::min<std::size_t>(rMesh.PointDim(), 3);
    const int bits = detail::sfc_bits;

    // Bounding box of the centroids (serial, deterministic).
    double lo[3] = {std::numeric_limits<double>::infinity(),
                    std::numeric_limits<double>::infinity(),
                    std::numeric_limits<double>::infinity()};
    double hi[3] = {-std::numeric_limits<double>::infinity(),
                    -std::numeric_limits<double>::infinity(),
                    -std::numeric_limits<double>::infinity()};
    for (std::size_t i = 0; i < total; ++i) {
        for (std::size_t d = 0; d < dim; ++d) {
            const double c = cent[3 * i + d];
            lo[d] = std::min(lo[d], c);
            hi[d] = std::max(hi[d], c);
        }
    }
    double scale[3] = {0.0, 0.0, 0.0};
    detail::sfc_axis_scales(lo, hi, dim, bits, scale);

    // Quantize + Hilbert key per centroid (disjoint slots, parallel-safe).
    std::vector<std::uint64_t> keys(total);
    parallel_for(total, [&](std::size_t i) {
        std::uint32_t q[3] = {0, 0, 0};
        for (std::size_t d = 0; d < dim; ++d) {
            const double t = (cent[3 * i + d] - lo[d]) * scale[d];
            q[d] = detail::sfc_quantize(t, bits);
        }
        keys[i] = detail::sfc_hilbert_key(q, bits);
    });

    // Serial stable argsort along the curve (ties broken by cell index): an
    // LSD radix sort on the key, the order std::stable_sort gave.
    const std::vector<std::int64_t> order = detail::sfc_stable_argsort(keys);

    // Serial cut into nparts contiguous ranges.
    if (rWeights.empty()) {
        // Pure integer rule: part sizes are floor(n/k) or ceil(n/k) (<= 1 apart).
        for (std::size_t r = 0; r < total; ++r)
            parts[static_cast<std::size_t>(order[r])] = static_cast<int>(
                (static_cast<std::int64_t>(r) * nparts) / static_cast<std::int64_t>(total));
    } else {
        // Each cell goes to the ideal interval containing its weight midpoint;
        // midpoints are nondecreasing along the curve, so parts stay contiguous.
        double sum = 0.0;
        for (double w : rWeights)
            sum += w;
        double prefix = 0.0;
        for (std::size_t r = 0; r < total; ++r) {
            const double w = rWeights[static_cast<std::size_t>(order[r])];
            int p = static_cast<int>(std::floor((prefix + 0.5 * w) * nparts / sum));
            p = std::min(nparts - 1, std::max(0, p));
            parts[static_cast<std::size_t>(order[r])] = p;
            prefix += w;
        }
    }
    return parts;
}

// --- KaHIP method ------------------------------------------------------------

#ifdef MESHIOPLUSPLUS_HAS_KAHIP

// Per-cell part assignment via KaHIP's serial kaffpa() (ported from the Kratos
// KaHIPApplication's KaHIPPartitioner). The CSR buffers are built in the index
// width the *installed* KaHIP library uses -- kahip_sizeof_idx() at runtime,
// never the compile-time kahip_idx typedef, whose default (int32) need not
// match a -D64BITMODE=On build of the library.
std::vector<int> partition_kahip_parts(const Mesh& rMesh, const PartitionOptions& rOptions,
                                       const std::vector<double>& rWeights, std::size_t total) {
    const int nparts = rOptions.mNParts;
    if (total == 0)
        return {};
    if (nparts == 1)
        return std::vector<int>(total, 0);
    if (total > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        throw std::invalid_argument(
            "partition: mesh has " + std::to_string(total) +
            " cells; KaHIP's kaffpa interface indexes cells with a 32-bit int");

    detail::DualGraphCsr graph = detail::build_facet_dual_graph(rMesh, total);

    // Vertex weights: kaffpa takes int; scale so the total maps to ~2^30
    // (relative weights preserved, sums safe in a 32-bit KaHIP build), with a
    // floor of 1 so no cell becomes weightless.
    std::vector<int> vwgt;
    if (!rWeights.empty()) {
        double sum = 0.0;
        for (double w : rWeights)
            sum += w;
        const double scale = static_cast<double>(std::int64_t(1) << 30) / sum;
        vwgt.resize(total);
        for (std::size_t i = 0; i < total; ++i)
            vwgt[i] = static_cast<int>(std::max<long long>(1, std::llround(rWeights[i] * scale)));
    }

    int n = static_cast<int>(total);
    int k = nparts;
    double imbalance = rOptions.mImbalance;  // kaffpa takes a non-const pointer
    int mode = ECO;
    switch (rOptions.mMode) {
        case PartitionMode::Fast:
            mode = FAST;
            break;
        case PartitionMode::Eco:
            mode = ECO;
            break;
        case PartitionMode::Strong:
            mode = STRONG;
            break;
    }
    int* p_vwgt = vwgt.empty() ? nullptr : vwgt.data();
    std::vector<int> part(total, 0);

    const int idx_width = kahip_sizeof_idx();
    if (idx_width == 8) {
        // 64-bit KaHIP: our CSR is already int64 -- pass it straight through.
        std::int64_t edgecut = 0;
        kaffpa(&n, p_vwgt, reinterpret_cast<kahip_idx*>(graph.mXadj.data()), nullptr,
               reinterpret_cast<kahip_idx*>(graph.mAdjncy.data()), &k, &imbalance,
               /*suppress_output=*/true, rOptions.mSeed, mode,
               reinterpret_cast<kahip_idx*>(&edgecut), part.data());
    } else {
        // 32-bit KaHIP: narrow the CSR, guarding against overflow.
        if (graph.mXadj[total] > std::numeric_limits<std::int32_t>::max())
            throw std::invalid_argument(
                "partition: the dual graph has " + std::to_string(graph.mXadj[total]) +
                " directed edges, which overflows this KaHIP build's 32-bit indices; "
                "rebuild KaHIP with -D64BITMODE=On");
        std::vector<std::int32_t> xadj(graph.mXadj.begin(), graph.mXadj.end());
        std::vector<std::int32_t> adjncy(graph.mAdjncy.begin(), graph.mAdjncy.end());
        std::int32_t edgecut = 0;
        kaffpa(&n, p_vwgt, reinterpret_cast<kahip_idx*>(xadj.data()), nullptr,
               reinterpret_cast<kahip_idx*>(adjncy.data()), &k, &imbalance,
               /*suppress_output=*/true, rOptions.mSeed, mode,
               reinterpret_cast<kahip_idx*>(&edgecut), part.data());
    }
    return part;
}

#else  // !MESHIOPLUSPLUS_HAS_KAHIP

// Always defined so `method == KaHIP` fails with an error naming the CMake
// option (registry_compiled_out() / vtk_codec_* spirit) -- never a link error,
// never a silent downgrade to SFC.
std::vector<int> partition_kahip_parts(const Mesh& rMesh, const PartitionOptions& rOptions,
                                       const std::vector<double>& rWeights, std::size_t total) {
    (void)rMesh;
    (void)rOptions;
    (void)rWeights;
    (void)total;
    throw std::invalid_argument(
        "partition: method 'kahip' requires a build with -DMESHIOPLUSPLUS_WITH_KAHIP=ON");
}

#endif  // MESHIOPLUSPLUS_HAS_KAHIP

// --- dispatch ----------------------------------------------------------------

// --- ghost (halo) layers -----------------------------------------------------
//
// The cell <-> node incidences live in `detail/cell_adjacency.hpp`, shared with
// `gradient`'s least-squares stencil so the two cannot disagree about what
// "shares a node" means. They used to be private to this file, and read dense
// connectivity as `Conn().As<std::int64_t>()` -- which performs no dtype check,
// so on a MESHIO-backed mesh carrying Int32 connectivity every node id was two
// fused Int32 entries. Most such ids failed the range filter below and simply
// vanished, leaving halos silently too small; the shared helper reads through
// `detail::read_int` instead.

// KaHIP and the graph-partitioner providers take the allowed imbalance as a fraction.
void partition_check_imbalance(const PartitionOptions& rOptions) {
    if (!(rOptions.mImbalance > 0.0 && rOptions.mImbalance < 1.0))
        throw std::invalid_argument("partition: imbalance must be in (0, 1), got " +
                                    std::to_string(rOptions.mImbalance));
}

// Run a registered GraphPartitionerProvider on the mesh's facet dual graph.
std::vector<int> partition_provider_parts(const Mesh& rMesh, const PartitionOptions& rOptions,
                                          const GraphPartitionerProvider& rProvider,
                                          const std::vector<double>& rWeights, std::size_t total) {
    if (total == 0)
        return {};
    if (rOptions.mNParts == 1)
        return std::vector<int>(total, 0);
    partition_check_imbalance(rOptions);
    const detail::DualGraphCsr graph = detail::build_facet_dual_graph(rMesh, total);
    std::vector<std::int64_t> scaled_w;
    if (!rWeights.empty()) {
        double max_w = 0.0;
        for (double w : rWeights)
            max_w = std::max(max_w, w);
        const double scale = max_w > 0.0 ? (1.0e6 / max_w) : 1.0;
        scaled_w.resize(total);
        for (std::size_t i = 0; i < total; ++i)
            scaled_w[i] = std::max<std::int64_t>(
                1, static_cast<std::int64_t>(std::floor(rWeights[i] * scale + 0.5)));
    }
    GraphPartitionerRequest req;
    req.mpXadj = graph.mXadj.data();
    req.mpAdjncy = graph.mAdjncy.data();
    req.mNumVertices = total;
    req.mNParts = rOptions.mNParts;
    req.mImbalance = rOptions.mImbalance;
    req.mMode = rOptions.mMode == PartitionMode::Fast     ? 0
                : rOptions.mMode == PartitionMode::Strong ? 2
                                                          : 1;
    req.mSeed = rOptions.mSeed;
    req.mpWeights = scaled_w.empty() ? nullptr : scaled_w.data();
    const std::vector<std::int64_t> raw = rProvider.mPartition(req);
    if (raw.size() != total)
        throw std::runtime_error("partition: provider '" + rProvider.mName +
                                 "' returned wrong label count");
    std::vector<int> out(total);
    for (std::size_t i = 0; i < total; ++i)
        out[i] = static_cast<int>(raw[i]);
    return out;
}

// Connected-parts post-pass (roadmap 9.7.3): keep each part's largest facet-connected
// component and reassign disconnected islands to the neighbour sharing the most facets.
void partition_connected_postpass(const Mesh& rMesh, std::vector<int>& rParts, int NParts,
                                  std::size_t Total) {
    if (Total == 0 || NParts <= 1)
        return;
    const detail::DualGraphCsr graph =
        detail::build_facet_dual_graph(rMesh, Total, /*PolygonRings=*/true);
    std::vector<std::size_t> queue;
    queue.reserve(Total);
    std::vector<std::int32_t> comp_id(Total, -1);

    for (int pass = 0; pass < 32; ++pass) {
        bool changed = false;
        std::fill(comp_id.begin(), comp_id.end(), -1);
        for (int p = 0; p < NParts; ++p) {
            std::vector<std::vector<std::size_t>> comps;
            for (std::size_t i = 0; i < Total; ++i) {
                if (rParts[i] != p || comp_id[i] >= 0)
                    continue;
                const std::int32_t cid = static_cast<std::int32_t>(comps.size());
                comps.emplace_back();
                auto& comp = comps.back();
                queue.clear();
                queue.push_back(i);
                comp_id[i] = cid;
                for (std::size_t qi = 0; qi < queue.size(); ++qi) {
                    const std::size_t u = queue[qi];
                    comp.push_back(u);
                    for (std::int64_t ei = graph.mXadj[u]; ei < graph.mXadj[u + 1]; ++ei) {
                        const std::size_t v =
                            static_cast<std::size_t>(graph.mAdjncy[static_cast<std::size_t>(ei)]);
                        if (rParts[v] == p && comp_id[v] < 0) {
                            comp_id[v] = cid;
                            queue.push_back(v);
                        }
                    }
                }
            }
            if (comps.size() <= 1)
                continue;
            // Keep the largest component (ties broken by smallest lowest cell id, i.e., earliest
            // index).
            std::size_t best = 0;
            for (std::size_t k = 1; k < comps.size(); ++k) {
                if (comps[k].size() > comps[best].size())
                    best = k;
            }
            for (std::size_t k = 0; k < comps.size(); ++k) {
                if (k == best)
                    continue;
                std::vector<std::size_t> border_counts(static_cast<std::size_t>(NParts), 0);
                for (std::size_t u : comps[k]) {
                    for (std::int64_t ei = graph.mXadj[u]; ei < graph.mXadj[u + 1]; ++ei) {
                        const int np = rParts[static_cast<std::size_t>(
                            graph.mAdjncy[static_cast<std::size_t>(ei)])];
                        if (np != p && np >= 0 && np < NParts)
                            ++border_counts[static_cast<std::size_t>(np)];
                    }
                }
                int target = -1;
                std::size_t max_facets = 0;
                for (int q = 0; q < NParts; ++q) {
                    if (border_counts[static_cast<std::size_t>(q)] > max_facets) {
                        max_facets = border_counts[static_cast<std::size_t>(q)];
                        target = q;
                    }
                }
                if (target >= 0) {
                    for (std::size_t u : comps[k])
                        rParts[u] = target;
                    changed = true;
                }
            }
        }
        if (!changed)
            break;
    }
}

// Validate the options and resolve Auto to a concrete method.
PartitionMethod partition_resolve_method(const PartitionOptions& rOptions) {
    if (rOptions.mNParts < 1)
        throw std::invalid_argument("partition: nparts must be >= 1, got " +
                                    std::to_string(rOptions.mNParts));
    if (rOptions.mGhostLayers < 0)
        throw std::invalid_argument("partition: ghost_layers must be >= 0, got " +
                                    std::to_string(rOptions.mGhostLayers));
    PartitionMethod method = rOptions.mMethod;
    if (method == PartitionMethod::Auto)
        method = partition_has_kahip() ? PartitionMethod::KaHIP : PartitionMethod::SFC;
    if (method == PartitionMethod::KaHIP)
        partition_check_imbalance(rOptions);
    return method;
}

// The per-global-cell part assignment (values in [0, nparts)).
std::vector<int> partition_compute_parts(const Mesh& rMesh, const PartitionOptions& rOptions) {
    if (rOptions.mNParts < 1)
        throw std::invalid_argument("partition: nparts must be >= 1, got " +
                                    std::to_string(rOptions.mNParts));
    if (rOptions.mGhostLayers < 0)
        throw std::invalid_argument("partition: ghost_layers must be >= 0, got " +
                                    std::to_string(rOptions.mGhostLayers));
    const std::size_t total = partition_total_cells(rMesh);
    std::vector<double> weights;
    if (!rOptions.mWeightsKey.empty())
        weights = partition_weights(rMesh, rOptions.mWeightsKey, total);

    std::vector<int> parts;
    if (!rOptions.mMethodName.empty()) {
        const std::string& name = rOptions.mMethodName;
        if (name == "sfc" || name == "hilbert") {
            parts = partition_sfc_parts(rMesh, rOptions, weights, total);
        } else if (name == "auto") {
            if (auto prov = graph_partitioner("kahip"))
                parts = partition_provider_parts(rMesh, rOptions, *prov, weights, total);
            else if (partition_has_kahip()) {
                partition_check_imbalance(rOptions);
                parts = partition_kahip_parts(rMesh, rOptions, weights, total);
            } else
                parts = partition_sfc_parts(rMesh, rOptions, weights, total);
        } else if (auto prov = graph_partitioner(name)) {
            parts = partition_provider_parts(rMesh, rOptions, *prov, weights, total);
        } else if (name == "kahip") {
            partition_check_imbalance(rOptions);
            parts = partition_kahip_parts(rMesh, rOptions, weights, total);
        } else {
            throw std::invalid_argument("partition: unknown or unavailable method '" + name +
                                        "' (register a GraphPartitionerProvider or use 'sfc')");
        }
    } else {
        const PartitionMethod method = partition_resolve_method(rOptions);
        if (method == PartitionMethod::KaHIP) {
            if (auto prov = graph_partitioner("kahip"))
                parts = partition_provider_parts(rMesh, rOptions, *prov, weights, total);
            else
                parts = partition_kahip_parts(rMesh, rOptions, weights, total);
        } else {
            parts = partition_sfc_parts(rMesh, rOptions, weights, total);
        }
    }
    if (rOptions.mConnectedParts)
        partition_connected_postpass(rMesh, parts, rOptions.mNParts, total);
    return parts;
}

}  // namespace

PartitionMethod partition_method_from_name(const std::string& rName) {
    if (rName == "sfc" || rName == "hilbert")
        return PartitionMethod::SFC;
    if (rName == "kahip")
        return PartitionMethod::KaHIP;
    if (rName == "auto" || rName.empty())
        return PartitionMethod::Auto;
    throw std::invalid_argument("partition: unknown method '" + rName +
                                "' (expected 'sfc', 'kahip', or 'auto')");
}

PartitionMode partition_mode_from_name(const std::string& rName) {
    if (rName == "fast")
        return PartitionMode::Fast;
    if (rName == "eco" || rName.empty())
        return PartitionMode::Eco;
    if (rName == "strong")
        return PartitionMode::Strong;
    throw std::invalid_argument("partition: unknown mode '" + rName +
                                "' (expected 'fast', 'eco', or 'strong')");
}

bool partition_has_kahip() noexcept {
#ifdef MESHIOPLUSPLUS_HAS_KAHIP
    return true;
#else
    return false;
#endif
}

std::vector<NDArray> partition_labels(const Mesh& rMesh, const PartitionOptions& rOptions) {
    // One label per input cell IS the ownership map; ghosting is a property of
    // the extracted pieces (a cell can be a ghost of several parts at once), so
    // it cannot be expressed here. Refuse rather than silently ignore it.
    if (rOptions.mGhostLayers != 0)
        throw std::invalid_argument(
            "partition_labels: ghost_layers has no meaning for a flat per-cell label array "
            "(a cell may be a ghost of several parts); use partition() for ghosted pieces");
    const std::vector<int> parts = partition_compute_parts(rMesh, rOptions);
    std::vector<NDArray> out;
    out.reserve(rMesh.NumCellBlocks());
    std::size_t base = 0;
    for (const auto cb : rMesh.CellRange()) {
        const std::size_t ncells = cb.NumCells();
        NDArray a = NDArray::Uninit(DType::Int64, {ncells});
        std::int64_t* dst = a.As<std::int64_t>();
        for (std::size_t c = 0; c < ncells; ++c)
            dst[c] = static_cast<std::int64_t>(parts[base + c]);
        out.push_back(std::move(a));
        base += ncells;
    }
    return out;
}

PartitionResult partition(const Mesh& rMesh, const PartitionOptions& rOptions) {
    const std::vector<int> parts = partition_compute_parts(rMesh, rOptions);
    const std::size_t nblocks = rMesh.NumCellBlocks();
    const std::size_t nparts = static_cast<std::size_t>(rOptions.mNParts);

    const std::size_t total = parts.size();

    // Ghost (halo) layers: cells owned by ANOTHER part that share at least one
    // node with this part's cells, grown breadth-first `mGhostLayers` times.
    // Shared-node (rather than shared-facet) adjacency is the conservative
    // choice -- it is what a node-based assembly actually needs, and it is the
    // same neighbour definition the KaHIP dual graph falls back on.
    const int nghost = rOptions.mGhostLayers;
    detail::CellIncidence cell_nodes, node_cells;
    if (nghost > 0) {
        cell_nodes = detail::build_cell_node_incidence(rMesh, rMesh.NumPoints());
        node_cells = detail::invert_cell_node_incidence(cell_nodes, rMesh.NumPoints(), total);
    }

    // Per part, per block, the kept (ascending) local cell indices, and the
    // matching ghost depth (0 = owned) for the partition:ghost tag.
    std::vector<std::vector<std::vector<std::int64_t>>> kept(nparts);
    std::vector<std::vector<std::vector<std::int64_t>>> depth(nparts);
    // ...and the part that owns each kept cell (p itself for an owned one),
    // for the partition:owner tag.
    std::vector<std::vector<std::vector<std::int64_t>>> owner(nparts);
    for (std::size_t p = 0; p < nparts; ++p) {
        kept[p].assign(nblocks, {});
        depth[p].assign(nblocks, {});
        owner[p].assign(nblocks, {});
    }

    const std::vector<std::int64_t> bases = detail::block_bases(rMesh);
    // stamp[c] == p means cell c is already in part p's set, so each cell is
    // visited once per part instead of needing a per-part boolean array.
    std::vector<int> stamp(total, -1);
    std::vector<int> cell_depth(total, 0);
    std::vector<std::int64_t> owned, frontier, next;

    for (std::size_t p = 0; p < nparts; ++p) {
        owned.clear();
        for (std::size_t c = 0; c < total; ++c)
            if (static_cast<std::size_t>(parts[c]) == p) {
                stamp[c] = static_cast<int>(p);
                cell_depth[c] = 0;
                owned.push_back(static_cast<std::int64_t>(c));
            }

        frontier = owned;
        for (int layer = 1; layer <= nghost && !frontier.empty(); ++layer) {
            next.clear();
            for (std::int64_t c : frontier)
                for (std::int64_t k = cell_nodes.mOffsets[static_cast<std::size_t>(c)];
                     k < cell_nodes.mOffsets[static_cast<std::size_t>(c) + 1]; ++k) {
                    const std::int64_t nid = cell_nodes.mEntries[static_cast<std::size_t>(k)];
                    if (nid < 0 || static_cast<std::size_t>(nid) >= rMesh.NumPoints())
                        continue;
                    for (std::int64_t j = node_cells.mOffsets[static_cast<std::size_t>(nid)];
                         j < node_cells.mOffsets[static_cast<std::size_t>(nid) + 1]; ++j) {
                        const std::int64_t c2 = node_cells.mEntries[static_cast<std::size_t>(j)];
                        if (stamp[static_cast<std::size_t>(c2)] == static_cast<int>(p))
                            continue;
                        stamp[static_cast<std::size_t>(c2)] = static_cast<int>(p);
                        cell_depth[static_cast<std::size_t>(c2)] = layer;
                        owned.push_back(c2);
                        next.push_back(c2);
                    }
                }
            frontier.swap(next);
        }

        // Ascending global order -> ascending (block, local) order, which is
        // what build_cell_subset expects.
        std::sort(owned.begin(), owned.end());
        for (std::int64_t g : owned) {
            const auto [blk, row] = detail::global_to_block_row(bases, g);
            kept[p][blk].push_back(row);
            depth[p][blk].push_back(cell_depth[static_cast<std::size_t>(g)]);
            owner[p][blk].push_back(static_cast<std::int64_t>(parts[static_cast<std::size_t>(g)]));
        }
    }

    // Exactly nparts pieces (possibly empty), input block structure kept 1:1
    // (drop_empty_blocks=false -- deliberately unlike split -- so mCellMaps
    // indexes by input block and the pieces recombine cleanly).
    PartitionResult res;
    res.mPieces.reserve(nparts);
    for (std::size_t p = 0; p < nparts; ++p) {
        detail::SubsetResult sub = detail::build_cell_subset(
            rMesh, kept[p], rOptions.mRecordIds ? "partition:original_point_id" : "",
            rOptions.mRecordIds ? "partition:original_cell_id" : "",
            /*drop_empty_blocks=*/false, "partition", /*is_piece=*/true);
        PartitionPiece piece;
        piece.mPartId = static_cast<int>(p);
        piece.mMesh = std::move(sub.mMesh);
        piece.mPointMap = std::move(sub.mPointMap);
        piece.mCellMaps = std::move(sub.mCellMaps);
        if (nghost > 0) {
            // 0 = owned by this part, L = reached at BFS layer L. Emitted for
            // every block so the array stays block-aligned (the cell_data
            // invariant), including the empty ones.
            // partition:owner beside it: the part each cell belongs to, so a
            // halo cell names the piece that owns it (doc/ghosts.md).
            const auto as_array = [](const std::vector<std::int64_t>& rValues) {
                NDArray a = NDArray::Uninit(DType::Int64, {rValues.size()});
                std::int64_t* dst = a.As<std::int64_t>();
                for (std::size_t i = 0; i < rValues.size(); ++i)
                    dst[i] = rValues[i];
                return a;
            };
            for (std::size_t blk = 0; blk < nblocks; ++blk)
                piece.mMesh.AppendCellData(detail::kPartitionGhost, as_array(depth[p][blk]));
            for (std::size_t blk = 0; blk < nblocks; ++blk)
                piece.mMesh.AppendCellData(detail::kPartitionOwner, as_array(owner[p][blk]));
        }
        res.mPieces.push_back(std::move(piece));
    }
    return res;
}

}  // namespace meshioplusplus
