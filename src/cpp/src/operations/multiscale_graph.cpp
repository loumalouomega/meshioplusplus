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
// A graph and its coarsenings; see operations/multiscale_graph.hpp for the rules.
// The Python twin is _proximity.py's bistride_hierarchy.

// System includes
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/operations/multiscale_graph.hpp"
#include "../detail/cell_centroids.hpp"
#include "../detail/parallel_workers.hpp"
#include "../detail/typed_view.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/mesh_api.hpp"
#include "meshioplusplus/operations/agglomerate.hpp"
#include "meshioplusplus/operations/decimate.hpp"
#include "meshioplusplus/operations/neighbors.hpp"
#include "meshioplusplus/operations/transfer_operator.hpp"
#include "meshioplusplus/parallel.hpp"

namespace meshioplusplus {

namespace {

[[noreturn]] void msg_fail(const std::string& rWhat, const char* pOp = "multiscale_graph") {
    throw std::invalid_argument("meshio++: " + std::string(pOp) + ": " + rWhat);
}

/// A graph with ascending rows.
struct MsgGraph {
    std::vector<std::int64_t> mStart{0};
    std::vector<std::int64_t> mTo;

    std::size_t Size() const { return mStart.size() - 1; }
    std::size_t Degree(std::size_t Node) const {
        return static_cast<std::size_t>(mStart[Node + 1] - mStart[Node]);
    }
    const std::int64_t* Row(std::size_t Node) const { return mTo.data() + mStart[Node]; }
};

/// The kept nodes joined where @p rFine has a path of one or two edges between them.
MsgGraph msg_two_hop(const MsgGraph& rFine, const std::vector<std::int64_t>& rKept,
                     const std::vector<std::int64_t>& rNewId) {
    const std::size_t n = rKept.size();
    std::vector<std::vector<std::int64_t>> parts;
    std::vector<std::int64_t> degree(n, 0);
    const std::size_t workers = detail::parallel_workers();
    const std::size_t chunks = workers == 1 || n < 2048 ? 1 : 4 * workers;
    parts.resize(chunks);
    parallel_for(
        chunks,
        [&](std::size_t c) {
            std::vector<std::int64_t> mark(rFine.Size(), -1);
            std::vector<std::int64_t>& out = parts[c];
            const std::size_t end = n * (c + 1) / chunks;
            for (std::size_t i = n * c / chunks; i < end; ++i) {
                const std::int64_t node = rKept[i];
                const std::size_t first = out.size();
                mark[static_cast<std::size_t>(node)] = node;
                const auto visit = [&](std::int64_t To) {
                    const auto t = static_cast<std::size_t>(To);
                    if (rNewId[t] >= 0 && mark[t] != node) {
                        mark[t] = node;
                        out.push_back(rNewId[t]);
                    }
                };
                const auto from = static_cast<std::size_t>(node);
                const std::int64_t* p_near = rFine.Row(from);
                for (std::size_t a = 0; a < rFine.Degree(from); ++a) {
                    visit(p_near[a]);
                    const auto mid = static_cast<std::size_t>(p_near[a]);
                    const std::int64_t* p_far = rFine.Row(mid);
                    for (std::size_t b = 0; b < rFine.Degree(mid); ++b)
                        visit(p_far[b]);
                }
                std::sort(out.begin() + static_cast<std::ptrdiff_t>(first), out.end());
                degree[i] = static_cast<std::int64_t>(out.size() - first);
            }
        },
        1);
    MsgGraph coarse;
    coarse.mStart.resize(n + 1, 0);
    for (std::size_t i = 0; i < n; ++i)
        coarse.mStart[i + 1] = coarse.mStart[i] + degree[i];
    coarse.mTo.resize(static_cast<std::size_t>(coarse.mStart[n]));
    parallel_for(
        chunks,
        [&](std::size_t c) {
            if (!parts[c].empty())
                std::memcpy(coarse.mTo.data() + coarse.mStart[n * c / chunks], parts[c].data(),
                            parts[c].size() * sizeof(std::int64_t));
        },
        1);
    return coarse;
}

/// The nodes the next level keeps, ascending: of each component, the smaller class of
/// the breadth-first depths' parity from the node nearest the component's centroid.
std::vector<std::int64_t> msg_survivors(const MsgGraph& rGraph, const std::vector<double>& rPoints,
                                        std::size_t Dim) {
    const std::size_t n = rGraph.Size();
    // Nodes grouped by component, the components in the order of their lowest node.
    std::vector<std::int64_t> label(n, -1);
    std::vector<std::int64_t> queue(n);
    std::vector<std::size_t> sizes;
    for (std::size_t seed = 0; seed < n; ++seed) {
        if (label[seed] >= 0)
            continue;
        const auto name = static_cast<std::int64_t>(sizes.size());
        std::size_t head = 0, tail = 0;
        queue[tail++] = static_cast<std::int64_t>(seed);
        label[seed] = name;
        while (head < tail) {
            const auto node = static_cast<std::size_t>(queue[head++]);
            const std::int64_t* p_row = rGraph.Row(node);
            for (std::size_t a = 0; a < rGraph.Degree(node); ++a) {
                const auto to = static_cast<std::size_t>(p_row[a]);
                if (label[to] < 0) {
                    label[to] = name;
                    queue[tail++] = p_row[a];
                }
            }
        }
        sizes.push_back(tail);
    }
    std::vector<std::size_t> at(sizes.size() + 1, 0);
    for (std::size_t c = 0; c < sizes.size(); ++c)
        at[c + 1] = at[c] + sizes[c];
    std::vector<std::int64_t> members(n);
    {
        std::vector<std::size_t> next(at.begin(), at.end() - 1);
        for (std::size_t i = 0; i < n; ++i)
            members[next[static_cast<std::size_t>(label[i])]++] = static_cast<std::int64_t>(i);
    }
    std::vector<std::int32_t> depth(n, -1);
    std::vector<char> keep(n, 0);
    std::vector<double> centre(Dim);
    for (std::size_t c = 0; c < sizes.size(); ++c) {
        const std::int64_t* p_rows = members.data() + at[c];
        const std::size_t m = sizes[c];
        std::fill(centre.begin(), centre.end(), 0.0);
        for (std::size_t i = 0; i < m; ++i)
            for (std::size_t k = 0; k < Dim; ++k)
                centre[k] += rPoints[static_cast<std::size_t>(p_rows[i]) * Dim + k];
        for (std::size_t k = 0; k < Dim; ++k)
            centre[k] /= static_cast<double>(m);
        double best = std::numeric_limits<double>::infinity();
        std::int64_t seed = p_rows[0];
        for (std::size_t i = 0; i < m; ++i) {
            double sum = 0.0;
            for (std::size_t k = 0; k < Dim; ++k) {
                const double d = rPoints[static_cast<std::size_t>(p_rows[i]) * Dim + k] - centre[k];
                sum += d * d;
            }
            const double distance = std::sqrt(sum);
            if (distance < best) {
                best = distance;
                seed = p_rows[i];
            }
        }
        std::size_t head = 0, tail = 0, even = 0;
        queue[tail++] = seed;
        depth[static_cast<std::size_t>(seed)] = 0;
        while (head < tail) {
            const auto node = static_cast<std::size_t>(queue[head++]);
            even += depth[node] % 2 == 0 ? 1U : 0U;
            const std::int64_t* p_row = rGraph.Row(node);
            for (std::size_t a = 0; a < rGraph.Degree(node); ++a) {
                const auto to = static_cast<std::size_t>(p_row[a]);
                if (depth[to] < 0) {
                    depth[to] = depth[node] + 1;
                    queue[tail++] = p_row[a];
                }
            }
        }
        const std::size_t odd = m - even;
        const int parity = odd == 0 || even <= odd ? 0 : 1;
        for (std::size_t i = 0; i < m; ++i) {
            const auto node = static_cast<std::size_t>(p_rows[i]);
            keep[node] = depth[node] % 2 == parity ? 1 : 0;
        }
    }
    std::vector<std::int64_t> kept;
    kept.reserve(n / 2 + 1);
    for (std::size_t i = 0; i < n; ++i)
        if (keep[i] != 0)
            kept.push_back(static_cast<std::int64_t>(i));
    return kept;
}

NDArray msg_ints(const std::vector<std::int64_t>& rValues) {
    NDArray out = NDArray::Uninit(DType::Int64, {rValues.size()});
    if (!rValues.empty())
        std::memcpy(out.Data(), rValues.data(), rValues.size() * sizeof(std::int64_t));
    return out;
}

NDArray msg_edge_index(const MsgGraph& rGraph) {
    const std::size_t e = rGraph.mTo.size();
    NDArray out = NDArray::Uninit(DType::Int64, {std::size_t{2}, e});
    std::int64_t* p_out = out.As<std::int64_t>();
    parallel_for_bw(rGraph.Size(), [&](std::size_t i) {
        std::fill(p_out + rGraph.mStart[i], p_out + rGraph.mStart[i + 1],
                  static_cast<std::int64_t>(i));
    });
    if (e != 0)
        std::memcpy(p_out + e, rGraph.mTo.data(), e * sizeof(std::int64_t));
    return out;
}

/// Source minus target and its length, `_proximity.py`'s `edge_vectors`.
NDArray msg_edge_features(const NDArray& rEdgeIndex, const std::vector<double>& rPoints,
                          std::size_t Dim) {
    const std::size_t e = rEdgeIndex.Shape()[1];
    const std::int64_t* p_edges = rEdgeIndex.As<std::int64_t>();
    NDArray out = NDArray::Uninit(DType::Float64, {e, Dim + 1});
    double* p_out = out.As<double>();
    parallel_for_bw(e, [&](std::size_t i) {
        const double* p_a = rPoints.data() + static_cast<std::size_t>(p_edges[i]) * Dim;
        const double* p_b = rPoints.data() + static_cast<std::size_t>(p_edges[e + i]) * Dim;
        double* p_row = p_out + i * (Dim + 1);
        double sum = 0.0;
        for (std::size_t k = 0; k < Dim; ++k) {
            p_row[k] = p_a[k] - p_b[k];
            sum += p_row[k] * p_row[k];
        }
        p_row[Dim] = std::sqrt(sum);
    });
    return out;
}

NDArray msg_points(const std::vector<double>& rPoints, std::size_t Dim) {
    NDArray out = NDArray::Uninit(DType::Float64, {rPoints.size() / Dim, Dim});
    if (!rPoints.empty())
        std::memcpy(out.Data(), rPoints.data(), rPoints.size() * sizeof(double));
    return out;
}

MultiscaleGraphLevel msg_level(const MsgGraph& rGraph, const std::vector<double>& rPoints,
                               std::size_t Dim, bool Features) {
    MultiscaleGraphLevel level;
    level.mPoints = msg_points(rPoints, Dim);
    level.mEdgeIndex = msg_edge_index(rGraph);
    if (Features)
        level.mEdgeFeatures = msg_edge_features(level.mEdgeIndex, rPoints, Dim);
    return level;
}

/// The interpolation from the survivors: a survivor's own value, or the mean of the
/// surviving neighbours. Every other node has one: its depth's parity is the other
/// class's, so the node it was reached from, or one it reaches, survived.
void msg_interpolation(const MsgGraph& rGraph, const std::vector<std::int64_t>& rNewId,
                       MultiscaleGraphLevel& rLevel) {
    const std::size_t n = rGraph.Size();
    std::vector<std::int64_t> start(n + 1, 0);
    parallel_for_bw(n, [&](std::size_t i) {
        std::int64_t count = 1;
        if (rNewId[i] < 0) {
            const std::int64_t* p_row = rGraph.Row(i);
            count = std::count_if(p_row, p_row + rGraph.Degree(i), [&](std::int64_t To) {
                return rNewId[static_cast<std::size_t>(To)] >= 0;
            });
        }
        start[i + 1] = count;
    });
    for (std::size_t i = 0; i < n; ++i)
        start[i + 1] += start[i];
    const auto nnz = static_cast<std::size_t>(start[n]);
    rLevel.mIndices = NDArray::Uninit(DType::Int64, {nnz});
    rLevel.mWeights = NDArray::Uninit(DType::Float64, {nnz});
    std::int64_t* p_to = rLevel.mIndices.As<std::int64_t>();
    double* p_weight = rLevel.mWeights.As<double>();
    parallel_for_bw(n, [&](std::size_t i) {
        std::int64_t at = start[i];
        if (rNewId[i] >= 0) {
            p_to[at] = rNewId[i];
            p_weight[at] = 1.0;
            return;
        }
        const double weight = 1.0 / static_cast<double>(start[i + 1] - at);
        const std::int64_t* p_row = rGraph.Row(i);
        for (std::size_t a = 0; a < rGraph.Degree(i); ++a) {
            const std::int64_t to = rNewId[static_cast<std::size_t>(p_row[a])];
            if (to >= 0) {
                p_to[at] = to;
                p_weight[at++] = weight;
            }
        }
    });
    rLevel.mIndptr = msg_ints(start);
}

void msg_check_levels(std::int64_t NumLevels, const char* pOp = "multiscale_graph") {
    if (NumLevels < 1)
        msg_fail("num_levels must be at least 1, got " + std::to_string(NumLevels), pOp);
}

MultiscaleGraph msg_bistride(MsgGraph Graph, std::vector<double> Points, std::size_t Dim,
                             const MultiscaleGraphOptions& rOptions,
                             const char* pOp = "multiscale_graph") {
    MultiscaleGraph out;
    out.mLevels.push_back(msg_level(Graph, Points, Dim, rOptions.mEdgeFeatures));
    for (std::int64_t l = 0; l < rOptions.mNumLevels; ++l) {
        const std::size_t n = Graph.Size();
        if (n < 2)
            msg_fail("level " + std::to_string(l) + " has " + std::to_string(n) +
                         " node(s); there is nothing left to coarsen -- ask for fewer levels",
                     pOp);
        const std::vector<std::int64_t> kept = msg_survivors(Graph, Points, Dim);
        if (kept.size() < 2)
            msg_fail("coarsening level " + std::to_string(l) + " leaves " +
                         std::to_string(kept.size()) +
                         " node(s), too few to connect -- ask for fewer levels",
                     pOp);
        std::vector<std::int64_t> new_id(n, -1);
        for (std::size_t i = 0; i < kept.size(); ++i)
            new_id[static_cast<std::size_t>(kept[i])] = static_cast<std::int64_t>(i);
        msg_interpolation(Graph, new_id, out.mLevels.back());
        out.mLevels.back().mIds = msg_ints(kept);
        Graph = msg_two_hop(Graph, kept, new_id);
        std::vector<double> coarse(kept.size() * Dim);
        for (std::size_t i = 0; i < kept.size(); ++i)
            std::copy_n(Points.data() + static_cast<std::size_t>(kept[i]) * Dim, Dim,
                        coarse.data() + i * Dim);
        Points = std::move(coarse);
        out.mLevels.push_back(msg_level(Graph, Points, Dim, rOptions.mEdgeFeatures));
    }
    return out;
}

MsgGraph msg_graph_of(const Mesh& rMesh, AdjacencyKind Kind) {
    const Adjacency adj = adjacency(rMesh, Kind);
    MsgGraph graph;
    const std::int64_t* p_start = adj.mIndptr.As<std::int64_t>();
    const std::int64_t* p_to = adj.mIndices.As<std::int64_t>();
    graph.mStart.assign(p_start, p_start + adj.mIndptr.Size());
    graph.mTo.assign(p_to, p_to + adj.mIndices.Size());
    if (graph.mStart.empty())
        graph.mStart.assign(1, 0);
    return graph;
}

std::vector<double> msg_positions(const Mesh& rMesh, std::size_t& rDim) {
    rDim = rMesh.PointDim();
    const detail::DoubleView xyz(rMesh.Points());
    std::vector<double> out(rMesh.NumPoints() * rDim);
    parallel_for_bw(out.size(), [&](std::size_t i) { out[i] = xyz[i]; });
    return out;
}

std::vector<double> msg_cell_positions(const Mesh& rMesh, std::size_t& rDim) {
    rDim = std::min<std::size_t>(rMesh.PointDim(), 3);
    std::size_t cells = 0;
    for (const auto cb : rMesh.CellRange())
        cells += cb.NumCells();
    const std::vector<double> centroids = detail::cell_centroids(rMesh, cells);
    std::vector<double> out(cells * rDim);
    for (std::size_t c = 0; c < cells; ++c)
        std::copy_n(centroids.data() + 3 * c, rDim, out.data() + rDim * c);
    return out;
}

/// `transfer_operator`'s rows from the decimated surface.
Mesh msg_decimated(const Mesh& rFine, double Ratio, MultiscaleGraphLevel& rLevel) {
    DecimateOptions decimation;
    decimation.mTargetRatio = Ratio;
    Mesh coarse = std::move(decimate(rFine, decimation).mMesh);
    if (coarse.NumPoints() < 2)
        return coarse;
    TransferOperatorOptions transfer;
    transfer.mMode = TransferOperatorMode::Barycentric;
    transfer.mFallbackNearest = true;
    const MeshOperatorResult op = transfer_operator(coarse, rFine, transfer);
    rLevel.mIndptr = msg_ints(op.mIndptr);
    rLevel.mIndices = msg_ints(op.mIndices);
    rLevel.mWeights = NDArray::Uninit(DType::Float64, {op.mValues.size()});
    std::copy(op.mValues.begin(), op.mValues.end(), rLevel.mWeights.As<double>());
    return coarse;
}

/// One entry of 1 a row: the group each cell joined.
Mesh msg_agglomerated(const Mesh& rFine, double Ratio, MultiscaleGraphLevel& rLevel) {
    AgglomerateOptions options;
    options.mTargetGroupSize =
        std::max<std::size_t>(2, static_cast<std::size_t>(std::llround(1.0 / Ratio)));
    AgglomerateResult result = agglomerate(rFine, options);
    const std::size_t n = result.mCellMap.Size();
    rLevel.mIndices = std::move(result.mCellMap);
    rLevel.mIndptr = NDArray::Uninit(DType::Int64, {n + 1});
    std::int64_t* p_start = rLevel.mIndptr.As<std::int64_t>();
    std::iota(p_start, p_start + n + 1, std::int64_t{0});
    rLevel.mWeights = NDArray::Uninit(DType::Float64, {n});
    std::fill_n(rLevel.mWeights.As<double>(), n, 1.0);
    return std::move(result.mMesh);
}

/// The hierarchies whose levels are meshes themselves.
MultiscaleGraph msg_of_meshes(const Mesh& rMesh, const MultiscaleGraphOptions& rOptions) {
    const bool surface = rOptions.mCoarsening == MultiscaleCoarsening::Decimate;
    const AdjacencyKind kind = surface ? AdjacencyKind::Node : AdjacencyKind::Cell;
    if (rOptions.mKind != kind)
        msg_fail(surface ? "coarsening 'decimate' needs the node graph"
                         : "coarsening 'agglomerate' needs the cell graph");
    if (!(rOptions.mRatio > 0.0 && rOptions.mRatio < 1.0))
        msg_fail("ratio must lie between 0 and 1");
    if (surface)
        for (const auto cb : rMesh.CellRange())
            if (cb.Type() != "triangle")
                msg_fail("coarsening 'decimate' takes triangles only, not '" +
                         std::string(cb.Type()) + "'");
    MultiscaleGraph out;
    Mesh held;
    const Mesh* p_fine = &rMesh;
    for (std::int64_t l = 0;; ++l) {
        std::size_t dim = 0;
        const std::vector<double> points =
            surface ? msg_positions(*p_fine, dim) : msg_cell_positions(*p_fine, dim);
        const std::size_t n = dim == 0 ? 0 : points.size() / dim;
        if (l > 0 && n < 2)
            msg_fail("coarsening level " + std::to_string(l - 1) + " leaves " + std::to_string(n) +
                     " node(s), too few to connect -- ask for fewer levels");
        out.mLevels.push_back(
            msg_level(msg_graph_of(*p_fine, kind), points, dim, rOptions.mEdgeFeatures));
        if (l == rOptions.mNumLevels)
            return out;
        Mesh coarse = surface ? msg_decimated(*p_fine, rOptions.mRatio, out.mLevels.back())
                              : msg_agglomerated(*p_fine, rOptions.mRatio, out.mLevels.back());
        held = std::move(coarse);
        p_fine = &held;
    }
}

/// The pairs of points within the radius that share no edge.
void msg_world_edges(const NDArray& rPoints, double Radius, bool Features,
                     const NDArray& rEdgeIndex, MultiscaleGraph& rOut) {
    NeighborOptions options;
    options.mRadius = Radius;
    const NeighborPairs pairs = neighbor_pairs(rPoints, options);
    const std::size_t e = rEdgeIndex.Shape()[1];
    const std::int64_t* p_edges = rEdgeIndex.As<std::int64_t>();
    using Pair = std::pair<std::int64_t, std::int64_t>;
    std::vector<Pair> kept;
    const std::int64_t* p_a = pairs.mSource.As<std::int64_t>();
    const std::int64_t* p_b = pairs.mTarget.As<std::int64_t>();
    kept.reserve(2 * pairs.mSource.Size());
    for (std::size_t i = 0; i < pairs.mSource.Size(); ++i) {
        // The edges are sorted by source and then by target.
        const auto row = std::equal_range(p_edges, p_edges + e, p_a[i]);
        if (std::binary_search(row.first + e, row.second + e, p_b[i]))
            continue;
        kept.emplace_back(p_a[i], p_b[i]);
        kept.emplace_back(p_b[i], p_a[i]);
    }
    parallel_sort(kept.begin(), kept.end());
    rOut.mWorldEdgeIndex = NDArray::Uninit(DType::Int64, {std::size_t{2}, kept.size()});
    std::int64_t* p_out = rOut.mWorldEdgeIndex.As<std::int64_t>();
    for (std::size_t i = 0; i < kept.size(); ++i) {
        p_out[i] = kept[i].first;
        p_out[kept.size() + i] = kept[i].second;
    }
    if (Features) {
        const double* p_xyz = rPoints.As<double>();
        rOut.mWorldEdgeFeatures = msg_edge_features(
            rOut.mWorldEdgeIndex, std::vector<double>(p_xyz, p_xyz + rPoints.Size()),
            rPoints.Shape()[1]);
    }
}

}  // namespace

MultiscaleCoarsening multiscale_coarsening_from_name(const std::string& rName) {
    if (rName == "bistride")
        return MultiscaleCoarsening::Bistride;
    if (rName == "decimate")
        return MultiscaleCoarsening::Decimate;
    if (rName == "agglomerate")
        return MultiscaleCoarsening::Agglomerate;
    msg_fail("unknown coarsening '" + rName +
             "'; expected 'bistride', 'decimate' or 'agglomerate'");
}

MultiscaleGraph multiscale_graph(const Mesh& rMesh, const MultiscaleGraphOptions& rOptions) {
    msg_check_levels(rOptions.mNumLevels);
    if (!(rOptions.mWorldRadius >= 0.0))
        msg_fail("world_radius must not be negative");
    MultiscaleGraph out;
    if (rOptions.mCoarsening != MultiscaleCoarsening::Bistride) {
        out = msg_of_meshes(rMesh, rOptions);
    } else {
        if (rOptions.mKind == AdjacencyKind::Clique)
            msg_fail("the graph is 'node' or 'cell'");
        std::size_t dim = 0;
        std::vector<double> points;
        if (rOptions.mKind == AdjacencyKind::Cell) {
            points = msg_cell_positions(rMesh, dim);
        } else {
            points = msg_positions(rMesh, dim);
        }
        out = msg_bistride(msg_graph_of(rMesh, rOptions.mKind), std::move(points), dim, rOptions);
    }
    if (rOptions.mWorldRadius > 0.0) {
        const NDArray& r_points = out.mLevels.front().mPoints;
        const NDArray& r_edges = out.mLevels.front().mEdgeIndex;
        msg_world_edges(r_points, rOptions.mWorldRadius, rOptions.mEdgeFeatures, r_edges, out);
    }
    return out;
}

MultiscaleGraph bistride_hierarchy(const NDArray& rEdgeIndex, const NDArray& rPoints,
                                   const MultiscaleGraphOptions& rOptions) {
    constexpr const char* kOp = "bistride_hierarchy";
    msg_check_levels(rOptions.mNumLevels, kOp);
    if (rPoints.Dtype() != DType::Float64 || rPoints.Shape().size() != 2 || rPoints.Shape()[1] == 0)
        msg_fail("points must be float64 (n, d)", kOp);
    if (rEdgeIndex.Dtype() != DType::Int64 || rEdgeIndex.Shape().size() != 2 ||
        rEdgeIndex.Shape()[0] != 2)
        msg_fail("edge_index must be int64 (2, e)", kOp);
    const std::size_t n = rPoints.Shape()[0], e = rEdgeIndex.Shape()[1];
    const std::int64_t* p_from = rEdgeIndex.As<std::int64_t>();
    const std::int64_t* p_to = p_from + e;
    for (std::size_t i = 0; i < 2 * e; ++i)
        if (p_from[i] < 0 || static_cast<std::size_t>(p_from[i]) >= n)
            msg_fail("edge_index refers to a node outside 0.." +
                         std::to_string(static_cast<std::int64_t>(n) - 1) + "; positions has " +
                         std::to_string(n) + " rows",
                     kOp);
    // Two counting sorts, by target and then by source, leave ascending rows. The same
    // from the other end gives the reverse graph, which must be the graph itself.
    const auto graph_of = [&](const std::int64_t* pA, const std::int64_t* pB) {
        std::vector<std::int64_t> by_b(n + 1, 0);
        for (std::size_t i = 0; i < e; ++i)
            ++by_b[static_cast<std::size_t>(pB[i]) + 1];
        for (std::size_t i = 0; i < n; ++i)
            by_b[i + 1] += by_b[i];
        std::vector<std::size_t> order(e);
        for (std::size_t i = 0; i < e; ++i)
            order[static_cast<std::size_t>(by_b[static_cast<std::size_t>(pB[i])]++)] = i;
        MsgGraph graph;
        graph.mStart.assign(n + 1, 0);
        graph.mTo.resize(e);
        for (std::size_t i = 0; i < e; ++i)
            ++graph.mStart[static_cast<std::size_t>(pA[i]) + 1];
        for (std::size_t i = 0; i < n; ++i)
            graph.mStart[i + 1] += graph.mStart[i];
        std::vector<std::int64_t> next(graph.mStart.begin(), graph.mStart.end() - 1);
        for (const std::size_t i : order)
            graph.mTo[static_cast<std::size_t>(next[static_cast<std::size_t>(pA[i])]++)] = pB[i];
        return graph;
    };
    MsgGraph graph = graph_of(p_from, p_to);
    const MsgGraph reverse = graph_of(p_to, p_from);
    if (graph.mStart != reverse.mStart || graph.mTo != reverse.mTo)
        throw Unsupported("meshio++: bistride_hierarchy: an edge lacks its other direction");
    const double* p_xyz = rPoints.As<double>();
    return msg_bistride(std::move(graph), std::vector<double>(p_xyz, p_xyz + rPoints.Size()),
                        rPoints.Shape()[1], rOptions, kOp);
}

}  // namespace meshioplusplus
