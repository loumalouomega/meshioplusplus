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
 * @file operations/multiscale_graph.hpp
 * @brief A mesh's graph and its coarsenings, as a multiscale graph network
 * reads them (doc/proximity_graphs.md).
 *
 * A message-passing layer moves information along one edge. A hierarchy of
 * coarser graphs lets it cross a mesh in a few layers. Three ways to coarsen:
 *
 * - **Bistride** (Cao, Chai, Li and Jiang, *Efficient Learning of Mesh-Based
 *   Physical Simulation with BSMS-GNN*, ICML 2023). Every connected component is
 *   searched breadth-first from the node nearest its centroid. The nodes at an
 *   even depth and those at an odd one are two classes: the smaller one survives
 *   (the even one on a tie), and survivors are joined where the finer graph has a
 *   path of one or two edges between them. No coordinate moves, and no geometry is
 *   needed beyond the choice of the first node.
 * - **Decimate**. Each level is the finer surface after `decimate`, so its nodes
 *   lie on the shape but are not nodes of the finer level. For triangle meshes.
 * - **Agglomerate**. Each level's nodes are the groups `agglomerate` makes of the
 *   finer mesh's cells. For the cell graph of a volume mesh.
 *
 * The result does not depend on the parallel backend or its threads.
 */

// System includes
#include <cstdint>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/ndarray.hpp"
#include "meshioplusplus/operations/adjacency.hpp"

namespace meshioplusplus {

/// How `multiscale_graph` makes a level from the finer one.
enum class MultiscaleCoarsening : std::int32_t {
    Bistride = 0,     ///< Every other breadth-first level of each component.
    Decimate = 1,     ///< The surface after `decimate`.
    Agglomerate = 2,  ///< The groups of cells `agglomerate` makes.
};

/** @brief `"bistride"`, `"decimate"` or `"agglomerate"`; anything else throws naming them. */
MESHIOPLUSPLUS_API MultiscaleCoarsening multiscale_coarsening_from_name(const std::string& rName);

struct MultiscaleGraphOptions {
    /// How many coarsenings; the result has one level more.
    std::int64_t mNumLevels = 3;
    MultiscaleCoarsening mCoarsening = MultiscaleCoarsening::Bistride;
    /// The graph to coarsen: `Node`, or `Cell` with the cells' centroids as positions.
    AdjacencyKind mKind = AdjacencyKind::Node;
    /// The size of a level as a share of the finer one, in (0, 1): of its triangles for
    /// `Decimate`, of its cells for `Agglomerate`. `Bistride` does not read it.
    double mRatio = 0.25;
    /// Compute `mEdgeFeatures`.
    bool mEdgeFeatures = true;
    /// The radius of the finest level's world edges, or 0 for none.
    double mWorldRadius = 0.0;
};

/// One level of a hierarchy, the finest first.
struct MultiscaleGraphLevel {
    /// Float64 `(n, d)`.
    NDArray mPoints;
    /// Int64 `(2, e)`: source and target, both directions of every edge, sorted.
    NDArray mEdgeIndex;
    /// Float64 `(e, d + 1)`: source minus target, and its length. Absent when not asked for.
    NDArray mEdgeFeatures;
    /// Int64: the nodes of this level that are the next one's, ascending. Absent
    /// on the coarsest level, and unless `Bistride`.
    NDArray mIds;
    /// The interpolation from the next level to this one, a CSR matrix of `n` rows
    /// that each sum to 1. `Bistride`: a survivor takes its own value, another node
    /// the mean of its surviving neighbours. `Decimate`: `transfer_operator`'s
    /// weights. `Agglomerate`: the value of the cell's group. Its transpose, with rows
    /// scaled to sum to 1, restricts. Absent on the coarsest level.
    NDArray mIndptr;
    NDArray mIndices;
    NDArray mWeights;
};

struct MultiscaleGraph {
    std::vector<MultiscaleGraphLevel> mLevels;
    /// The finest level's pairs within `mWorldRadius` that share no edge: Int64 `(2, w)`,
    /// both directions, sorted; and their features. Absent without a radius.
    NDArray mWorldEdgeIndex;
    NDArray mWorldEdgeFeatures;
};

/**
 * @brief The hierarchy of the graph of @p rMesh.
 * @throws std::invalid_argument on a level count below 1, a level that would keep
 *         fewer than two nodes, a ratio outside (0, 1), a negative radius,
 *         `Decimate` with a cell graph or a mesh other than triangles, or
 *         `Agglomerate` with a node graph.
 */
MESHIOPLUSPLUS_API MultiscaleGraph multiscale_graph(const Mesh& rMesh,
                                                    const MultiscaleGraphOptions& rOptions = {});

/**
 * @brief The bistride hierarchy of a graph given by its edges.
 * @param rEdgeIndex Int64 `(2, e)`, with both directions of every edge.
 * @param rPoints Float64 `(n, d)`.
 * @param rOptions `mCoarsening`, `mKind`, `mRatio` and `mWorldRadius` are not read.
 * @throws std::invalid_argument as `multiscale_graph`, or on an edge to no node.
 * @throws Unsupported when an edge lacks its other direction.
 */
MESHIOPLUSPLUS_API MultiscaleGraph bistride_hierarchy(const NDArray& rEdgeIndex,
                                                      const NDArray& rPoints,
                                                      const MultiscaleGraphOptions& rOptions = {});

}  // namespace meshioplusplus
