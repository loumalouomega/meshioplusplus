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
#pragma once

/**
 * @file detail/repair_chain.hpp
 * @brief Repair operations one after another on one mesh, with the maps from the
 * first input to the last output (`resolve_self_intersections`, `repair_ladder`).
 *
 * A **core-private** header (the `crease_edges.hpp` precedent): no installed
 * header names it, and it adds nothing to the API or the ABI.
 */

// System includes
#include <cstdint>
#include <vector>

// Project includes
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/ndarray.hpp"
#include "meshioplusplus/operations/repair_step.hpp"

namespace meshioplusplus::detail {

class RepairChain {
public:
    /// Start from @p rInput, which must outlive this object.
    explicit RepairChain(const Mesh& rInput);

    /// The mesh so far.
    const Mesh& Current() const { return mTaken ? mMesh : *mpInput; }
    /// Whether any mesh was taken.
    bool HasChanged() const { return mTaken; }

    /// Go on from @p Next, made from `Current()` with the given maps: a point or
    /// cell to its (first) successor, -1 when it has none. Blocks may only have
    /// been added at the end.
    void Take(Mesh Next, const NDArray& rPointMap, const std::vector<NDArray>& rCellMaps);
    /// Likewise the outcome of an operation; nothing when it changed nothing.
    void Take(RepairStepResult&& rResult);

    /// Hand over the mesh and the maps, with `repair:parent_cell` and
    /// `repair:source_point` when @p RecordParentIds (they must then have been
    /// put on the first mesh with `seed_parent_ids`).
    void Finish(RepairStepResult& rResult, bool RecordParentIds);

private:
    const Mesh* mpInput;
    bool mTaken = false;
    Mesh mMesh;
    std::vector<std::int64_t> mPoint;              // per input point
    std::vector<std::vector<std::int64_t>> mCell;  // per input block and cell
};

/// Attach the ids that `record_parent_ids` reports to @p rMesh, for the
/// operations to carry along like any other data.
void seed_parent_ids(Mesh& rMesh);

/// Attach Int64 ids to a copy of @p rMesh, and read the maps back from what an
/// operation without maps of its own made of it: the ids are removed again.
struct RepairIdTags {
    static Mesh Tagged(const Mesh& rMesh);
    static Mesh Untagged(const Mesh& rTagged, std::size_t NumPointsIn,
                         const std::vector<std::size_t>& rCellsIn, NDArray& rPointMap,
                         std::vector<NDArray>& rCellMaps);
};

}  // namespace meshioplusplus::detail
