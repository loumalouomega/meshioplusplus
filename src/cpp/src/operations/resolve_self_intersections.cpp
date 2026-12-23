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
// Cutting self-intersections out. See operations/resolve_self_intersections.hpp.

// System includes
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/detail/subset.hpp"
#include "meshioplusplus/operations/fill_holes.hpp"
#include "meshioplusplus/operations/find_intersections.hpp"
#include "meshioplusplus/operations/resolve_self_intersections.hpp"
#include "meshioplusplus/operations/split_non_manifold.hpp"
#include "meshioplusplus/region.hpp"

// Project includes (private, not installed)
#include "../detail/repair_chain.hpp"
#include "../detail/surface_edit.hpp"
#include "../detail/surface_topology.hpp"

namespace meshioplusplus {

namespace {

constexpr const char* kRsiKept = "repair:kept_boundary";
constexpr std::size_t kRsiMaxListed = 100;
/// Rounds in a row that may fail. The first retry has flat patches, which do not bulge
/// into what is next to them, and each further one a wider ring too.
constexpr int kRsiMaxFailures = 3;

using RsiPairs = std::vector<std::array<std::int64_t, 2>>;

// The intersecting pairs of the surface cells, by their global ids.
RsiPairs rsi_pairs(const Mesh& rMesh) {
    FindIntersectionsOptions o;
    o.mAttachFlags = false;
    o.mSegments = false;
    std::vector<std::vector<std::int64_t>> keep;
    std::vector<std::int64_t> cell_of;
    std::int64_t id = 0;
    bool all = true;
    for (const auto cb : rMesh.CellRange()) {
        const bool surface =
            !cb.IsPolyhedron() && (cb.Type().starts_with("polygon") ||
                                   cell_type_dimension(cell_type_from_name(cb.Type())) == 2);
        const auto n = static_cast<std::int64_t>(cb.NumCells());
        std::vector<std::int64_t>& r_keep = keep.emplace_back();
        for (std::int64_t c = 0; c < n; ++c, ++id)
            if (surface) {
                r_keep.push_back(c);
                cell_of.push_back(id);
            }
        all = all && surface;
    }
    if (all)
        return find_intersections(rMesh, o).mPairs;
    if (cell_of.empty())
        return {};
    RsiPairs pairs =
        find_intersections(detail::build_cell_subset(rMesh, keep, "", "", true).mMesh, o).mPairs;
    for (auto& r_pair : pairs)
        for (std::int64_t& r_cell : r_pair)
            r_cell = cell_of[static_cast<std::size_t>(r_cell)];
    return pairs;
}

std::int64_t rsi_boundary_edges(const detail::SurfaceTopology& rTop) {
    std::int64_t n = 0;
    for (std::size_t e = 0; e < rTop.NumEdges(); ++e)
        n += rTop.mEdges.Size(e) == 1 ? 1 : 0;
    return n;
}

struct RsiRound {
    bool mCut = false;  // faces were removed
    std::int64_t mRemoved = 0;
    std::int64_t mAdded = 0;
    std::int64_t mPointsAdded = 0;
    bool mClosed = false;      // no more boundary than before
    std::int64_t mSpared = 0;  // components with too much to lose
};

// Remove the faces of rPairs with Ring rings round them.
RsiRound rsi_cut(detail::RepairChain& rChain, const RsiPairs& rPairs, int Ring) {
    RsiRound round;
    detail::SurfaceEdit edit(rChain.Current(), "resolve_self_intersections",
                             detail::SurfaceFaces::AsStored);
    const detail::SurfaceTopology top =
        detail::build_surface_topology(edit.Rings(), edit.NumPoints());
    std::vector<std::int64_t> cells;
    for (const auto& [a, b] : rPairs) {
        cells.push_back(a);
        cells.push_back(b);
    }
    std::sort(cells.begin(), cells.end());
    std::vector<std::uint8_t> hit(top.NumFaces(), 0);
    for (std::size_t f = 0; f < top.NumFaces(); ++f)
        hit[f] = std::binary_search(cells.begin(), cells.end(), edit.CellOf(top.mFaces.mCell[f]));
    const auto over_corners = [&](std::size_t F, auto&& visit) {
        for (std::int64_t s = top.mFaces.mStart[F]; s < top.mFaces.mStart[F + 1]; ++s)
            visit(static_cast<std::size_t>(top.Node(s)));
    };
    for (int r = 0; r < Ring; ++r) {
        std::vector<std::uint8_t> near(edit.NumPoints(), 0);
        for (std::size_t f = 0; f < top.NumFaces(); ++f)
            if (hit[f])
                over_corners(f, [&](std::size_t P) { near[P] = 1; });
        for (std::size_t f = 0; f < top.NumFaces(); ++f)
            over_corners(f, [&](std::size_t P) { hit[f] = hit[f] || near[P] ? 1 : 0; });
    }
    // Spare the components that would lose more than half their faces.
    std::vector<std::int64_t> lost(top.mComponents.size(), 0);
    for (std::size_t f = 0; f < top.NumFaces(); ++f)
        lost[static_cast<std::size_t>(top.mComponentOf[f])] += hit[f];
    const auto spared = [&](std::size_t C) { return 2 * lost[C] > top.mComponents[C].mFaces; };
    for (std::size_t c = 0; c < lost.size(); ++c)
        round.mSpared += spared(c) ? 1 : 0;
    for (std::size_t f = 0; f < top.NumFaces(); ++f)
        if (hit[f] && !spared(static_cast<std::size_t>(top.mComponentOf[f]))) {
            edit.Drop(top.mFaces.mCell[f]);
            ++round.mRemoved;
        }
    if (round.mRemoved == 0)
        return round;
    // Pieces that came off: below a tenth of what they came off, they go too.
    std::vector<std::int64_t> component_of(edit.NumFaces(), -1);
    for (std::size_t f = 0; f < top.NumFaces(); ++f)
        component_of[static_cast<std::size_t>(top.mFaces.mCell[f])] = top.mComponentOf[f];
    const detail::SurfaceTopology rest =
        detail::build_surface_topology(edit.Rings(), edit.NumPoints());
    for (std::size_t f = 0; f < rest.NumFaces(); ++f) {
        const std::int64_t face = rest.mFaces.mCell[f];
        const auto was = static_cast<std::size_t>(component_of[static_cast<std::size_t>(face)]);
        const std::int64_t size =
            rest.mComponents[static_cast<std::size_t>(rest.mComponentOf[f])].mFaces;
        if (lost[was] > 0 && !spared(was) && 10 * size < top.mComponents[was].mFaces) {
            edit.Drop(face);
            ++round.mRemoved;
        }
    }
    detail::SurfaceEmitOptions emit;
    emit.mDropOrphans = true;
    RepairStepResult cut;
    edit.Emit(emit, cut);
    rChain.Take(std::move(cut));
    round.mCut = true;
    return round;
}

RsiRound rsi_round(detail::RepairChain& rChain, const RsiPairs& rPairs, int Failures, bool HasRim,
                   std::int64_t Boundary, const ResolveSelfIntersectionsOptions& rOptions) {
    RsiRound round = rsi_cut(rChain, rPairs, rOptions.mRing + std::max(Failures - 1, 0));
    if (!round.mCut)
        return round;
    rChain.Take(split_non_manifold(rChain.Current()));
    FillHolesOptions fill;
    fill.mMaxHoleEdges = rOptions.mMaxHoleEdges;
    fill.mMaxHoleSize = 0.0;
    fill.mFillStyle = Failures > 0 ? RepairFillStyle::Flat : RepairFillStyle::Curved;
    fill.mFillValue = rOptions.mFillValue;
    fill.mRegionForNewCells = rOptions.mRegionForNewCells;
    if (HasRim)
        fill.mKeepBoundaries = {kRsiKept};
    RepairStepResult filled = fill_holes(rChain.Current(), fill);
    round.mAdded = filled.Count("num_faces_added");
    round.mPointsAdded = filled.Count("num_points_added");
    round.mClosed = filled.Count("num_boundary_edges_after") <= Boundary;
    rChain.Take(std::move(filled));
    return round;
}

// A copy of rMesh with its boundary edges in the Side region that keeps them open.
Mesh rsi_with_rim(const Mesh& rMesh, const detail::SurfaceEdit& rEdit,
                  const detail::SurfaceTopology& rTop) {
    std::vector<std::array<std::int64_t, 2>> sides;
    for (std::size_t e = 0; e < rTop.NumEdges(); ++e) {
        if (rTop.mEdges.Size(e) != 1)
            continue;
        const std::int64_t s = rTop.Use(e, 0);
        const std::int64_t face =
            rTop.mFaces.mCell[static_cast<std::size_t>(rTop.mFaceOf[static_cast<std::size_t>(s)])];
        const std::int64_t* ring = rEdit.Ring(face);
        const std::size_t n = rEdit.FaceSize(face);
        for (std::size_t k = 0; k < n; ++k)
            if (ring[k] == rTop.Node(s) && ring[(k + 1) % n] == rTop.Node(rTop.Next(s)))
                sides.push_back({rEdit.CellOf(face), static_cast<std::int64_t>(k)});
    }
    std::sort(sides.begin(), sides.end());
    NDArray entries = NDArray::Uninit(DType::Int64, {sides.size(), std::size_t{2}});
    for (std::size_t i = 0; i < sides.size(); ++i)
        for (std::size_t k = 0; k < 2; ++k)
            entries.As<std::int64_t>()[2 * i + k] = sides[i][k];
    Mesh out = detail::clone_mesh(rMesh);
    out.AddRegion(Region(kRsiKept, RegionKind::Side, 1, -1, std::move(entries)));
    return out;
}

}  // namespace

RepairStepResult resolve_self_intersections(const Mesh& rMesh,
                                            const ResolveSelfIntersectionsOptions& rOptions) {
    if (rOptions.mRing < 0)
        throw std::invalid_argument(
            "meshio++: resolve_self_intersections: ring must not be negative");
    if (rOptions.mMaxIterations < 1)
        throw std::invalid_argument(
            "meshio++: resolve_self_intersections: max_iterations must be at least 1");
    RepairStepResult out;
    std::int64_t boundary = 0;
    Mesh start;
    {
        detail::SurfaceEdit edit(rMesh, "resolve_self_intersections",
                                 detail::SurfaceFaces::AsStored);
        out.mSkipped = edit.PassedThrough();
        const detail::SurfaceTopology top =
            detail::build_surface_topology(edit.Rings(), edit.NumPoints());
        boundary = rsi_boundary_edges(top);
        start = boundary > 0 ? rsi_with_rim(rMesh, edit, top) : detail::clone_mesh(rMesh);
    }
    if (rOptions.mRecordParentIds)
        detail::seed_parent_ids(start);

    RsiPairs pairs = rsi_pairs(rMesh);
    const auto before = static_cast<std::int64_t>(pairs.size());
    std::int64_t removed = 0, added = 0, points_added = 0, iterations = 0, spared = 0;
    detail::RepairChain chain(start);
    int failures = 0;
    bool unclosed = false;
    while (!pairs.empty() && iterations < rOptions.mMaxIterations && failures < kRsiMaxFailures) {
        ++iterations;
        // On a chain of its own, so that a round that fails leaves nothing behind.
        detail::RepairChain attempt(chain.Current());
        const RsiRound round =
            rsi_round(attempt, pairs, failures, boundary > 0, boundary, rOptions);
        spared = std::max(spared, round.mSpared);
        if (!round.mCut)
            break;  // only components to spare: a wider ring takes even more
        RsiPairs left = rsi_pairs(attempt.Current());
        if (!round.mClosed || left.size() >= pairs.size()) {
            unclosed = unclosed || !round.mClosed;
            ++failures;
            continue;
        }
        RepairStepResult step;
        attempt.Finish(step, false);
        chain.Take(std::move(step.mMesh), step.mPointMap, step.mCellMaps);
        pairs = std::move(left);
        removed += round.mRemoved;
        added += round.mAdded;
        points_added += round.mPointsAdded;
        failures = 0;
    }
    out.mCounts = {{"num_pairs_before", before},
                   {"num_pairs_after", static_cast<std::int64_t>(pairs.size())},
                   {"num_faces_removed", removed},
                   {"num_faces_added", added},
                   {"num_points_added", points_added},
                   {"iterations", iterations}};
    out.mDefectsRemain = !pairs.empty();
    if (!pairs.empty()) {
        RepairExamples left{"remaining_pairs", 2, {}};
        for (std::size_t i = 0; i < std::min(pairs.size(), kRsiMaxListed); ++i)
            left.mIds.insert(left.mIds.end(), pairs[i].begin(), pairs[i].end());
        out.mExamples.push_back(std::move(left));
        std::string why = std::to_string(pairs.size()) + " pairs of faces still intersect: ";
        if (spared > 0)
            why +=
                "cutting them out would take more than half of a component. For bodies that "
                "overlap use mesh_boolean, wrap, or tetrahedralize and extract_surface";
        else if (iterations >= rOptions.mMaxIterations)
            why += "max_iterations was reached";
        else if (unclosed)
            why += "cutting them out leaves holes that could not be closed";
        else
            why += "patching the surface there made as many new ones";
        out.mWarnings.push_back(std::move(why));
    }
    chain.Finish(out, rOptions.mRecordParentIds);
    out.mUnchanged = removed == 0;
    for (std::size_t i = out.mMesh.NumRegions(); i-- > 0;)
        if (out.mMesh.Region(i).mName == kRsiKept)
            out.mMesh.RemoveRegion(i);
    return out;
}

}  // namespace meshioplusplus
