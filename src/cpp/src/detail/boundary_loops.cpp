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
// Tracing boundary loops. See boundary_loops.hpp.

// System includes
#include <algorithm>
#include <cstddef>
#include <map>
#include <stdexcept>
#include <utility>

// Project includes
#include "meshioplusplus/detail/value_io.hpp"

// Project includes (private, not installed)
#include "boundary_loops.hpp"

namespace meshioplusplus::detail {

BoundaryLoops trace_boundary_loops(const SurfaceTopology& rTop) {
    constexpr std::int64_t none = -1, several = -2;
    // Per fan, the boundary edge a loop leaves its vertex by: the one the fan's
    // face runs toward the vertex.
    std::vector<std::int64_t> leaves(rTop.mFanNode.size(), none);
    std::vector<std::int64_t> enters(rTop.mFanNode.size(), none);
    std::vector<std::int64_t> boundary;
    for (std::size_t e = 0; e < rTop.NumEdges(); ++e)
        if (rTop.mEdges.Size(e) == 1)
            boundary.push_back(rTop.Use(e, 0));
    std::sort(boundary.begin(), boundary.end());
    const auto note = [&](std::int64_t& rSlot, std::int64_t Value) {
        rSlot = rSlot == none ? Value : several;
    };
    const auto fan = [&](std::int64_t Slot) {
        return static_cast<std::size_t>(rTop.mFanOf[static_cast<std::size_t>(Slot)]);
    };
    for (const std::int64_t s : boundary) {
        note(leaves[fan(rTop.Next(s))], s);
        note(enters[fan(s)], s);
    }
    BoundaryLoops out;
    std::vector<std::uint8_t> visited(rTop.mFaceOf.size(), 0);
    for (const std::int64_t start : boundary) {
        if (visited[static_cast<std::size_t>(start)])
            continue;
        // The walk: from the end of `start`'s face edge to its beginning, on
        // through the fan there.
        std::vector<std::int64_t> walk;
        std::int64_t s = start;
        bool closed = true;
        while (true) {
            if (visited[static_cast<std::size_t>(s)]) {
                closed = s == start;
                break;
            }
            visited[static_cast<std::size_t>(s)] = 1;
            walk.push_back(s);
            const std::size_t f = fan(s);
            if (enters[f] != s || leaves[f] < 0) {
                closed = false;
                break;
            }
            s = leaves[f];
        }
        if (!closed) {
            ++out.mBroken;
            continue;
        }
        // Cut the walk where it meets a point again.
        std::map<std::int64_t, std::size_t> at;
        BoundaryLoop open;
        for (const std::int64_t slot : walk) {
            const std::int64_t from = rTop.Node(rTop.Next(slot)), to = rTop.Node(slot);
            at[from] = open.mPoints.size();
            open.mPoints.push_back(from);
            open.mSlots.push_back(slot);
            const auto it = at.find(to);
            if (it == at.end())
                continue;
            const auto first = static_cast<std::ptrdiff_t>(it->second);
            BoundaryLoop loop;
            loop.mPoints.assign(open.mPoints.begin() + first, open.mPoints.end());
            loop.mSlots.assign(open.mSlots.begin() + first, open.mSlots.end());
            for (const std::int64_t v : loop.mPoints)
                at.erase(v);
            open.mPoints.resize(static_cast<std::size_t>(first));
            open.mSlots.resize(static_cast<std::size_t>(first));
            out.mSimple.push_back(std::move(loop));
        }
    }
    return out;
}

KeptBoundaries kept_boundaries(const Mesh& rMesh, const std::vector<std::string>& rNames,
                               const char* pOp) {
    KeptBoundaries out;
    if (rNames.empty())
        return out;
    std::vector<std::int64_t> base{0};
    for (const auto cb : rMesh.CellRange())
        base.push_back(base.back() + static_cast<std::int64_t>(cb.NumCells()));
    const auto row_of = [&](std::int64_t Cell) {
        const auto b = static_cast<std::size_t>(std::upper_bound(base.begin(), base.end(), Cell) -
                                                base.begin() - 1);
        const auto cb = rMesh.Cells(b);
        const auto c = static_cast<std::size_t>(Cell - base[b]);
        std::vector<std::int64_t> row;
        if (cb.IsPolyhedron())
            return row;
        const std::size_t n = cb.IsRagged() ? cb.RowSize(c) : cb.NodesPerCell();
        for (std::size_t k = 0; k < n; ++k)
            row.push_back(cb.IsRagged() ? cb.Row(c)[k] : read_int(cb.Conn(), c * n + k));
        return row;
    };
    for (const std::string& r_name : rNames) {
        bool found = false;
        for (std::size_t i = 0; i < rMesh.NumRegions(); ++i) {
            const Region& r = rMesh.Region(i);
            if (r.mName != r_name)
                continue;
            found = true;
            const std::int64_t* p = r.Entries();
            if (r.mKind == RegionKind::Point) {
                out.mPointSets.emplace_back(p, p + r.NumEntries());
                continue;
            }
            for (std::size_t k = 0; k < r.NumEntries(); ++k) {
                const std::int64_t cell = p[k * r.Stride()];
                if (cell < 0 || cell >= base.back())
                    continue;
                const std::vector<std::int64_t> row = row_of(cell);
                if (r.mKind == RegionKind::Side) {
                    const std::int64_t f = p[2 * k + 1];
                    if (row.size() > 2 && f >= 0 && static_cast<std::size_t>(f) < row.size()) {
                        const auto a = row[static_cast<std::size_t>(f)];
                        const auto b = row[(static_cast<std::size_t>(f) + 1) % row.size()];
                        out.mEdges.insert(std::minmax(a, b));
                    }
                } else if (row.size() == 2) {
                    out.mEdges.insert(std::minmax(row[0], row[1]));
                }
            }
        }
        if (!found)
            throw std::invalid_argument(std::string("meshio++: ")
                                            .append(pOp)
                                            .append(": keep_boundaries names '")
                                            .append(r_name)
                                            .append("', which is no region of the mesh"));
    }
    return out;
}

bool is_kept_boundary(const KeptBoundaries& rKept, const BoundaryLoop& rLoop) {
    const std::size_t n = rLoop.mPoints.size();
    if (!rKept.mEdges.empty())
        for (std::size_t k = 0; k < n; ++k)
            if (rKept.mEdges.count(std::minmax(rLoop.mPoints[k], rLoop.mPoints[(k + 1) % n])))
                return true;
    for (const auto& r_set : rKept.mPointSets)
        if (std::all_of(rLoop.mPoints.begin(), rLoop.mPoints.end(), [&](std::int64_t V) {
                return std::binary_search(r_set.begin(), r_set.end(), V);
            }))
            return true;
    return false;
}

}  // namespace meshioplusplus::detail
