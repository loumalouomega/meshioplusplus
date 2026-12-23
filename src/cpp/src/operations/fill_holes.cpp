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
// Closing the holes of a surface. See operations/fill_holes.hpp for the rules and
// detail/hole_fill.hpp for the patch.

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/operations/fill_holes.hpp"
#include "meshioplusplus/region.hpp"

// Project includes (private, not installed)
#include "../detail/bounding_box_utils.hpp"
#include "../detail/hole_fill.hpp"
#include "../detail/surface_edit.hpp"
#include "../detail/surface_topology.hpp"

namespace meshioplusplus {

namespace {

using detail::SurfaceTopology;
using detail::Vec3;
using FhEdge = std::pair<std::int64_t, std::int64_t>;  // sorted

// A simple loop: edge k runs from mPoints[k] to the next one, against the face
// that owns the topology slot mSlots[k].
struct FhLoop {
    std::vector<std::int64_t> mPoints;
    std::vector<std::int64_t> mSlots;
};

struct FhLoops {
    std::vector<FhLoop> mSimple;
    std::int64_t mBroken = 0;  // walks that do not close
};

FhLoops fh_trace(const SurfaceTopology& rTop) {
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
    FhLoops out;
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
        FhLoop open;
        for (const std::int64_t slot : walk) {
            const std::int64_t from = rTop.Node(rTop.Next(slot)), to = rTop.Node(slot);
            at[from] = open.mPoints.size();
            open.mPoints.push_back(from);
            open.mSlots.push_back(slot);
            const auto it = at.find(to);
            if (it == at.end())
                continue;
            const auto first = static_cast<std::ptrdiff_t>(it->second);
            FhLoop loop;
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

// The edges and points of the regions whose holes stay open.
struct FhKept {
    std::set<FhEdge> mEdges;
    std::vector<std::vector<std::int64_t>> mPointSets;  // sorted
};

FhKept fh_kept(const Mesh& rMesh, const std::vector<std::string>& rNames) {
    FhKept out;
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
            row.push_back(cb.IsRagged() ? cb.Row(c)[k] : detail::read_int(cb.Conn(), c * n + k));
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
            throw std::invalid_argument("meshio++: fill_holes: keep_boundaries names '" + r_name +
                                        "', which is no region of the mesh");
    }
    return out;
}

bool fh_is_kept(const FhKept& rKept, const FhLoop& rLoop) {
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

// Whether every point lies on one line, to 1e-12 of its length.
bool fh_has_no_width(const std::vector<Vec3>& rLoop, double Diagonal) {
    std::size_t far = 0;
    double best = 0.0;
    for (std::size_t k = 1; k < rLoop.size(); ++k) {
        const double d = detail::vec3_norm_sq(detail::vec3_sub(rLoop[k], rLoop[0]));
        if (d > best) {
            best = d;
            far = k;
        }
    }
    if (!(best > 0.0))
        return true;
    const Vec3 axis =
        detail::vec3_scale(detail::vec3_sub(rLoop[far], rLoop[0]), 1.0 / std::sqrt(best));
    for (const Vec3& r_p : rLoop)
        if (detail::vec3_norm(detail::vec3_cross(axis, detail::vec3_sub(r_p, rLoop[0]))) >
            1e-12 * Diagonal)
            return false;
    return true;
}

// The corner of a face farthest from the line of the edge at @p Slot.
std::int64_t fh_apex(const SurfaceTopology& rTop, const detail::SurfaceEdit& rEdit,
                     std::int64_t Slot) {
    const std::int64_t end = rTop.Next(Slot);
    const Vec3& r_a = rEdit.Point(rTop.Node(Slot));
    const Vec3 axis = detail::vec3_sub(rEdit.Point(rTop.Node(end)), r_a);
    std::int64_t best = rTop.Node(rTop.Next(end));
    double farthest = -1.0;
    for (std::int64_t s = rTop.Next(end); s != Slot; s = rTop.Next(s)) {
        const double d = detail::vec3_norm_sq(
            detail::vec3_cross(axis, detail::vec3_sub(rEdit.Point(rTop.Node(s)), r_a)));
        if (d > farthest) {
            farthest = d;
            best = rTop.Node(s);
        }
    }
    return best;
}

// Per patch triangle the input cell its integer data comes from: that of the face
// across its longest rim edge, else that of the nearest triangle with one.
std::vector<std::int64_t> fh_donors(const detail::SurfaceEdit& rEdit, const SurfaceTopology& rTop,
                                    const FhLoop& rLoop,
                                    const std::vector<std::array<std::int64_t, 3>>& rTriangles) {
    const std::size_t n = rLoop.mPoints.size();
    std::map<FhEdge, std::int64_t> rim;  // directed, as the patch walks it
    for (std::size_t k = 0; k < n; ++k)
        rim[{rLoop.mPoints[k], rLoop.mPoints[(k + 1) % n]}] =
            rEdit.DonorOf(rTop.mFaces.mCell[static_cast<std::size_t>(
                rTop.mFaceOf[static_cast<std::size_t>(rLoop.mSlots[k])])]);
    std::vector<std::int64_t> donor(rTriangles.size(), -1);
    std::map<FhEdge, std::size_t> owner;
    std::vector<std::size_t> front;
    for (std::size_t t = 0; t < rTriangles.size(); ++t) {
        double longest = -1.0;
        for (std::size_t e = 0; e < 3; ++e) {
            const FhEdge edge{rTriangles[t][e], rTriangles[t][(e + 1) % 3]};
            owner[edge] = t;
            const auto it = rim.find(edge);
            if (it == rim.end())
                continue;
            const double l = detail::vec3_norm_sq(
                detail::vec3_sub(rEdit.Point(edge.first), rEdit.Point(edge.second)));
            if (l > longest) {
                longest = l;
                donor[t] = it->second;
            }
        }
        if (longest >= 0.0)
            front.push_back(t);
    }
    for (std::size_t at = 0; at < front.size(); ++at)
        for (std::size_t e = 0; e < 3; ++e) {
            const auto& r_t = rTriangles[front[at]];
            const auto it = owner.find({r_t[(e + 1) % 3], r_t[e]});
            if (it == owner.end() || donor[it->second] >= 0)
                continue;
            donor[it->second] = donor[front[at]];
            front.push_back(it->second);
        }
    return donor;
}

void fh_skip(RepairStepResult& rResult, std::int64_t Count, const char* pReason) {
    if (Count > 0)
        rResult.mSkipped.push_back(
            {std::to_string(Count) + (Count == 1 ? " hole" : " holes"), pReason});
}

}  // namespace

RepairStepResult fill_holes(const Mesh& rMesh, const FillHolesOptions& rOptions) {
    if (std::isnan(rOptions.mMaxHoleSize))
        throw std::invalid_argument("meshio++: fill_holes: max_hole_size must not be NaN");
    if (!std::isfinite(rOptions.mDensity) || rOptions.mDensity <= 0.0 || rOptions.mDensity > 100.0)
        throw std::invalid_argument("meshio++: fill_holes: density must be in (0, 100]");
    detail::SurfaceEdit edit(rMesh, "fill_holes", detail::SurfaceFaces::AsStored);
    const FhKept kept = fh_kept(rMesh, rOptions.mKeepBoundaries);
    RepairStepResult out;
    out.mSkipped = edit.PassedThrough();
    const SurfaceTopology top = detail::build_surface_topology(edit.Rings(), edit.NumPoints());
    const FhLoops loops = fh_trace(top);
    std::int64_t boundary_before = 0;
    for (std::size_t e = 0; e < top.NumEdges(); ++e)
        boundary_before += top.mEdges.Size(e) == 1 ? 1 : 0;

    // --- which loops ------------------------------------------------------------
    const double size_limit =
        rOptions.mRelative ? rOptions.mMaxHoleSize * edit.Diagonal() : rOptions.mMaxHoleSize;
    std::int64_t too_long = 0, too_wide = 0, on_kept = 0, no_width = 0, flap = 0;
    std::vector<const FhLoop*> fill;
    for (const FhLoop& r_loop : loops.mSimple) {
        std::vector<Vec3> xyz;
        xyz.reserve(r_loop.mPoints.size());
        for (const std::int64_t v : r_loop.mPoints)
            xyz.push_back(edit.Point(v));
        if (fh_is_kept(kept, r_loop)) {
            ++on_kept;
        } else if (rOptions.mMaxHoleEdges > 0 &&
                   static_cast<std::int64_t>(r_loop.mPoints.size()) > rOptions.mMaxHoleEdges) {
            ++too_long;
        } else if (rOptions.mMaxHoleSize > 0.0 &&
                   detail::BoundingBoxUtils::Diagonal(detail::BoundingBoxUtils::FromPoints(xyz)) >
                       size_limit) {
            ++too_wide;
        } else if (r_loop.mPoints.size() < 3 || fh_has_no_width(xyz, edit.Diagonal())) {
            ++no_width;
        } else if (r_loop.mPoints.size() == 3 &&
                   top.mFaceOf[static_cast<std::size_t>(r_loop.mSlots[0])] ==
                       top.mFaceOf[static_cast<std::size_t>(r_loop.mSlots[1])]) {
            ++flap;
        } else {
            fill.push_back(&r_loop);
        }
    }

    // --- the surroundings of every rim point ---------------------------------------
    std::vector<std::int64_t> rim_slot(edit.NumPoints(), -1);
    std::vector<std::vector<std::int64_t>> ring;
    for (const FhLoop* p_loop : fill)
        for (const std::int64_t v : p_loop->mPoints)
            if (rim_slot[static_cast<std::size_t>(v)] < 0) {
                rim_slot[static_cast<std::size_t>(v)] = static_cast<std::int64_t>(ring.size());
                ring.emplace_back();
            }
    const auto join = [&](std::int64_t A, std::int64_t B) {
        for (const auto& [from, to] : {std::pair{A, B}, std::pair{B, A}}) {
            if (static_cast<std::size_t>(from) >= rim_slot.size() ||
                rim_slot[static_cast<std::size_t>(from)] < 0)
                continue;
            auto& r_ring = ring[static_cast<std::size_t>(rim_slot[static_cast<std::size_t>(from)])];
            const auto it = std::lower_bound(r_ring.begin(), r_ring.end(), to);
            if (it == r_ring.end() || *it != to)
                r_ring.insert(it, to);
        }
    };
    if (!fill.empty())
        for (std::size_t e = 0; e < top.NumEdges(); ++e) {
            const std::int64_t s = top.Use(e, 0);
            join(top.Node(s), top.Node(top.Next(s)));
        }

    // --- the patches ------------------------------------------------------------------
    std::int64_t faces_added = 0, fans_instead = 0;
    for (const FhLoop* p_loop : fill) {
        const std::vector<std::int64_t>& r_loop = p_loop->mPoints;
        const std::size_t n = r_loop.size();
        std::vector<std::array<std::int64_t, 3>> triangles;
        bool fan = rOptions.mFillStyle == RepairFillStyle::Fan;
        if (!fan || n == 3) {
            detail::HoleFillInput in;
            in.pPoints = &edit.Points();
            in.mLoop = r_loop;
            in.mRefine = rOptions.mRefine && !fan;
            in.mFairing = rOptions.mFillStyle == RepairFillStyle::Curved
                              ? detail::HoleFairing::ThinPlate
                              : detail::HoleFairing::Membrane;
            in.mWeight = detail::HoleWeight::DihedralArea;
            in.mAvoidRimChords = true;
            in.mDensity = rOptions.mDensity;
            for (std::size_t k = 0; k < n; ++k) {
                const auto& r_ring =
                    ring[static_cast<std::size_t>(rim_slot[static_cast<std::size_t>(r_loop[k])])];
                double sum = 0.0;
                for (const std::int64_t q : r_ring)
                    sum +=
                        detail::vec3_norm(detail::vec3_sub(edit.Point(q), edit.Point(r_loop[k])));
                in.mRimRing.push_back(r_ring);
                in.mRimSpacing.push_back(sum / static_cast<double>(r_ring.size()));
                in.mRimApex.push_back(fh_apex(top, edit, p_loop->mSlots[k]));
            }
            const auto base = static_cast<std::int64_t>(edit.NumPoints());
            detail::HoleFillPatch patch = detail::hole_fill(in, base);
            const auto finite = [](const Vec3& rP) {
                return std::isfinite(rP[0]) && std::isfinite(rP[1]) && std::isfinite(rP[2]);
            };
            if (!std::all_of(patch.mPoints.begin(), patch.mPoints.end(), finite)) {
                in.mFairing = detail::HoleFairing::None;
                patch = detail::hole_fill(in, base);
            }
            if (patch.mImpossible) {
                fan = true;
                ++fans_instead;
            } else {
                for (std::size_t k = 0; k < patch.mPoints.size(); ++k) {
                    const auto& r_from = patch.mParents[k];
                    edit.AddPoint(
                        patch.mPoints[k],
                        {{r_from[0], 1.0 / 3.0}, {r_from[1], 1.0 / 3.0}, {r_from[2], 1.0 / 3.0}});
                }
                triangles = std::move(patch.mTriangles);
                fan = false;
            }
        }
        if (fan) {
            detail::SurfaceEdit::Sources sources;
            Vec3 centre{0.0, 0.0, 0.0};
            const double weight = 1.0 / static_cast<double>(n);
            for (const std::int64_t v : r_loop) {
                centre = detail::vec3_add(centre, edit.Point(v));
                sources.emplace_back(v, weight);
            }
            const std::int64_t c = edit.AddPoint(detail::vec3_scale(centre, weight), sources);
            for (std::size_t k = 0; k < n; ++k)
                triangles.push_back({r_loop[k], r_loop[(k + 1) % n], c});
        }
        const std::vector<std::int64_t> donor = fh_donors(edit, top, *p_loop, triangles);
        for (std::size_t t = 0; t < triangles.size(); ++t) {
            const auto& r_t = triangles[t];
            edit.AddTriangle(r_t[0], r_t[1], r_t[2], -1, donor[t]);
            for (std::size_t e = 0; e < 3; ++e)
                join(r_t[e], r_t[(e + 1) % 3]);
        }
        faces_added += static_cast<std::int64_t>(triangles.size());
    }

    std::int64_t boundary_after = boundary_before;
    for (const FhLoop* p_loop : fill)
        boundary_after -= static_cast<std::int64_t>(p_loop->mPoints.size());
    const auto filled = static_cast<std::int64_t>(fill.size());
    const std::int64_t all = static_cast<std::int64_t>(loops.mSimple.size()) + loops.mBroken;
    out.mCounts = {
        {"num_holes", all},
        {"num_holes_filled", filled},
        {"num_holes_skipped", all - filled},
        {"num_faces_added", faces_added},
        {"num_points_added", static_cast<std::int64_t>(edit.NumPoints() - edit.NumInputPoints())},
        {"num_boundary_edges_before", boundary_before},
        {"num_boundary_edges_after", boundary_after}};
    out.mDefectsRemain = all - filled > on_kept;
    fh_skip(out, on_kept, "on a boundary named in keep_boundaries");
    fh_skip(out, too_long, "more edges than max_hole_edges");
    fh_skip(out, too_wide, "wider than max_hole_size");
    fh_skip(out, no_width, "its points lie on one line: a seam, which stitch closes");
    fh_skip(out, flap, "the border of a single triangle");
    fh_skip(out, loops.mBroken,
            "the faces round it disagree about their side, or it meets a non-manifold edge: orient "
            "or split first");
    if (fans_instead > 0)
        out.mWarnings.push_back(std::to_string(fans_instead) +
                                " holes got a fan: every other triangulation would give an edge a "
                                "third face");
    if (fill.empty() && !rOptions.mRecordParentIds) {
        edit.EmitUnchanged(out);
        return out;
    }
    detail::SurfaceEmitOptions emit;
    emit.mFillValue = rOptions.mFillValue;
    emit.mRecordParentIds = rOptions.mRecordParentIds;
    emit.mRegionForNewCells = rOptions.mRegionForNewCells;
    edit.Emit(emit, out);
    out.mUnchanged = fill.empty();
    return out;
}

}  // namespace meshioplusplus
