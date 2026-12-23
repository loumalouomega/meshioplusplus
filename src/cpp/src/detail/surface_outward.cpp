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
// The side the components of a surface face; see surface_outward.hpp.

// System includes
#include <algorithm>
#include <array>
#include <string>
#include <utility>

// Project includes
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/detail/surface_distance.hpp"
#include "meshioplusplus/parallel.hpp"

// Project includes (private, not installed)
#include "cell_flip.hpp"
#include "component_nesting.hpp"
#include "geometry_utils.hpp"
#include "surface_edit.hpp"
#include "surface_outward.hpp"
#include "tri_bvh.hpp"

namespace meshioplusplus::detail {

namespace {

Vec3 sow_point(const double* pXyz, std::int64_t P) {
    const double* p = pXyz + 3 * P;
    return {p[0], p[1], p[2]};
}

// The triangles of the picked components (faces fanned from their first corner),
// component by component, starting at rStart[k].
TriangleSoup sow_soup(const SurfaceTopology& rTopology, const double* pXyz,
                      const std::vector<std::size_t>& rPicked, std::vector<std::int64_t>& rStart) {
    std::vector<std::int64_t> index(rTopology.mComponents.size(), -1);
    for (std::size_t k = 0; k < rPicked.size(); ++k)
        index[rPicked[k]] = static_cast<std::int64_t>(k);
    const SurfaceRings& r_faces = rTopology.mFaces;
    rStart.assign(rPicked.size() + 1, 0);
    for (std::size_t f = 0; f < r_faces.NumFaces(); ++f) {
        const std::int64_t k = index[static_cast<std::size_t>(rTopology.mComponentOf[f])];
        if (k >= 0)
            rStart[static_cast<std::size_t>(k) + 1] +=
                r_faces.mStart[f + 1] - r_faces.mStart[f] - 2;
    }
    for (std::size_t k = 0; k < rPicked.size(); ++k)
        rStart[k + 1] += rStart[k];
    TriangleSoup soup;
    soup.mCorners.resize(3 * static_cast<std::size_t>(rStart.back()));
    soup.mSourceCell.resize(static_cast<std::size_t>(rStart.back()));
    std::vector<std::int64_t> cursor(rStart.begin(), rStart.end() - 1);
    for (std::size_t f = 0; f < r_faces.NumFaces(); ++f) {
        const std::int64_t k = index[static_cast<std::size_t>(rTopology.mComponentOf[f])];
        if (k < 0)
            continue;
        const std::int64_t* ring = r_faces.mNodes.data() + r_faces.mStart[f];
        const std::int64_t size = r_faces.mStart[f + 1] - r_faces.mStart[f];
        for (std::int64_t i = 1; i + 1 < size; ++i) {
            const auto t = static_cast<std::size_t>(cursor[static_cast<std::size_t>(k)]++);
            soup.mCorners[3 * t] = sow_point(pXyz, ring[0]);
            soup.mCorners[3 * t + 1] = sow_point(pXyz, ring[i]);
            soup.mCorners[3 * t + 2] = sow_point(pXyz, ring[i + 1]);
            soup.mSourceCell[t] = r_faces.mCell[f];
        }
    }
    return soup;
}

// The winding numbers of an open component on the two sides of its largest
// triangle, added up.
double sow_open_side(const TriangleSoup& rSoup, std::size_t First, std::size_t Last) {
    const Vec3* p = rSoup.mCorners.data();
    std::size_t best = First;
    double largest = -1.0;
    for (std::size_t t = First; t < Last; ++t) {
        const double a = GeometryUtils::TriangleTwiceArea(p[3 * t], p[3 * t + 1], p[3 * t + 2]);
        if (a > largest) {
            largest = a;
            best = t;
        }
    }
    if (!(largest > 0.0))
        return 0.0;
    const Vec3 &a = p[3 * best], &b = p[3 * best + 1], &c = p[3 * best + 2];
    const Vec3 centre = vec3_scale(vec3_add(vec3_add(a, b), c), 1.0 / 3.0);
    // The largest face itself adds the same to one side as it takes from the
    // other, so it is left out and one point on it serves for both.
    double sum = 0.0;
    for (std::size_t t = First; t < Last; ++t)
        if (t != best)
            sum += tri_solid_angle(p[3 * t], p[3 * t + 1], p[3 * t + 2], centre);
    return 2.0 * sum / (4.0 * std::acos(-1.0));
}

}  // namespace

std::vector<ClosedSide> closed_component_sides(const SurfaceTopology& rTopology,
                                               const double* pXyz) {
    std::vector<std::size_t> closed;
    for (std::size_t c = 0; c < rTopology.mComponents.size(); ++c)
        if (rTopology.mComponents[c].IsClosedOriented())
            closed.push_back(c);
    std::vector<ClosedSide> out(closed.size());
    if (closed.empty())
        return out;
    std::vector<std::int64_t> start;
    const TriangleSoup soup = sow_soup(rTopology, pXyz, closed, start);
    parallel_for(
        closed.size(),
        [&](std::size_t k) {
            const auto first = static_cast<std::size_t>(start[k]);
            const auto count = static_cast<std::size_t>(start[k + 1]) - first;
            const Vec3* p = soup.mCorners.data() + 3 * first;
            out[k].mComponent = closed[k];
            out[k].mVolume = GeometryUtils::ClosedSurfaceVolume(
                count,
                [&](std::size_t t) {
                    return std::array<Vec3, 3>{p[3 * t], p[3 * t + 1], p[3 * t + 2]};
                },
                p[0], false);
            double twice = 0.0;
            for (std::size_t t = 0; t < count; ++t)
                twice += GeometryUtils::TriangleTwiceArea(p[3 * t], p[3 * t + 1], p[3 * t + 2]);
            out[k].mArea = 0.5 * twice;
        },
        1);
    const std::vector<std::uint8_t> cavity = odd_nesting(soup, start);
    for (std::size_t k = 0; k < closed.size(); ++k)
        out[k].mCavity = cavity[k] != 0;
    return out;
}

OutwardTurns outward_turns(const SurfaceTopology& rTopology, const double* pXyz, double Tolerance) {
    OutwardTurns out;
    out.mTurn.assign(rTopology.mComponents.size(), 0);
    for (const ClosedSide& r_side : closed_component_sides(rTopology, pXyz)) {
        if (r_side.IsFlat(Tolerance)) {
            ++out.mNumUndecided;
            continue;
        }
        out.mNumCavities += r_side.mCavity ? 1 : 0;
        out.mTurn[r_side.mComponent] = r_side.FacesWrongWay() ? 1 : 0;
    }
    std::vector<std::size_t> open;
    for (std::size_t c = 0; c < rTopology.mComponents.size(); ++c) {
        const SurfaceComponent& r_c = rTopology.mComponents[c];
        if (!r_c.IsClosed() && r_c.mNonManifoldUses == 0 && r_c.mInconsistentEdges == 0)
            open.push_back(c);
    }
    if (!open.empty()) {
        std::vector<std::int64_t> start;
        const TriangleSoup soup = sow_soup(rTopology, pXyz, open, start);
        std::vector<double> side(open.size());
        parallel_for(
            open.size(),
            [&](std::size_t k) {
                side[k] = sow_open_side(soup, static_cast<std::size_t>(start[k]),
                                        static_cast<std::size_t>(start[k + 1]));
            },
            1);
        for (std::size_t k = 0; k < open.size(); ++k) {
            // A twentieth of a turn round the whole: less is a sheet.
            if (std::fabs(side[k]) < 0.05)
                ++out.mNumUndecided;
            else
                out.mTurn[open[k]] = side[k] < 0.0 ? 1 : 0;
        }
    }
    for (const std::uint8_t t : out.mTurn)
        out.mNumTurned += t;
    return out;
}

RepairStepResult orient_surface_cells(const Mesh& rMesh, bool Outward) {
    SurfaceEdit edit(rMesh, "repair", SurfaceFaces::AsStored);
    RepairStepResult out;
    out.mSkipped = edit.PassedThrough();
    SurfaceRings rings = edit.Rings();
    SurfaceTopology top = build_surface_topology(rings, edit.NumPoints());
    const auto inconsistent = [](const SurfaceTopology& rTop) {
        std::int64_t n = 0;
        for (const SurfaceComponent& r_c : rTop.mComponents)
            n += r_c.mInconsistentEdges;
        return n;
    };
    const std::int64_t before = inconsistent(top);
    const SurfaceOrientation solved = orient_surface(top);
    // Of the two choices for a component, the one that turns fewer faces.
    std::vector<std::int64_t> turned(top.mComponents.size(), 0);
    for (std::size_t f = 0; f < top.NumFaces(); ++f)
        turned[static_cast<std::size_t>(top.mComponentOf[f])] += solved.mFlip[f];
    std::vector<std::uint8_t> flip(rings.NumFaces(), 0);  // per face of the mesh
    std::int64_t unorientable = 0;
    for (const std::uint8_t u : solved.mUnorientable)
        unorientable += u;
    const auto reverse = [&](std::int64_t Face) {
        std::int64_t* p = rings.mNodes.data();
        std::reverse(p + rings.mStart[static_cast<std::size_t>(Face)] + 1,
                     p + rings.mStart[static_cast<std::size_t>(Face) + 1]);
        flip[static_cast<std::size_t>(Face)] ^= 1;
    };
    for (std::size_t f = 0; f < top.NumFaces(); ++f) {
        const auto c = static_cast<std::size_t>(top.mComponentOf[f]);
        if (solved.mUnorientable[c])
            continue;
        const bool other = 2 * turned[c] > top.mComponents[c].mFaces;
        if ((solved.mFlip[f] != 0) != other)
            reverse(top.mFaces.mCell[f]);
    }
    OutwardTurns turns;
    top = build_surface_topology(rings, edit.NumPoints());
    if (Outward) {
        turns = outward_turns(top, edit.Points().empty() ? nullptr : edit.Points()[0].data(),
                              1e-9 * edit.Diagonal());
        for (std::size_t f = 0; f < top.NumFaces(); ++f)
            if (turns.mTurn[static_cast<std::size_t>(top.mComponentOf[f])])
                reverse(top.mFaces.mCell[f]);
    }
    std::vector<std::uint8_t> mask;
    {
        std::size_t cells = 0;
        for (const auto cb : rMesh.CellRange())
            cells += cb.NumCells();
        mask.assign(cells, 0);
    }
    std::int64_t flipped = 0;
    for (std::size_t f = 0; f < flip.size(); ++f)
        if (flip[f]) {
            mask[static_cast<std::size_t>(edit.CellOf(static_cast<std::int64_t>(f)))] = 1;
            ++flipped;
        }
    out.mCounts = {{"num_inconsistent_edges_before", before},
                   {"num_inconsistent_edges_after", inconsistent(top)},
                   {"num_flipped", flipped},
                   {"num_components", static_cast<std::int64_t>(top.mComponents.size())},
                   {"num_unorientable", unorientable},
                   {"num_components_turned", turns.mNumTurned},
                   {"num_cavities", turns.mNumCavities},
                   {"num_undecided", turns.mNumUndecided}};
    out.mDefectsRemain = unorientable > 0;
    if (unorientable > 0)
        out.mWarnings.push_back(std::to_string(unorientable) +
                                " components have one side only and were left as they are");
    edit.EmitUnchanged(out);
    if (flipped > 0) {
        out.mMesh = flip_cells(rMesh, mask, "repair");
        out.mUnchanged = false;
    }
    return out;
}

}  // namespace meshioplusplus::detail
