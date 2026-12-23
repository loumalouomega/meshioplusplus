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
// Wrapping a soup into a closed manifold surface. See operations/wrap.hpp.

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/detail/surface_distance.hpp"
#include "meshioplusplus/operations/wrap.hpp"

// Project includes (private, not installed)
#include "../detail/bcc_octree_tets.hpp"
#include "../detail/linear_octree.hpp"
#include "../detail/octree_size_field.hpp"
#include "../detail/tri_bvh.hpp"
#include "../detail/union_find.hpp"

namespace meshioplusplus {

namespace {

using detail::Vec3;
using WrpTri = std::array<std::int64_t, 3>;

constexpr const char* kWrpPrefix = "meshio++: wrap: ";
/// The far-field parameter of the winding number.
constexpr double kWrpBeta = 2.3;
/// How close to a lattice point a crossing may lie, as a fraction of its edge.
constexpr double kWrpMargin = 0.1;
/// A lattice point within this many cells of the input lies on it.
constexpr double kWrpOn = 1e-9;
/// Halvings of an edge in the search for its crossing: to 1/256 of the edge, far below
/// the cell size, and each costs a winding number per crossing.
constexpr int kWrpBisections = 8;
/// Points move onto the input from within this many cells.
constexpr double kWrpReach = 0.3;
constexpr int kWrpPasses = 4;

[[noreturn]] void wrp_fail(const std::string& rWhat) {
    throw std::invalid_argument(kWrpPrefix + rWhat);
}

// Whether points are inside: wound round, or within the offset.
class WrpInside {
public:
    WrpInside(const detail::TriBvh& rTree, const detail::DistanceQuery* pQuery, double Isovalue,
              double Offset)
        : mrTree(rTree), mpQuery(pQuery), mIsovalue(Isovalue), mOffset(Offset) {}

    std::vector<std::uint8_t> operator()(const std::vector<Vec3>& rPoints) const {
        std::vector<std::uint8_t> out(rPoints.size());
        const std::vector<double> w = detail::fast_windings(mrTree, rPoints, kWrpBeta);
        for (std::size_t i = 0; i < out.size(); ++i)
            out[i] = std::abs(w[i]) >= mIsovalue ? 1 : 0;
        if (mOffset > 0.0) {
            const auto near = detail::query_closest_points(*mpQuery, rPoints);
            for (std::size_t i = 0; i < out.size(); ++i)
                if (near[i].mDistance <= mOffset)
                    out[i] = 1;
        }
        return out;
    }

private:
    const detail::TriBvh& mrTree;
    const detail::DistanceQuery* mpQuery;
    double mIsovalue;
    double mOffset;
};

// The surface between the inside and outside points of a tetrahedral lattice, one
// point per crossed edge: closed and manifold when no inside point is on the
// lattice's boundary.
struct WrpSurface {
    std::vector<std::array<std::int64_t, 2>> mEdges;  // inside point, outside point; ascending
    std::vector<WrpTri> mTris;                        // wound outward

    std::int64_t Id(std::int64_t In, std::int64_t Out) const {
        const std::array<std::int64_t, 2> key{In, Out};
        return std::lower_bound(mEdges.begin(), mEdges.end(), key) - mEdges.begin();
    }
};

// Even permutations of a tetrahedron's corners, by the inside corners they start with.
constexpr int kWrpOne[4][4] = {{0, 1, 2, 3}, {1, 0, 3, 2}, {2, 0, 1, 3}, {3, 0, 2, 1}};
constexpr int kWrpTwo[6][4] = {{0, 1, 2, 3}, {0, 2, 3, 1}, {0, 3, 1, 2},
                               {1, 2, 0, 3}, {1, 3, 2, 0}, {2, 3, 0, 1}};

WrpSurface wrp_contour(const std::vector<std::array<std::int64_t, 4>>& rTets,
                       const std::vector<std::uint8_t>& rInside) {
    WrpSurface out;
    std::vector<std::size_t> cut;
    const auto in = [&](std::int64_t P) { return rInside[static_cast<std::size_t>(P)] != 0; };
    for (std::size_t t = 0; t < rTets.size(); ++t) {
        const auto& v = rTets[t];
        const int n = in(v[0]) + in(v[1]) + in(v[2]) + in(v[3]);
        if (n == 0 || n == 4)
            continue;
        cut.push_back(t);
        for (const std::int64_t a : v)
            for (const std::int64_t b : v)
                if (in(a) && !in(b))
                    out.mEdges.push_back({a, b});
    }
    std::sort(out.mEdges.begin(), out.mEdges.end());
    out.mEdges.erase(std::unique(out.mEdges.begin(), out.mEdges.end()), out.mEdges.end());
    for (const std::size_t t : cut) {
        const auto& v = rTets[t];
        int mask = 0;
        for (std::size_t k = 0; k < 4; ++k)
            mask |= in(v[k]) ? 1 << k : 0;
        for (const auto& p : kWrpOne) {
            const auto a = v[static_cast<std::size_t>(p[0])], b = v[static_cast<std::size_t>(p[1])],
                       c = v[static_cast<std::size_t>(p[2])], d = v[static_cast<std::size_t>(p[3])];
            if (mask == 1 << p[0])
                out.mTris.push_back({out.Id(a, b), out.Id(a, c), out.Id(a, d)});
            else if (mask == (15 ^ (1 << p[0])))
                out.mTris.push_back({out.Id(b, a), out.Id(d, a), out.Id(c, a)});
        }
        for (const auto& p : kWrpTwo) {
            if (mask != ((1 << p[0]) | (1 << p[1])))
                continue;
            const auto a = v[static_cast<std::size_t>(p[0])], b = v[static_cast<std::size_t>(p[1])],
                       c = v[static_cast<std::size_t>(p[2])], d = v[static_cast<std::size_t>(p[3])];
            const std::int64_t ac = out.Id(a, c), ad = out.Id(a, d), bd = out.Id(b, d),
                               bc = out.Id(b, c);
            // Any diagonal conforms: it lies inside the tetrahedron.
            out.mTris.push_back({ac, ad, bd});
            out.mTris.push_back({ac, bd, bc});
        }
    }
    return out;
}

Vec3 wrp_normal(const Vec3& rA, const Vec3& rB, const Vec3& rC) {
    return detail::vec3_cross(detail::vec3_sub(rB, rA), detail::vec3_sub(rC, rA));
}

// Move the points onto the input as far as no face round them turns or shrinks away.
void wrp_project(const detail::DistanceQuery& rQuery, const std::vector<WrpTri>& rTris,
                 double Reach, std::vector<Vec3>& rPoints, WrapResult& rResult) {
    std::vector<std::int64_t> start(rPoints.size() + 1, 0);
    for (const WrpTri& t : rTris)
        for (const std::int64_t p : t)
            ++start[static_cast<std::size_t>(p) + 1];
    for (std::size_t i = 0; i < rPoints.size(); ++i)
        start[i + 1] += start[i];
    std::vector<std::int64_t> around(3 * rTris.size()), at(start.begin(), start.end() - 1);
    std::vector<Vec3> normal(rTris.size());
    for (std::size_t t = 0; t < rTris.size(); ++t) {
        for (const std::int64_t p : rTris[t])
            around[static_cast<std::size_t>(at[static_cast<std::size_t>(p)]++)] =
                static_cast<std::int64_t>(t);
        const auto c = [&](std::size_t K) {
            return rPoints[static_cast<std::size_t>(rTris[t][K])];
        };
        normal[t] = wrp_normal(c(0), c(1), c(2));
    }
    const auto fits = [&](std::size_t P, const Vec3& rTo) {
        for (std::int64_t i = start[P]; i < start[P + 1]; ++i) {
            const auto t = static_cast<std::size_t>(around[static_cast<std::size_t>(i)]);
            std::array<Vec3, 3> c{};
            for (std::size_t k = 0; k < 3; ++k) {
                const auto q = static_cast<std::size_t>(rTris[t][k]);
                c[k] = q == P ? rTo : rPoints[q];
            }
            const Vec3 n = wrp_normal(c[0], c[1], c[2]);
            const double was = detail::vec3_norm(normal[t]), now = detail::vec3_norm(n);
            if (!(now >= 0.1 * was) || detail::vec3_dot(n, normal[t]) < 0.3 * was * now)
                return false;
        }
        return true;
    };
    std::vector<std::uint8_t> state(rPoints.size(), 0);  // 1 has some way to go, 2 is there
    for (int pass = 0; pass < kWrpPasses; ++pass) {
        const auto near = detail::query_closest_points(rQuery, rPoints);
        for (std::size_t p = 0; p < rPoints.size(); ++p) {
            if (state[p] == 2 || !near[p].mFound || (state[p] == 0 && near[p].mDistance > Reach))
                continue;
            state[p] = 1;
            const Vec3 way = detail::vec3_sub(near[p].mPoint, rPoints[p]);
            for (const double part : {1.0, 0.5, 0.25}) {
                const Vec3 to =
                    part == 1.0 ? near[p].mPoint
                                : Vec3{rPoints[p][0] + part * way[0], rPoints[p][1] + part * way[1],
                                       rPoints[p][2] + part * way[2]};
                if (!fits(p, to))
                    continue;
                rPoints[p] = to;
                state[p] = part == 1.0 ? 2 : 1;
                break;
            }
        }
    }
    rResult.mCounts.emplace_back("num_projected", std::count(state.begin(), state.end(), 2));
    rResult.mCounts.emplace_back("num_projection_refused",
                                 std::count(state.begin(), state.end(), 1));
}

}  // namespace

WrapResult wrap(const Mesh& rMesh, const WrapOptions& rOptions) {
    if (!std::isfinite(rOptions.mCellSize) || rOptions.mCellSize <= 0.0)
        wrp_fail("cell_size must be positive");
    if (!std::isfinite(rOptions.mOffset) || rOptions.mOffset < 0.0)
        wrp_fail("offset must be a finite number that is not negative");
    if (!(rOptions.mIsovalue > 0.0 && rOptions.mIsovalue < 1.0))
        wrp_fail("isovalue must be between 0 and 1");
    if (rOptions.mMaxCells < 1)
        wrp_fail("max_cells must be positive");
    const detail::OctreeSkin skin = detail::octree_skin(rMesh, std::string(), kWrpPrefix);
    const double diagonal = detail::vec3_norm(detail::vec3_sub(skin.mHi, skin.mLo));
    if (!(diagonal > 0.0))
        wrp_fail("the surface has no extent");
    const double unit = rOptions.mRelative ? diagonal : 1.0;
    const double cell = rOptions.mCellSize * unit, offset = rOptions.mOffset * unit;
    if (cell > 0.5 * diagonal)
        wrp_fail("cell_size must be at most half of the bounding-box diagonal");
    const double rings = std::ceil(offset / cell) + 1.0;
    if (rings > 64.0)
        wrp_fail("offset must be at most 63 times cell_size");

    // The lattice: cells of the asked size at the input, growing away from it.
    const double coarse = std::max(cell, diagonal / 8.0);
    Vec3 lo = skin.mLo, hi = skin.mHi;
    for (std::size_t k = 0; k < 3; ++k) {
        lo[k] -= offset + 2.0 * coarse;
        hi[k] += offset + 2.0 * coarse;
    }
    const detail::OctreeFrame frame = detail::octree_frame(lo, hi, cell, coarse, -1, kWrpPrefix);
    std::vector<detail::SizedPrim> prims(skin.mSoup.NumTriangles());
    for (std::size_t t = 0; t < prims.size(); ++t) {
        prims[t].mA = skin.mSoup.mCorners[3 * t];
        prims[t].mB = skin.mSoup.mCorners[3 * t + 1];
        prims[t].mC = skin.mSoup.mCorners[3 * t + 2];
        prims[t].mSize = cell;
    }
    detail::AdaptiveOctree octree =
        detail::octree_adaptive_build(frame, prims, frame.LevelFor(cell), rOptions.mMaxCells);
    detail::linear_octree_dilate(octree.mTree, octree.mCut, static_cast<std::int32_t>(rings),
                                 rOptions.mMaxCells);
    detail::linear_octree_balance(octree.mTree, detail::OctreeAdjacency::Full, rOptions.mMaxCells);
    const detail::BccLattice lattice = detail::bcc_octree_lattice(octree.mTree, 0);
    std::vector<Vec3> nodes(lattice.mIjk2.size());
    const double half = 0.5 * frame.Fine();
    for (std::size_t i = 0; i < nodes.size(); ++i)
        for (std::size_t k = 0; k < 3; ++k)
            nodes[i][k] = frame.mOrigin[k] + half * static_cast<double>(lattice.mIjk2[i][k]);

    // Inside and outside, and the surface between.
    const detail::TriBvh tree = detail::build_tri_bvh(skin.mSoup);
    SurfaceDistanceOptions distance;
    distance.mWatertightCheck = SdfWatertightCheck::Off;
    const detail::DistanceQuery query = detail::build_distance_query(skin.mSoup, distance);
    const WrpInside is_inside(tree, &query, rOptions.mIsovalue, offset);
    std::vector<std::uint8_t> inside = is_inside(nodes);
    for (std::size_t i = 0; i < nodes.size(); ++i)
        for (std::size_t k = 0; k < 3; ++k)
            if (lattice.mIjk2[i][k] == 0 || lattice.mIjk2[i][k] == 2 * octree.mTree.Extent(k))
                inside[i] = 0;
    if (offset == 0.0) {
        // On the input the winding number is no number: one half on a face, anything on
        // an edge. Such points are outside, so that an open sheet encloses nothing.
        std::vector<std::size_t> candidates;
        std::vector<Vec3> at;
        for (std::size_t i = 0; i < nodes.size(); ++i)
            if (inside[i]) {
                candidates.push_back(i);
                at.push_back(nodes[i]);
            }
        const auto near = detail::query_closest_points(query, at);
        for (std::size_t i = 0; i < at.size(); ++i)
            if (near[i].mFound && near[i].mDistance <= kWrpOn * cell)
                inside[candidates[i]] = 0;
    }
    const WrpSurface surface = wrp_contour(lattice.mTets, inside);
    std::vector<double> least(surface.mEdges.size(), 0.0), most(surface.mEdges.size(), 1.0);
    std::vector<Vec3> points(surface.mEdges.size());
    const auto place = [&](std::size_t E, double T) {
        const Vec3& a = nodes[static_cast<std::size_t>(surface.mEdges[E][0])];
        const Vec3& b = nodes[static_cast<std::size_t>(surface.mEdges[E][1])];
        for (std::size_t k = 0; k < 3; ++k)
            points[E][k] = a[k] + T * (b[k] - a[k]);
    };
    for (int step = 0; step < kWrpBisections; ++step) {
        for (std::size_t e = 0; e < points.size(); ++e)
            place(e, 0.5 * (least[e] + most[e]));
        const std::vector<std::uint8_t> in = is_inside(points);
        for (std::size_t e = 0; e < points.size(); ++e)
            (in[e] ? least : most)[e] = 0.5 * (least[e] + most[e]);
    }
    for (std::size_t e = 0; e < points.size(); ++e)
        place(e, std::clamp(0.5 * (least[e] + most[e]), kWrpMargin, 1.0 - kWrpMargin));

    WrapResult out;
    detail::UnionFind<std::size_t> parts(points.size());
    for (const WrpTri& t : surface.mTris) {
        parts.Unite(static_cast<std::size_t>(t[0]), static_cast<std::size_t>(t[1]));
        parts.Unite(static_cast<std::size_t>(t[0]), static_cast<std::size_t>(t[2]));
    }
    std::int64_t components = 0;
    for (std::size_t i = 0; i < points.size(); ++i)
        components += parts.Find(i) == i ? 1 : 0;
    out.mCounts = {{"num_points", static_cast<std::int64_t>(points.size())},
                   {"num_faces", static_cast<std::int64_t>(surface.mTris.size())},
                   {"num_components", components}};
    if (rOptions.mProject && offset == 0.0) {
        wrp_project(query, surface.mTris, kWrpReach * cell, points, out);
    } else {
        out.mCounts.emplace_back("num_projected", 0);
        out.mCounts.emplace_back("num_projection_refused", 0);
    }
    out.mCounts.emplace_back("num_lattice_cells", static_cast<std::int64_t>(lattice.mTets.size()));
    out.mDefectsRemain = points.empty();
    if (points.empty())
        out.mWarnings.emplace_back(
            "the surface encloses nothing at this isovalue; give an offset to wrap an open sheet");
    if (offset > 0.0 && offset < cell)
        out.mWarnings.emplace_back(
            "the offset is smaller than cell_size: thin parts of the wrap can be missed");

    NDArray xyz(DType::Float64, {points.size(), std::size_t{3}});
    for (std::size_t i = 0; i < points.size(); ++i)
        for (std::size_t k = 0; k < 3; ++k)
            xyz.As<double>()[3 * i + k] = points[i][k];
    NDArray conn(DType::Int64, {surface.mTris.size(), std::size_t{3}});
    for (std::size_t t = 0; t < surface.mTris.size(); ++t)
        for (std::size_t k = 0; k < 3; ++k)
            conn.As<std::int64_t>()[3 * t + k] = surface.mTris[t][k];
    out.mMesh.AssignPoints(std::move(xyz));
    out.mMesh.AddCellBlock("triangle", std::move(conn));
    return out;
}

}  // namespace meshioplusplus
