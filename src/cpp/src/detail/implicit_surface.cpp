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
// The engine of wrap. See implicit_surface.hpp.

// System includes
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <memory>
#include <numbers>
#include <numeric>
#include <span>
#include <string>
#include <unordered_map>
#include <utility>

// Project includes
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/parallel.hpp"

// Project includes (private, not installed)
#include "bcc_octree_tets.hpp"
#include "geometry_utils.hpp"
#include "implicit_surface.hpp"
#include "jacobi_eigen.hpp"
#include "linear_octree.hpp"
#include "surface_intersections.hpp"

namespace meshioplusplus::detail {

namespace {

using ImsTri = std::array<std::int64_t, 3>;

/// The far-field parameter of the winding number.
constexpr double kImsBeta = 2.3;
/// How close to a lattice point a crossing may lie, as a fraction of its edge.
constexpr double kImsMargin = 0.1;
/// A lattice point within this many cells of the input lies on it.
constexpr double kImsOn = 1e-9;
/// How far beside such a point, in cells, its two sides are looked at.
constexpr double kImsBeside = 1e-3;
/// Halvings of an edge in the search for its crossing: to 1/256 of the edge, far below
/// the cell size, and each costs a winding number per crossing.
constexpr int kImsBisections = 8;
/// Points move onto the input from within this many cells.
constexpr double kImsReach = 0.3;
constexpr int kImsPasses = 4;
/// How much deeper than the closing radius a filled point must lie, in cells: the
/// error of the contour that depth is measured from.
constexpr double kImsCloseMargin = 0.02;
/// The least angle of a crease of the grown body, in degrees.
constexpr double kImsGrownAngle = 20.0;
/// A crossing within this many cells of the input has the normal of the input there.
constexpr double kImsNear = 0.15;
/// Eigenvalues below this fraction of the largest are no direction of a crease.
constexpr double kImsRank = 0.02;
/// How far a feature point may lie from the planes it is made of, in cells.
constexpr double kImsResidual = 0.1;
/// The cosine from which two normals at one point count as one: 5 degrees.
constexpr double kImsSameNormal = 0.996;
/// A feature point this close to a point of its patch, in cells, is that point.
constexpr double kImsTooNear = 0.05;

std::size_t ims_at(std::int64_t I) {
    return static_cast<std::size_t>(I);
}

Vec3 ims_along(const Vec3& rFrom, const Vec3& rTo, double T) {
    return {rFrom[0] + T * (rTo[0] - rFrom[0]), rFrom[1] + T * (rTo[1] - rFrom[1]),
            rFrom[2] + T * (rTo[2] - rFrom[2])};
}

SurfaceDistanceOptions ims_distance_options() {
    SurfaceDistanceOptions out;
    out.mWatertightCheck = SdfWatertightCheck::Off;
    return out;
}

// The contour of the grown body, as something to measure depth from.
struct ImsGrown {
    TriangleSoup mSoup;
    DistanceQuery mQuery;
};

// Whether points are inside: wound round, within the offset, or in a closed gap.
class ImsInside {
public:
    ImsInside(const ImplicitInput& rInput, double Isovalue, double Offset)
        : mrInput(rInput), mIsovalue(Isovalue), mOffset(Offset) {}

    /// Count as inside what lies within @p Reach of the input and deeper than
    /// @p Depth below @p rGrown as well.
    void Close(const ImsGrown& rGrown, double Reach, double Depth) {
        mpGrown = &rGrown;
        mReach = Reach;
        mDepth = Depth;
    }

    /// Per point 0 outside, 1 in the body and 2 in a gap that is closed; gaps count only
    /// where @p pGaps, when given, says so.
    std::vector<std::uint8_t> operator()(const std::vector<Vec3>& rPoints,
                                         const std::vector<std::uint8_t>* pGaps = nullptr) const {
        std::vector<std::uint8_t> out(rPoints.size());
        const std::vector<double> w = mrInput.Windings(rPoints);
        for (std::size_t i = 0; i < out.size(); ++i)
            out[i] = w[i] >= mIsovalue ? 1 : 0;
        if (mOffset > 0.0 || mpGrown != nullptr) {
            const auto near = query_closest_points(mrInput.Query(), rPoints);
            std::vector<std::size_t> grown;
            std::vector<Vec3> at;
            for (std::size_t i = 0; i < out.size(); ++i) {
                if (mOffset > 0.0 && near[i].mDistance <= mOffset)
                    out[i] = 1;
                if (mpGrown != nullptr && !out[i] && near[i].mDistance <= mReach &&
                    (pGaps == nullptr || (*pGaps)[i])) {
                    grown.push_back(i);
                    at.push_back(rPoints[i]);
                }
            }
            if (!at.empty()) {
                const auto below = query_closest_points(mpGrown->mQuery, at);
                for (std::size_t i = 0; i < at.size(); ++i)
                    if (below[i].mFound && below[i].mDistance >= mDepth)
                        out[grown[i]] = 2;
            }
        }
        return out;
    }

private:
    const ImplicitInput& mrInput;
    double mIsovalue;
    double mOffset;
    const ImsGrown* mpGrown = nullptr;
    double mReach = 0.0;
    double mDepth = 0.0;
};

struct ImsLattice {
    std::vector<Vec3> mNodes;
    std::vector<std::uint8_t> mIsRim;  // per node: on the lattice's boundary
    std::vector<std::array<std::int64_t, 4>> mTets;
};

// Cells of the asked size at the input and Reach round it, growing away from it.
ImsLattice ims_lattice(const ImplicitInput& rInput, const ImplicitOptions& rOptions, double Reach,
                       const char* pPrefix) {
    const OctreeSkin& r_skin = rInput.Skin();
    const double cell = rOptions.mCellSize;
    const double coarse = std::max(cell, rInput.Diagonal() / 8.0);
    Vec3 lo = r_skin.mLo, hi = r_skin.mHi;
    for (std::size_t k = 0; k < 3; ++k) {
        lo[k] -= Reach + 2.0 * coarse;
        hi[k] += Reach + 2.0 * coarse;
    }
    const OctreeFrame frame = octree_frame(lo, hi, cell, coarse, -1, pPrefix);
    std::vector<SizedPrim> prims;
    prims.reserve(r_skin.mSoup.NumTriangles());
    for (std::size_t t = 0; t < r_skin.mSoup.NumTriangles(); ++t) {
        if (rOptions.pFine != nullptr && !(*rOptions.pFine)[t])
            continue;
        SizedPrim& r_prim = prims.emplace_back();
        r_prim.mA = r_skin.mSoup.mCorners[3 * t];
        r_prim.mB = r_skin.mSoup.mCorners[3 * t + 1];
        r_prim.mC = r_skin.mSoup.mCorners[3 * t + 2];
        r_prim.mSize = cell;
    }
    AdaptiveOctree octree =
        octree_adaptive_build(frame, prims, frame.LevelFor(cell), rOptions.mMaxCells);
    linear_octree_dilate(octree.mTree, octree.mCut,
                         static_cast<std::int32_t>(implicit_surface_rings(rOptions)),
                         rOptions.mMaxCells);
    linear_octree_balance(octree.mTree, OctreeAdjacency::Full, rOptions.mMaxCells);
    BccLattice lattice = bcc_octree_lattice(octree.mTree, 0);
    ImsLattice out;
    out.mNodes.resize(lattice.mIjk2.size());
    out.mIsRim.assign(lattice.mIjk2.size(), 0);
    const double half = 0.5 * frame.Fine();
    for (std::size_t i = 0; i < out.mNodes.size(); ++i)
        for (std::size_t k = 0; k < 3; ++k) {
            const auto x = lattice.mIjk2[i][k];
            out.mNodes[i][k] = frame.mOrigin[k] + half * static_cast<double>(x);
            if (x == 0 || x == 2 * octree.mTree.Extent(k))
                out.mIsRim[i] = 1;
        }
    out.mTets = std::move(lattice.mTets);
    return out;
}

// The surface between the inside and outside points of a tetrahedral lattice, one
// point per crossed edge: closed and manifold when no inside point is on the
// lattice's boundary.
struct ImsContour {
    std::vector<std::array<std::int64_t, 2>> mEdges;    // inside point, outside point; ascending
    std::vector<std::array<std::int64_t, 4>> mPatches;  // per cut tetrahedron, wound outward;
                                                        // a triangle ends in -1
    std::int64_t Id(std::int64_t In, std::int64_t Out) const {
        const std::array<std::int64_t, 2> key{In, Out};
        return std::lower_bound(mEdges.begin(), mEdges.end(), key) - mEdges.begin();
    }
    std::size_t PatchSize(std::size_t P) const { return mPatches[P][3] < 0 ? 3 : 4; }
};

// Even permutations of a tetrahedron's corners, by the inside corners they start with.
constexpr int kImsOne[4][4] = {{0, 1, 2, 3}, {1, 0, 3, 2}, {2, 0, 1, 3}, {3, 0, 2, 1}};
constexpr int kImsTwo[6][4] = {{0, 1, 2, 3}, {0, 2, 3, 1}, {0, 3, 1, 2},
                               {1, 2, 0, 3}, {1, 3, 2, 0}, {2, 3, 0, 1}};

ImsContour ims_contour(const std::vector<std::array<std::int64_t, 4>>& rTets,
                       const std::vector<std::uint8_t>& rInside) {
    ImsContour out;
    std::vector<std::size_t> cut;
    const auto in = [&](std::int64_t P) { return rInside[ims_at(P)] != 0; };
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
    out.mPatches.reserve(cut.size());
    for (const std::size_t t : cut) {
        const auto& v = rTets[t];
        int mask = 0;
        for (std::size_t k = 0; k < 4; ++k)
            mask |= in(v[k]) ? 1 << k : 0;
        const auto corners = [&](const int(&rP)[4]) {
            return std::array<std::int64_t, 4>{
                v[static_cast<std::size_t>(rP[0])], v[static_cast<std::size_t>(rP[1])],
                v[static_cast<std::size_t>(rP[2])], v[static_cast<std::size_t>(rP[3])]};
        };
        for (const auto& p : kImsOne) {
            const auto [a, b, c, d] = corners(p);
            if (mask == 1 << p[0])
                out.mPatches.push_back({out.Id(a, b), out.Id(a, c), out.Id(a, d), -1});
            else if (mask == (15 ^ (1 << p[0])))
                out.mPatches.push_back({out.Id(b, a), out.Id(d, a), out.Id(c, a), -1});
        }
        for (const auto& p : kImsTwo) {
            if (mask != ((1 << p[0]) | (1 << p[1])))
                continue;
            const auto [a, b, c, d] = corners(p);
            out.mPatches.push_back({out.Id(a, c), out.Id(a, d), out.Id(b, d), out.Id(b, c)});
        }
    }
    return out;
}

// The triangles of the patches. Any diagonal conforms: it lies inside the tetrahedron.
std::vector<ImsTri> ims_triangles(const ImsContour& rContour) {
    std::vector<ImsTri> out;
    out.reserve(2 * rContour.mPatches.size());
    for (const auto& r_p : rContour.mPatches) {
        out.push_back({r_p[0], r_p[1], r_p[2]});
        if (r_p[3] >= 0)
            out.push_back({r_p[0], r_p[2], r_p[3]});
    }
    return out;
}

// Per crossed edge, how far along it from the inside the surface lies.
std::vector<double> ims_crossings(const ImsContour& rContour, const std::vector<Vec3>& rNodes,
                                  const ImsInside& rInside,
                                  const std::vector<std::uint8_t>* pGaps) {
    std::vector<double> least(rContour.mEdges.size(), 0.0), most(rContour.mEdges.size(), 1.0);
    std::vector<Vec3> points(rContour.mEdges.size());
    for (int step = 0; step < kImsBisections; ++step) {
        for (std::size_t e = 0; e < points.size(); ++e)
            points[e] =
                ims_along(rNodes[ims_at(rContour.mEdges[e][0])],
                          rNodes[ims_at(rContour.mEdges[e][1])], 0.5 * (least[e] + most[e]));
        const std::vector<std::uint8_t> in = rInside(points, pGaps);
        for (std::size_t e = 0; e < points.size(); ++e)
            (in[e] ? least : most)[e] = 0.5 * (least[e] + most[e]);
    }
    for (std::size_t e = 0; e < points.size(); ++e)
        least[e] = 0.5 * (least[e] + most[e]);
    return least;
}

// Which places on the input have the inside on both sides, as the parts of overlapping
// bodies that lie in each other: they are not on the surface.
std::vector<std::uint8_t> ims_buried(const std::vector<SurfaceProjection>& rHits, double Cell,
                                     const ImsInside& rInside,
                                     const std::vector<std::uint8_t>* pGaps) {
    std::vector<Vec3> sides;
    std::vector<std::uint8_t> gaps;
    sides.reserve(2 * rHits.size());
    for (std::size_t i = 0; i < rHits.size(); ++i) {
        const SurfaceProjection& r_hit = rHits[i];
        gaps.insert(gaps.end(), 2, pGaps != nullptr ? (*pGaps)[i] : std::uint8_t{1});
        const Vec3 step = vec3_scale(vec3_normalize(r_hit.mNormal), kImsBeside * Cell);
        sides.push_back(vec3_add(r_hit.mPoint, step));
        sides.push_back(vec3_sub(r_hit.mPoint, step));
    }
    const std::vector<std::uint8_t> in = rInside(sides, &gaps);
    std::vector<std::uint8_t> out(rHits.size());
    for (std::size_t i = 0; i < out.size(); ++i)
        out[i] = in[2 * i] && in[2 * i + 1] ? 1 : 0;
    return out;
}

// Where the points should move: onto the input, or, given @p pInside, back to their
// crossing where the input nearest to them is buried.
struct ImsTarget {
    Vec3 mPoint{0.0, 0.0, 0.0};
    double mDistance = 0.0;
    bool mFound = false;
};

std::vector<ImsTarget> ims_targets(const DistanceQuery& rQuery, const std::vector<Vec3>& rPoints,
                                   double Cell, const ImsInside* pInside,
                                   const std::vector<std::uint8_t>* pGaps,
                                   const std::vector<Vec3>& rCrossings) {
    std::vector<ImsTarget> out(rPoints.size());
    if (pInside == nullptr) {
        const auto near = query_closest_points(rQuery, rPoints);
        for (std::size_t p = 0; p < out.size(); ++p)
            out[p] = {near[p].mPoint, near[p].mDistance, near[p].mFound};
        return out;
    }
    const auto near = query_surface_projections(rQuery, rPoints);
    const std::vector<std::uint8_t> buried = ims_buried(near, Cell, *pInside, pGaps);
    for (std::size_t p = 0; p < out.size(); ++p) {
        out[p] = {near[p].mPoint, near[p].mDistance, near[p].mFound};
        if (buried[p]) {
            out[p].mPoint = rCrossings[p];
            out[p].mDistance = vec3_norm(vec3_sub(rCrossings[p], rPoints[p]));
        }
    }
    return out;
}

// Move the points onto the input as far as no face round them turns or shrinks away.
void ims_project(const DistanceQuery& rQuery, const std::vector<ImsTri>& rTris, double Cell,
                 const ImsInside* pInside, const std::vector<std::uint8_t>* pGaps,
                 const std::vector<Vec3>& rCrossings, std::vector<Vec3>& rPoints,
                 ImplicitSurface& rResult) {
    const double reach = kImsReach * Cell;
    std::vector<std::int64_t> start(rPoints.size() + 1, 0);
    for (const ImsTri& t : rTris)
        for (const std::int64_t p : t)
            ++start[ims_at(p) + 1];
    for (std::size_t i = 0; i < rPoints.size(); ++i)
        start[i + 1] += start[i];
    std::vector<std::int64_t> around(3 * rTris.size()), at(start.begin(), start.end() - 1);
    std::vector<Vec3> normal(rTris.size());
    for (std::size_t t = 0; t < rTris.size(); ++t) {
        for (const std::int64_t p : rTris[t])
            around[ims_at(at[ims_at(p)]++)] = static_cast<std::int64_t>(t);
        const auto c = [&](std::size_t K) { return rPoints[ims_at(rTris[t][K])]; };
        normal[t] = GeometryUtils::TriangleNormal(c(0), c(1), c(2));
    }
    const auto fits = [&](std::size_t P, const Vec3& rTo) {
        for (std::int64_t i = start[P]; i < start[P + 1]; ++i) {
            const std::size_t t = ims_at(around[ims_at(i)]);
            std::array<Vec3, 3> c{};
            for (std::size_t k = 0; k < 3; ++k) {
                const std::size_t q = ims_at(rTris[t][k]);
                c[k] = q == P ? rTo : rPoints[q];
            }
            const Vec3 n = GeometryUtils::TriangleNormal(c[0], c[1], c[2]);
            const double was = vec3_norm(normal[t]), now = vec3_norm(n);
            if (!(now >= 0.1 * was) || vec3_dot(n, normal[t]) < 0.3 * was * now)
                return false;
        }
        return true;
    };
    std::vector<std::uint8_t> state(rPoints.size(), 0);  // 1 has some way to go, 2 is there
    for (int pass = 0; pass < kImsPasses; ++pass) {
        const std::vector<ImsTarget> near =
            ims_targets(rQuery, rPoints, Cell, pInside, pGaps, rCrossings);
        for (std::size_t p = 0; p < rPoints.size(); ++p) {
            if (state[p] == 2 || !near[p].mFound || (state[p] == 0 && near[p].mDistance > reach))
                continue;
            state[p] = 1;
            const Vec3 way = vec3_sub(near[p].mPoint, rPoints[p]);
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
    rResult.mNumProjected = std::count(state.begin(), state.end(), 2);
    rResult.mNumProjectionRefused = std::count(state.begin(), state.end(), 1);
}

// A tangent plane of the surface.
struct ImsPlane {
    Vec3 mAt{0.0, 0.0, 0.0};
    Vec3 mNormal{0.0, 0.0, 0.0};  // unit, outward
};

// Per point the planes of the faces it lies on: several on an edge or a corner of the
// input, none where the surface is not near it.
struct ImsPlanes {
    std::vector<std::size_t> mStart{0};
    std::vector<ImsPlane> mAll;

    std::span<const ImsPlane> Of(std::int64_t P) const {
        const std::size_t p = ims_at(P);
        return {mAll.data() + mStart[p], mStart[p + 1] - mStart[p]};
    }
};

// The faces of the input round each of its welded points.
struct ImsFans {
    std::vector<std::size_t> mStart;
    std::vector<std::int64_t> mTris;

    explicit ImsFans(const OctreeSkin& rSkin) : mStart(rSkin.mPoints.size() + 1, 0) {
        for (const ImsTri& r_t : rSkin.mTris)
            for (const std::int64_t v : r_t)
                ++mStart[ims_at(v) + 1];
        std::partial_sum(mStart.begin(), mStart.end(), mStart.begin());
        mTris.resize(mStart.back());
        std::vector<std::size_t> at(mStart.begin(), mStart.end() - 1);
        for (std::size_t t = 0; t < rSkin.mTris.size(); ++t)
            for (const std::int64_t v : rSkin.mTris[t])
                mTris[at[ims_at(v)]++] = static_cast<std::int64_t>(t);
    }
};

// Whether a triangle of the soup has an area. A flat one has no distance that is a
// number everywhere, so a surface of them only is nothing to wrap.
bool ims_has_area(const TriangleSoup& rSoup, double Diagonal) {
    const double least = 1e-12 * Diagonal * Diagonal;
    for (std::size_t t = 0; t < rSoup.NumTriangles(); ++t)
        if (vec3_norm(GeometryUtils::TriangleNormal(
                rSoup.mCorners[3 * t], rSoup.mCorners[3 * t + 1], rSoup.mCorners[3 * t + 2])) >
            least)
            return true;
    return false;
}

// The triangles that meet where rHit is: one, those on an edge, or those at a corner.
std::vector<std::int64_t> ims_faces_at(const OctreeSkin& rSkin, const ImsFans& rFans,
                                       const SurfaceProjection& rHit) {
    const ImsTri& r_tri = rSkin.mTris[ims_at(rHit.mTriangle)];
    if (rHit.mFeature == TriangleFeature::Face)
        return {rHit.mTriangle};
    const bool corner = rHit.mFeature < TriangleFeature::EdgeAB;
    const std::size_t k = static_cast<std::size_t>(rHit.mFeature) - (corner ? 0 : 3);
    const std::int64_t a = r_tri[k], b = r_tri[(k + 1) % 3];
    std::vector<std::int64_t> out;
    for (std::size_t i = rFans.mStart[ims_at(a)]; i < rFans.mStart[ims_at(a) + 1]; ++i) {
        const ImsTri& r_t = rSkin.mTris[ims_at(rFans.mTris[i])];
        if (corner || std::find(r_t.begin(), r_t.end(), b) != r_t.end())
            out.push_back(rFans.mTris[i]);
    }
    return out;
}

ImsPlanes ims_planes(const ImplicitInput& rInput, const ImplicitOptions& rOptions,
                     const ImsInside& rInside, const std::vector<std::uint8_t>* pGaps,
                     const ImsGrown* pGrown, const ImsContour& rContour,
                     const std::vector<Vec3>& rNodes, const std::vector<Vec3>& rPoints) {
    const double near = kImsNear * rOptions.mCellSize;
    const auto hits = query_surface_projections(rInput.Query(), rPoints);
    std::vector<std::uint8_t> buried(rPoints.size(), 0);
    if (rOptions.mOffset == 0.0)
        buried = ims_buried(hits, rOptions.mCellSize, rInside, pGaps);
    std::vector<ClosestPointHit> up;
    if (pGrown != nullptr)
        up = query_closest_points(pGrown->mQuery, rPoints);
    const ImsFans fans(rInput.Skin());
    ImsPlanes out;
    out.mStart.reserve(rPoints.size() + 1);
    for (std::size_t e = 0; e < rPoints.size(); ++e) {
        const SurfaceProjection& r_hit = hits[e];
        const std::size_t first = out.mAll.size();
        const double far = std::abs(r_hit.mDistance - rOptions.mOffset);
        if (rOptions.mOffset > 0.0 && far <= near && r_hit.mDistance > 0.0) {
            // The level set of the distance: its gradient points away from the input.
            const Vec3 away = vec3_scale(vec3_sub(rPoints[e], r_hit.mPoint), 1.0 / r_hit.mDistance);
            out.mAll.push_back({vec3_add(r_hit.mPoint, vec3_scale(away, rOptions.mOffset)), away});
        } else if (rOptions.mOffset == 0.0 && r_hit.mDistance <= near && !buried[e]) {
            // Outward: from the inside end of the lattice edge to the outside one.
            const Vec3 way = vec3_sub(rNodes[ims_at(rContour.mEdges[e][1])],
                                      rNodes[ims_at(rContour.mEdges[e][0])]);
            const double side = vec3_dot(r_hit.mNormal, way);
            for (const std::int64_t t : ims_faces_at(rInput.Skin(), fans, r_hit)) {
                Vec3 n = vec3_normalize(rInput.Query().mFaceNormal[ims_at(t)]);
                if (!(vec3_norm_sq(n) > 0.0))
                    continue;
                if ((side == 0.0 ? vec3_dot(n, way) : side) < 0.0)
                    n = vec3_scale(n, -1.0);
                const bool seen = std::any_of(
                    out.mAll.begin() + static_cast<std::ptrdiff_t>(first), out.mAll.end(),
                    [&](const ImsPlane& rP) { return vec3_dot(rP.mNormal, n) > kImsSameNormal; });
                if (!seen)
                    out.mAll.push_back({r_hit.mPoint, n});
            }
        } else if (pGrown != nullptr && up[e].mFound && up[e].mDistance > 0.0) {
            out.mAll.push_back({rPoints[e], vec3_scale(vec3_sub(up[e].mPoint, rPoints[e]),
                                                       1.0 / up[e].mDistance)});
        }
        out.mStart.push_back(out.mAll.size());
    }
    return out;
}

// The point nearest to rFrom that minimises the squared distances to the planes.
struct ImsMinimiser {
    Vec3 mPoint{0.0, 0.0, 0.0};
    int mRank = 0;
    double mResidual = 0.0;     // the largest distance to a plane
    Vec3 mFree{0.0, 0.0, 0.0};  // with rank 2: the direction of the crease
};

ImsMinimiser ims_minimise(const std::vector<ImsPlane>& rPlanes, const Vec3& rFrom) {
    std::array<double, 9> a{}, v{};
    std::array<double, 3> w{};
    Vec3 b{0.0, 0.0, 0.0};
    for (const ImsPlane& r_p : rPlanes) {
        const double d = vec3_dot(r_p.mNormal, vec3_sub(r_p.mAt, rFrom));
        for (std::size_t i = 0; i < 3; ++i) {
            b[i] += d * r_p.mNormal[i];
            for (std::size_t j = 0; j < 3; ++j)
                a[3 * i + j] += r_p.mNormal[i] * r_p.mNormal[j];
        }
    }
    jacobi_eigen_sym(a.data(), 3, w.data(), v.data(), 1e-30);
    const double most = std::max({w[0], w[1], w[2]});
    ImsMinimiser out;
    out.mPoint = rFrom;
    for (std::size_t k = 0; k < 3; ++k) {
        const Vec3 axis{v[k], v[3 + k], v[6 + k]};
        if (!(w[k] > kImsRank * most)) {
            out.mFree = axis;
            continue;
        }
        out.mPoint = vec3_add(out.mPoint, vec3_scale(axis, vec3_dot(axis, b) / w[k]));
        ++out.mRank;
    }
    for (const ImsPlane& r_p : rPlanes)
        out.mResidual =
            std::max(out.mResidual, std::abs(vec3_dot(r_p.mNormal, vec3_sub(out.mPoint, r_p.mAt))));
    return out;
}

// Adds the feature points and flips the edges across the creases.
class ImsSharpener {
public:
    ImsSharpener(const ImsContour& rContour, const ImsPlanes& rPlanes, double Cell,
                 double FeatureAngle, std::vector<Vec3>& rPoints, std::vector<ImsTri>& rTris)
        : mrContour(rContour),
          mrPlanes(rPlanes),
          mrPoints(rPoints),
          mrTris(rTris),
          mCell(Cell),
          mCos(std::cos(FeatureAngle * std::numbers::pi / 180.0)),
          mFirst(static_cast<std::int64_t>(rPoints.size())) {}

    std::int64_t Run(const DistanceQuery* pQuery) {
        FindMixed();
        if (mMixed.empty())
            return 0;
        FindCandidates();
        TakeCorners();
        if (pQuery != nullptr)
            CheckAgainst(*pQuery);
        for (int round = 0; round <= kUncrossRounds; ++round) {
            MakeFans();
            Flip();
            for (int pass = 0; pass < kMergePasses && MergeCaps(); ++pass) {
            }
            // The grown body is measured only, so crossings do not matter there.
            if (pQuery == nullptr || !DropCrossing())
                break;
        }
        Compact();
        return mNumFeatures;
    }

private:
    struct Candidate {
        Vec3 mPoint{0.0, 0.0, 0.0};
        double mFar = 0.0;  // from the middle of the patch
        bool mValid = false;
    };

    // Whether two unit normals belong to different faces.
    bool Differ(const Vec3& rA, const Vec3& rB) const { return vec3_dot(rA, rB) < mCos; }

    // Whether two points lie on faces that differ, with none in common.
    bool Across(std::int64_t A, std::int64_t B) const {
        const auto a = mrPlanes.Of(A), b = mrPlanes.Of(B);
        for (const ImsPlane& r_a : a)
            for (const ImsPlane& r_b : b)
                if (!Differ(r_a.mNormal, r_b.mNormal))
                    return false;
        return !a.empty() && !b.empty();
    }

    // The planes of the points of patch P that a crease separates.
    std::vector<ImsPlane> PlanesAcross(std::size_t P) const {
        std::vector<ImsPlane> out;
        const std::size_t n = mrContour.PatchSize(P);
        for (std::size_t i = 0; i < n; ++i) {
            bool across = false;
            for (std::size_t j = 0; j < n; ++j)
                across = across || Across(mrContour.mPatches[P][i], mrContour.mPatches[P][j]);
            const auto own = mrPlanes.Of(mrContour.mPatches[P][i]);
            if (across)
                out.insert(out.end(), own.begin(), own.end());
        }
        if (!out.empty() || InOneFace(P))
            return out;
        // Points on different creases of one corner.
        for (std::size_t i = 0; i < n; ++i) {
            const auto own = mrPlanes.Of(mrContour.mPatches[P][i]);
            out.insert(out.end(), own.begin(), own.end());
        }
        return out;
    }

    // Whether one face passes through every point of patch P.
    bool InOneFace(std::size_t P) const {
        const auto on = [&](std::int64_t V, const Vec3& rN) {
            const auto own = mrPlanes.Of(V);
            return own.empty() || std::any_of(own.begin(), own.end(), [&](const ImsPlane& rP) {
                       return !Differ(rP.mNormal, rN);
                   });
        };
        bool known = false;
        for (std::size_t i = 0; i < mrContour.PatchSize(P); ++i)
            for (const ImsPlane& r_plane : mrPlanes.Of(mrContour.mPatches[P][i])) {
                known = true;
                bool all = true;
                for (std::size_t j = 0; j < mrContour.PatchSize(P); ++j)
                    all = all && on(mrContour.mPatches[P][j], r_plane.mNormal);
                if (all)
                    return true;
            }
        return !known;
    }

    Vec3 Middle(std::size_t P) const {
        Vec3 out{0.0, 0.0, 0.0};
        const std::size_t n = mrContour.PatchSize(P);
        for (std::size_t k = 0; k < n; ++k)
            out = vec3_add(out, mrPoints[ims_at(mrContour.mPatches[P][k])]);
        return vec3_scale(out, 1.0 / static_cast<double>(n));
    }

    // The patches that a crease passes through.
    void FindMixed() {
        for (std::size_t p = 0; p < mrContour.mPatches.size(); ++p)
            if (!PlanesAcross(p).empty())
                mMixed.push_back(p);
    }

    // The planes at the points of the patches that share a point with patch P, itself
    // included.
    std::vector<ImsPlane> PlanesRound(std::size_t P) const {
        std::vector<std::int64_t> points;
        for (std::size_t k = 0; k < mrContour.PatchSize(P); ++k) {
            const auto v = ims_at(mrContour.mPatches[P][k]);
            for (std::size_t i = mStart[v]; i < mStart[v + 1]; ++i)
                for (const std::int64_t q : mrContour.mPatches[mAround[i]])
                    if (q >= 0)
                        points.push_back(q);
        }
        std::sort(points.begin(), points.end());
        points.erase(std::unique(points.begin(), points.end()), points.end());
        std::vector<ImsPlane> out;
        for (const std::int64_t q : points) {
            const auto own = mrPlanes.Of(q);
            out.insert(out.end(), own.begin(), own.end());
        }
        return out;
    }

    // The middle of the stretch of a crease that runs through patch P. An edge of the
    // patch from one face to the other crosses the crease where the straight line
    // between its ends does with the faces unfolded into a plane, so the stretches of
    // neighbouring patches meet and do not overlap.
    Vec3 OnCrease(std::size_t P, const Vec3& rAt, const Vec3& rAlong) const {
        const std::size_t n = mrContour.PatchSize(P);
        std::array<double, 4> along{}, off{};
        for (std::size_t k = 0; k < n; ++k) {
            const Vec3 way = vec3_sub(mrPoints[ims_at(mrContour.mPatches[P][k])], rAt);
            along[k] = vec3_dot(way, rAlong);
            off[k] = vec3_norm(vec3_sub(way, vec3_scale(rAlong, along[k])));
        }
        double sum = 0.0;
        int count = 0;
        for (std::size_t k = 0; k < n; ++k) {
            const std::size_t l = (k + 1) % n;
            const double width = off[k] + off[l];
            if (Across(mrContour.mPatches[P][k], mrContour.mPatches[P][l]) && width > 0.0) {
                sum += (along[k] * off[l] + along[l] * off[k]) / width;
                ++count;
            } else if (off[k] <= 1e-6 * mCell) {
                sum += along[k];
                ++count;
            }
        }
        return count == 0 ? rAt
                          : vec3_add(rAt, vec3_scale(rAlong, sum / static_cast<double>(count)));
    }

    void FindCandidates() {
        mStart.assign(static_cast<std::size_t>(mFirst) + 1, 0);
        for (const auto& r_patch : mrContour.mPatches)
            for (const std::int64_t v : r_patch)
                if (v >= 0)
                    ++mStart[ims_at(v) + 1];
        std::partial_sum(mStart.begin(), mStart.end(), mStart.begin());
        mAround.resize(mStart.back());
        std::vector<std::size_t> at(mStart.begin(), mStart.end() - 1);
        for (std::size_t p = 0; p < mrContour.mPatches.size(); ++p)
            for (const std::int64_t v : mrContour.mPatches[p])
                if (v >= 0)
                    mAround[at[ims_at(v)]++] = p;
        mOwn.resize(mMixed.size());
        mCorner.resize(mMixed.size());
        for (std::size_t m = 0; m < mMixed.size(); ++m) {
            const Vec3 middle = Middle(mMixed[m]);
            const auto candidate = [&](const std::vector<ImsPlane>& rPlanes, int Rank) {
                Candidate out;
                ImsMinimiser best = ims_minimise(rPlanes, middle);
                if (best.mRank == 2)
                    best.mPoint = OnCrease(mMixed[m], best.mPoint, best.mFree);
                out.mPoint = best.mPoint;
                out.mFar = vec3_norm(vec3_sub(best.mPoint, middle));
                out.mValid = best.mRank == Rank && best.mResidual <= kImsResidual * mCell &&
                             out.mFar <= mCell;
                for (std::size_t k = 0; k < mrContour.PatchSize(mMixed[m]); ++k) {
                    const Vec3& r_p = mrPoints[ims_at(mrContour.mPatches[mMixed[m]][k])];
                    out.mValid =
                        out.mValid && vec3_norm(vec3_sub(r_p, best.mPoint)) > kImsTooNear * mCell;
                }
                return out;
            };
            const std::vector<ImsPlane> own = PlanesAcross(mMixed[m]);
            mOwn[m] = candidate(own, 2);
            mCorner[m] = candidate(PlanesRound(mMixed[m]), 3);
            if (!mCorner[m].mValid)
                mCorner[m] = candidate(own, 3);
        }
    }

    // Every corner goes to the patch nearest to it.
    void TakeCorners() {
        std::vector<std::size_t> order;
        for (std::size_t m = 0; m < mCorner.size(); ++m)
            if (mCorner[m].mValid)
                order.push_back(m);
        std::sort(order.begin(), order.end(), [&](std::size_t A, std::size_t B) {
            return std::pair{mCorner[A].mFar, A} < std::pair{mCorner[B].mFar, B};
        });
        // Buckets of a quarter cell: two corners this close are one.
        const double same = 0.25 * mCell;
        std::unordered_map<std::uint64_t, std::vector<Vec3>> taken;
        const auto key = [&](const Vec3& rP, int I, int J, int K) {
            const auto part = [&](std::size_t A, int Step) {
                return static_cast<std::uint64_t>(
                           static_cast<std::int64_t>(std::floor((rP[A] - mrPoints[0][A]) / same)) +
                           Step) &
                       0x1fffffU;
            };
            return part(0, I) << 42U | part(1, J) << 21U | part(2, K);
        };
        const auto is_taken = [&](const Vec3& rAt) {
            for (int i = -1; i <= 1; ++i)
                for (int j = -1; j <= 1; ++j)
                    for (int k = -1; k <= 1; ++k)
                        if (const auto it = taken.find(key(rAt, i, j, k)); it != taken.end())
                            for (const Vec3& r_other : it->second)
                                if (vec3_norm(vec3_sub(r_other, rAt)) < same)
                                    return true;
            return false;
        };
        std::vector<std::uint8_t> is_corner(mOwn.size(), 0);
        // Points that lie on a corner already.
        for (std::size_t p = 0; p < static_cast<std::size_t>(mFirst); ++p)
            if (const auto own = mrPlanes.Of(static_cast<std::int64_t>(p)); own.size() > 2)
                if (ims_minimise({own.begin(), own.end()}, mrPoints[p]).mRank == 3)
                    taken[key(mrPoints[p], 0, 0, 0)].push_back(mrPoints[p]);
        for (const std::size_t m : order) {
            const Vec3& r_at = mCorner[m].mPoint;
            if (is_taken(r_at) || !Fits(m, r_at))
                continue;
            taken[key(r_at, 0, 0, 0)].push_back(r_at);
            mOwn[m] = mCorner[m];
            is_corner[m] = 1;
        }
        // The crease of a patch beside a corner can end there: two points in one place
        // would fold the fans round them, and the edge flips lead to the corner anyway.
        for (std::size_t m = 0; m < mOwn.size(); ++m)
            if (mOwn[m].mValid && is_corner[m] == 0 && is_taken(mOwn[m].mPoint))
                mOwn[m].mValid = false;
    }

    // A point where the planes meet but the input is not is no feature of it.
    void CheckAgainst(const DistanceQuery& rQuery) {
        std::vector<Vec3> at;
        at.reserve(mOwn.size());
        for (const Candidate& r_c : mOwn)
            at.push_back(r_c.mPoint);
        const auto near = query_closest_points(rQuery, at);
        for (std::size_t m = 0; m < mOwn.size(); ++m)
            mOwn[m].mValid = mOwn[m].mValid && near[m].mDistance <= kImsResidual * mCell;
    }

    // The normals a point stands for: the faces that meet there.
    template <class F>
    void OverNormals(std::int64_t P, F&& rVisit) const {
        if (P < mFirst) {
            for (const ImsPlane& r_plane : mrPlanes.Of(P))
                rVisit(r_plane.mNormal);
            return;
        }
        for (const Vec3& r_n : mNormals[ims_at(P - mFirst)])
            rVisit(r_n);
    }

    // How well a triangle agrees with the faces its corners lie on: 1 lies in them, -1
    // is turned over. One across a crease is compared with their mean.
    double Agreement(const ImsTri& rTri) const {
        const Vec3 n = vec3_normalize(GeometryUtils::TriangleNormal(
            mrPoints[ims_at(rTri[0])], mrPoints[ims_at(rTri[1])], mrPoints[ims_at(rTri[2])]));
        if (!(vec3_norm_sq(n) > 0.0))
            return -1.0;
        Vec3 sum{0.0, 0.0, 0.0};
        bool known = false;
        for (const std::int64_t p : rTri) {
            double best = -2.0;
            Vec3 nearest{0.0, 0.0, 0.0};
            OverNormals(p, [&](const Vec3& rN) {
                if (const double d = vec3_dot(n, rN); d > best) {
                    best = d;
                    nearest = rN;
                    known = true;
                }
            });
            sum = vec3_add(sum, nearest);
        }
        return known ? vec3_dot(n, vec3_normalize(sum)) : 1.0;
    }

    // Make a feature point for mixed patch M at @p rAt; -1, and nothing is made, when
    // the fan round it would fold.
    std::int64_t Make(std::size_t M, const Vec3& rAt) {
        const std::size_t p = mMixed[M], n = mrContour.PatchSize(p);
        const auto id = static_cast<std::int64_t>(mrPoints.size());
        mrPoints.push_back(rAt);
        std::vector<Vec3>& r_normals = mNormals.emplace_back();
        for (const ImsPlane& r_plane : PlanesRound(p))
            if (std::abs(vec3_dot(r_plane.mNormal, vec3_sub(rAt, r_plane.mAt))) <=
                    kImsResidual * mCell &&
                std::none_of(r_normals.begin(), r_normals.end(), [&](const Vec3& rN) {
                    return vec3_dot(rN, r_plane.mNormal) > kImsSameNormal;
                }))
                r_normals.push_back(r_plane.mNormal);
        for (std::size_t k = 0; k < n; ++k)
            if (Agreement({id, mrContour.mPatches[p][k], mrContour.mPatches[p][(k + 1) % n]}) <=
                kLeast) {
                mrPoints.pop_back();
                mNormals.pop_back();
                return -1;
            }
        return id;
    }

    bool Fits(std::size_t M, const Vec3& rAt) {
        if (Make(M, rAt) < 0)
            return false;
        mrPoints.pop_back();
        mNormals.pop_back();
        return true;
    }

    void MakeFans() {
        mrPoints.resize(ims_at(mFirst));
        mNormals.clear();
        mMaker.clear();
        std::vector<std::int64_t> feature(mrContour.mPatches.size(), -1);
        for (std::size_t m = 0; m < mMixed.size(); ++m)
            if (mOwn[m].mValid) {
                feature[mMixed[m]] = Make(m, mOwn[m].mPoint);
                if (feature[mMixed[m]] >= 0)
                    mMaker.push_back(m);
            }
        mrTris.clear();
        for (std::size_t p = 0; p < mrContour.mPatches.size(); ++p) {
            const auto& r_patch = mrContour.mPatches[p];
            if (feature[p] >= 0) {
                const std::size_t n = mrContour.PatchSize(p);
                for (std::size_t k = 0; k < n; ++k)
                    mrTris.push_back({feature[p], r_patch[k], r_patch[(k + 1) % n]});
                continue;
            }
            mrTris.push_back({r_patch[0], r_patch[1], r_patch[2]});
            if (r_patch[3] >= 0)
                mrTris.push_back({r_patch[0], r_patch[2], r_patch[3]});
        }
    }

    // Whether an edge lies in one face, or along a crease.
    bool Shares(std::int64_t A, std::int64_t B) const {
        double best = -2.0;
        OverNormals(A, [&](const Vec3& rA) {
            OverNormals(B, [&](const Vec3& rB) { best = std::max(best, vec3_dot(rA, rB)); });
        });
        return best == -2.0 || best >= mCos;
    }

    static std::uint64_t EdgeKey(std::int64_t A, std::int64_t B) {
        const auto [lo, hi] = std::minmax(A, B);
        return static_cast<std::uint64_t>(lo) << 32U | static_cast<std::uint64_t>(hi);
    }

    // Flip the edges that cut a crease off, as long as there are fewer afterwards.
    void Flip() {
        const std::vector<std::uint8_t> near = NearCreases();
        std::unordered_map<std::uint64_t, std::array<std::int64_t, 2>> faces;
        std::vector<std::int64_t> degree(mrPoints.size(), 0);
        std::vector<std::array<std::int64_t, 2>> edges;
        for (std::size_t t = 0; t < mrTris.size(); ++t) {
            const ImsTri& r_t = mrTris[t];
            for (std::size_t k = 0; k < 3; ++k) {
                const std::int64_t a = r_t[k], b = r_t[(k + 1) % 3];
                ++degree[ims_at(a)];
                if (!near[ims_at(a)] && !near[ims_at(b)])
                    continue;
                const auto [it, fresh] = faces.try_emplace(
                    EdgeKey(a, b), std::array<std::int64_t, 2>{static_cast<std::int64_t>(t), -1});
                if (!fresh)
                    it->second[1] = static_cast<std::int64_t>(t);
                else if (near[ims_at(a)] && near[ims_at(b)] && !Shares(a, b))
                    edges.push_back({std::min(a, b), std::max(a, b)});
            }
        }
        const auto replace = [&](std::int64_t A, std::int64_t B, std::int64_t From,
                                 std::int64_t To) {
            const auto it = faces.find(EdgeKey(A, B));
            if (it != faces.end())
                for (std::int64_t& r_f : it->second)
                    r_f = r_f == From ? To : r_f;
        };
        for (bool any = true; any && !edges.empty();) {
            any = false;
            std::vector<std::array<std::int64_t, 2>> left;
            for (const auto& r_edge : edges) {
                const auto found = faces.find(EdgeKey(r_edge[0], r_edge[1]));
                if (found == faces.end())
                    continue;  // gone with one of its ends
                left.push_back(r_edge);
                const std::array<std::int64_t, 2> pair = found->second;
                if (pair[1] < 0)
                    continue;
                // a -> b as the first triangle walks it; c and d across.
                const ImsTri one = mrTris[ims_at(pair[0])], two = mrTris[ims_at(pair[1])];
                std::size_t k = 0;
                while (EdgeKey(one[k], one[(k + 1) % 3]) != EdgeKey(r_edge[0], r_edge[1]))
                    ++k;
                const std::int64_t a = one[k], b = one[(k + 1) % 3], c = one[(k + 2) % 3];
                std::int64_t d = -1;
                for (const std::int64_t v : two)
                    d = v != a && v != b ? v : d;
                if (d < 0 || c == d)
                    continue;
                if (degree[ims_at(a)] < 4 || degree[ims_at(b)] < 4) {
                    // No edge of such a point can be flipped: take the point out.
                    const bool first_end = degree[ims_at(a)] < 4;
                    const ImsTri cap = first_end ? ImsTri{c, d, b} : ImsTri{d, c, a};
                    const std::int64_t gone = first_end ? a : b;
                    const auto third = faces.find(EdgeKey(gone, c));
                    if (third == faces.end() || degree[ims_at(gone)] != 3 ||
                        degree[ims_at(c)] < 4 || degree[ims_at(d)] < 4 ||
                        degree[ims_at(cap[2])] < 4 || Agreement(cap) <= kLeast)
                        continue;
                    const std::int64_t last =
                        third->second[0] == pair[0] ? third->second[1] : third->second[0];
                    mrTris[ims_at(pair[0])] = cap;
                    mrTris[ims_at(pair[1])][0] = mrTris[ims_at(last)][0] = -1;
                    replace(d, cap[2], pair[1], pair[0]);
                    replace(c, d, last, pair[0]);
                    for (const std::int64_t v : cap) {
                        faces.erase(EdgeKey(gone, v));
                        --degree[ims_at(v)];
                    }
                    degree[ims_at(gone)] = 0;
                    left.pop_back();
                    any = true;
                    continue;
                }
                if (faces.count(EdgeKey(c, d)) != 0 || !Shares(c, d))
                    continue;
                const ImsTri first{c, d, b}, second{d, c, a};
                if (std::min(Agreement(first), Agreement(second)) <= kLeast)
                    continue;
                mrTris[ims_at(pair[0])] = first;
                mrTris[ims_at(pair[1])] = second;
                faces.erase(EdgeKey(a, b));
                faces[EdgeKey(c, d)] = pair;
                replace(d, b, pair[1], pair[0]);
                replace(c, a, pair[0], pair[1]);
                --degree[ims_at(a)];
                --degree[ims_at(b)];
                ++degree[ims_at(c)];
                ++degree[ims_at(d)];
                left.pop_back();
                any = true;
            }
            edges = std::move(left);
        }
    }

    const Vec3& At(std::int64_t P) const { return mrPoints[ims_at(P)]; }

    // The corner of a triangle whose angle is next to 180 degrees, or 3.
    std::size_t CapCorner(const ImsTri& rTri) const {
        for (std::size_t k = 0; k < 3; ++k) {
            const Vec3 one = vec3_sub(At(rTri[(k + 1) % 3]), At(rTri[k]));
            const Vec3 two = vec3_sub(At(rTri[(k + 2) % 3]), At(rTri[k]));
            if (vec3_dot(one, two) < kFlat * vec3_norm(one) * vec3_norm(two))
                return k;
        }
        return 3;
    }

    // Whether the faces that point From stands for pass through point To.
    bool FacesReach(std::int64_t From, std::int64_t To) const {
        const auto reaches = [&](const Vec3& rNormal, const Vec3& rAt) {
            return std::abs(vec3_dot(rNormal, vec3_sub(At(To), rAt))) <= kImsResidual * mCell;
        };
        if (From >= mFirst) {
            const auto& r_normals = mNormals[ims_at(From - mFirst)];
            return std::all_of(r_normals.begin(), r_normals.end(),
                               [&](const Vec3& rN) { return reaches(rN, At(From)); });
        }
        const auto own = mrPlanes.Of(From);
        return !own.empty() && std::all_of(own.begin(), own.end(), [&](const ImsPlane& rP) {
            return reaches(rP.mNormal, rP.mAt);
        });
    }

    // A point of the contour a hair off a crease leaves triangles without height between
    // it and the feature points. Move such a point into one of them, where the faces it
    // lies on go through that one and no triangle turns over. Returns whether any moved.
    bool MergeCaps() {
        std::vector<std::size_t> caps;
        std::unordered_map<std::int64_t, std::vector<std::size_t>> star;
        for (std::size_t t = 0; t < mrTris.size(); ++t)
            if (mrTris[t][0] >= 0 && CapCorner(mrTris[t]) < 3) {
                caps.push_back(t);
                for (const std::int64_t v : mrTris[t])
                    star.try_emplace(v);
            }
        if (caps.empty())
            return false;
        for (std::size_t t = 0; t < mrTris.size(); ++t)
            if (mrTris[t][0] >= 0)
                for (const std::int64_t v : mrTris[t])
                    if (const auto it = star.find(v); it != star.end())
                        it->second.push_back(t);
        bool any = false;
        for (const std::size_t cap : caps) {
            if (mrTris[cap][0] < 0)
                continue;
            const std::size_t k = CapCorner(mrTris[cap]);
            if (k == 3)
                continue;
            const std::int64_t gone = mrTris[cap][k];
            std::int64_t near = mrTris[cap][(k + 1) % 3], far = mrTris[cap][(k + 2) % 3];
            if (vec3_norm_sq(vec3_sub(At(far), At(gone))) <
                vec3_norm_sq(vec3_sub(At(near), At(gone))))
                std::swap(near, far);
            any = MergeInto(gone, near, star) || MergeInto(gone, far, star) || any;
        }
        return any;
    }

    bool MergeInto(std::int64_t Gone, std::int64_t To,
                   std::unordered_map<std::int64_t, std::vector<std::size_t>>& rStar) {
        if (!FacesReach(Gone, To))
            return false;
        std::vector<std::size_t>& r_gone = rStar.at(Gone);
        std::vector<std::size_t>& r_to = rStar.at(To);
        const auto ring = [&](const std::vector<std::size_t>& rTris) {
            std::vector<std::int64_t> out;
            for (const std::size_t t : rTris)
                out.insert(out.end(), mrTris[t].begin(), mrTris[t].end());
            std::sort(out.begin(), out.end());
            out.erase(std::unique(out.begin(), out.end()), out.end());
            return out;
        };
        // The two points and the two across the edge between them, else it would pinch.
        std::vector<std::int64_t> both;
        const auto one = ring(r_gone), two = ring(r_to);
        std::set_intersection(one.begin(), one.end(), two.begin(), two.end(),
                              std::back_inserter(both));
        if (both.size() != 4)
            return false;
        const auto moved = [&](std::size_t T) {
            ImsTri tri = mrTris[T];
            std::replace(tri.begin(), tri.end(), Gone, To);
            return tri;
        };
        const auto has = [&](std::size_t T, std::int64_t V) {
            return std::find(mrTris[T].begin(), mrTris[T].end(), V) != mrTris[T].end();
        };
        for (const std::size_t t : r_gone)
            if (!has(t, To) && (Agreement(moved(t)) <= kLeast ||
                                (CapCorner(moved(t)) < 3 && CapCorner(mrTris[t]) == 3)))
                return false;
        for (const std::size_t t : r_gone) {
            if (!has(t, To)) {
                mrTris[t] = moved(t);
                r_to.push_back(t);
                continue;
            }
            for (const std::int64_t v : mrTris[t])
                if (const auto it = rStar.find(v); v != Gone && it != rStar.end())
                    std::erase(it->second, t);
            mrTris[t][0] = -1;
        }
        r_gone.clear();
        return true;
    }

    // The points of the patches a crease passes through, and the feature points.
    std::vector<std::uint8_t> NearCreases() const {
        std::vector<std::uint8_t> near(mrPoints.size(), 0);
        for (const std::size_t p : mMixed)
            for (const std::int64_t v : mrContour.mPatches[p])
                if (v >= 0)
                    near[ims_at(v)] = 1;
        std::fill(near.begin() + static_cast<std::ptrdiff_t>(mFirst), near.end(), 1);
        return near;
    }

    // Where three faces meet in a corner that no patch can hold, the fans on its creases
    // can cross. Give up the feature points of the triangles that do, or else those next
    // to them: the contour without them does not cross. Returns whether any were.
    bool DropCrossing() {
        const std::vector<std::uint8_t> near = NearCreases();
        std::vector<std::int64_t> corners;
        for (const ImsTri& r_t : mrTris)
            if (r_t[0] >= 0 && std::any_of(r_t.begin(), r_t.end(),
                                           [&](std::int64_t V) { return near[ims_at(V)] != 0; }))
                corners.insert(corners.end(), r_t.begin(), r_t.end());
        NDArray points = NDArray::Uninit(DType::Float64, {mrPoints.size(), 3});
        std::copy_n(mrPoints.data()->data(), 3 * mrPoints.size(), points.As<double>());
        NDArray cells = NDArray::Uninit(DType::Int64, {corners.size() / 3, 3});
        std::copy(corners.begin(), corners.end(), cells.As<std::int64_t>());
        Mesh mesh;
        mesh.AssignPoints(std::move(points));
        mesh.AddCellBlock("triangle", std::move(cells));

        bool any = false;
        const auto drop = [&](std::size_t M) {
            any = any || mOwn[M].mValid;
            mOwn[M].mValid = false;
        };
        for (const auto& r_pair : intersecting_surface_cells(mesh)) {
            std::vector<std::int64_t> at;
            for (const std::int64_t t : r_pair)
                at.insert(at.end(), corners.begin() + 3 * t, corners.begin() + 3 * t + 3);
            if (std::any_of(at.begin(), at.end(), [&](std::int64_t V) { return V >= mFirst; })) {
                for (const std::int64_t v : at)
                    if (v >= mFirst)
                        drop(mMaker[ims_at(v - mFirst)]);
                continue;
            }
            for (const std::int64_t v : at)
                for (std::size_t i = mStart[ims_at(v)]; i < mStart[ims_at(v) + 1]; ++i)
                    if (const auto it = std::lower_bound(mMixed.begin(), mMixed.end(), mAround[i]);
                        it != mMixed.end() && *it == mAround[i])
                        drop(static_cast<std::size_t>(it - mMixed.begin()));
        }
        return any;
    }

    // Leave out the triangles and points that were taken out.
    void Compact() {
        std::vector<std::uint8_t> used(mrPoints.size(), 0);
        for (const ImsTri& r_t : mrTris)
            if (r_t[0] >= 0)
                for (const std::int64_t v : r_t)
                    used[ims_at(v)] = 1;
        std::vector<std::int64_t> number(mrPoints.size(), -1);
        std::size_t kept = 0;
        for (std::size_t p = 0; p < mrPoints.size(); ++p) {
            if (used[p] == 0)
                continue;
            if (static_cast<std::int64_t>(p) >= mFirst)
                ++mNumFeatures;
            number[p] = static_cast<std::int64_t>(kept);
            mrPoints[kept++] = mrPoints[p];
        }
        mrPoints.resize(kept);
        std::erase_if(mrTris, [](const ImsTri& rT) { return rT[0] < 0; });
        for (ImsTri& r_t : mrTris)
            for (std::int64_t& r_v : r_t)
                r_v = number[ims_at(r_v)];
    }

    // The least agreement a new triangle may have.
    static constexpr double kLeast = 0.1;
    // The cosine of an angle that makes a triangle a cap: 172 degrees.
    static constexpr double kFlat = -0.99;
    // A merge can leave a new cap beside it.
    static constexpr int kMergePasses = 8;
    // How often feature points whose fans cross are given up.
    static constexpr int kUncrossRounds = 8;

    const ImsContour& mrContour;
    const ImsPlanes& mrPlanes;
    std::vector<Vec3>& mrPoints;
    std::vector<ImsTri>& mrTris;
    double mCell;
    double mCos;
    std::int64_t mFirst;  // the first feature point
    std::int64_t mNumFeatures = 0;
    std::vector<std::size_t> mMixed;           // patches
    std::vector<std::size_t> mStart, mAround;  // point -> patches
    std::vector<Candidate> mOwn, mCorner;      // per mixed patch
    std::vector<std::vector<Vec3>> mNormals;   // per feature point
    std::vector<std::size_t> mMaker;           // per feature point, its mixed patch
};

// On the input the winding number is no number: one half on a face, anything on an
// edge. A point there is inside when both sides of the input are, as on a face buried
// in another body, and else outside, so that an open sheet encloses nothing.
void ims_settle_on_input(const ImplicitInput& rInput, const ImsLattice& rLattice, double Cell,
                         const ImsInside& rInside, const std::vector<std::uint8_t>* pGaps,
                         std::vector<std::uint8_t>& rFlags) {
    const std::vector<Vec3>& r_nodes = rLattice.mNodes;
    // Outside points matter next to an inside one only.
    std::vector<std::uint8_t> look = rFlags;
    for (const auto& r_tet : rLattice.mTets)
        if (std::any_of(r_tet.begin(), r_tet.end(),
                        [&](std::int64_t V) { return rFlags[ims_at(V)] != 0; }))
            for (const std::int64_t v : r_tet)
                look[ims_at(v)] = rLattice.mIsRim[ims_at(v)] ? 0 : 1;
    std::vector<std::size_t> candidates;
    std::vector<Vec3> at;
    for (std::size_t i = 0; i < r_nodes.size(); ++i)
        if (look[i]) {
            candidates.push_back(i);
            at.push_back(r_nodes[i]);
        }
    const auto near = query_surface_projections(rInput.Query(), at);
    std::vector<std::uint8_t> gaps;
    if (pGaps != nullptr)
        for (const std::size_t c : candidates)
            gaps.push_back((*pGaps)[c]);
    const std::vector<std::uint8_t> buried =
        ims_buried(near, Cell, rInside, pGaps != nullptr ? &gaps : nullptr);
    for (std::size_t i = 0; i < at.size(); ++i)
        if (near[i].mFound && near[i].mDistance <= kImsOn * Cell)
            rFlags[candidates[i]] = buried[i];
}

// The contour of the body grown by Radius, its crossings where they are found and its
// creases sharp: cut off, they would leave a fillet in every inner corner.
std::unique_ptr<ImsGrown> ims_grow(const ImplicitInput& rInput, const ImplicitOptions& rOptions,
                                   const ImsLattice& rLattice, double Radius) {
    const ImsInside is_inside(rInput, rOptions.mIsovalue, Radius);
    std::vector<std::uint8_t> inside = is_inside(rLattice.mNodes);
    for (std::size_t i = 0; i < inside.size(); ++i)
        inside[i] = rLattice.mIsRim[i] ? 0 : inside[i];
    const ImsContour contour = ims_contour(rLattice.mTets, inside);
    const std::vector<double> t = ims_crossings(contour, rLattice.mNodes, is_inside, nullptr);
    auto out = std::make_unique<ImsGrown>();
    TriangleSoup& r_soup = out->mSoup;
    for (std::size_t e = 0; e < t.size(); ++e)
        r_soup.mPoints.push_back(ims_along(rLattice.mNodes[ims_at(contour.mEdges[e][0])],
                                           rLattice.mNodes[ims_at(contour.mEdges[e][1])], t[e]));
    r_soup.mVertices = ims_triangles(contour);
    ImplicitOptions grown = rOptions;
    grown.mOffset = Radius;
    const ImsPlanes planes = ims_planes(rInput, grown, is_inside, nullptr, nullptr, contour,
                                        rLattice.mNodes, r_soup.mPoints);
    ImsSharpener(contour, planes, rOptions.mCellSize, kImsGrownAngle, r_soup.mPoints,
                 r_soup.mVertices)
        .Run(nullptr);
    for (std::size_t i = 0; i < r_soup.mVertices.size(); ++i) {
        r_soup.mSourceCell.push_back(static_cast<std::int64_t>(i));
        for (const std::int64_t v : r_soup.mVertices[i])
            r_soup.mCorners.push_back(r_soup.mPoints[ims_at(v)]);
    }
    if (r_soup.NumTriangles() == 0)
        return nullptr;
    out->mQuery = build_distance_query(r_soup, ims_distance_options());
    return out;
}

// Take back what the closing filled away from any gap: a ball leaves a fillet in every
// inner corner too. A gap is where the input faces itself across no more than Width: the
// ray from its nearest point through a filled one meets it again that soon. What was
// filled within Width of such a point, through filled points, stays. Returns the points
// round what stays, where alone gaps count from here on.
std::vector<std::uint8_t> ims_keep_gaps(const ImplicitInput& rInput, const ImsLattice& rLattice,
                                        double Width, std::vector<std::uint8_t>& rFlags) {
    std::vector<std::int64_t> filled;
    std::vector<Vec3> at;
    for (std::size_t i = 0; i < rFlags.size(); ++i)
        if (rFlags[i] == 2) {
            filled.push_back(static_cast<std::int64_t>(i));
            at.push_back(rLattice.mNodes[i]);
        }
    const auto near = query_closest_points(rInput.Query(), at);
    std::vector<std::int64_t> seed(rFlags.size(), -1);
    std::vector<std::uint8_t> facing(at.size(), 0);
    parallel_for(at.size(), [&](std::size_t i) {
        const double d = near[i].mDistance;
        if (!near[i].mFound || !(d > 0.0) || d >= Width)
            return;
        const Vec3 away = vec3_scale(vec3_sub(at[i], near[i].mPoint), 1.0 / d);
        facing[i] = tri_bvh_ray(rInput.Tree(), at[i], away, 0.0, Width - d).mTriangle >= 0 ? 1 : 0;
    });
    std::vector<std::int64_t> front;
    for (std::size_t i = 0; i < at.size(); ++i)
        if (facing[i]) {
            seed[ims_at(filled[i])] = filled[i];
            front.push_back(filled[i]);
        }
    // The filled neighbours of each filled point.
    std::vector<std::array<std::int64_t, 2>> next;
    for (const auto& r_tet : rLattice.mTets)
        for (const std::int64_t a : r_tet)
            for (const std::int64_t b : r_tet)
                if (a != b && rFlags[ims_at(a)] == 2 && rFlags[ims_at(b)] == 2)
                    next.push_back({a, b});
    std::sort(next.begin(), next.end());
    next.erase(std::unique(next.begin(), next.end()), next.end());
    for (std::size_t head = 0; head < front.size(); ++head) {
        const std::int64_t a = front[head], from = seed[ims_at(a)];
        for (auto it = std::lower_bound(next.begin(), next.end(), std::array{a, std::int64_t{-1}});
             it != next.end() && (*it)[0] == a; ++it) {
            const std::int64_t b = (*it)[1];
            if (seed[ims_at(b)] >= 0 || vec3_norm(vec3_sub(rLattice.mNodes[ims_at(b)],
                                                           rLattice.mNodes[ims_at(from)])) > Width)
                continue;
            seed[ims_at(b)] = from;
            front.push_back(b);
        }
    }
    for (const std::int64_t i : filled)
        if (seed[ims_at(i)] < 0)
            rFlags[ims_at(i)] = 0;
    std::vector<std::uint8_t> out(rFlags.size(), 0);
    for (const auto& r_tet : rLattice.mTets)
        if (std::any_of(r_tet.begin(), r_tet.end(),
                        [&](std::int64_t V) { return rFlags[ims_at(V)] == 2; }))
            for (const std::int64_t v : r_tet)
                out[ims_at(v)] = 1;
    return out;
}

}  // namespace

ImplicitInput::ImplicitInput(const Mesh& rMesh, const char* pPrefix)
    : mSkin(octree_skin(rMesh, std::string(), pPrefix)),
      mTree(build_tri_bvh(mSkin.mSoup)),
      mQuery(build_distance_query(mSkin.mSoup, ims_distance_options())),
      mDiagonal(vec3_norm(vec3_sub(mSkin.mHi, mSkin.mLo))) {}

std::vector<double> ImplicitInput::Windings(const std::vector<Vec3>& rPoints) const {
    std::vector<double> out = fast_windings(mTree, rPoints, kImsBeta);
    for (double& r_w : out)
        r_w = std::abs(r_w);
    return out;
}

double implicit_surface_rings(const ImplicitOptions& rOptions) {
    return std::ceil((rOptions.mOffset + 0.5 * rOptions.mClose) / rOptions.mCellSize) + 1.0;
}

ImplicitSurface implicit_surface(const ImplicitInput& rInput, const ImplicitOptions& rOptions,
                                 const char* pPrefix) {
    if (!ims_has_area(rInput.Skin().mSoup, rInput.Diagonal()))
        return {};
    const double cell = rOptions.mCellSize, offset = rOptions.mOffset;
    const double radius = 0.5 * rOptions.mClose;
    const ImsLattice lattice = ims_lattice(rInput, rOptions, offset + radius, pPrefix);

    // Inside and outside, and the surface between.
    ImsInside is_inside(rInput, rOptions.mIsovalue, offset);
    std::unique_ptr<ImsGrown> grown;
    if (radius > 0.0) {
        grown = ims_grow(rInput, rOptions, lattice, offset + radius);
        if (grown)
            is_inside.Close(*grown, offset + radius, radius + kImsCloseMargin * cell);
    }
    std::vector<std::uint8_t> inside = is_inside(lattice.mNodes);
    for (std::size_t i = 0; i < inside.size(); ++i)
        inside[i] = lattice.mIsRim[i] ? 0 : inside[i];
    std::vector<std::uint8_t> gaps;  // per lattice point
    if (grown)
        gaps = ims_keep_gaps(rInput, lattice, rOptions.mClose + 2.0 * offset, inside);
    if (offset == 0.0)
        ims_settle_on_input(rInput, lattice, cell, is_inside, grown ? &gaps : nullptr, inside);
    const ImsContour contour = ims_contour(lattice.mTets, inside);
    std::vector<std::uint8_t> crossing_gaps;  // per crossed edge
    if (grown)
        for (const auto& [in, out_] : contour.mEdges)
            crossing_gaps.push_back(gaps[ims_at(in)] || gaps[ims_at(out_)] ? 1 : 0);
    const std::vector<std::uint8_t>* p_gaps = grown ? &crossing_gaps : nullptr;
    const std::vector<double> t = ims_crossings(contour, lattice.mNodes, is_inside, p_gaps);

    ImplicitSurface out;
    out.mNumLatticeCells = static_cast<std::int64_t>(lattice.mTets.size());
    out.mPoints.resize(t.size());
    std::vector<Vec3> crossings(rOptions.mSharp ? t.size() : 0);
    for (std::size_t e = 0; e < t.size(); ++e) {
        const Vec3& r_in = lattice.mNodes[ims_at(contour.mEdges[e][0])];
        const Vec3& r_out = lattice.mNodes[ims_at(contour.mEdges[e][1])];
        out.mPoints[e] = ims_along(r_in, r_out, std::clamp(t[e], kImsMargin, 1.0 - kImsMargin));
        if (rOptions.mSharp)
            crossings[e] = ims_along(r_in, r_out, t[e]);
    }
    out.mTris = ims_triangles(contour);
    if (rOptions.mProject && offset == 0.0)
        ims_project(rInput.Query(), out.mTris, cell, rOptions.mSharp ? &is_inside : nullptr, p_gaps,
                    crossings, out.mPoints, out);
    if (rOptions.mSharp && !out.mPoints.empty()) {
        const ImsPlanes planes = ims_planes(rInput, rOptions, is_inside, p_gaps, grown.get(),
                                            contour, lattice.mNodes, out.mPoints);
        ImsSharpener sharpener(contour, planes, cell, rOptions.mFeatureAngle, out.mPoints,
                               out.mTris);
        out.mNumFeaturePoints = sharpener.Run(offset == 0.0 && !grown ? &rInput.Query() : nullptr);
    }
    return out;
}

}  // namespace meshioplusplus::detail
