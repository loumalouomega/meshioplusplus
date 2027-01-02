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
// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <memory>
#include <numbers>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "../detail/fem_kernels.hpp"
#include "../detail/hausdorff_samples.hpp"
#include "../detail/lost_detail.hpp"
#include "../detail/tri_bvh.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/detail/surface_distance.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/parallel.hpp"
#include "meshioplusplus/providers.hpp"
#include "meshioplusplus/operations/hausdorff.hpp"
#include "meshioplusplus/operations/octree_mesh.hpp"
#include "meshioplusplus/operations/resolve_self_intersections.hpp"
#include "meshioplusplus/operations/optimize_volume.hpp"
#include "meshioplusplus/operations/sdf.hpp"
#include "meshioplusplus/operations/tetrahedralize.hpp"
#include "meshioplusplus/progress.hpp"
#include "meshioplusplus/region.hpp"
#include "meshioplusplus/detail/geometry.hpp"
#include "../detail/edge_use_table.hpp"
#include "../detail/tet_facets.hpp"
#include "../detail/tet_native.hpp"
#include "../detail/union_find.hpp"
#include "../detail/bounding_box_utils.hpp"
#include "../detail/geometry_utils.hpp"

namespace meshioplusplus {

namespace {

constexpr const char* kTetPrefix = "meshio++: tetrahedralize: ";
constexpr double kTetPi = std::numbers::pi;
// The deepest nest octree_mesh cleaves (its cap on the levels of the winding
// number).
constexpr std::int64_t kTetMaxNestDepth = 16;

using detail::Vec3;

[[noreturn]] void tet_fail(const std::string& rWhy) {
    throw std::invalid_argument(std::string(kTetPrefix) + rWhy);
}

// The extremes of the six dihedral angles of a tetrahedron, in degrees: at each
// edge, the angle between the two faces there (`GeometryUtils::TetDihedralAnglesDeg`;
// an inverted tetrahedron has the same angles, a degenerate edge counts as 0).
void tet_dihedrals(const std::array<Vec3, 4>& rX, double& rLo, double& rHi) {
    for (const double angle :
         detail::GeometryUtils::TetDihedralAnglesDeg(rX[0], rX[1], rX[2], rX[3])) {
        rLo = std::min(rLo, angle);
        rHi = std::max(rHi, angle);
    }
}

// Whether a mesher kept a region's surface, checked here whatever it reports
// (roadmap 7.7.2): the request's points first and bit-equal, and the faces of
// exactly one tetrahedron the request's triangles.
bool tet_region_kept(const TetMeshRegionRequest& rRequest, const TetMeshRegionResult& rRegion) {
    const std::size_t n_in = rRequest.mPoints.size();
    if (rRegion.mPoints.size() < n_in)
        return false;
    for (std::size_t i = 0; i < n_in; ++i)
        if (rRegion.mPoints[i] != rRequest.mPoints[i])
            return false;
    std::vector<std::array<std::int64_t, 3>> faces;
    faces.reserve(4 * rRegion.mTets.size());
    static constexpr int kFace[4][3] = {{1, 2, 3}, {0, 3, 2}, {0, 1, 3}, {0, 2, 1}};
    for (const auto& r_t : rRegion.mTets)
        for (const auto& r_f : kFace) {
            std::array<std::int64_t, 3> f{r_t[static_cast<std::size_t>(r_f[0])],
                                          r_t[static_cast<std::size_t>(r_f[1])],
                                          r_t[static_cast<std::size_t>(r_f[2])]};
            std::sort(f.begin(), f.end());
            faces.push_back(f);
        }
    std::sort(faces.begin(), faces.end());
    std::vector<std::array<std::int64_t, 3>> got;
    for (std::size_t i = 0; i < faces.size();) {
        std::size_t j = i;
        while (j < faces.size() && faces[j] == faces[i])
            ++j;
        if (j - i == 1)
            got.push_back(faces[i]);
        i = j;
    }
    std::vector<std::array<std::int64_t, 3>> want;
    want.reserve(rRequest.mTriangles.size());
    for (const auto& r_t : rRequest.mTriangles) {
        std::array<std::int64_t, 3> f = r_t;
        std::sort(f.begin(), f.end());
        want.push_back(f);
    }
    std::sort(want.begin(), want.end());
    return got == want;
}

// A triangle mesh of @p rPoints and @p rTris, for a distance query.
Mesh tet_triangle_mesh(const std::vector<Vec3>& rPoints,
                       const std::vector<std::array<std::int64_t, 3>>& rTris) {
    Mesh m;
    NDArray p = NDArray::Uninit(DType::Float64, {rPoints.size(), std::size_t{3}});
    for (std::size_t i = 0; i < rPoints.size(); ++i)
        for (std::size_t k = 0; k < 3; ++k)
            p.As<double>()[3 * i + k] = rPoints[i][k];
    m.AssignPoints(std::move(p));
    NDArray c = NDArray::Uninit(DType::Int64, {rTris.size(), std::size_t{3}});
    for (std::size_t t = 0; t < rTris.size(); ++t)
        for (std::size_t k = 0; k < 3; ++k)
            c.As<std::int64_t>()[3 * t + k] = rTris[t][k];
    m.AddCellBlock("triangle", std::move(c));
    return m;
}

// optimize_volume on the tetrahedra of each region, in place: the region's
// points compacted into a mesh of their own, the moved points and the new
// connectivity written back. The point set and the boundary are invariant.
void tet_post_optimize(std::vector<Vec3>& rPoints, std::vector<std::array<std::int64_t, 4>>& rTets,
                       std::vector<std::int64_t>& rRegion, std::size_t NumRegions) {
    std::vector<std::array<std::int64_t, 4>> out_tets;
    std::vector<std::int64_t> out_region;
    out_tets.reserve(rTets.size());
    out_region.reserve(rTets.size());
    std::vector<std::int64_t> local(rPoints.size(), -1);
    for (std::size_t s = 0; s < NumRegions; ++s) {
        std::vector<std::int64_t> used;
        std::vector<std::array<std::int64_t, 4>> mine;
        for (std::size_t t = 0; t < rTets.size(); ++t) {
            if (rRegion[t] != static_cast<std::int64_t>(s))
                continue;
            std::array<std::int64_t, 4> l{};
            for (std::size_t k = 0; k < 4; ++k) {
                const auto g = static_cast<std::size_t>(rTets[t][k]);
                if (local[g] < 0) {
                    local[g] = static_cast<std::int64_t>(used.size());
                    used.push_back(rTets[t][k]);
                }
                l[k] = local[g];
            }
            mine.push_back(l);
        }
        if (mine.empty())
            continue;
        Mesh m;
        NDArray p = NDArray::Uninit(DType::Float64, {used.size(), std::size_t{3}});
        for (std::size_t i = 0; i < used.size(); ++i)
            for (std::size_t k = 0; k < 3; ++k)
                p.As<double>()[3 * i + k] = rPoints[static_cast<std::size_t>(used[i])][k];
        m.AssignPoints(std::move(p));
        NDArray c = NDArray::Uninit(DType::Int64, {mine.size(), std::size_t{4}});
        for (std::size_t t = 0; t < mine.size(); ++t)
            for (std::size_t k = 0; k < 4; ++k)
                c.As<std::int64_t>()[4 * t + k] = mine[t][k];
        m.AddCellBlock("tetra", std::move(c));
        const OptimizeVolumeResult r = optimize_volume(m, OptimizeVolumeOptions{});
        const Mesh& om = r.mMesh;
        if (om.NumPoints() != used.size())
            throw std::logic_error(std::string(kTetPrefix) +
                                   "post_optimize changed the point set (an internal error)");
        for (std::size_t i = 0; i < used.size(); ++i)
            for (std::size_t k = 0; k < 3; ++k)
                rPoints[static_cast<std::size_t>(used[i])][k] =
                    detail::read_double(om.Points(), 3 * i + k);
        for (std::size_t b = 0; b < om.NumCellBlocks(); ++b) {
            const auto cells = om.Cells(b);
            for (std::size_t t = 0; t < cells.NumCells(); ++t) {
                std::array<std::int64_t, 4> g{};
                for (std::size_t k = 0; k < 4; ++k)
                    g[k] =
                        used[static_cast<std::size_t>(detail::read_int(cells.Conn(), 4 * t + k))];
                out_tets.push_back(g);
                out_region.push_back(static_cast<std::int64_t>(s));
            }
        }
        for (const std::int64_t g : used)
            local[static_cast<std::size_t>(g)] = -1;
    }
    rTets = std::move(out_tets);
    rRegion = std::move(out_region);
}

/**
 * The boundary of a fitted mesh (the octree backend, or a mesher that does not
 * keep the surface): the facets one tetrahedron has, outward, in @p rBnd, and
 * in @p rBndFace each one's face_array value, the one of the surface triangle
 * nearest its centroid (-1 without a face_array). A facet that two regions
 * share is an interface: it is listed once, facing out of the deeper region
 * (@p rDepth, how many shells hold a region), as the surface's own triangle.
 */
void tet_fitted_boundary(const std::vector<Vec3>& rPoints,
                         const std::vector<std::array<std::int64_t, 4>>& rTets,
                         const std::vector<std::int64_t>& rTetRegion,
                         const std::vector<std::int64_t>& rDepth, const std::vector<Vec3>& rX,
                         const std::vector<std::array<std::int64_t, 3>>& rTris,
                         const std::vector<std::int64_t>& rTriFace, bool HasFace,
                         std::vector<std::array<std::int64_t, 3>>& rBnd,
                         std::vector<std::int64_t>& rBndFace) {
    const auto& points = rPoints;
    const auto& tets = rTets;
    const auto& x = rX;
    const auto& tris = rTris;
    const auto& tri_face = rTriFace;
    const bool has_face = HasFace;
    auto& bnd = rBnd;
    auto& bnd_face = rBndFace;
    // The boundary: the facets one tetrahedron has, outward, in the order
    // of their tetrahedra; of the two that share an interface, the deeper
    // region's (the lower region's at the same depth).
    const std::vector<std::int64_t> mates = detail::tet_facet_mates(tets, points.size());
    const auto deeper = [&](std::int64_t A, std::int64_t B) {
        const std::int64_t a = rDepth[static_cast<std::size_t>(A)];
        const std::int64_t b = rDepth[static_cast<std::size_t>(B)];
        return a != b ? a > b : A < B;
    };
    for (std::size_t t = 0; t < tets.size(); ++t)
        for (int f = 0; f < 4; ++f) {
            const auto& r_t = tets[t];
            const auto& r_c = detail::kTetFacetCorners[static_cast<std::size_t>(f)];
            std::array<std::int64_t, 3> v{r_t[r_c[0]], r_t[r_c[1]], r_t[r_c[2]]};
            const std::int64_t mate = mates[4 * t + static_cast<std::size_t>(f)];
            if (mate >= 0) {
                const std::int64_t other = rTetRegion[static_cast<std::size_t>(mate / 4)];
                if (other == rTetRegion[t] || !deeper(rTetRegion[t], other))
                    continue;
            }
            // Facing away from the tetrahedron's fourth corner.
            const Vec3& r_a = points[static_cast<std::size_t>(v[0])];
            const Vec3 n =
                detail::vec3_cross(detail::vec3_sub(points[static_cast<std::size_t>(v[1])], r_a),
                                   detail::vec3_sub(points[static_cast<std::size_t>(v[2])], r_a));
            if (detail::vec3_dot(
                    n, detail::vec3_sub(
                           points[static_cast<std::size_t>(r_t[static_cast<std::size_t>(f)])],
                           r_a)) > 0.0)
                std::swap(v[1], v[2]);
            bnd.push_back(v);
        }
    // Each boundary triangle takes the face_array value of the surface
    // triangle nearest its centroid (ties to the lower index).
    if (has_face && !bnd.empty()) {
        const Mesh surface = tet_triangle_mesh(x, tris);
        const detail::TriangleSoup soup = detail::build_triangle_soup(surface, "");
        const detail::DistanceQuery query =
            detail::build_distance_query(soup, SurfaceDistanceOptions{});
        std::vector<detail::Vec3> centres(bnd.size());
        for (std::size_t t = 0; t < bnd.size(); ++t)
            for (std::size_t k = 0; k < 3; ++k)
                centres[t][k] = (points[static_cast<std::size_t>(bnd[t][0])][k] +
                                 points[static_cast<std::size_t>(bnd[t][1])][k] +
                                 points[static_cast<std::size_t>(bnd[t][2])][k]) /
                                3.0;
        const auto hits = detail::query_closest_points(query, centres);
        bnd_face.resize(bnd.size(), -1);
        for (std::size_t t = 0; t < bnd.size(); ++t)
            if (hits[t].mFound && hits[t].mSourceCell >= 0)
                bnd_face[t] = tri_face[static_cast<std::size_t>(hits[t].mSourceCell)];
    } else {
        bnd_face.assign(bnd.size(), -1);
    }
}

// The two-sided Hausdorff distance between a fitted boundary and the surface,
// sampled at the vertices and triangle centroids of both.
double tet_boundary_hausdorff(const std::vector<Vec3>& rPoints,
                              const std::vector<std::array<std::int64_t, 3>>& rBnd,
                              const std::vector<Vec3>& rX,
                              const std::vector<std::array<std::int64_t, 3>>& rTris) {
    if (rBnd.empty())
        return 0.0;
    return detail::hausdorff_max_distance(tet_triangle_mesh(rPoints, rBnd),
                                          tet_triangle_mesh(rX, rTris), /*FaceSamples=*/1);
}

/// One region's or one nest's surface as a mesh of its own points, ascending.
struct TetSkin {
    Mesh mMesh;
    double mDiagonal = 0.0;
};

TetSkin tet_skin_mesh(const std::vector<Vec3>& rX,
                      const std::vector<std::array<std::int64_t, 3>>& rFaces) {
    std::vector<std::int64_t> used;
    used.reserve(3 * rFaces.size());
    for (const auto& r_f : rFaces)
        used.insert(used.end(), r_f.begin(), r_f.end());
    std::sort(used.begin(), used.end());
    used.erase(std::unique(used.begin(), used.end()), used.end());
    std::vector<Vec3> points;
    points.reserve(used.size());
    detail::BoundingBox3 box = detail::BoundingBoxUtils::Empty();
    for (const std::int64_t v : used) {
        points.push_back(rX[static_cast<std::size_t>(v)]);
        detail::BoundingBoxUtils::Expand(box, points.back());
    }
    std::vector<std::array<std::int64_t, 3>> local(rFaces.size());
    for (std::size_t f = 0; f < rFaces.size(); ++f)
        for (std::size_t k = 0; k < 3; ++k)
            local[f][k] = std::lower_bound(used.begin(), used.end(), rFaces[f][k]) - used.begin();
    TetSkin out;
    out.mMesh = tet_triangle_mesh(points, local);
    out.mDiagonal = detail::BoundingBoxUtils::Diagonal(box);
    return out;
}

/**
 * The region of each tetrahedron of a nest meshed in one call: its material is
 * the number of the nest's shells around it, and two shells at one depth give
 * the same material, so each face-connected component of a material is given
 * the shell of that depth that winds round it the most (measured at its
 * largest tetrahedron). @p rShells the nest's shells, @p rWinding the winding
 * number of a shell at a point. Empty when a shell gets no component: its
 * region is too small for the lattice, or it touches another of its depth.
 */
template <typename Winding>
std::vector<std::int64_t> tet_nest_regions(const std::vector<Vec3>& rPoints,
                                           const std::vector<std::array<std::int64_t, 4>>& rTets,
                                           const std::vector<std::int64_t>& rMaterial,
                                           const std::vector<std::size_t>& rShells,
                                           const std::vector<std::int64_t>& rDepth,
                                           const Winding& rWinding) {
    static constexpr int side_corners[4][3] = {{1, 2, 3}, {0, 3, 2}, {0, 1, 3}, {0, 2, 1}};
    const std::size_t nt = rTets.size();
    std::vector<std::pair<std::array<std::int64_t, 3>, std::size_t>> facets;
    facets.reserve(4 * nt);
    for (std::size_t t = 0; t < nt; ++t)
        for (const auto& r_f : side_corners) {
            std::array<std::int64_t, 3> k{rTets[t][static_cast<std::size_t>(r_f[0])],
                                          rTets[t][static_cast<std::size_t>(r_f[1])],
                                          rTets[t][static_cast<std::size_t>(r_f[2])]};
            std::sort(k.begin(), k.end());
            facets.emplace_back(k, t);
        }
    std::sort(facets.begin(), facets.end());
    detail::UnionFind<std::size_t> sets(nt);
    for (std::size_t i = 1; i < facets.size(); ++i)
        if (facets[i].first == facets[i - 1].first &&
            rMaterial[facets[i].second] == rMaterial[facets[i - 1].second])
            sets.Unite(facets[i - 1].second, facets[i].second);
    // Each component's largest tetrahedron (the first of equal ones).
    std::map<std::size_t, std::pair<double, std::size_t>> largest;
    const auto corner = [&](std::size_t T, std::size_t K) -> const Vec3& {
        return rPoints[static_cast<std::size_t>(rTets[T][K])];
    };
    for (std::size_t t = 0; t < nt; ++t) {
        const double v =
            detail::tet_volume6(corner(t, 0), corner(t, 1), corner(t, 2), corner(t, 3));
        const auto [it, fresh] = largest.emplace(sets.Find(t), std::make_pair(v, t));
        if (!fresh && v > it->second.first)
            it->second = {v, t};
    }
    std::map<std::size_t, std::int64_t> region_of;
    std::vector<std::int64_t> hit;
    for (const auto& [root, best] : largest) {
        Vec3 q{0.0, 0.0, 0.0};
        for (std::size_t k = 0; k < 4; ++k)
            q = detail::vec3_add(q, detail::vec3_scale(corner(best.second, k), 0.25));
        double most = -1.0;
        std::int64_t region = -1;
        for (const std::size_t s : rShells) {
            if (rDepth[s] != rMaterial[best.second])
                continue;
            const double w = std::fabs(rWinding(s, q));
            if (w > most) {
                most = w;
                region = static_cast<std::int64_t>(s);
            }
        }
        region_of[root] = region;
        hit.push_back(region);
    }
    std::sort(hit.begin(), hit.end());
    hit.erase(std::unique(hit.begin(), hit.end()), hit.end());
    if (hit.size() != rShells.size() || (!hit.empty() && hit.front() < 0))
        return {};
    std::vector<std::int64_t> out(nt);
    for (std::size_t t = 0; t < nt; ++t)
        out[t] = region_of.at(sets.Find(t));
    return out;
}

/**
 * The native backend: every shell in one mesh, so that neighbouring regions
 * share their interface. A component of it belongs to the deepest shell it is
 * inside of; one that shells touching each other cut off outside them, to the
 * region around them, or to none.
 */
void tet_native_regions(
    const std::vector<Vec3>& rX, const std::vector<std::array<std::int64_t, 3>>& rTris,
    const std::vector<std::int64_t>& rTriFace, const std::vector<std::int64_t>& rShellOf,
    const std::vector<char>& rFlipped, const std::vector<std::int64_t>& rContainer,
    const std::vector<std::int64_t>& rDepth, double MaxSize, const TetrahedralizeOptions& rOptions,
    TetrahedralizeResult& rResult, std::vector<Vec3>& rPoints,
    std::vector<std::array<std::int64_t, 4>>& rTets, std::vector<std::int64_t>& rTetRegion,
    std::vector<std::array<std::int64_t, 3>>& rBnd, std::vector<std::int64_t>& rBndFace) {
    rResult.mBackend = "native";
    detail::TetNativeOptions options;
    options.mMaxSize = MaxSize;
    options.mGrading = rOptions.mGrading;
    options.mOptimizeSteps = rOptions.mOptimizeSteps;
    options.mMaxCells = rOptions.mMaxCells;
    options.mSplitSurface = rOptions.mSplitSurface;
    detail::TetNativeResult made;
    try {
        made = detail::tet_native_mesh(rX, rTris, options);
    } catch (const CancelledError&) {
        throw;
    } catch (const std::length_error& error) {
        throw std::length_error(std::string(kTetPrefix) + error.what());
    } catch (const std::runtime_error& error) {
        throw std::runtime_error(std::string(kTetPrefix) + error.what());
    }
    const std::int64_t on_skin = made.mCounts.mPointsLeft;
    if (on_skin > 0 && rOptions.mStrictBoundary)
        throw std::runtime_error(
            std::string(kTetPrefix) + "the surface's triangles cannot be kept: " +
            std::to_string(on_skin) + " points would stay on its edges (strict_boundary)");
    std::map<std::int32_t, std::int64_t> inside, around;
    for (std::size_t t = 0; t < rTris.size(); ++t) {
        const auto s = static_cast<std::size_t>(rShellOf[t]);
        const std::size_t in = rFlipped[s] ? 0 : 1;
        const auto [it, fresh] = inside.emplace(made.mSides[t][in], static_cast<std::int64_t>(s));
        if (!fresh && rDepth[s] > rDepth[static_cast<std::size_t>(it->second)])
            it->second = static_cast<std::int64_t>(s);
        around.emplace(made.mSides[t][1 - in], rContainer[s]);
    }
    for (const auto& [component, region] : inside)
        around[component] = region;
    // The tetrahedra region by region, and the points they use.
    std::vector<std::size_t> order;
    std::vector<std::int64_t> region_of(made.mCells.mTets.size());
    for (std::size_t t = 0; t < region_of.size(); ++t) {
        region_of[t] = around.at(made.mCells.mComponent[t]);
        if (region_of[t] >= 0)
            order.push_back(t);
    }
    std::stable_sort(order.begin(), order.end(),
                     [&](std::size_t A, std::size_t B) { return region_of[A] < region_of[B]; });
    std::vector<std::int64_t> index(made.mCells.mPoints.size(), -1);
    for (const std::size_t t : order)
        for (const std::int64_t v : made.mCells.mTets[t])
            index[static_cast<std::size_t>(v)] = 0;
    for (std::size_t i = 0; i < index.size(); ++i) {
        if (i >= rX.size() && index[i] < 0)
            continue;
        index[i] = static_cast<std::int64_t>(rPoints.size());
        rPoints.push_back(made.mCells.mPoints[i]);
    }
    for (const std::size_t t : order) {
        std::array<std::int64_t, 4> v = made.mCells.mTets[t];
        for (std::int64_t& r_v : v)
            r_v = index[static_cast<std::size_t>(r_v)];
        rTets.push_back(v);
        rTetRegion.push_back(region_of[t]);
    }
    rResult.mBoundaryPreserved = on_skin == 0;
    rResult.mBoundarySubdivided = on_skin > 0;
    rResult.mNumBoundaryPointsAdded = on_skin;
    std::int64_t shared = 0;
    for (std::size_t i = 0; i < made.mCanonical.size(); ++i)
        shared += made.mCanonical[i] != static_cast<std::int64_t>(i);
    if (shared > 0)
        rResult.mWarnings.push_back(std::to_string(shared) +
                                    " of the surface's points coincide with earlier ones, "
                                    "which the result uses in their place");
    if (on_skin == 0) {
        rBnd = rTris;
        rBndFace = rTriFace;
        if (shared > 0)
            for (auto& r_t : rBnd)
                for (std::int64_t& r_v : r_t)
                    r_v = made.mCanonical[static_cast<std::size_t>(r_v)];
    } else {
        std::vector<std::vector<std::size_t>> parts(rTris.size());
        for (std::size_t t = 0; t < made.mCells.mTriangles.size(); ++t) {
            std::array<std::int64_t, 3> v = made.mCells.mTriangles[t];
            for (std::int64_t& r_v : v)
                r_v = index[static_cast<std::size_t>(r_v)];
            rBnd.push_back(v);
            const auto parent = static_cast<std::size_t>(made.mCells.mParent[t]);
            rBndFace.push_back(rTriFace[parent]);
            parts[parent].push_back(t);
        }
        // Those that coincide with an earlier one, of a region next to its, have the
        // same parts.
        for (std::size_t t = 0; t < rTris.size(); ++t) {
            const auto& [first, flipped] = made.mStandsFor[t];
            if (first == static_cast<std::int64_t>(t))
                continue;
            for (const std::size_t part : parts[static_cast<std::size_t>(first)]) {
                rBnd.push_back(rBnd[part]);
                if (flipped)
                    std::swap(rBnd.back()[1], rBnd.back()[2]);
                rBndFace.push_back(rTriFace[t]);
            }
        }
        rResult.mHausdorffToSurface = tet_boundary_hausdorff(rPoints, rBnd, rX, rTris);
        rResult.mWarnings.push_back(std::to_string(on_skin) +
                                    " points stay on the surface's edges and split its triangles");
    }
    for (const std::string& r_w : rResult.mWarnings)
        log::warn("{}{}", kTetPrefix, r_w);
}

}  // namespace

bool tetrahedralize_has_netgen() {
    return tet_mesher() != nullptr;
}

std::vector<std::string> tetrahedralize_backends() {
    std::vector<std::string> names = tet_mesher_names();
    names.emplace_back("native");
    names.emplace_back("octree");
    std::sort(names.begin(), names.end());
    names.erase(std::unique(names.begin(), names.end()), names.end());
    return names;
}

namespace {

// `mResolveIntersections`: false when the surface does not cross itself;
// otherwise the mesh of the surface that `resolve_self_intersections` makes.
bool tet_resolved(Mesh& rSurface, const std::vector<Vec3>& rX,
                  const std::vector<std::array<std::int64_t, 3>>& rTris,
                  const std::vector<std::int64_t>& rTriFace, const TetrahedralizeOptions& rOptions,
                  TetrahedralizeResult& rResult) {
    const std::string face_name = "tetrahedralize:source_triangle";
    NDArray source = NDArray::Uninit(DType::Int64, {rTris.size()});
    std::iota(source.As<std::int64_t>(), source.As<std::int64_t>() + rTris.size(), std::int64_t{0});
    std::vector<NDArray> column;
    column.push_back(std::move(source));
    rSurface.AddCellData(face_name, std::move(column));
    const RepairStepResult step = resolve_self_intersections(rSurface);
    const std::int64_t before = step.Count("num_pairs_before"),
                       after = step.Count("num_pairs_after");
    if (before == 0)
        return false;
    if (after > 0)
        throw std::runtime_error(std::string(kTetPrefix) + std::to_string(after) + " of the " +
                                 std::to_string(before) +
                                 " pairs of triangles that cross are left after "
                                 "resolve_self_intersections (resolve_intersections)");
    // The surface it made, its triangles with the face of the one they come
    // from (-1 for a new one).
    std::vector<Vec3> x(step.mMesh.NumPoints());
    for (std::size_t i = 0; i < x.size(); ++i)
        for (std::size_t k = 0; k < 3; ++k)
            x[i][k] = detail::read_double(step.mMesh.Points(), 3 * i + k);
    std::vector<std::array<std::int64_t, 3>> tris;
    std::vector<std::int64_t> face;
    for (std::size_t b = 0; b < step.mMesh.NumCellBlocks(); ++b) {
        const auto cells = step.mMesh.Cells(b);
        const NDArray& r_source = step.mMesh.CellData(face_name, b);
        for (std::size_t c = 0; c < cells.NumCells(); ++c) {
            tris.push_back({detail::read_int(cells.Conn(), 3 * c),
                            detail::read_int(cells.Conn(), 3 * c + 1),
                            detail::read_int(cells.Conn(), 3 * c + 2)});
            const std::int64_t t = detail::read_int(r_source, c);
            const bool own = t >= 0 && static_cast<std::size_t>(t) < rTris.size();
            face.push_back(own ? rTriFace[static_cast<std::size_t>(t)] : -1);
        }
    }
    Mesh surface = tet_triangle_mesh(x, tris);
    if (std::any_of(rTriFace.begin(), rTriFace.end(), [](std::int64_t F) { return F >= 0; })) {
        NDArray a = NDArray::Uninit(DType::Int64, {face.size()});
        std::copy(face.begin(), face.end(), a.As<std::int64_t>());
        std::vector<NDArray> faces;
        faces.push_back(std::move(a));
        surface.AddCellData(rOptions.mFaceArray, std::move(faces));
    }
    TetrahedralizeOptions options = rOptions;
    options.mResolveIntersections = false;
    rResult = tetrahedralize(surface, options);
    rResult.mSurfaceChanged = true;
    rResult.mNumIntersectionsResolved = before;
    rResult.mSurfaceDeviation = tet_boundary_hausdorff(x, tris, rX, rTris);
    rResult.mWarnings.push_back(std::to_string(before) +
                                " pairs of the surface's triangles crossed: the surface meshed is "
                                "the one resolve_self_intersections made of it, " +
                                std::to_string(rResult.mSurfaceDeviation) + " away at most");
    log::warn("{}{}", kTetPrefix, rResult.mWarnings.back());
    return true;
}

}  // namespace

TetrahedralizeResult tetrahedralize(const Mesh& rSurface, const TetrahedralizeOptions& rOptions) {
    const TetrahedralizeOptions& o = rOptions;
    if (o.mBackend != TetrahedralizeBackend::Auto && o.mBackend != TetrahedralizeBackend::Netgen &&
        o.mBackend != TetrahedralizeBackend::Octree && o.mBackend != TetrahedralizeBackend::Named &&
        o.mBackend != TetrahedralizeBackend::Native)
        tet_fail("backend must be auto, netgen, native, octree or a named mesher");
    if (o.mBackend == TetrahedralizeBackend::Named && o.mProvider.empty())
        tet_fail("a named backend needs the mesher's name");
    if (!(std::isfinite(o.mMaxSize) && o.mMaxSize >= 0.0))
        tet_fail("max_size must be finite and not negative");
    if (!(std::isfinite(o.mMaxVolume) && o.mMaxVolume >= 0.0))
        tet_fail("max_volume must be finite and not negative");
    if (!(std::isfinite(o.mGrading) && o.mGrading >= 0.0 && o.mGrading <= 1.0))
        tet_fail("grading must lie in [0, 1]");
    if (o.mOptimizeSteps < 0 || o.mOptimizeSteps > 100)
        tet_fail("optimize_steps must be between 0 and 100");
    if (o.mMaxCells < 1)
        tet_fail("max_cells must be positive");
    if (o.mSplitSurface && o.mStrictBoundary)
        tet_fail("split_surface splits the triangles that strict_boundary keeps: ask for one");

    // The triangles, block by block.
    const std::size_t np = rSurface.NumPoints();
    const NDArray& r_pts = rSurface.Points();
    if (np > 0 && (r_pts.Ndim() != 2 || r_pts.Shape()[1] != 3))
        tet_fail("the surface's points must be three-dimensional");
    std::vector<Vec3> x(np);
    for (std::size_t i = 0; i < np; ++i)
        for (std::size_t k = 0; k < 3; ++k)
            x[i][k] = detail::read_double(r_pts, 3 * i + k);
    std::vector<std::array<std::int64_t, 3>> tris;
    std::vector<std::int64_t> tri_face;  // mFaceArray, or -1
    bool has_face = false;
    for (std::size_t b = 0; b < rSurface.NumCellBlocks(); ++b) {
        const auto cells = rSurface.Cells(b);
        const std::string& type(cells.Type());
        if (type.starts_with("line") || type == "vertex")
            continue;
        if (type == "quad" || type == "polygon")
            tet_fail("a '" + type +
                     "' block: the surface must be triangles (split them with convert_cells)");
        if (type != "triangle" || cells.IsRagged())
            tet_fail("a '" + type +
                     "' block: the surface must be linear triangles (linearize or extract_surface "
                     "first)");
        const bool face = !o.mFaceArray.empty() && rSurface.HasCellData(o.mFaceArray);
        has_face = has_face || face;
        for (std::size_t c = 0; c < cells.NumCells(); ++c) {
            std::array<std::int64_t, 3> t{};
            for (std::size_t k = 0; k < 3; ++k) {
                t[k] = detail::read_int(cells.Conn(), 3 * c + k);
                if (t[k] < 0 || static_cast<std::size_t>(t[k]) >= np)
                    tet_fail("a triangle names a point out of range");
            }
            tris.push_back(t);
            tri_face.push_back(face ? detail::read_int(rSurface.CellData(o.mFaceArray, b), c) : -1);
        }
    }
    if (tris.empty())
        tet_fail("the surface has no triangle");
    {
        Mesh check;
        NDArray p = NDArray::Uninit(DType::Float64, {np, std::size_t{3}});
        for (std::size_t i = 0; i < np; ++i)
            for (std::size_t k = 0; k < 3; ++k)
                p.As<double>()[3 * i + k] = x[i][k];
        check.AssignPoints(std::move(p));
        NDArray c = NDArray::Uninit(DType::Int64, {tris.size(), std::size_t{3}});
        for (std::size_t t = 0; t < tris.size(); ++t)
            for (std::size_t k = 0; k < 3; ++k)
                c.As<std::int64_t>()[3 * t + k] = tris[t][k];
        check.AddCellBlock("triangle", std::move(c));
        const SurfaceQuality q = surface_watertight_check(check);
        if (!q.mWatertight)
            tet_fail(
                "the surface must be closed, manifold, consistently oriented and without "
                "degenerate triangles: it has " +
                std::to_string(q.mBoundaryEdges) + " open edges, " +
                std::to_string(q.mNonManifoldEdges) + " non-manifold edges, " +
                std::to_string(q.mInconsistentPairs) + " misoriented edge pairs and " +
                std::to_string(q.mDegenerateTriangles) + " degenerate triangles (repair it first)");
        TetrahedralizeResult resolved;
        if (o.mResolveIntersections && tet_resolved(check, x, tris, tri_face, o, resolved))
            return resolved;
    }

    // The backend: Netgen when asked for or, under Auto, when built in; the
    // native octree route otherwise.
    const bool has_netgen = tetrahedralize_has_netgen();
    if (o.mBackend == TetrahedralizeBackend::Netgen && !has_netgen)
        throw Unsupported(std::string(kTetPrefix) +
                          "the netgen backend is not available: install the "
                          "meshioplusplus-netgen package (pip install "
                          "meshioplusplus[netgen]), or rebuild with "
                          "-DMESHIOPLUSPLUS_WITH_NETGEN=ON and Netgen's nglib installed, or use "
                          "backend=octree (roadmap 6.7)");
    // A named mesher (roadmap 7.7.2): `native`, `octree` and `netgen` by name are the
    // backends themselves; anything else must be registered.
    std::shared_ptr<const TetMesherProvider> p_named;
    bool named_octree = false;
    bool use_native = o.mBackend == TetrahedralizeBackend::Native;
    if (o.mBackend == TetrahedralizeBackend::Named) {
        if (o.mProvider == "octree") {
            named_octree = true;
        } else if (o.mProvider == "native") {
            use_native = true;
        } else {
            p_named = tet_mesher(o.mProvider);
            if (!p_named && o.mProvider == "netgen")
                p_named = tet_mesher();
            if (!p_named) {
                std::string known;
                for (const std::string& r_name : tetrahedralize_backends())
                    known += (known.empty() ? "" : ", ") + r_name;
                throw Unsupported(
                    std::string(kTetPrefix) + "no tetrahedral mesher named '" + o.mProvider +
                    "' (available: auto, " + known +
                    "; tetgen, gmsh, ftetwild, cdt and delmesher are found on PATH, or through "
                    "MESHIOPLUSPLUS_TETGEN, _GMSH, _FTETWILD, _CDT and _DELMESHER)");
            }
        }
    }
    if (o.mStrictBoundary && !use_native)
        tet_fail("strict_boundary is an option of the native backend");
    if (o.mSplitSurface && !use_native)
        tet_fail("split_surface is an option of the native backend");
    const bool use_netgen = !named_octree && !use_native &&
                            (p_named || o.mBackend == TetrahedralizeBackend::Netgen ||
                             (o.mBackend == TetrahedralizeBackend::Auto && has_netgen));
    const std::size_t nt = tris.size();
    // Shells: the triangles connected across edges, in the order of their
    // first triangle.
    detail::UnionFind<std::size_t> sets(nt);
    const auto find = [&](std::size_t A) { return sets.Find(A); };
    {
        detail::EdgeUseTable<std::int64_t> edges;
        for (std::size_t t = 0; t < nt; ++t)
            for (std::size_t k = 0; k < 3; ++k)
                edges.Add(tris[t][k], tris[t][(k + 1) % 3], static_cast<std::int64_t>(t));
        edges.Build();
        edges.ForEachSharedFace([&](std::int64_t A, std::int64_t B) {
            sets.Unite(static_cast<std::size_t>(A), static_cast<std::size_t>(B));
        });
    }
    std::vector<std::int64_t> shell_of(nt, -1);
    std::vector<std::vector<std::size_t>> shells;
    {
        std::map<std::size_t, std::size_t> index;
        for (std::size_t t = 0; t < nt; ++t) {
            const auto [it, fresh] = index.emplace(find(t), shells.size());
            if (fresh)
                shells.emplace_back();
            shells[it->second].push_back(t);
            shell_of[t] = static_cast<std::int64_t>(it->second);
        }
    }
    const std::size_t ns = shells.size();
    // Each shell's signed volume; one facing in is turned outward.
    std::vector<double> volume(ns, 0.0);
    std::vector<char> turned(ns, 0);
    for (std::size_t s = 0; s < ns; ++s) {
        for (const std::size_t t : shells[s])
            volume[s] +=
                detail::tet_volume6({0.0, 0.0, 0.0}, x[static_cast<std::size_t>(tris[t][0])],
                                    x[static_cast<std::size_t>(tris[t][1])],
                                    x[static_cast<std::size_t>(tris[t][2])]) /
                6.0;
        if (volume[s] < 0.0) {
            turned[s] = 1;
            volume[s] = -volume[s];
        }
        if (!(volume[s] > 0.0))
            tet_fail("shell " + std::to_string(s) + " encloses no volume");
    }
    const auto oriented = [&](std::size_t T) {
        std::array<std::int64_t, 3> t = tris[T];
        if (turned[static_cast<std::size_t>(shell_of[T])])
            std::swap(t[1], t[2]);
        return t;
    };
    // Nesting: shell s lies in shell r when the winding number of r at one of
    // s's points is 1; s's region is in its innermost container's.
    std::vector<std::int64_t> container(ns, -1);
    const auto winding = [&](std::size_t R, const Vec3& rAt) {
        double w = 0.0;
        for (const std::size_t t : shells[R]) {
            const auto v = oriented(t);
            w += detail::tri_solid_angle(x[static_cast<std::size_t>(v[0])],
                                         x[static_cast<std::size_t>(v[1])],
                                         x[static_cast<std::size_t>(v[2])], rAt);
        }
        return w / (4.0 * kTetPi);
    };
    for (std::size_t s = 0; s < ns; ++s) {
        const detail::Vec3 q = x[static_cast<std::size_t>(tris[shells[s][0]][0])];
        for (std::size_t r = 0; r < ns; ++r) {
            if (r == s || !(volume[r] > volume[s]))
                continue;
            if (std::fabs(winding(r, q)) > 0.5 &&
                (container[s] < 0 || volume[r] < volume[static_cast<std::size_t>(container[s])]))
                container[s] = static_cast<std::int64_t>(r);
        }
    }
    // How many shells hold each region, itself counted (a container encloses
    // strictly more volume, so the chain ends).
    std::vector<std::int64_t> depth(ns, 1);
    for (std::size_t s = 0; s < ns; ++s)
        for (std::int64_t r = container[s]; r >= 0; r = container[static_cast<std::size_t>(r)])
            ++depth[s];

    double maxh = o.mMaxSize > 0.0 ? o.mMaxSize : 0.0;
    if (o.mMaxVolume > 0.0) {
        const double h = std::cbrt(6.0 * std::numbers::sqrt2 * o.mMaxVolume);
        maxh = maxh > 0.0 ? std::min(maxh, h) : h;
    }
    // The region of shell s: its triangles outward, its children's inward.
    const auto region_faces = [&](std::size_t S) {
        std::vector<std::array<std::int64_t, 3>> faces;
        for (const std::size_t t : shells[S])
            faces.push_back(oriented(t));
        for (std::size_t c = 0; c < ns; ++c)
            if (container[c] == static_cast<std::int64_t>(S))
                for (const std::size_t t : shells[c]) {
                    auto v = oriented(t);
                    std::swap(v[1], v[2]);
                    faces.push_back(v);
                }
        return faces;
    };
    TetrahedralizeResult result;
    result.mNumRegions = static_cast<std::int64_t>(ns);
    std::vector<Vec3> points;
    std::vector<std::array<std::int64_t, 4>> tets;
    std::vector<std::int64_t> tet_region;
    // The result's triangles and their face_array values: the surface's own
    // (Netgen and the meshers that keep it), or the tetrahedra's boundary
    // facets (octree, and a mesher that fits its own boundary, fTetWild).
    std::vector<std::array<std::int64_t, 3>> bnd;
    std::vector<std::int64_t> bnd_face;
    // A mesher that fits its own boundary within a tolerance: its points are
    // all its own, its boundary is measured against the surface, not checked.
    bool fitted_mesher = false;
    if (use_native) {
        tet_native_regions(x, tris, tri_face, shell_of, turned, container, depth, maxh, o, result,
                           points, tets, tet_region, bnd, bnd_face);
    } else if (use_netgen) {
        const std::shared_ptr<const TetMesherProvider> p_mesher = p_named ? p_named : tet_mesher();
        result.mBackend = p_mesher->mName;
        fitted_mesher = !p_mesher->mKeepsBoundary;
        result.mBoundaryPreserved = !fitted_mesher;
        if (!fitted_mesher)
            points.assign(x.begin(), x.end());
        for (std::size_t s = 0; s < ns; ++s) {
            progress_checkpoint(
                static_cast<double>(s) / static_cast<double>(std::max<std::size_t>(1, ns)),
                "tetrahedralize:region");
            // The region's triangles; the points they use, ascending.
            const std::vector<std::array<std::int64_t, 3>> faces = region_faces(s);
            std::vector<std::int64_t> used;
            for (const auto& r_f : faces)
                used.insert(used.end(), r_f.begin(), r_f.end());
            std::sort(used.begin(), used.end());
            used.erase(std::unique(used.begin(), used.end()), used.end());
            std::map<std::int64_t, std::int64_t> local;
            for (std::size_t i = 0; i < used.size(); ++i)
                local[used[i]] = static_cast<std::int64_t>(i);
            TetMeshRegionRequest request;
            request.mMaxSize = maxh;
            request.mGrading = o.mGrading;
            request.mOptimizeSteps = o.mOptimizeSteps;
            for (const std::int64_t g : used)
                request.mPoints.push_back(x[static_cast<std::size_t>(g)]);
            for (const auto& r_f : faces)
                request.mTriangles.push_back(
                    {local.at(r_f[0]), local.at(r_f[1]), local.at(r_f[2])});
            TetMeshRegionResult region;
            try {
                region = p_mesher->mMeshRegion(request);
            } catch (const CancelledError&) {
                throw;
            } catch (const std::runtime_error& r_err) {
                throw std::runtime_error(std::string(kTetPrefix) + "region " + std::to_string(s) +
                                         ": " + r_err.what());
            }
            if (static_cast<std::int64_t>(tets.size() + region.mTets.size()) > o.mMaxCells)
                throw std::length_error(std::string(kTetPrefix) + "the mesh would have more than " +
                                        std::to_string(o.mMaxCells) + " tetrahedra (max_cells)");
            if (!fitted_mesher && (!region.mBoundaryPreserved || !tet_region_kept(request, region)))
                result.mBoundaryPreserved = false;
            // New points, after every earlier region's: the request's own map
            // back to the surface's (none for a fitting mesher, whose points
            // are all new).
            const std::size_t kept = fitted_mesher ? 0 : used.size();
            std::vector<std::int64_t> global(region.mPoints.size(), -1);
            for (std::size_t i = 0; i < kept && i < global.size(); ++i)
                global[i] = used[i];
            for (std::size_t i = kept; i < region.mPoints.size(); ++i) {
                global[i] = static_cast<std::int64_t>(points.size());
                points.push_back(region.mPoints[i]);
            }
            for (const auto& r_tet : region.mTets) {
                std::array<std::int64_t, 4> t{};
                for (std::size_t j = 0; j < 4; ++j) {
                    if (r_tet[j] < 0 || static_cast<std::size_t>(r_tet[j]) >= global.size())
                        throw std::runtime_error(std::string(kTetPrefix) +
                                                 "the tetrahedral mesher returned a bad index");
                    t[j] = global[static_cast<std::size_t>(r_tet[j])];
                }
                if (detail::tet_volume6(points[static_cast<std::size_t>(t[0])],
                                        points[static_cast<std::size_t>(t[1])],
                                        points[static_cast<std::size_t>(t[2])],
                                        points[static_cast<std::size_t>(t[3])]) < 0.0)
                    std::swap(t[1], t[2]);
                tets.push_back(t);
                tet_region.push_back(static_cast<std::int64_t>(s));
            }
        }
        if (fitted_mesher) {
            tet_fitted_boundary(points, tets, tet_region, depth, x, tris, tri_face, has_face, bnd,
                                bnd_face);
            result.mHausdorffToSurface = tet_boundary_hausdorff(points, bnd, x, tris);
            if (ns > 1)
                result.mWarnings.push_back(
                    "the " + p_mesher->mName + " mesher meshes each of the " + std::to_string(ns) +
                    " regions on its own: they do not share points across their interfaces");
            for (const std::string& r_w : result.mWarnings)
                log::warn("{}{}", kTetPrefix, r_w);
        } else {
            if (!result.mBoundaryPreserved)
                throw std::runtime_error(std::string(kTetPrefix) + "the " + p_mesher->mName +
                                         " mesher moved the surface's points or triangles");
            bnd = tris;
            bnd_face = tri_face;
        }
    } else {
        // The native route (octree_mesh's isosurface stuffing, Labelle and
        // Shewchuk 2007). A region on its own is meshed from the same faces
        // Netgen takes: the winding number of its faces is 1 inside it. Shells
        // inside one another are meshed in one call, every shell outward: the
        // winding number is then the number of shells around a point, a
        // material per depth, and lattice cleaving cuts the materials so that
        // two regions share their interface's points. The boundary is fitted
        // to the surface within the distance reported, not kept.
        result.mBackend = "octree";
        result.mBoundaryPreserved = false;
        double edge_sum = 0.0;
        for (const auto& r_t : tris)
            for (std::size_t k = 0; k < 3; ++k) {
                const Vec3 e = detail::vec3_sub(x[static_cast<std::size_t>(r_t[(k + 1) % 3])],
                                                x[static_cast<std::size_t>(r_t[k])]);
                edge_sum += std::sqrt(detail::vec3_dot(e, e));
            }
        const double mean_edge = edge_sum / (3.0 * static_cast<double>(nt));
        const double skin_size = maxh > 0.0 ? std::min(maxh, mean_edge) : mean_edge;
        // octree_mesh on some faces: its tetrahedra (indices into `points`,
        // which its points join) and their materials.
        struct Lattice {
            std::vector<std::array<std::int64_t, 4>> mTets;
            std::vector<std::int64_t> mMaterial;
            double mHausdorff = 0.0;
            std::vector<std::string> mLost;  // what the cells were too large for
        };
        const auto lattice = [&](const std::vector<std::array<std::int64_t, 3>>& rFaces,
                                 OctreeMeshConformity Conformity) {
            const TetSkin skin = tet_skin_mesh(x, rFaces);
            OctreeMeshOptions oo;
            oo.mOutput = OctreeMeshOutput::Tetra;
            oo.mConformity = Conformity;
            oo.mSkinGrading = OctreeMeshSkinGrading::Uniform;
            oo.mSurfaceSize = skin_size;
            oo.mMinSize = skin_size;
            // The largest leaf: max_size, or octree_mesh's default (an eighth
            // of the region's diagonal), never under the skin's size.
            oo.mMaxSize = std::max(maxh > 0.0 ? maxh : skin.mDiagonal / 8.0, skin_size);
            oo.mFitIterations = o.mOptimizeSteps;
            oo.mMaxTets =
                std::max<std::int64_t>(1, o.mMaxCells - static_cast<std::int64_t>(tets.size()));
            oo.mAttachDistance = false;
            OctreeMeshResult om;
            try {
                om = octree_mesh(skin.mMesh, oo);
            } catch (const std::invalid_argument& r_e) {
                // The lattice's own budget, which max_cells sets.
                if (std::string(r_e.what()).find("max_tets") == std::string::npos)
                    throw;
                throw std::length_error(std::string(kTetPrefix) + "the mesh would have more than " +
                                        std::to_string(o.mMaxCells) + " tetrahedra (max_cells)");
            }
            Lattice out;
            out.mHausdorff = om.mHausdorffToSkin;
            for (const std::string& r_w : om.mWarnings)
                if (detail::is_lost_detail_warning(r_w))
                    out.mLost.push_back(r_w.substr(r_w.find("octree_mesh: ") + 13));
            const std::size_t base = points.size();
            const NDArray& r_op = om.mMesh.Points();
            for (std::size_t i = 0; i < om.mMesh.NumPoints(); ++i)
                points.push_back({detail::read_double(r_op, 3 * i),
                                  detail::read_double(r_op, 3 * i + 1),
                                  detail::read_double(r_op, 3 * i + 2)});
            const bool materials = om.mMesh.HasCellData(kOctreeMeshMaterialName);
            for (std::size_t b = 0; b < om.mMesh.NumCellBlocks(); ++b) {
                const auto cells = om.mMesh.Cells(b);
                if (std::string(cells.Type()) != "tetra")
                    continue;
                for (std::size_t c = 0; c < cells.NumCells(); ++c) {
                    std::array<std::int64_t, 4> t{};
                    for (std::size_t k = 0; k < 4; ++k)
                        t[k] = static_cast<std::int64_t>(base) +
                               detail::read_int(cells.Conn(), 4 * c + k);
                    if (detail::tet_volume6(points[static_cast<std::size_t>(t[0])],
                                            points[static_cast<std::size_t>(t[1])],
                                            points[static_cast<std::size_t>(t[2])],
                                            points[static_cast<std::size_t>(t[3])]) < 0.0)
                        std::swap(t[1], t[2]);
                    out.mTets.push_back(t);
                    out.mMaterial.push_back(
                        materials
                            ? detail::read_int(om.mMesh.CellData(kOctreeMeshMaterialName, b), c)
                            : 1);
                }
            }
            if (static_cast<std::int64_t>(tets.size() + out.mTets.size()) > o.mMaxCells)
                throw std::length_error(std::string(kTetPrefix) + "the mesh would have more than " +
                                        std::to_string(o.mMaxCells) + " tetrahedra (max_cells)");
            return out;
        };
        // The nests: each outermost shell with the shells inside it.
        std::vector<std::vector<std::size_t>> nests(ns);
        for (std::size_t s = 0; s < ns; ++s) {
            std::size_t root = s;
            while (container[root] >= 0)
                root = static_cast<std::size_t>(container[root]);
            nests[root].push_back(s);
        }
        std::size_t done = 0, apart = 0;
        std::vector<std::string> lost;  // `octree_mesh` has logged these
        bool nested = false;
        for (const std::vector<std::size_t>& r_nest : nests) {
            if (r_nest.empty())
                continue;
            const auto step = [&] {
                progress_checkpoint(
                    static_cast<double>(done) / static_cast<double>(std::max<std::size_t>(1, ns)),
                    "tetrahedralize:region");
            };
            std::int64_t deepest = 0;
            for (const std::size_t s : r_nest)
                deepest = std::max(deepest, depth[s]);
            // Cleaving takes a bounded number of materials, the outside one
            // of them.
            if (r_nest.size() > 1 && deepest <= kTetMaxNestDepth) {
                step();
                std::vector<std::array<std::int64_t, 3>> faces;
                for (const std::size_t s : r_nest)
                    for (const std::size_t t : shells[s])
                        faces.push_back(oriented(t));
                const std::size_t base = points.size();
                Lattice l = lattice(faces, OctreeMeshConformity::Cleaving);
                const std::vector<std::int64_t> region =
                    tet_nest_regions(points, l.mTets, l.mMaterial, r_nest, depth, winding);
                if (!region.empty()) {
                    lost.insert(lost.end(), l.mLost.begin(), l.mLost.end());
                    tets.insert(tets.end(), l.mTets.begin(), l.mTets.end());
                    tet_region.insert(tet_region.end(), region.begin(), region.end());
                    done += r_nest.size();
                    nested = true;
                    continue;
                }
                points.resize(base);
            }
            if (r_nest.size() > 1)
                apart += r_nest.size();
            for (const std::size_t s : r_nest) {
                step();
                Lattice l = lattice(region_faces(s), OctreeMeshConformity::Stuffing);
                result.mHausdorffToSurface = std::max(result.mHausdorffToSurface, l.mHausdorff);
                lost.insert(lost.end(), l.mLost.begin(), l.mLost.end());
                tets.insert(tets.end(), l.mTets.begin(), l.mTets.end());
                tet_region.insert(tet_region.end(), l.mTets.size(), static_cast<std::int64_t>(s));
                ++done;
            }
        }
        if (nested) {
            // The tetrahedra region by region, as a region on its own gives.
            std::vector<std::size_t> order(tets.size());
            std::iota(order.begin(), order.end(), std::size_t{0});
            std::stable_sort(order.begin(), order.end(), [&](std::size_t A, std::size_t B) {
                return tet_region[A] < tet_region[B];
            });
            std::vector<std::array<std::int64_t, 4>> sorted_tets(tets.size());
            std::vector<std::int64_t> sorted_region(tets.size());
            for (std::size_t i = 0; i < order.size(); ++i) {
                sorted_tets[i] = tets[order[i]];
                sorted_region[i] = tet_region[order[i]];
            }
            tets = std::move(sorted_tets);
            tet_region = std::move(sorted_region);
        }
        tet_fitted_boundary(points, tets, tet_region, depth, x, tris, tri_face, has_face, bnd,
                            bnd_face);
        // One call's own distance is its outer skin's: the interfaces count too.
        if (nested)
            result.mHausdorffToSurface =
                std::max(result.mHausdorffToSurface, tet_boundary_hausdorff(points, bnd, x, tris));
        if (o.mBackend == TetrahedralizeBackend::Auto)
            result.mWarnings.push_back(
                "no Netgen backend is built in: the native octree backend fits the boundary "
                "within " +
                std::to_string(result.mHausdorffToSurface) +
                " of the surface instead of keeping its triangles (build with "
                "-DMESHIOPLUSPLUS_WITH_NETGEN=ON to keep them)");
        if (apart > 0)
            result.mWarnings.push_back(
                "the octree backend meshes " + std::to_string(apart) +
                " nested regions on their own (more than " + std::to_string(kTetMaxNestDepth) +
                " deep, touching one another, or too small for max_size): they do not share "
                "points across their interfaces");
        for (const std::string& r_w : result.mWarnings)
            log::warn("{}{}", kTetPrefix, r_w);
        result.mWarnings.insert(result.mWarnings.end(), lost.begin(), lost.end());
    }
    result.mNumBoundaryTriangles = static_cast<std::int64_t>(bnd.size());

    // The post-optimisation: optimize_volume on each region on its own (it
    // knows no materials, so a region's interface, part of its boundary, stays
    // pinned and the regions keep conforming). It moves interior points and
    // reconnects interior faces only, so the boundary and every count above
    // are unchanged.
    if (o.mPostOptimize && !tets.empty())
        tet_post_optimize(points, tets, tet_region, ns);

    // The measures.
    result.mNumTetrahedra = static_cast<std::int64_t>(tets.size());
    result.mNumPoints = static_cast<std::int64_t>(points.size());
    result.mNumNewPoints =
        static_cast<std::int64_t>(points.size()) -
        (use_native || (use_netgen && !fitted_mesher) ? static_cast<std::int64_t>(np) : 0);
    double lo = 180.0, hi = 0.0;
    std::int64_t flat = 0;
    for (const auto& r_t : tets) {
        const std::array<Vec3, 4> c{
            points[static_cast<std::size_t>(r_t[0])], points[static_cast<std::size_t>(r_t[1])],
            points[static_cast<std::size_t>(r_t[2])], points[static_cast<std::size_t>(r_t[3])]};
        const double volume6 = detail::tet_volume6(c[0], c[1], c[2], c[3]);
        flat += volume6 > 0.0 ? 0 : 1;
        result.mVolume += volume6 / 6.0;
        tet_dihedrals(c, lo, hi);
    }
    if (flat > 0)
        result.mWarnings.push_back(std::to_string(flat) +
                                   " tetrahedra are so flat that their volume rounds to nothing");
    if (!tets.empty() && lo < detail::kTetFlatDeg) {
        std::vector<std::uint8_t> kinds = detail::tet_flat_cells(points, tets, tet_region, bnd);
        // The native backend may have put points of its own on the surface.
        detail::tet_flat_forced(points, tets, tet_region, bnd, use_native ? np : points.size(),
                                kinds);
        for (const std::uint8_t f : kinds) {
            result.mNumFlatTetrahedra += f != 0;
            result.mNumForcedFlatTetrahedra += f == 2;
        }
    }
    result.mMinDihedralDeg = tets.empty() ? 0.0 : lo;
    result.mMaxDihedralDeg = tets.empty() ? 0.0 : hi;

    // The mesh: the points, the tetrahedra, the surface's triangles.
    Mesh& r_m = result.mMesh;
    NDArray pts = NDArray::Uninit(DType::Float64, {points.size(), std::size_t{3}});
    for (std::size_t i = 0; i < points.size(); ++i)
        for (std::size_t k = 0; k < 3; ++k)
            pts.As<double>()[3 * i + k] = points[i][k];
    r_m.AssignPoints(std::move(pts));
    NDArray tc = NDArray::Uninit(DType::Int64, {tets.size(), std::size_t{4}});
    for (std::size_t t = 0; t < tets.size(); ++t)
        for (std::size_t k = 0; k < 4; ++k)
            tc.As<std::int64_t>()[4 * t + k] = tets[t][k];
    r_m.AddCellBlock("tetra", std::move(tc));
    const std::size_t nb = bnd.size();
    NDArray fc = NDArray::Uninit(DType::Int64, {nb, std::size_t{3}});
    for (std::size_t t = 0; t < nb; ++t)
        for (std::size_t k = 0; k < 3; ++k)
            fc.As<std::int64_t>()[3 * t + k] = bnd[t][k];
    r_m.AddCellBlock("triangle", std::move(fc));
    const auto column = [](std::size_t N, const std::int64_t* pFrom, std::int64_t Fill) {
        NDArray a = NDArray::Uninit(DType::Int64, {N});
        for (std::size_t i = 0; i < N; ++i)
            a.As<std::int64_t>()[i] = pFrom ? pFrom[i] : Fill;
        return a;
    };
    {
        std::vector<NDArray> blocks;
        blocks.push_back(column(tets.size(), tet_region.data(), 0));
        blocks.push_back(column(nb, nullptr, -1));
        r_m.AddCellData(kTetrahedralizeRegion, std::move(blocks));
    }
    if (has_face) {
        std::vector<NDArray> blocks;
        blocks.push_back(column(tets.size(), nullptr, -1));
        blocks.push_back(column(nb, bnd_face.data(), 0));
        r_m.AddCellData(o.mFaceArray, std::move(blocks));
    }
    for (std::size_t s = 0; s < ns; ++s) {
        std::vector<std::int64_t> ids;
        for (std::size_t t = 0; t < tets.size(); ++t)
            if (tet_region[t] == static_cast<std::int64_t>(s))
                ids.push_back(static_cast<std::int64_t>(t));
        r_m.AddRegion(Region("region:" + std::to_string(s), RegionKind::Cell, 3, -1,
                             column(ids.size(), ids.data(), 0)));
    }
    if (has_face) {
        // Each surface triangle's tetrahedron facet, the one outside it
        // first found (a shell between two regions is a facet of both; the
        // lower region's is taken).
        std::vector<std::uint8_t> on_bnd(points.size(), 0);
        std::vector<std::array<std::int64_t, 3>> keys(nb);
        for (std::size_t t = 0; t < nb; ++t) {
            keys[t] = bnd[t];
            std::sort(keys[t].begin(), keys[t].end());
            for (const std::int64_t v : keys[t])
                on_bnd[static_cast<std::size_t>(v)] = 1;
        }
        std::vector<std::array<std::int64_t, 3>> sorted = keys;
        parallel_sort(sorted.begin(), sorted.end());
        std::vector<std::int64_t> facet_of(nb, -1);  // per sorted key
        const auto index_of = [&](const std::array<std::int64_t, 3>& rKey) {
            const auto it = std::lower_bound(sorted.begin(), sorted.end(), rKey);
            return it != sorted.end() && *it == rKey
                       ? static_cast<std::int64_t>(it - sorted.begin())
                       : std::int64_t{-1};
        };
        for (std::size_t s = 0; s < 4 * tets.size(); ++s) {
            const auto k = detail::tet_facet_key(tets, s);
            if (!on_bnd[static_cast<std::size_t>(k[0])] ||
                !on_bnd[static_cast<std::size_t>(k[1])] || !on_bnd[static_cast<std::size_t>(k[2])])
                continue;
            const std::int64_t at = index_of(k);
            if (at >= 0 && facet_of[static_cast<std::size_t>(at)] < 0)
                facet_of[static_cast<std::size_t>(at)] = static_cast<std::int64_t>(s);
        }
        std::map<std::int64_t, std::vector<std::int64_t>> sides;
        for (std::size_t t = 0; t < nb; ++t) {
            if (bnd_face[t] < 0)
                continue;
            const std::int64_t s = facet_of[static_cast<std::size_t>(index_of(keys[t]))];
            if (s < 0)
                continue;
            auto& r_s = sides[bnd_face[t]];
            r_s.push_back(s / 4);
            r_s.push_back(s % 4);
        }
        for (const auto& [face, r_e] : sides) {
            NDArray e = NDArray::Uninit(DType::Int64, {r_e.size() / 2, std::size_t{2}});
            std::copy(r_e.begin(), r_e.end(), e.As<std::int64_t>());
            r_m.AddRegion(
                Region("face:" + std::to_string(face), RegionKind::Side, 2, -1, std::move(e)));
        }
    }
    log::debug("tetrahedralize: {} tetrahedra in {} regions, dihedral angles {:.1f} to {:.1f}",
               result.mNumTetrahedra, result.mNumRegions, result.mMinDihedralDeg,
               result.mMaxDihedralDeg);
    return result;
}

}  // namespace meshioplusplus
