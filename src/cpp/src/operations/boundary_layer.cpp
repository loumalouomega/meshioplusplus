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
#include <cstring>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "../detail/edge_use_table.hpp"
#include "../detail/layer_sweep.hpp"
#include "../detail/math_utils.hpp"
#include "../detail/offset_normals.hpp"
#include "../detail/predicates.hpp"
#include "../detail/tri_bvh.hpp"
#include "../detail/tri_tri.hpp"
#include "boundary_layer_curved.hpp"
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/detail/surface_distance.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/operations/boundary_layer.hpp"
#include "meshioplusplus/parallel.hpp"
#include "meshioplusplus/region.hpp"
#include "meshioplusplus/detail/geometry.hpp"

namespace meshioplusplus {

namespace {

using detail::Vec3;

constexpr const char* kBoundaryLayerPrefix = "meshio++: boundary_layer: ";
// A cell is valid when its least scaled corner Jacobian passes this.
constexpr double kBlMinJacobian = 1e-6;

[[noreturn]] void bl_fail(const std::string& rWhy) {
    throw std::invalid_argument(std::string(kBoundaryLayerPrefix) + rWhy);
}

// Row I of a C-contiguous array, as bytes.
std::size_t bl_row_bytes(const NDArray& rA) {
    std::size_t r = dtype_size(rA.Dtype());
    for (std::size_t d = 1; d < rA.Ndim(); ++d)
        r *= rA.Shape()[d];
    return r;
}

// The rows `rFrom` of `rA`, as a new array.
NDArray bl_gather(const NDArray& rA, const std::vector<std::int64_t>& rFrom) {
    std::vector<std::size_t> shape = rA.Shape();
    if (shape.empty())
        shape.push_back(0);
    shape[0] = rFrom.size();
    NDArray out = NDArray::Uninit(rA.Dtype(), shape);
    const std::size_t row = bl_row_bytes(rA);
    for (std::size_t i = 0; i < rFrom.size(); ++i)
        std::memcpy(out.Data() + i * row, rA.Data() + static_cast<std::size_t>(rFrom[i]) * row,
                    row);
    return out;
}

// The front test (6.9.1, after Pirzadeh 1996's advancing-layer test): every
// layer cell against the surface's faces and the last layer's (quads by
// their first diagonal), over a bounding-volume hierarchy, by the exact
// triangle-triangle kernel: a face that crosses one of the cell's faces, or
// lies inside the cell, meets it. A face whose column shares a surface point
// with the cell is its neighbour and is left out. Marks the surface points
// of each such cell, and of a last-layer face it meets, in `rBad`; returns
// the pairs found. Cells are tested in parallel, each pair once, so the
// count does not depend on threads.
std::int64_t bl_front_crossings(const detail::LayerSweepResult& rSweep, std::vector<char>& rBad) {
    detail::TriangleSoup soup;
    const std::size_t npts = rSweep.mOrigin.size();
    soup.mPoints.resize(npts);
    for (std::size_t i = 0; i < npts; ++i)
        soup.mPoints[i] = {rSweep.mPoints[3 * i], rSweep.mPoints[3 * i + 1],
                           rSweep.mPoints[3 * i + 2]};
    std::vector<char> is_cap;
    {
        const std::size_t ntri = rSweep.mCapTriangles.size() + rSweep.mWallTriangles.size() +
                                 2 * (rSweep.mCapQuads.size() + rSweep.mWallQuads.size());
        soup.mVertices.reserve(ntri);
        soup.mCorners.reserve(3 * ntri);
        soup.mSourceCell.reserve(ntri);
        is_cap.reserve(ntri);
    }
    const auto add = [&](std::int64_t A, std::int64_t B, std::int64_t C, bool Cap) {
        soup.mVertices.push_back({A, B, C});
        for (const std::int64_t v : {A, B, C})
            soup.mCorners.push_back(soup.mPoints[static_cast<std::size_t>(v)]);
        soup.mSourceCell.push_back(static_cast<std::int64_t>(is_cap.size()));
        is_cap.push_back(Cap ? 1 : 0);
    };
    for (const bool cap : {true, false}) {
        for (const auto& r_c : cap ? rSweep.mCapTriangles : rSweep.mWallTriangles)
            add(r_c.mNodes[0], r_c.mNodes[1], r_c.mNodes[2], cap);
        for (const auto& r_c : cap ? rSweep.mCapQuads : rSweep.mWallQuads) {
            add(r_c.mNodes[0], r_c.mNodes[1], r_c.mNodes[2], cap);
            add(r_c.mNodes[0], r_c.mNodes[2], r_c.mNodes[3], cap);
        }
    }
    const std::size_t nt = is_cap.size();
    if (nt == 0)
        return 0;
    const detail::TriBvh tree = detail::build_tri_bvh(soup);
    // The cells, each with its kind (its node count), and the triangles of
    // its faces by local node.
    struct BlCell {
        const detail::LayerSweepCell* pCell;
        int mKind;
    };
    std::vector<BlCell> cells;
    cells.reserve(rSweep.mHexahedra.size());
    for (const auto& r_c : rSweep.mHexahedra)
        cells.push_back({&r_c, 8});
    for (const auto& r_c : rSweep.mWedges)
        cells.push_back({&r_c, 6});
    for (const auto& r_c : rSweep.mPyramids)
        cells.push_back({&r_c, 5});
    for (const auto& r_c : rSweep.mTetrahedra)
        cells.push_back({&r_c, 4});
    using Tri = std::array<int, 3>;
    static const std::vector<Tri> k_hex = {{0, 1, 2}, {0, 2, 3}, {4, 5, 6}, {4, 6, 7},
                                           {0, 1, 5}, {0, 5, 4}, {1, 2, 6}, {1, 6, 5},
                                           {2, 3, 7}, {2, 7, 6}, {3, 0, 4}, {3, 4, 7}};
    static const std::vector<Tri> k_wedge = {{0, 1, 2}, {3, 4, 5}, {0, 1, 4}, {0, 4, 3},
                                             {1, 2, 5}, {1, 5, 4}, {2, 0, 3}, {2, 3, 5}};
    static const std::vector<Tri> k_pyramid = {{0, 1, 2}, {0, 2, 3}, {0, 1, 4},
                                               {1, 2, 4}, {2, 3, 4}, {3, 0, 4}};
    static const std::vector<Tri> k_tet = {{0, 1, 2}, {0, 1, 3}, {1, 2, 3}, {2, 0, 3}};
    const auto faces_of = [&](int Kind) -> const std::vector<Tri>& {
        return Kind == 8 ? k_hex : Kind == 6 ? k_wedge : Kind == 5 ? k_pyramid : k_tet;
    };
    const auto pt = [&](std::int64_t I) { return rSweep.mPoints.data() + 3 * I; };
    std::vector<std::vector<std::size_t>> hits(cells.size());
    parallel_for(
        cells.size(),
        [&](std::size_t C) {
            const detail::LayerSweepCell& r_c = *cells[C].pCell;
            const int kind = cells[C].mKind;
            const auto nn = static_cast<std::size_t>(kind);
            Vec3 lo{std::numeric_limits<double>::infinity(),
                    std::numeric_limits<double>::infinity(),
                    std::numeric_limits<double>::infinity()};
            Vec3 hi{-lo[0], -lo[1], -lo[2]};
            Vec3 mid{0.0, 0.0, 0.0};
            for (std::size_t k = 0; k < nn; ++k) {
                const double* x = pt(r_c.mNodes[k]);
                for (std::size_t d = 0; d < 3; ++d) {
                    lo[d] = std::min(lo[d], x[d]);
                    hi[d] = std::max(hi[d], x[d]);
                    mid[d] += x[d] / double(nn);
                }
            }
            const auto shares = [&](std::size_t U) {
                for (std::size_t a = 0; a < nn; ++a)
                    for (std::size_t b = 0; b < 3; ++b)
                        if (rSweep.mOrigin[static_cast<std::size_t>(r_c.mNodes[a])] ==
                            rSweep.mOrigin[static_cast<std::size_t>(soup.mVertices[U][b])])
                            return true;
                return false;
            };
            // Inside the cell: on no face's far side from its centroid (the
            // cells are valid, so nearly convex).
            // The faces are tried from the one that last kept a point out: it
            // mostly keeps the next one out too.
            const std::vector<Tri>& r_faces = faces_of(kind);
            std::array<double, 12> s_mid{};
            bool have_mid = false;
            std::size_t first_face = 0;
            const auto inside = [&](const double* pP) {
                const auto side = [&](std::size_t F, const double* pX) {
                    const Tri& r_f = r_faces[F];
                    return detail::orient3d(pt(r_c.mNodes[static_cast<std::size_t>(r_f[0])]),
                                            pt(r_c.mNodes[static_cast<std::size_t>(r_f[1])]),
                                            pt(r_c.mNodes[static_cast<std::size_t>(r_f[2])]), pX);
                };
                if (!have_mid)
                    for (std::size_t f = 0; f < r_faces.size(); ++f)
                        s_mid[f] = side(f, mid.data());
                have_mid = true;
                for (std::size_t n = 0; n < r_faces.size(); ++n) {
                    const std::size_t f = (first_face + n) % r_faces.size();
                    const double s_p = side(f, pP);
                    if ((s_mid[f] > 0.0 && s_p < 0.0) || (s_mid[f] < 0.0 && s_p > 0.0)) {
                        first_face = f;
                        return false;
                    }
                }
                return true;
            };
            // Each face's box: a triangle whose box is strictly apart from a
            // face's cannot meet it, and tri_tri_intersect is exact, so the
            // test below skips only pairs it would have answered false.
            std::array<Vec3, 12> face_lo{};
            std::array<Vec3, 12> face_hi{};
            for (std::size_t f = 0; f < r_faces.size(); ++f)
                for (std::size_t d = 0; d < 3; ++d) {
                    const double* a = pt(r_c.mNodes[static_cast<std::size_t>(r_faces[f][0])]);
                    const double* b = pt(r_c.mNodes[static_cast<std::size_t>(r_faces[f][1])]);
                    const double* c = pt(r_c.mNodes[static_cast<std::size_t>(r_faces[f][2])]);
                    face_lo[f][d] = std::min({a[d], b[d], c[d]});
                    face_hi[f][d] = std::max({a[d], b[d], c[d]});
                }
            static thread_local std::vector<std::int32_t> stack;
            stack.assign(1, 0);
            while (!stack.empty()) {
                const auto n = static_cast<std::size_t>(stack.back());
                stack.pop_back();
                const detail::TriBvhNode& r_n = tree.mNodes[n];
                bool apart = false;
                for (std::size_t d = 0; d < 3 && !apart; ++d)
                    apart = r_n.mHi[d] < lo[d] || r_n.mLo[d] > hi[d];
                if (apart)
                    continue;
                if (r_n.mRight >= 0) {
                    stack.push_back(r_n.mRight);
                    stack.push_back(static_cast<std::int32_t>(n + 1));
                    continue;
                }
                for (std::int32_t i = 0; i < r_n.mCount; ++i) {
                    const auto u = static_cast<std::size_t>(
                        tree.mOrder[static_cast<std::size_t>(r_n.mBegin + i)]);
                    if (shares(u))
                        continue;
                    const double* d0 = soup.mCorners[3 * u].data();
                    const double* d1 = soup.mCorners[3 * u + 1].data();
                    const double* d2 = soup.mCorners[3 * u + 2].data();
                    bool meets = inside(d0);
                    Vec3 tri_lo{};
                    Vec3 tri_hi{};
                    for (std::size_t d = 0; d < 3; ++d) {
                        tri_lo[d] = std::min({d0[d], d1[d], d2[d]});
                        tri_hi[d] = std::max({d0[d], d1[d], d2[d]});
                    }
                    for (std::size_t f = 0; f < r_faces.size() && !meets; ++f) {
                        const Tri& r_f = r_faces[f];
                        bool apart_f = false;
                        for (std::size_t d = 0; d < 3 && !apart_f; ++d)
                            apart_f = face_hi[f][d] < tri_lo[d] || face_lo[f][d] > tri_hi[d];
                        if (apart_f)
                            continue;
                        meets = detail::tri_tri_intersect(
                            pt(r_c.mNodes[static_cast<std::size_t>(r_f[0])]),
                            pt(r_c.mNodes[static_cast<std::size_t>(r_f[1])]),
                            pt(r_c.mNodes[static_cast<std::size_t>(r_f[2])]), d0, d1, d2);
                    }
                    if (meets)
                        hits[C].push_back(u);
                }
            }
        },
        16);
    std::int64_t count = 0;
    for (std::size_t c = 0; c < cells.size(); ++c)
        for (const std::size_t u : hits[c]) {
            ++count;
            const detail::LayerSweepCell& r_c = *cells[c].pCell;
            for (int k = 0; k < cells[c].mKind; ++k)
                rBad[static_cast<std::size_t>(rSweep.mOrigin[static_cast<std::size_t>(
                    r_c.mNodes[static_cast<std::size_t>(k)])])] = 1;
            if (is_cap[u])
                for (std::size_t k = 0; k < 3; ++k)
                    rBad[static_cast<std::size_t>(
                        rSweep.mOrigin[static_cast<std::size_t>(soup.mVertices[u][k])])] = 1;
        }
    return count;
}

}  // namespace

BoundaryLayerResult boundary_layer(const Mesh& rSurface, const BoundaryLayerOptions& rOptions) {
    if (detail::boundary_layer_is_curved(rSurface))
        return detail::boundary_layer_curved(rSurface, rOptions);
    const BoundaryLayerOptions& o = rOptions;
    if (!(std::isfinite(o.mFirstHeight) && o.mFirstHeight > 0.0))
        bl_fail("first_height must be positive and finite");
    if (!(std::isfinite(o.mGrowth) && o.mGrowth >= 1.0 && o.mGrowth <= 10.0))
        bl_fail("growth must be between 1 and 10");
    if (o.mNumLayers < 1 || o.mNumLayers > 1000)
        bl_fail("num_layers must be between 1 and 1000");
    if (!(o.mCollisionFraction > 0.0 && o.mCollisionFraction <= 1.0))
        bl_fail("collision_fraction must be in (0, 1]");
    if (o.mSmoothIterations < 0 || o.mSmoothIterations > 1000)
        bl_fail("smooth_iterations must be between 0 and 1000");
    if (o.mMaxShrink < 0 || o.mMaxShrink > 60)
        bl_fail("max_shrink must be between 0 and 60");
    if (o.mCollapse != BoundaryLayerCollapse::Points &&
        o.mCollapse != BoundaryLayerCollapse::Layers)
        bl_fail("collapse must be points or layers");
    if (o.mNormalSmoothIterations < 0 || o.mNormalSmoothIterations > 1000)
        bl_fail("normal_smooth_iterations must be between 0 and 1000");
    const std::size_t np = rSurface.NumPoints();
    const NDArray& r_pts = rSurface.Points();
    if (np > 0 && (r_pts.Ndim() != 2 || r_pts.Shape()[1] != 3))
        bl_fail("the surface's points must be three-dimensional");
    std::vector<double> x(3 * np);
    for (std::size_t i = 0; i < 3 * np; ++i)
        x[i] = detail::read_double(r_pts, i);
    const auto point = [&](std::int64_t P) {
        const auto i = static_cast<std::size_t>(P);
        return Vec3{x[3 * i], x[3 * i + 1], x[3 * i + 2]};
    };

    // The faces, and where each comes from.
    std::vector<std::array<std::int64_t, 4>> faces;
    std::vector<std::array<std::size_t, 2>> source;  // (block, cell)
    std::vector<char> face_block(rSurface.NumCellBlocks(), 0);
    for (std::size_t b = 0; b < rSurface.NumCellBlocks(); ++b) {
        const auto cells = rSurface.Cells(b);
        const std::string& type(cells.Type());
        if (type.starts_with("line") || type == "vertex")
            continue;
        if ((type != "triangle" && type != "quad") || cells.IsRagged())
            bl_fail("a '" + type + "' block: layers grow from triangles and quads, linear or " +
                    "quadratic (linearize or extract_surface first)");
        face_block[b] = 1;
        const std::size_t k = type == "triangle" ? 3 : 4;
        for (std::size_t c = 0; c < cells.NumCells(); ++c) {
            std::array<std::int64_t, 4> f{-1, -1, -1, -1};
            for (std::size_t i = 0; i < k; ++i) {
                f[i] = detail::read_int(cells.Conn(), k * c + i);
                if (f[i] < 0 || static_cast<std::size_t>(f[i]) >= np)
                    bl_fail("a face names a point out of range");
            }
            faces.push_back(f);
            source.push_back({b, c});
        }
    }
    if (faces.empty())
        bl_fail("the surface has no triangle or quad");
    const std::size_t nf = faces.size();
    const auto corners = [&](std::size_t F) { return faces[F][3] >= 0 ? 4 : 3; };
    // Manifold and consistently oriented.
    {
        detail::EdgeUseTable<std::int64_t> uses;
        for (std::size_t f = 0; f < nf; ++f)
            for (int i = 0; i < corners(f); ++i) {
                const std::int64_t a = faces[f][static_cast<std::size_t>(i)];
                const std::int64_t b = faces[f][static_cast<std::size_t>((i + 1) % corners(f))];
                uses.Add(a, b, static_cast<std::int64_t>(f));
            }
        uses.Build();
        for (std::size_t e = 0; e < uses.NumEdges(); ++e) {
            const std::size_t count = uses.Count(e);
            const std::string name =
                "(" + std::to_string(uses.Lo(e)) + ", " + std::to_string(uses.Hi(e)) + ")";
            if (count > 2)
                bl_fail("edge " + name + " is used by more than two faces");
            if (count == 2 && uses.At(e, 0).mForward == uses.At(e, 1).mForward)
                bl_fail("the faces at edge " + name + " disagree on its direction (orient them)");
        }
    }
    // Each point's most normal normal (Aubry and Löhner 2009), smoothed
    // (6.9.1), and its stretch: detail/offset_normals, shared with
    // offset_surface.
    detail::OffsetNormals normals =
        detail::offset_normals(x, faces, o.mReverse ? -1.0 : 1.0, o.mNormalSmoothIterations);
    const std::vector<Vec3>& dir = normals.mDirections;
    const std::vector<double>& stretch = normals.mStretch;
    const std::vector<char>& used = normals.mUsed;
    const std::vector<char>& not_visible = normals.mNotVisible;
    std::vector<double> sigma(np, 0.0);
    for (std::size_t p = 0; p < np; ++p)
        sigma[p] = stretch[p] > 0.0 ? 1.0 : 0.0;
    // The levels' offsets, before each point's own fraction and stretch.
    const auto nl = static_cast<std::size_t>(o.mNumLayers);
    std::vector<double> level(nl);
    {
        double h = o.mFirstHeight, s = 0.0;
        for (std::size_t k = 0; k < nl; ++k) {
            s += h;
            level[k] = s;
            h *= o.mGrowth;
        }
    }
    const double total = level.back();
    // Collisions: a ray along each point's direction against the surface.
    detail::TriangleSoup soup;
    soup.mPoints.resize(np);
    for (std::size_t i = 0; i < np; ++i)
        soup.mPoints[i] = point(static_cast<std::int64_t>(i));
    for (std::size_t f = 0; f < nf; ++f) {
        const auto& r_f = faces[f];
        const auto tri = [&](std::int64_t A, std::int64_t B, std::int64_t C) {
            soup.mVertices.push_back({A, B, C});
            soup.mCorners.push_back(point(A));
            soup.mCorners.push_back(point(B));
            soup.mCorners.push_back(point(C));
            soup.mSourceCell.push_back(static_cast<std::int64_t>(f));
        };
        tri(r_f[0], r_f[1], r_f[2]);
        if (r_f[3] >= 0)
            tri(r_f[0], r_f[2], r_f[3]);
    }
    const detail::TriBvh tree = detail::build_tri_bvh(soup);
    parallel_for(
        np,
        [&](std::size_t P) {
            if (!(sigma[P] > 0.0))
                return;
            double shortest = std::numeric_limits<double>::infinity();
            for (const std::int64_t q : normals.Neighbours(P))
                shortest = std::min(shortest, detail::vec3_norm(detail::vec3_sub(
                                                  point(q), point(static_cast<std::int64_t>(P)))));
            const double want = total * stretch[P];
            const detail::TriRayHit hit =
                detail::tri_bvh_ray(tree, point(static_cast<std::int64_t>(P)), dir[P],
                                    1e-6 * shortest, want / o.mCollisionFraction);
            if (hit.mTriangle >= 0)
                sigma[P] = std::min(1.0, o.mCollisionFraction * hit.mT / want);
        },
        64);
    // Tapered: each fraction at most the mean of itself and its neighbours'.
    for (int it = 0; it < o.mSmoothIterations; ++it) {
        std::vector<double> next = sigma;
        for (std::size_t p = 0; p < np; ++p) {
            const auto pnbrs = normals.Neighbours(p);
            if (!used[p] || pnbrs.empty())
                continue;
            double mean = 0.0;
            for (const std::int64_t q : pnbrs)
                mean += sigma[static_cast<std::size_t>(q)];
            mean /= double(pnbrs.size());
            next[p] = std::min(sigma[p], 0.5 * (sigma[p] + mean));
        }
        sigma = std::move(next);
    }
    // Sweep, judge, shrink the points of the cells that fold, and again.
    detail::LayerSweepInput in;
    in.pPoints = x.data();
    in.mNumPoints = static_cast<std::int64_t>(np);
    // The sweep orients a cell by its face's normal: against it, each face
    // runs the other way.
    in.mFaces = faces;
    if (o.mReverse)
        for (auto& r_f : in.mFaces) {
            if (r_f[3] >= 0)
                std::swap(r_f[1], r_f[3]);
            else
                std::swap(r_f[1], r_f[2]);
        }
    in.mLayers = o.mNumLayers;
    in.mDirections.resize(3 * np);
    for (std::size_t p = 0; p < np; ++p)
        for (std::size_t c = 0; c < 3; ++c)
            in.mDirections[3 * p + c] = dir[p][c];
    std::vector<int> halvings(np, 0);
    // With Layers, the layers each point grows (6.9.1).
    std::vector<std::size_t> grown(np, nl);
    const bool by_layers = o.mCollapse == BoundaryLayerCollapse::Layers;
    detail::LayerSweepResult sweep;
    double min_sj = std::numeric_limits<double>::infinity();
    std::int64_t front_crossings = 0;
    const int max_rounds = std::max(64 * (o.mMaxShrink + 2), by_layers ? 4 * o.mNumLayers + 64 : 0);
    for (int round = 0;; ++round) {
        in.mOffsets.assign(np * nl, 0.0);
        for (std::size_t p = 0; p < np; ++p)
            if (sigma[p] > 0.0 && grown[p] > 0)
                for (std::size_t k = 0; k < nl; ++k)
                    in.mOffsets[p * nl + k] =
                        sigma[p] * stretch[p] * level[std::min(k, grown[p] - 1)];
        sweep = detail::layer_sweep(in);
        std::vector<char> bad_point(np, 0);
        bool bad = false;
        min_sj = std::numeric_limits<double>::infinity();
        const auto judge = [&](const std::vector<detail::LayerSweepCell>& rCells, int Kind) {
            for (const auto& r_c : rCells) {
                const double sj =
                    detail::layer_cell_scaled_jacobian(sweep.mPoints.data(), r_c, Kind);
                min_sj = std::min(min_sj, sj);
                if (sj > kBlMinJacobian)
                    continue;
                bad = true;
                for (int i = 0; i < Kind; ++i)
                    bad_point[static_cast<std::size_t>(sweep.mOrigin[static_cast<std::size_t>(
                        r_c.mNodes[static_cast<std::size_t>(i)])])] = 1;
            }
        };
        judge(sweep.mHexahedra, 8);
        judge(sweep.mWedges, 6);
        judge(sweep.mPyramids, 5);
        judge(sweep.mTetrahedra, 4);
        if (!bad && o.mFrontCheck) {
            const std::int64_t crossings = bl_front_crossings(sweep, bad_point);
            front_crossings += crossings;
            bad = crossings > 0;
        }
        if (!bad)
            break;
        if (round > max_rounds)
            throw std::logic_error(std::string(kBoundaryLayerPrefix) +
                                   "internal error: the layers do not settle");
        for (std::size_t p = 0; p < np; ++p) {
            if (!bad_point[p] || !(sigma[p] > 0.0) || grown[p] == 0)
                continue;
            if (by_layers) {
                if (--grown[p] == 0)
                    sigma[p] = 0.0;
            } else if (halvings[p] < o.mMaxShrink) {
                sigma[p] *= 0.5;
                ++halvings[p];
            } else {
                sigma[p] = 0.0;
            }
        }
    }

    // The mesh: the cells, then the wall and the cap.
    BoundaryLayerResult result;
    const auto warn = [&](const std::string& rMsg) {
        log::warn("boundary_layer: {}", rMsg);
        result.mWarnings.push_back(rMsg);
    };
    Mesh& r_m = result.mMesh;
    const std::size_t nout = sweep.mOrigin.size();
    NDArray pts = NDArray::Uninit(DType::Float64, {nout, std::size_t{3}});
    std::copy(sweep.mPoints.begin(), sweep.mPoints.end(), pts.As<double>());
    r_m.AssignPoints(std::move(pts));
    struct Block {
        const char* pType;
        const std::vector<detail::LayerSweepCell>* pCells;
        std::size_t mNodes;
        int mRole;  // 3 cells, 0 wall, 1 cap
    };
    const std::vector<Block> blocks = {
        {"wedge", &sweep.mWedges, 6, 3},           {"hexahedron", &sweep.mHexahedra, 8, 3},
        {"pyramid", &sweep.mPyramids, 5, 3},       {"tetra", &sweep.mTetrahedra, 4, 3},
        {"triangle", &sweep.mWallTriangles, 3, 0}, {"quad", &sweep.mWallQuads, 4, 0},
        {"triangle", &sweep.mCapTriangles, 3, 1},  {"quad", &sweep.mCapQuads, 4, 1}};
    std::vector<const Block*> written;
    std::vector<std::int64_t> wall_ids, cap_ids, cell_ids;
    const auto ids_of = [&](int Role) -> std::vector<std::int64_t>& {
        return Role == 3 ? cell_ids : Role == 0 ? wall_ids : cap_ids;
    };
    for (const int role : {3, 0, 1}) {
        std::size_t count = 0;
        for (const Block& r_b : blocks)
            count += r_b.mRole == role ? r_b.pCells->size() : 0;
        ids_of(role).reserve(count);
    }
    std::int64_t global = 0;
    for (const Block& r_b : blocks) {
        if (r_b.pCells->empty())
            continue;
        NDArray conn = NDArray::Uninit(DType::Int64, {r_b.pCells->size(), r_b.mNodes});
        std::int64_t* pc = conn.As<std::int64_t>();
        for (std::size_t c = 0; c < r_b.pCells->size(); ++c) {
            for (std::size_t k = 0; k < r_b.mNodes; ++k)
                pc[r_b.mNodes * c + k] = (*r_b.pCells)[c].mNodes[k];
            ids_of(r_b.mRole).push_back(global++);
        }
        r_m.AddCellBlock(r_b.pType, std::move(conn));
        written.push_back(&r_b);
    }
    // The layer of every cell and face.
    {
        std::vector<NDArray> arrays;
        for (const Block* p_b : written) {
            NDArray a = NDArray::Uninit(DType::Int32, {p_b->pCells->size()});
            for (std::size_t c = 0; c < p_b->pCells->size(); ++c)
                a.As<std::int32_t>()[c] = (*p_b->pCells)[c].mLayer;
            arrays.push_back(std::move(a));
        }
        r_m.AddCellData(kBoundaryLayerName, std::move(arrays));
    }
    // The surface's own cell data, carried from each face to what grew from it.
    for (const std::string& name : rSurface.CellDataNames()) {
        if (name == kBoundaryLayerName)
            continue;
        const NDArray* p_first = nullptr;
        bool ok = true;
        for (std::size_t b = 0; b < rSurface.NumCellBlocks() && ok; ++b) {
            if (!face_block[b])
                continue;
            const NDArray& r_a = rSurface.CellData(name, b);
            if (!p_first)
                p_first = &r_a;
            else if (r_a.Dtype() != p_first->Dtype() ||
                     bl_row_bytes(r_a) != bl_row_bytes(*p_first) || r_a.Ndim() != p_first->Ndim())
                ok = false;
        }
        if (!p_first || !ok) {
            warn("cell data '" + name + "' differs between the surface's blocks and is dropped");
            continue;
        }
        // One array of every face's rows, then gathered per written block.
        std::vector<std::size_t> shape = p_first->Shape();
        shape[0] = nf;
        NDArray all = NDArray::Uninit(p_first->Dtype(), shape);
        const std::size_t row = bl_row_bytes(*p_first);
        for (std::size_t f = 0; f < nf; ++f)
            std::memcpy(all.Data() + f * row,
                        rSurface.CellData(name, source[f][0]).Data() + source[f][1] * row, row);
        std::vector<NDArray> arrays;
        for (const Block* p_b : written) {
            std::vector<std::int64_t> from(p_b->pCells->size());
            for (std::size_t c = 0; c < from.size(); ++c)
                from[c] = (*p_b->pCells)[c].mFace;
            arrays.push_back(bl_gather(all, from));
        }
        r_m.AddCellData(name, std::move(arrays));
    }
    for (const std::string& name : rSurface.PointDataNames())
        r_m.AddPointData(name, bl_gather(rSurface.PointData(name), sweep.mOrigin));
    for (const std::string& name : rSurface.FieldDataNames())
        r_m.AddFieldData(name, detail::data_owned_copy(rSurface.FieldData(name)));
    const auto column = [](const std::vector<std::int64_t>& rV) {
        NDArray a = NDArray::Uninit(DType::Int64, {rV.size()});
        std::copy(rV.begin(), rV.end(), a.As<std::int64_t>());
        return a;
    };
    // The surface's regions: a Cell region holds what grew from its faces
    // (cells, wall and cap), a Point region every copy of its points.
    {
        std::vector<std::int64_t> block_start(rSurface.NumCellBlocks() + 1, 0);
        for (std::size_t b = 0; b < rSurface.NumCellBlocks(); ++b)
            block_start[b + 1] =
                block_start[b] + static_cast<std::int64_t>(rSurface.Cells(b).NumCells());
        std::vector<std::int64_t> face_of_global(static_cast<std::size_t>(block_start.back()), -1);
        for (std::size_t f = 0; f < nf; ++f)
            face_of_global[static_cast<std::size_t>(block_start[source[f][0]]) + source[f][1]] =
                static_cast<std::int64_t>(f);
        std::size_t dropped = 0;
        std::vector<std::int64_t> entries;
        for (std::size_t i = 0; i < rSurface.NumRegions(); ++i) {
            const Region& r_r = rSurface.Region(i);
            const NDArray& r_e = r_r.mEntries;
            entries.clear();
            if (r_r.mKind == RegionKind::Cell) {
                std::vector<char> in_region(nf, 0);
                for (std::size_t k = 0; k < r_r.NumEntries(); ++k) {
                    const std::int64_t g = detail::read_int(r_e, k);
                    if (g >= 0 && static_cast<std::size_t>(g) < face_of_global.size() &&
                        face_of_global[static_cast<std::size_t>(g)] >= 0)
                        in_region[static_cast<std::size_t>(
                            face_of_global[static_cast<std::size_t>(g)])] = 1;
                }
                std::int64_t id = 0;
                for (const Block* p_b : written)
                    for (const auto& r_c : *p_b->pCells) {
                        if (in_region[static_cast<std::size_t>(r_c.mFace)])
                            entries.push_back(id);
                        ++id;
                    }
            } else if (r_r.mKind == RegionKind::Point) {
                std::vector<char> in_region(np, 0);
                for (std::size_t k = 0; k < r_r.NumEntries(); ++k) {
                    const std::int64_t q = detail::read_int(r_e, k);
                    if (q >= 0 && static_cast<std::size_t>(q) < np)
                        in_region[static_cast<std::size_t>(q)] = 1;
                }
                for (std::size_t q = 0; q < nout; ++q)
                    if (in_region[static_cast<std::size_t>(sweep.mOrigin[q])])
                        entries.push_back(static_cast<std::int64_t>(q));
            } else {
                ++dropped;
                continue;
            }
            r_m.AddRegion(Region(r_r.mName, r_r.mKind,
                                 r_r.mKind == RegionKind::Cell ? -1 : r_r.mDim, r_r.mTag,
                                 column(entries)));
        }
        if (dropped > 0)
            warn(std::to_string(dropped) + " side region(s) of the surface are dropped");
    }
    r_m.AddRegion(Region(kBoundaryLayerCells, RegionKind::Cell, 3, -1, column(cell_ids)));
    r_m.AddRegion(Region(kBoundaryLayerWall, RegionKind::Cell, 2, -1, column(wall_ids)));
    r_m.AddRegion(Region(kBoundaryLayerCap, RegionKind::Cell, 2, -1, column(cap_ids)));

    // The report.
    result.mNumWedges = static_cast<std::int64_t>(sweep.mWedges.size());
    result.mNumHexahedra = static_cast<std::int64_t>(sweep.mHexahedra.size());
    result.mNumPyramids = static_cast<std::int64_t>(sweep.mPyramids.size());
    result.mNumTetrahedra = static_cast<std::int64_t>(sweep.mTetrahedra.size());
    result.mNumCells =
        result.mNumWedges + result.mNumHexahedra + result.mNumPyramids + result.mNumTetrahedra;
    result.mMinScaledJacobian = result.mNumCells > 0 ? min_sj : 0.0;
    result.mMinThickness = std::numeric_limits<double>::infinity();
    result.mMaxThickness = 0.0;
    for (std::size_t p = 0; p < np; ++p) {
        if (!used[p])
            continue;
        const bool fewer = grown[p] < nl && grown[p] > 0 && sigma[p] > 0.0;
        result.mNumShrunk += sigma[p] < 1.0 || grown[p] < nl ? 1 : 0;
        result.mNumCollapsed += sigma[p] > 0.0 && grown[p] > 0 ? 0 : 1;
        result.mNumNotVisible += not_visible[p] ? 1 : 0;
        result.mNumFewerLayers += fewer ? 1 : 0;
        const double thick = grown[p] > 0 ? sigma[p] * level[grown[p] - 1] : 0.0;
        result.mMinThickness = std::min(result.mMinThickness, thick);
        result.mMaxThickness = std::max(result.mMaxThickness, thick);
    }
    result.mNumFrontCrossings = front_crossings;
    if (!std::isfinite(result.mMinThickness))
        result.mMinThickness = 0.0;
    {
        detail::EdgeUseTable<std::int64_t> uses;
        std::int64_t cap_face = 0;
        for (const auto* p_cap : {&sweep.mCapTriangles, &sweep.mCapQuads})
            for (const auto& r_c : *p_cap) {
                const int k = r_c.mNodes[3] >= 0 ? 4 : 3;
                for (int i = 0; i < k; ++i) {
                    const std::int64_t a = r_c.mNodes[static_cast<std::size_t>(i)];
                    const std::int64_t b = r_c.mNodes[static_cast<std::size_t>((i + 1) % k)];
                    uses.Add(a, b, cap_face);
                }
                ++cap_face;
            }
        uses.Build();
        result.mCapClosed = uses.NumEdges() > 0;
        for (std::size_t e = 0; e < uses.NumEdges(); ++e)
            if (uses.Count(e) != 2)
                result.mCapClosed = false;
    }
    if (result.mNumFrontCrossings > 0)
        log::debug("boundary_layer: {} crossings of the last layer's faces given way to",
                   result.mNumFrontCrossings);
    if (result.mNumFewerLayers > 0)
        warn(std::to_string(result.mNumFewerLayers) +
             " points grow fewer layers than asked (their top layers would fold or cross)");
    if (result.mNumCollapsed > 0)
        warn(std::to_string(result.mNumCollapsed) +
             " points do not grow (their layers would fold or no direction sees all their "
             "faces); their cells are pyramids and tetrahedra");
    return result;
}

}  // namespace meshioplusplus
