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
// mesh_cad_surface and triangulate_polygon_2d: see operations/mesh_cad.hpp
// for the contract and doc/mesh_cad.md for the algorithm. Anonymous-namespace
// helpers are prefixed `mcad_` (the amalgamation concatenates every
// translation unit into one).

// System includes
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <functional>
#include <initializer_list>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

// Project includes
#include "../detail/cdt2d.hpp"
#include "../detail/union_find.hpp"
#include "../detail/math_utils.hpp"
#include "../detail/curved_triangle.hpp"
#include "../detail/curved_quad.hpp"
#include "../detail/curved_untangle.hpp"
#include "../detail/edge_sampler.hpp"
#include "../detail/geometry_utils.hpp"
#include "../detail/json_value.hpp"
#include "../detail/mesh_cad_reparam.hpp"
#include "../detail/mesh_cad_size.hpp"
#include "../detail/quad_recombine.hpp"
#include "mesh_cad_testing.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/operations/hessian.hpp"
#include "meshioplusplus/operations/mesh_cad.hpp"
#include "meshioplusplus/parallel.hpp"
#include "meshioplusplus/region.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/detail/geometry.hpp"

#include "mesh_cad_internal.hpp"

namespace meshioplusplus::detail::mcad_detail {

void mcad_mesh_face(McadFace& rF, const BrepFace& rBrepFace, const std::vector<McadUse>& rUses,
                    const std::vector<std::optional<detail::TrimTrace>>& rTraces,
                    const std::vector<Vec3>& rBoundary, const MeshCadSurfaceOptions& rO,
                    const McadQuality& rQ, detail::McadCoarseMesh* pSnapshot,
                    const detail::McadDisc* pDisc) {
    MeshCadFaceRecord& r_rec = rF.mRecord;
    const auto fail = [&](MeshCadFaceStatus S, const std::string& rWhy) {
        r_rec.mStatus = S;
        r_rec.mReason = rWhy;
        rF.mTriangles.clear();
        rF.mInterior.clear();
        rF.mAsks.clear();
        rF.mLopAsks.clear();
        rF.mLopped.clear();
        rF.mCurvedEdges.clear();
        rF.mCurvedCentre.clear();
        rF.mCurvedNormal.clear();
        rF.mHighOrder.clear();
        rF.mHighOrderUv.clear();
        rF.mCurvedCornerUv.clear();
        rF.mTriOwner.clear();
    };
    for (const auto& r_loop : rF.mLoops)
        for (const std::size_t u : r_loop)
            if (rUses[u].mFail != MeshCadFaceStatus::Ok)
                return fail(rUses[u].mFail, rUses[u].mWhy);
    const double h = rO.mTargetSize;
    rF.mPoleRingsPlaced = false;
    rF.mCollapsed = false;
    rF.mStraightCorner = false;
    rF.mFolded = false;

    McadPlane pl_built = mcad_face_plane(rF, rUses, rTraces);
    if (pDisc && pl_built.mTotal >= 3 && !mcad_disc_plane(pl_built, *pDisc))
        return fail(MeshCadFaceStatus::Other, "a loop sample is not in its coarse mesh");
    const McadPlane& pl = pl_built;
    if (pl.mTotal < 3)
        return fail(MeshCadFaceStatus::Empty, "its loops have fewer than three points");
    if (!pl.mInRange)
        return fail(MeshCadFaceStatus::Unsupported,
                    "its parameters lie outside the range the exact predicates hold in");
    {
        // The surface exists on its knot range only: past it the patch is
        // evaluated clamped, so a trim that leaves the range by more than a
        // thousandth of it would put points off the face.
        const auto& r_box = rF.pSurface->Box();
        const double du = 1e-3 * (r_box[1] - r_box[0]);
        const double dv = 1e-3 * (r_box[3] - r_box[2]);
        for (const auto& r_poly : pl.mLoops)
            for (const McadEntry& r_e : r_poly)
                if (static_cast<std::int64_t>(rUses[r_e.mUse].mFace) == r_rec.mFace &&
                    !(r_e.mUv[0] >= r_box[0] - du && r_e.mUv[0] <= r_box[1] + du &&
                      r_e.mUv[1] >= r_box[2] - dv && r_e.mUv[1] <= r_box[3] + dv))
                    return fail(MeshCadFaceStatus::Unsupported,
                                "its trims leave its surface's parameter range");
    }
    const auto& loops = pl.mLoops;
    const auto& jac = pl.mJac;
    const double l11 = pl.mL11;
    const double l12 = pl.mL12;
    const double l22 = pl.mL22;
    const double* xlo = pl.mXlo;
    const double* xhi = pl.mXhi;
    const detail::BrepSurfaceEval& r_s = *rF.pSurface;
    // The surface at a point of the plane, and its derivatives along the
    // plane's coordinates before L: in the parameters, or, in a flattening
    // (6.4.4), through the coarse triangle holding the point to its owner's
    // parameters, the derivatives by the chain rule. False when a flattening
    // has no triangle there (the nearest one's clamped values are used).
    const auto surface_x = [&](const detail::Cdt2d::Vec2& rX, double* pX, double* pSu,
                               double* pSv) {
        const Vec2 q = pl.ToUv(rX);
        if (!pl.pDisc) {
            r_s.Eval(q[0], q[1], pX, pSu, pSv);
            return true;
        }
        const detail::McadDisc::Hit hit = pl.pDisc->Locate(q);
        Vec3 su{}, sv{};
        pl.pDisc->mSurfaces[static_cast<std::size_t>(hit.mOwner)]->Eval(
            hit.mUv[0], hit.mUv[1], pX, pSu ? su.data() : nullptr, pSv ? sv.data() : nullptr);
        if (pSu && pSv)
            for (std::size_t k = 0; k < 3; ++k) {
                pSu[k] = su[k] * hit.mD[0] + sv[k] * hit.mD[2];
                pSv[k] = su[k] * hit.mD[1] + sv[k] * hit.mD[3];
            }
        return hit.mInside;
    };
    // The surface and parameters at a point of the plane (its owner's, in a
    // flattening).
    const auto params_x =
        [&](const detail::Cdt2d::Vec2& rX) -> std::pair<const detail::BrepSurfaceEval*, Vec2> {
        const Vec2 q = pl.ToUv(rX);
        if (!pl.pDisc)
            return {&r_s, q};
        const detail::McadDisc::Hit hit = pl.pDisc->Locate(q);
        return {pl.pDisc->mSurfaces[static_cast<std::size_t>(hit.mOwner)], hit.mUv};
    };
    detail::Cdt2d cdt(xlo[0], xlo[1], xhi[0], xhi[1]);
    // A varying metric (6.4.1): Lawson's flips decide in the surface's own
    // metric at each edge, the first fundamental form in the plane's
    // coordinates, (J L^-1)^T (J L^-1); the size is a scale the in-circle
    // test does not see. A flattening (6.4.4) is meshed in its mean metric:
    // it is close to conformal, which an in-circle test does not see either.
    // A metric source (6.10.2) composes with the surface as (J L^-1)^T M
    // (J L^-1), the same tests taking it unchanged.
    const bool varying =
        (rO.mMetric == MeshCadMetric::Varying || rQ.pMetric) && !rF.mMeanMetric && !pl.pDisc;
    // The metric source at a point, its sizes clamped to the local size;
    // and its square root, which maps the surface to the metric's space.
    const auto metric_at = [&](const Vec3& rX, std::array<double, 9>* pRoot) {
        std::array<double, 9> m{};
        rQ.pMetric->At(rX, rQ.pSize ? rQ.pSize->At(rX) : h, m, pRoot);
        return m;
    };
    if (varying)
        cdt.SetMetric([&](const detail::Cdt2d::Vec2& rX) {
            const Vec2 uv = pl.ToUv(rX);
            Vec3 x{}, su{}, sv{};
            r_s.Eval(uv[0], uv[1], x.data(), su.data(), sv.data());
            Vec3 c1{}, c2{};
            for (std::size_t k = 0; k < 3; ++k) {
                c1[k] = su[k] / l11;
                c2[k] = sv[k] / l22 - su[k] * l12 / (l11 * l22);
            }
            if (rQ.pMetric) {
                const std::array<double, 9> m = metric_at(x, nullptr);
                const Vec3 m1{m[0] * c1[0] + m[1] * c1[1] + m[2] * c1[2],
                              m[3] * c1[0] + m[4] * c1[1] + m[5] * c1[2],
                              m[6] * c1[0] + m[7] * c1[1] + m[8] * c1[2]};
                const Vec3 m2{m[0] * c2[0] + m[1] * c2[1] + m[2] * c2[2],
                              m[3] * c2[0] + m[4] * c2[1] + m[5] * c2[2],
                              m[6] * c2[0] + m[7] * c2[1] + m[8] * c2[2]};
                return std::array<double, 3>{c1[0] * m1[0] + c1[1] * m1[1] + c1[2] * m1[2],
                                             c1[0] * m2[0] + c1[1] * m2[1] + c1[2] * m2[2],
                                             c2[0] * m2[0] + c2[1] * m2[1] + c2[2] * m2[2]};
            }
            return std::array<double, 3>{c1[0] * c1[0] + c1[1] * c1[1] + c1[2] * c1[2],
                                         c1[0] * c2[0] + c1[1] * c2[1] + c1[2] * c2[2],
                                         c2[0] * c2[0] + c2[1] * c2[1] + c2[2] * c2[2]};
        });
    // A triangle in the metric's space: its corners mapped by the square
    // root of the metric at its centroid (the identity without a source).
    const auto in_metric = [&](const Vec3& rA, const Vec3& rB, const Vec3& rC) {
        std::array<Vec3, 3> out{rA, rB, rC};
        if (!rQ.pMetric)
            return out;
        const Vec3 g{(rA[0] + rB[0] + rC[0]) / 3.0, (rA[1] + rB[1] + rC[1]) / 3.0,
                     (rA[2] + rB[2] + rC[2]) / 3.0};
        std::array<double, 9> root{};
        (void)metric_at(g, &root);
        for (auto& r_p : out) {
            const Vec3 d{r_p[0] - g[0], r_p[1] - g[1], r_p[2] - g[2]};
            r_p = {root[0] * d[0] + root[1] * d[1] + root[2] * d[2],
                   root[3] * d[0] + root[4] * d[1] + root[5] * d[2],
                   root[6] * d[0] + root[7] * d[1] + root[8] * d[2]};
        }
        return out;
    };
    // The smallest angle flips and smoothing raise: on the surface, or in the
    // metric source's space.
    const auto quality_angle = [&](const Vec3& rA, const Vec3& rB, const Vec3& rC) {
        if (!rQ.pMetric)
            return mcad_min_angle(rA, rB, rC);
        const auto t = in_metric(rA, rB, rC);
        return mcad_min_angle(t[0], t[1], t[2]);
    };
    const std::vector<std::int64_t> vid = cdt.InsertBatch(pl.mXs);
    // Each triangulation vertex is one mesh point: a boundary vertex holds
    // its id, an interior one -(1 + its index in mInterior).
    detail::ScopedArena arena;
    detail::ArenaUnorderedMap<std::int64_t, std::int64_t> mesh_of(arena);
    {
        std::size_t at = 0;
        for (const auto& r_poly : loops)
            for (const McadEntry& r_e : r_poly) {
                const auto [it, fresh] = mesh_of.emplace(vid[at++], r_e.mId);
                if (!fresh && it->second != r_e.mId)
                    return fail(MeshCadFaceStatus::Degenerate,
                                "two distinct boundary points have the same parameters");
            }
    }
    // The use and sample each boundary segment starts at, by its vertices:
    // where a split refinement asks for goes.
    struct Origin {
        std::size_t mUse;
        std::size_t mK;
        std::int64_t mStart;  ///< the vertex at sample k
    };
    detail::ArenaMap<std::pair<std::int64_t, std::int64_t>, Origin> origin(arena);
    const auto seg_key = [](std::int64_t A, std::int64_t B) {
        return std::make_pair(std::min(A, B), std::max(A, B));
    };
    {
        std::size_t at = 0;
        for (const auto& r_poly : loops) {
            for (std::size_t i = 0; i < r_poly.size(); ++i) {
                const std::int64_t a = vid[at + i];
                const std::int64_t b = vid[at + (i + 1) % r_poly.size()];
                if (a == b)
                    continue;
                // A use walked backwards runs from its sample k to k - 1.
                if (r_poly[i].mReversed)
                    origin.emplace(seg_key(a, b), Origin{r_poly[i].mUse, r_poly[i].mK - 1, b});
                else
                    origin.emplace(seg_key(a, b), Origin{r_poly[i].mUse, r_poly[i].mK, a});
                const detail::Cdt2dStatus st = cdt.InsertSegment(a, b);
                if (st == detail::Cdt2dStatus::SelfIntersecting)
                    return fail(MeshCadFaceStatus::SelfIntersecting,
                                "its boundary crosses itself in the face's parameters at this "
                                "target size");
                if (st != detail::Cdt2dStatus::Ok)
                    return fail(MeshCadFaceStatus::Other, detail::cdt2d_status_name(st));
            }
            at += r_poly.size();
        }
    }
    if (cdt.Classify() != detail::Cdt2dStatus::Ok)
        return fail(MeshCadFaceStatus::OpenLoop, "its loops do not bound a domain consistently");
    if (cdt.InsideTriangles().empty())
        return fail(MeshCadFaceStatus::Empty, "its loops enclose no area");

    // Embedded edges, after the classification so the even-odd rule counted
    // the loops alone: every sample strictly inside the domain or on the
    // loop vertex that is its own mesh point, then recovered as constrained
    // segments like the loops (Anglada 1997). One that is not is left out,
    // and the face is meshed without it.
    std::vector<std::array<Vec3, 2>> embedded_segments;
    // (use, sample) of each embedded sample: its vertex and parameters, for
    // the coarse mesh.
    detail::ArenaMap<std::pair<std::size_t, std::size_t>, std::pair<std::int64_t, Vec2>>
        embedded_vertex(arena);
    for (const std::size_t u : rF.mEmbedded) {
        const McadUse& r_u = rUses[u];
        if (!rTraces[u])
            continue;  // already in mSkipped
        if (r_u.mFail != MeshCadFaceStatus::Ok) {
            rF.mSkipped.emplace_back(u, r_u.mWhy);
            continue;
        }
        std::vector<Vec2> xs;
        bool inside = true;
        for (std::size_t j = 0; j < r_u.mIds.size() && inside; ++j) {
            if (pl.pDisc) {
                // Its samples are vertices of the coarse mesh, or it was left
                // out there.
                const auto it = pl.pDisc->pCoarse->mOfSample.find({u, j});
                if (it == pl.pDisc->pCoarse->mOfSample.end()) {
                    inside = false;
                    break;
                }
                xs.push_back(pl.ToX(pl.pDisc->mP[it->second]));
            } else {
                xs.push_back(pl.ToX(rTraces[u]->Uv(r_u.mParams[j])));
            }
            if (!detail::cdt2d_in_range(xs.back()[0]) || !detail::cdt2d_in_range(xs.back()[1])) {
                inside = false;
                break;
            }
            const detail::Cdt2dWhere w = cdt.Where(xs.back());
            if (w.mPlace == detail::Cdt2dPlace::OnVertex) {
                const auto it = mesh_of.find(w.mVertex);
                inside = it != mesh_of.end() && it->second == r_u.mIds[j];
            } else {
                inside = w.mPlace == detail::Cdt2dPlace::Inside;
            }
        }
        if (!inside) {
            rF.mSkipped.emplace_back(u,
                                     "it leaves the face's domain, or meets its boundary "
                                     "away from a corner");
            continue;
        }
        std::int64_t prev = -1;
        for (std::size_t j = 0; j < xs.size(); ++j) {
            const std::int64_t v = cdt.Insert(xs[j]);
            if (pSnapshot)
                embedded_vertex.emplace(std::make_pair(u, j),
                                        std::make_pair(v, rTraces[u]->Uv(r_u.mParams[j])));
            const auto [it, fresh] = mesh_of.emplace(v, r_u.mIds[j]);
            if (!fresh && it->second != r_u.mIds[j])
                return fail(MeshCadFaceStatus::Other,
                            "an embedded edge has two points at one place in the parameters");
            if (prev >= 0 && v != prev && cdt.InsertSegment(prev, v) != detail::Cdt2dStatus::Ok)
                return fail(MeshCadFaceStatus::Other, "an embedded edge could not be recovered");
            if (prev >= 0 && v != prev)
                origin.emplace(seg_key(prev, v), Origin{u, j - 1, prev});
            if (j > 0)
                embedded_segments.push_back({rBoundary[static_cast<std::size_t>(r_u.mIds[j - 1])],
                                             rBoundary[static_cast<std::size_t>(r_u.mIds[j])]});
            prev = v;
        }
    }

    // Interior points: an equilateral lattice in the mapped plane, its
    // spacing h over the largest stretch of the surface against the map (the
    // largest singular value of J L^-1 on the samples), so no lattice step is
    // longer than h on the surface.
    double kappa = 0.0;
    for (const auto& r_j : jac) {
        Vec3 c1{};
        Vec3 c2{};
        for (std::size_t k = 0; k < 3; ++k) {
            c1[k] = r_j[0][k] / l11;
            c2[k] = r_j[1][k] / l22 - r_j[0][k] * l12 / (l11 * l22);
        }
        const double a = c1[0] * c1[0] + c1[1] * c1[1] + c1[2] * c1[2];
        const double b = c1[0] * c2[0] + c1[1] * c2[1] + c1[2] * c2[2];
        const double d = c2[0] * c2[0] + c2[1] * c2[1] + c2[2] * c2[2];
        const double lmax = 0.5 * (a + d + std::sqrt((a - d) * (a - d) + 4.0 * b * b));
        kappa = std::max(kappa, std::sqrt(lmax));
    }
    if (kappa > 0.0 && xhi[0] > xlo[0] && xhi[1] > xlo[1]) {
        const double dx = h / kappa;
        const double dy = dx * std::numbers::sqrt3 / 2.0;
        const double rows = std::floor((xhi[1] - xlo[1]) / dy);
        const double cols = std::floor((xhi[0] - xlo[0]) / dx) + 1.0;
        if (rows * cols > double(rO.mMaxPoints))
            return fail(MeshCadFaceStatus::BudgetExceeded,
                        "its interior lattice would exceed max_points");
        McadGrid grid(h);
        std::size_t samples = embedded_segments.size();
        for (const auto& r_poly : loops)
            samples += r_poly.size();
        grid.Reserve(2 * samples, samples);
        for (const auto& r_poly : loops)
            for (std::size_t i = 0; i < r_poly.size(); ++i) {
                const Vec3& a = rBoundary[static_cast<std::size_t>(r_poly[i].mId)];
                const Vec3& b =
                    rBoundary[static_cast<std::size_t>(r_poly[(i + 1) % r_poly.size()].mId)];
                grid.AddPoint(a);
                grid.AddSegment(a, b);
            }
        for (const auto& r_seg : embedded_segments) {
            grid.AddPoint(r_seg[0]);
            grid.AddPoint(r_seg[1]);
            grid.AddSegment(r_seg[0], r_seg[1]);
        }
        // Graded poles (6.4.2): rings of points at 3-D distances h, 2h, ...
        // from each pole, along the face's parameter lines out of the pole's
        // degenerate segment, each as many points as its length holds at h,
        // so the pole is the centre of a star of near-equilateral triangles
        // instead of a fan's apex. The lattice keeps out of the rings' band.
        std::vector<std::pair<Vec3, double>> ring_band;
        // Not in a coarse mesh (it would depend on them) nor in a
        // flattening, which has no pole.
        if (rO.mPoleRings > 0 && !pSnapshot && !pl.pDisc) {
            std::map<std::int64_t, std::vector<Vec2>> pole_uv;
            Vec2 lo{std::numeric_limits<double>::infinity(),
                    std::numeric_limits<double>::infinity()};
            Vec2 hi{-lo[0], -lo[1]};
            Vec2 centre{0.0, 0.0};
            double count = 0.0;
            for (const auto& r_poly : loops)
                for (const McadEntry& r_e : r_poly) {
                    for (int d = 0; d < 2; ++d) {
                        lo[static_cast<std::size_t>(d)] = std::min(
                            lo[static_cast<std::size_t>(d)], r_e.mUv[static_cast<std::size_t>(d)]);
                        hi[static_cast<std::size_t>(d)] = std::max(
                            hi[static_cast<std::size_t>(d)], r_e.mUv[static_cast<std::size_t>(d)]);
                        centre[static_cast<std::size_t>(d)] += r_e.mUv[static_cast<std::size_t>(d)];
                    }
                    count += 1.0;
                    if (r_e.mId >= 0 && static_cast<std::size_t>(r_e.mId) < rQ.mPole.size() &&
                        rQ.mPole[static_cast<std::size_t>(r_e.mId)] != 0)
                        pole_uv[r_e.mId].push_back(r_e.mUv);
                }
            centre = {centre[0] / count, centre[1] / count};
            for (const auto& [id, r_uv] : pole_uv) {
                // The degenerate segment, and the way into the face across it.
                Vec2 a = r_uv.front(), b = r_uv.front();
                double far = 0.0;
                for (std::size_t i = 0; i < r_uv.size(); ++i)
                    for (std::size_t j = i + 1; j < r_uv.size(); ++j) {
                        const double d =
                            std::hypot(r_uv[i][0] - r_uv[j][0], r_uv[i][1] - r_uv[j][1]);
                        if (d > far) {
                            far = d;
                            a = r_uv[i];
                            b = r_uv[j];
                        }
                    }
                if (!(far > 0.0))
                    continue;  // a pole at one parameter point has no lines out of it
                Vec2 in{-(b[1] - a[1]) / far, (b[0] - a[0]) / far};
                const Vec2 mid{0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])};
                if (in[0] * (centre[0] - mid[0]) + in[1] * (centre[1] - mid[1]) < 0.0)
                    in = {-in[0], -in[1]};
                double t_max = std::numeric_limits<double>::infinity();
                for (int d = 0; d < 2; ++d) {
                    if (in[static_cast<std::size_t>(d)] > 0.0)
                        t_max = std::min(t_max, (hi[static_cast<std::size_t>(d)] -
                                                 std::min(a[static_cast<std::size_t>(d)],
                                                          b[static_cast<std::size_t>(d)])) /
                                                    in[static_cast<std::size_t>(d)]);
                    else if (in[static_cast<std::size_t>(d)] < 0.0)
                        t_max = std::min(t_max, (lo[static_cast<std::size_t>(d)] -
                                                 std::max(a[static_cast<std::size_t>(d)],
                                                          b[static_cast<std::size_t>(d)])) /
                                                    in[static_cast<std::size_t>(d)]);
                }
                if (!(t_max > 0.0) || !std::isfinite(t_max))
                    continue;
                const Vec3& r_p = rBoundary[static_cast<std::size_t>(id)];
                const double hp = rQ.pSize ? rQ.pSize->At(r_p) : h;
                const auto at = [&](double S, double T) {
                    return Vec2{a[0] + S * (b[0] - a[0]) + T * in[0],
                                a[1] + S * (b[1] - a[1]) + T * in[1]};
                };
                const auto surface = [&](const Vec2& rUv) {
                    Vec3 x{};
                    r_s.Eval(rUv[0], rUv[1], x.data(), nullptr, nullptr);
                    return x;
                };
                // The parameter offset along the line at S where the surface
                // is R from the pole: the first sign change on a scan, then
                // bisection; NaN where the line never gets that far.
                const auto offset = [&](double S, double R) {
                    constexpr int scan_count = 64;
                    double t0 = 0.0;
                    for (int j = 1; j <= scan_count; ++j) {
                        double t1 = t_max * double(j) / scan_count;
                        if (detail::vec3_norm(detail::vec3_sub(surface(at(S, t1)), r_p)) >= R) {
                            for (int it = 0; it < 60; ++it) {
                                const double tm = 0.5 * (t0 + t1);
                                if (detail::vec3_norm(detail::vec3_sub(surface(at(S, tm)), r_p)) >=
                                    R)
                                    t1 = tm;
                                else
                                    t0 = tm;
                            }
                            return 0.5 * (t0 + t1);
                        }
                        t0 = t1;
                    }
                    return std::numeric_limits<double>::quiet_NaN();
                };
                int placed = 0;
                for (std::int32_t k = 1; k <= rO.mPoleRings; ++k) {
                    const double r = double(k) * hp;
                    constexpr int trace_count = 64;
                    std::vector<double> cum{0.0};
                    Vec3 prev{};
                    bool ok = true;
                    for (int i = 0; i <= trace_count; ++i) {
                        const double t = offset(double(i) / trace_count, r);
                        if (!std::isfinite(t)) {
                            ok = false;
                            break;
                        }
                        const Vec3 x = surface(at(double(i) / trace_count, t));
                        if (i > 0)
                            cum.push_back(cum.back() +
                                          detail::vec3_norm(detail::vec3_sub(prev, x)));
                        prev = x;
                    }
                    if (!ok)
                        break;
                    const auto n = std::max<std::int64_t>(3, std::llround(cum.back() / hp));
                    for (std::int64_t j = 1; j < n; ++j) {
                        const double target = cum.back() * double(j) / double(n);
                        std::size_t i = 0;
                        while (i + 1 < cum.size() && cum[i + 1] < target)
                            ++i;
                        const double span = cum[i + 1] - cum[i];
                        const double sv =
                            (double(i) + (span > 0.0 ? (target - cum[i]) / span : 0.0)) /
                            trace_count;
                        const double t = offset(sv, r);
                        if (!std::isfinite(t))
                            continue;
                        const Vec2 uv = at(sv, t);
                        const Vec3 x = surface(uv);
                        if (grid.Near(x, 0.4 * hp, 0.3 * hp))
                            continue;
                        const std::int64_t v_id = cdt.InsertSteiner(pl.ToX(uv));
                        if (v_id < 0)
                            continue;
                        mesh_of[v_id] = -(1 + static_cast<std::int64_t>(rF.mInterior.size()));
                        rF.mInterior.push_back(x);
                        grid.AddPoint(x);
                    }
                    placed = k;
                }
                if (placed > 0)
                    ring_band.emplace_back(r_p, (double(placed) + 0.5) * hp);
            }
        }
        rF.mPoleRingsPlaced = !ring_band.empty();
        const auto nrows = static_cast<std::int64_t>(rows);
        const auto ncols = static_cast<std::int64_t>(cols);
        for (std::int64_t j = 1; j <= nrows; ++j) {
            const double y = xlo[1] + double(j) * dy;
            for (std::int64_t i = 0; i <= ncols; ++i) {
                const Vec2 xp{xlo[0] + (double(i) + 0.5 * double(j % 2)) * dx, y};
                if (!(xp[0] > xlo[0] && xp[0] < xhi[0]))
                    continue;
                Vec3 x{};
                if (!surface_x(xp, x.data(), nullptr, nullptr))
                    continue;  // outside a flattening's coarse mesh
                const double hx = rQ.pSize ? rQ.pSize->At(x) : h;
                if (grid.Near(x, 0.5 * hx, 0.4 * hx))
                    continue;
                if (std::any_of(ring_band.begin(), ring_band.end(), [&](const auto& rB) {
                        return detail::vec3_norm(detail::vec3_sub(x, rB.first)) < rB.second;
                    }))
                    continue;
                const std::int64_t v_id = cdt.InsertSteiner(xp);
                if (v_id < 0)
                    continue;
                mesh_of[v_id] = -(1 + static_cast<std::int64_t>(rF.mInterior.size()));
                rF.mInterior.push_back(x);
                grid.AddPoint(x);
            }
        }
        // After a meshing in which every triangle collapsed: three by three
        // points at the quarters of the plane's box, whatever h, so the face
        // has an inside (those outside its domain are not inserted).
        if (rF.mForceInterior)
            for (int j = 1; j <= 3; ++j)
                for (int i = 1; i <= 3; ++i) {
                    const Vec2 xp{xlo[0] + 0.25 * double(i) * (xhi[0] - xlo[0]),
                                  xlo[1] + 0.25 * double(j) * (xhi[1] - xlo[1])};
                    const std::int64_t v_id = cdt.InsertSteiner(xp);
                    if (v_id < 0 || mesh_of.count(v_id) > 0)
                        continue;
                    const Vec3 x = [&]() {
                        Vec3 y{};
                        surface_x(xp, y.data(), nullptr, nullptr);
                        return y;
                    }();
                    mesh_of[v_id] = -(1 + static_cast<std::int64_t>(rF.mInterior.size()));
                    rF.mInterior.push_back(x);
                    grid.AddPoint(x);
                }
    }

    const auto pos = [&](std::int64_t Id) -> const Vec3& {
        return Id >= 0 ? rBoundary[static_cast<std::size_t>(Id)]
                       : rF.mInterior[static_cast<std::size_t>(-Id - 1)];
    };
    if (pSnapshot) {
        // The coarse mesh (6.4.4): this unrefined triangulation, each
        // triangle with its corners' own parameters. The consecutive loop
        // samples of one mesh point (a pole: a degenerate trim's two ends)
        // are one vertex, the triangle they collapse is dropped, and the
        // pole's degenerate segment is kept for the collapsed coordinates;
        // the seam's two copies of a point stay apart, as in the parameters.
        detail::McadCoarseMesh& r_c = *pSnapshot;
        r_c = detail::McadCoarseMesh{};
        r_c.mL11 = l11;
        r_c.mL12 = l12;
        r_c.mL22 = l22;
        const std::size_t nv = static_cast<std::size_t>(cdt.NumVertices());
        std::vector<std::int64_t> rep(nv, -1);  // vertex -> its run's first vertex
        std::vector<char> exact(nv, 0);
        std::vector<Vec2> uv_of(nv);
        std::map<std::int64_t, std::vector<Vec2>> run_uv;  // run vertex -> its parameters
        {
            std::size_t at = 0;
            for (const auto& r_poly : loops) {
                const std::size_t n = r_poly.size();
                for (std::size_t i = 0; i < n; ++i) {
                    const auto v = static_cast<std::size_t>(vid[at + i]);
                    uv_of[v] = r_poly[i].mUv;
                    exact[v] = 1;
                }
                // Runs of one mesh id, cyclically: start after a change.
                std::size_t start = 0;
                while (start < n && r_poly[start].mId == r_poly[(start + n - 1) % n].mId)
                    ++start;
                if (start == n)
                    return;  // a loop of one point: nothing to flatten
                for (std::size_t i = 0; i < n;) {
                    const std::size_t a = (start + i) % n;
                    std::size_t len = 1;
                    while (len < n && r_poly[(a + len) % n].mId == r_poly[a].mId)
                        ++len;
                    const std::int64_t head = vid[at + a];
                    for (std::size_t j = 0; j < len; ++j) {
                        const std::int64_t w = vid[at + (a + j) % n];
                        rep[static_cast<std::size_t>(w)] = head;
                        if (len > 1)
                            run_uv[head].push_back(r_poly[(a + j) % n].mUv);
                    }
                    i += len;
                }
                at += n;
            }
        }
        for (const auto& [key, r_v] : embedded_vertex) {
            const auto w = static_cast<std::size_t>(r_v.first);
            uv_of[w] = r_v.second;
            exact[w] = 1;
        }
        std::vector<std::int64_t> coarse_of(nv, -1);
        const auto vertex = [&](std::int64_t V) -> std::size_t {
            std::int64_t r = rep[static_cast<std::size_t>(V)];
            if (r < 0)
                r = V;
            auto& r_slot = coarse_of[static_cast<std::size_t>(r)];
            if (r_slot < 0) {
                r_slot = static_cast<std::int64_t>(r_c.mX.size());
                const std::int64_t id = mesh_of.at(r);
                r_c.mX.push_back(pos(id));
                r_c.mId.push_back(id);
            }
            return static_cast<std::size_t>(r_slot);
        };
        for (const auto& r_t : cdt.InsideTriangles()) {
            std::array<std::size_t, 3> tri{};
            std::array<Vec2, 3> uv{};
            std::int8_t pole_corner = -1;
            int poles = 0;
            for (std::size_t k = 0; k < 3; ++k) {
                tri[k] = vertex(r_t[k]);
                const auto w = static_cast<std::size_t>(r_t[k]);
                uv[k] = exact[w] ? uv_of[w] : pl.ToUv(cdt.Point(r_t[k]));
                const std::int64_t r = rep[w] < 0 ? r_t[k] : rep[w];
                if (run_uv.count(r)) {
                    pole_corner = static_cast<std::int8_t>(k);
                    ++poles;
                }
            }
            if (tri[0] == tri[1] || tri[1] == tri[2] || tri[0] == tri[2])
                continue;  // a pole collapses it
            if (poles > 1) {
                r_c.mWhy = "a triangle of its coarse mesh touches two poles";
                pole_corner = -1;
            }
            r_c.mTris.push_back(tri);
            r_c.mCornerUv.push_back(uv);
            r_c.mOwner.push_back(0);
            r_c.mPoleCorner.push_back(pole_corner);
        }
        r_c.mReversed = {0};
        for (const auto& [head, r_uv] : run_uv) {
            // The segment: its two samples farthest apart.
            std::array<Vec2, 2> seg{r_uv.front(), r_uv.front()};
            double far = -1.0;
            for (std::size_t i = 0; i < r_uv.size(); ++i)
                for (std::size_t j = i + 1; j < r_uv.size(); ++j) {
                    const double d = std::hypot(r_uv[i][0] - r_uv[j][0], r_uv[i][1] - r_uv[j][1]);
                    if (d > far) {
                        far = d;
                        seg = {r_uv[i], r_uv[j]};
                    }
                }
            const std::int64_t c = coarse_of[static_cast<std::size_t>(head)];
            if (c >= 0)
                r_c.mPoleSegment[{0, static_cast<std::size_t>(c)}] = seg;
        }
        {
            std::size_t at = 0;
            for (const auto& r_poly : loops) {
                const auto coarse_at = [&](std::size_t I) {
                    const std::int64_t w = vid[at + I];
                    const std::int64_t r =
                        rep[static_cast<std::size_t>(w)] < 0 ? w : rep[static_cast<std::size_t>(w)];
                    return coarse_of[static_cast<std::size_t>(r)];
                };
                for (std::size_t i = 0; i < r_poly.size(); ++i) {
                    const std::int64_t c = coarse_at(i);
                    if (c >= 0)
                        r_c.mOfSample[{r_poly[i].mUse, r_poly[i].mK}] = static_cast<std::size_t>(c);
                    // A use's last sample is the next use's first (a loop
                    // walked against its uses reads it, 6.5.2).
                    const std::size_t next = (i + 1) % r_poly.size();
                    const std::int64_t cn = coarse_at(next);
                    if (r_poly[next].mUse != r_poly[i].mUse && cn >= 0)
                        r_c.mOfSample[{r_poly[i].mUse, rUses[r_poly[i].mUse].mIds.size() - 1}] =
                            static_cast<std::size_t>(cn);
                }
                at += r_poly.size();
            }
        }
        for (const auto& [key, r_v] : embedded_vertex) {
            const std::int64_t c = coarse_of[static_cast<std::size_t>(r_v.first)];
            if (c >= 0)
                r_c.mOfSample[key] = static_cast<std::size_t>(c);
        }
        // A pole corner whose segment is a point needs no collapsed
        // coordinates.
        for (std::size_t t = 0; t < r_c.mTris.size(); ++t) {
            const int c = r_c.mPoleCorner[t];  // NOLINT(bugprone-signed-char-misuse,cert-str34-c):
                                               // signed -1..2 corner sentinel
            if (c >= 0 && !r_c.mPoleSegment.count({0, r_c.mTris[t][static_cast<std::size_t>(c)]}))
                r_c.mPoleCorner[t] = -1;
        }
        r_c.mFilled = true;
        return;
    }
    const auto lift = [&](const detail::Cdt2d::Vec2& rX) {
        Vec3 x{};
        surface_x(rX, x.data(), nullptr, nullptr);
        return x;
    };
    // A flattening (6.4.4) has no pole: the pole is one vertex of it.
    const auto pole = [&](std::int64_t Id) {
        return !pl.pDisc && Id >= 0 && static_cast<std::size_t>(Id) < rQ.mPole.size() &&
               rQ.mPole[static_cast<std::size_t>(Id)] != 0;
    };
    // A pole is a fan's apex, where the face's parameters collapse: the
    // triangles within h of it (on the surface) are left to graded poles
    // (roadmap 6.4.2) and reported with the pole. Refinement there only
    // crowds the pole with points, since no point in the plane makes the
    // fan's thin triangles round.
    std::vector<std::int64_t> face_poles;
    for (const auto& r_poly : loops)
        for (const McadEntry& r_e : r_poly)
            if (pole(r_e.mId) &&
                std::find(face_poles.begin(), face_poles.end(), r_e.mId) == face_poles.end())
                face_poles.push_back(r_e.mId);
    std::sort(face_poles.begin(), face_poles.end());
    // The reach of a pole: h, or farther where the surface's metric departs
    // more than twofold from the plane's (the condition number of J L^-1
    // over 2 on the Jacobian samples), the region one affine map cannot
    // follow (a varying metric, roadmap 6.4.1, is what can).
    double pole_reach = h;
    if (rF.mPoleRingsPlaced) {
        // Its rings make a pole a star's centre: only the triangles at the
        // pole itself, whose third corners the rings place, are left alone.
        pole_reach = 0.5 * h;
    } else if (!face_poles.empty())
        for (std::size_t k = 0; k < pl.mJac.size(); ++k) {
            if (!mcad_stretched(pl.mJac[k][0], pl.mJac[k][1], pl))
                continue;
            double nearest = std::numeric_limits<double>::infinity();
            for (const std::int64_t p : face_poles)
                nearest =
                    std::min(nearest, detail::vec3_norm(detail::vec3_sub(pl.mJacAt[k], pos(p))));
            pole_reach = std::max(pole_reach, nearest);
        }
    const auto pole_near = [&](std::int64_t Id) -> std::int64_t {
        std::int64_t best = -1;
        double best_d = std::numeric_limits<double>::infinity();
        for (const std::int64_t p : face_poles) {
            const double d = Id == p ? 0.0 : detail::vec3_norm(detail::vec3_sub(pos(Id), pos(p)));
            if (d <= pole_reach && d < best_d) {
                best = p;
                best_d = d;
            }
        }
        return best;
    };
    // Whether a triangle lies where the surface stretches its plane more
    // than twofold (at its centroid). There a point placed for the surface
    // can leave triangles as bad on the surface as the one it replaced,
    // each smaller, and refinement need not stop (a planar bilinear patch
    // whose corner stretches 2.4-fold ran away to max_points). Such a
    // triangle is refined only while its shortest edge on the surface is
    // h / 4 or more, and no point it adds there lands closer than h / 4 to
    // its cavity: finitely many such points fit, and what stays under the
    // bound there is reported, until a varying metric (6.4.1).
    const auto stretched_at = [&](const detail::Cdt2d::Vec2& rX) {
        Vec3 x{};
        Vec3 su{};
        Vec3 sv{};
        surface_x(rX, x.data(), su.data(), sv.data());
        return mcad_stretched(su, sv, pl);
    };
    struct McadTriBoolCache {
        struct Slot {
            std::array<std::int64_t, 3> mKey{};
            std::int8_t mVal = -1;
        };
        std::vector<Slot> mSlots;
        std::size_t mUsed = 0;

        static std::size_t Hash(const std::array<std::int64_t, 3>& rK) {
            std::uint64_t h = 1469598103934665603ULL;
            for (std::int64_t v : rK) {
                h ^= static_cast<std::uint64_t>(v) + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
                h *= 1099511628211ULL;
            }
            return static_cast<std::size_t>(h);
        }

        void Rehash(std::size_t Cap) {
            std::vector<Slot> next(Cap);
            const std::size_t mask = Cap - 1;
            for (const Slot& s : mSlots) {
                if (s.mVal < 0)
                    continue;
                std::size_t idx = Hash(s.mKey) & mask;
                while (next[idx].mVal >= 0)
                    idx = (idx + 1) & mask;
                next[idx] = s;
            }
            mSlots.swap(next);
        }

        std::int8_t Find(const std::array<std::int64_t, 3>& rKey) const {
            if (mSlots.empty())
                return -1;
            const std::size_t mask = mSlots.size() - 1;
            std::size_t idx = Hash(rKey) & mask;
            while (mSlots[idx].mVal >= 0) {
                if (mSlots[idx].mKey == rKey)
                    return mSlots[idx].mVal;
                idx = (idx + 1) & mask;
            }
            return -1;
        }

        void Insert(const std::array<std::int64_t, 3>& rKey, bool Val) {
            if ((mUsed + 1) * 2 > mSlots.size())
                Rehash(std::max<std::size_t>(16, mSlots.size() * 2));
            const std::size_t mask = mSlots.size() - 1;
            std::size_t idx = Hash(rKey) & mask;
            while (mSlots[idx].mVal >= 0) {
                if (mSlots[idx].mKey == rKey) {
                    mSlots[idx].mVal = Val ? 1 : 0;
                    return;
                }
                idx = (idx + 1) & mask;
            }
            mSlots[idx] = {rKey, static_cast<std::int8_t>(Val ? 1 : 0)};
            ++mUsed;
        }
    };
    McadTriBoolCache stretched_cache;
    const auto stretched = [&](const detail::Cdt2d::Tri& rT) {
        std::array<std::int64_t, 3> key = rT;
        std::sort(key.begin(), key.end());
        const std::int8_t cached = stretched_cache.Find(key);
        if (cached >= 0)
            return cached != 0;
        const auto& xa = cdt.Point(rT[0]);
        const auto& xb = cdt.Point(rT[1]);
        const auto& xc = cdt.Point(rT[2]);
        const bool out =
            stretched_at({(xa[0] + xb[0] + xc[0]) / 3.0, (xa[1] + xb[1] + xc[1]) / 3.0});
        stretched_cache.Insert(key, out);
        return out;
    };
    const auto left_stretched = [&](const detail::Cdt2d::Tri& rT,
                                    const std::array<std::int64_t, 3>& rIds) {
        if (!(rQ.mMinAngleDeg > 0.0) || varying)
            return false;
        const double shortest =
            std::min({detail::vec3_norm(detail::vec3_sub(pos(rIds[0]), pos(rIds[1]))),
                      detail::vec3_norm(detail::vec3_sub(pos(rIds[1]), pos(rIds[2]))),
                      detail::vec3_norm(detail::vec3_sub(pos(rIds[2]), pos(rIds[0])))});
        return shortest < 0.25 * h && stretched(rT);
    };
    // A triangle judged on the surface; one a pole collapses, within h of a
    // pole, or under h / 4 where the surface stretches the plane, is exempt
    // (negative).
    const auto exempt = [&](const detail::Cdt2d::Tri& rT, std::array<std::int64_t, 3>& rIds) {
        for (int k = 0; k < 3; ++k)
            rIds[static_cast<std::size_t>(k)] = mesh_of.at(rT[static_cast<std::size_t>(k)]);
        if (rIds[0] == rIds[1] || rIds[1] == rIds[2] || rIds[0] == rIds[2] ||
            pole_near(rIds[0]) >= 0 || pole_near(rIds[1]) >= 0 || pole_near(rIds[2]) >= 0)
            return true;
        return left_stretched(rT, rIds);
    };
    // Delaunay in the plane is not Delaunay on the surface where the
    // face's metric departs from its mean: an edge whose flip raises the
    // smaller of its two triangles' smallest angles on the surface is
    // flipped (when the plane quadrilateral is convex, exact orient2d),
    // and refinement runs again on the new triangles.
    // Every inside edge (a < b): the apex left of a->b and the apex right,
    // and the last quadrilateral judged and not flipped across it, which is
    // judged the same until one of its corners moves.
    // Kept from one call to the next: refinement only inserts points, and
    // every triangle it makes lies around a point it inserted (insertion
    // and Lawson's flips make only those), so the stars of the points
    // inserted since the last call hold every edge whose quadrilateral
    // changed, and only those are written again. An edge refinement
    // removed keeps a stale entry nothing reads.
    struct Side {
        std::array<std::int64_t, 2> mApex{-1, -1};
        std::array<std::int64_t, 4> mKept{-1, -1, -1, -1};
    };
    struct SideHash {
        std::size_t operator()(const std::pair<std::int64_t, std::int64_t>& rE) const {
            return std::hash<std::int64_t>()(rE.first) * 1099511628211ull ^
                   std::hash<std::int64_t>()(rE.second);
        }
    };
    detail::ArenaUnorderedMap<std::pair<std::int64_t, std::int64_t>, Side, SideHash> sides(arena);
    // The edges a sweep judges, in key order: those written since they were
    // last judged, then those written again or put off; every other edge's
    // quadrilateral is kept, so a sweep over every edge judges the same
    // edges in the same order.
    std::vector<std::pair<std::int64_t, std::int64_t>> pending;
    std::vector<std::pair<std::int64_t, std::int64_t>> judge;
    std::vector<char> touched;
    std::vector<std::array<std::int64_t, 4>> flipped;
    // The points the sides describe; -1: build them from every triangle (at
    // first, after smoothing moves points, and after a call that stopped
    // with edges still pending, which refinement may since have removed).
    std::int64_t sides_upto = -1;
    // With pole rings a pole is a star's centre whose triangles flips may
    // improve on the surface: only those it collapses are left alone.
    const auto flip_exempt = [&](const detail::Cdt2d::Tri& rT, std::array<std::int64_t, 3>& rIds) {
        if (!rF.mPoleRingsPlaced)
            return exempt(rT, rIds);
        for (int k = 0; k < 3; ++k)
            rIds[static_cast<std::size_t>(k)] = mesh_of.at(rT[static_cast<std::size_t>(k)]);
        if (rIds[0] == rIds[1] || rIds[1] == rIds[2] || rIds[0] == rIds[2])
            return true;
        return left_stretched(rT, rIds);
    };
    const auto surface_flips = [&]() {
        std::int64_t flips = 0;
        const auto write = [&](const detail::Cdt2d::Tri& rT) {
            for (int k = 0; k < 3; ++k) {
                const std::int64_t x = rT[static_cast<std::size_t>((k + 1) % 3)];
                const std::int64_t y = rT[static_cast<std::size_t>((k + 2) % 3)];
                const auto ek = seg_key(x, y);
                sides[ek].mApex[x < y ? 0 : 1] = rT[static_cast<std::size_t>(k)];
                pending.push_back(ek);
            }
        };
        if (sides_upto < 0) {
            const std::vector<detail::Cdt2d::Tri> inside = cdt.InsideTriangles();
            sides.clear();
            sides.reserve(2 * inside.size());
            pending.clear();
            pending.reserve(3 * inside.size());
            for (const auto& r_t : inside)
                write(r_t);
        } else {
            for (std::int64_t v = sides_upto; v < cdt.NumVertices(); ++v)
                for (const auto& r_t : cdt.InsideStar(v))
                    write(r_t);
        }
        sides_upto = cdt.NumVertices();
        const auto fixed = cdt.ConstrainedEdges();
        for (int sweep = 0; sweep < 32; ++sweep) {
            // A flip changes the two triangles beside its edge, so the sides
            // recorded for the other edges of its quadrilateral are stale
            // until the next sweep.
            const auto nv_cdt = static_cast<std::size_t>(cdt.NumVertices());
            touched.assign(nv_cdt, 0);
            const auto was_touched = [&](std::int64_t V) {
                return V >= 0 && static_cast<std::size_t>(V) < touched.size() &&
                       touched[static_cast<std::size_t>(V)] != 0;
            };
            flipped.clear();
            std::sort(pending.begin(), pending.end());
            pending.erase(std::unique(pending.begin(), pending.end()), pending.end());
            judge.swap(pending);
            pending.clear();
            for (const auto& r_e : judge) {
                const auto sit = sides.find(r_e);
                if (sit == sides.end())
                    continue;
                Side& r_side = sit->second;
                const auto& inner_r_s = r_side.mApex;
                if (was_touched(r_e.first) && was_touched(r_e.second)) {
                    pending.push_back(r_e);
                    continue;
                }
                const std::array<std::int64_t, 4> quad{r_e.first, r_e.second, inner_r_s[0],
                                                       inner_r_s[1]};
                if (r_side.mKept == quad)
                    continue;
                if (inner_r_s[0] < 0 || inner_r_s[1] < 0 ||
                    std::binary_search(fixed.begin(), fixed.end(),
                                       std::array<std::int64_t, 2>{r_e.first, r_e.second})) {
                    r_side.mKept = quad;
                    continue;
                }
                const detail::Cdt2d::Tri t1{inner_r_s[0], r_e.first, r_e.second};
                const detail::Cdt2d::Tri t2{inner_r_s[1], r_e.second, r_e.first};
                const detail::Cdt2d::Tri n1{inner_r_s[0], r_e.first, inner_r_s[1]};
                const detail::Cdt2d::Tri n2{inner_r_s[0], inner_r_s[1], r_e.second};
                std::array<std::int64_t, 3> i1{}, i2{}, j1{}, j2{};
                if (flip_exempt(t1, i1) || flip_exempt(t2, i2) || flip_exempt(n1, j1) ||
                    flip_exempt(n2, j2)) {
                    r_side.mKept = quad;
                    continue;
                }
                const double now = std::min(quality_angle(pos(i1[0]), pos(i1[1]), pos(i1[2])),
                                            quality_angle(pos(i2[0]), pos(i2[1]), pos(i2[2])));
                const double then = std::min(quality_angle(pos(j1[0]), pos(j1[1]), pos(j1[2])),
                                             quality_angle(pos(j2[0]), pos(j2[1]), pos(j2[2])));
                if (then > now + 1e-9 && cdt.FlipEdge(r_e.first, r_e.second)) {
                    flipped.push_back(quad);
                    for (const std::int64_t v : quad)
                        if (v >= 0 && static_cast<std::size_t>(v) < touched.size())
                            touched[static_cast<std::size_t>(v)] = 1;
                } else {
                    r_side.mKept = quad;
                }
            }
            flips += static_cast<std::int64_t>(flipped.size());
            if (flipped.empty())
                break;
            // The next sweep's sides: a flipped edge is gone, and its two new
            // triangles (the new diagonal and the four sides of its
            // quadrilateral) are written again. Those are the only edges a
            // flip changes, and no two flips of a sweep share a triangle (an
            // edge both of whose ends a flip touched is put off).
            for (const auto& r_q : flipped)
                sides.erase(seg_key(r_q[0], r_q[1]));
            for (const auto& r_q : flipped) {
                write({r_q[2], r_q[0], r_q[3]});
                write({r_q[2], r_q[3], r_q[1]});
            }
        }
        if (!pending.empty())
            sides_upto = -1;
        return flips;
    };
    // Folds (6.4.3): on a small, strongly curved face a triangle valid in
    // the plane can lift with its normal against S_u x S_v (both taken with
    // the plane's counter-clockwise winding, which the plane's map keeps).
    // One that turns more than 120 degrees from the surface's normal at its
    // centroid is folded; the margin keeps a sliver across a narrow strip,
    // whose normal is near perpendicular to the surface's, from counting on
    // rounding. A pole's collapsed triangles are not folds.
    // The fold verdict of a triangle depends on its vertices alone, and the
    // surface normal at a vertex on that vertex alone, so both are kept for
    // this meshing: refinement judges a triangle several times (its first
    // pass, its last, the fold check) and a corner is shared by its star.
    McadTriBoolCache folded_cache;
    std::vector<std::optional<Vec3>> corner_normal;
    const auto folded = [&](const detail::Cdt2d::Tri& rT) {
        std::array<std::int64_t, 3> ids{};
        for (int k = 0; k < 3; ++k)
            ids[static_cast<std::size_t>(k)] = mesh_of.at(rT[static_cast<std::size_t>(k)]);
        if (ids[0] == ids[1] || ids[1] == ids[2] || ids[0] == ids[2])
            return false;
        std::array<std::int64_t, 3> key = rT;
        std::sort(key.begin(), key.end());
        const std::int8_t hit = folded_cache.Find(key);
        if (hit >= 0)
            return hit != 0;
        const Vec3& pa = pos(ids[0]);
        const Vec3& pb = pos(ids[1]);
        const Vec3& pc = pos(ids[2]);
        const Vec3 nt = detail::GeometryUtils::TriangleNormal(pa, pb, pc);
        const double nt2 = detail::MathUtils::NormSq(nt);
        const auto against = [&](const Vec3& ns) {
            return detail::MathUtils::Dot(nt, ns) <
                   -0.5 * std::sqrt(nt2 * detail::MathUtils::NormSq(ns));
        };
        // The surface's normal at a vertex's point, once per vertex.
        const auto normal_at = [&](std::int64_t v) -> Vec3 {
            if (corner_normal.size() < static_cast<std::size_t>(cdt.NumVertices()))
                corner_normal.resize(static_cast<std::size_t>(cdt.NumVertices()));
            auto& r_slot = corner_normal[static_cast<std::size_t>(v)];
            if (!r_slot) {
                Vec3 x{}, su{}, sv{};
                surface_x(cdt.Point(v), x.data(), su.data(), sv.data());
                r_slot = detail::MathUtils::Cross(su, sv);
            }
            return *r_slot;
        };
        const auto& xa = cdt.Point(rT[0]);
        const auto& xb = cdt.Point(rT[1]);
        const auto& xc = cdt.Point(rT[2]);
        // Against the surface at its centroid in the parameters, or at every
        // corner: a triangle spanning most of a closed curve can lift onto
        // the short way round, backwards there, while its parameter
        // centroid lies on the far side.
        const Vec2 centre{(xa[0] + xb[0] + xc[0]) / 3.0, (xa[1] + xb[1] + xc[1]) / 3.0};
        Vec3 cx{}, csu{}, csv{};
        surface_x(centre, cx.data(), csu.data(), csv.data());
        const Vec3 cns = detail::vec3_cross(csu, csv);
        const bool out = against(cns) || (against(normal_at(rT[0])) && against(normal_at(rT[1])) &&
                                          against(normal_at(rT[2])));
        folded_cache.Insert(key, out);
        return out;
    };
    // A face that folds is refined even with no angle or size sought: a
    // folded triangle is bad, split at its centroid in the plane, until none
    // is left (the real STEP models of doc/benchmarks.md#cad-corpus fold on
    // small fillets and holes; none of the fixtures does).
    bool fold_refine = false;
    for (const auto& r_t : cdt.InsideTriangles())
        if (folded(r_t)) {
            fold_refine = true;
            break;
        }
    rF.mNeedsRounds = rF.mNeedsRounds || fold_refine;
    detail::Cdt2dRefineReport refined;
    std::set<std::array<std::int64_t, 3>> forced;  // mesh ids, ascending
    std::map<std::int64_t, double> corner_angle;   // mesh point -> plane angle
    std::map<std::int64_t, detail::Cdt2d::Vec2> corner_x;
    // A size field refines too (6.3): with no angle sought, a bound so
    // small no triangle misses it, so only size makes a triangle bad.
    const double refine_deg = rQ.mMinAngleDeg > 0.0 ? rQ.mMinAngleDeg : 1e-3;
    // A face meshed unrefined after spending its points is not refined for
    // its size either (only a fold still is).
    const detail::MeshCadSizeField* const p_refine_size = rQ.mNoSizeRefine ? nullptr : rQ.pSize;
    // A metric source (6.10.2) judges every triangle by its lengths and
    // angles in the metric, which already holds the size field.
    const bool by_metric = rQ.pMetric && !rQ.mNoSizeRefine;
    if (rQ.mMinAngleDeg > 0.0 || p_refine_size || by_metric || fold_refine) {
        // Ruppert's refinement in the plane, every triangle judged on the
        // surface (Chew 1993; Boissonnat and Oudot 2005): the plane is only
        // where the point is found. The boundary is the edges', shared with
        // other faces, so its splits are asked for, not made.
        detail::Cdt2dRefineOptions ro;
        ro.mMinAngleDeg = refine_deg;
        ro.mSplitSegments = false;
        // An equal share of what max_points leaves after the boundary, so
        // the faces together stay within it whatever each one needs; and at
        // most twice the face's unrefined points (1024 at least) summed over
        // every round, since each round meshes the face again. On a surface
        // termination is not the plane's theorem, and a face that runs away
        // (the sphere at 30 degrees, past the 20.7 Ruppert guarantees) would
        // otherwise fill max_points, 50 million by default, in every round.
        // A face that converges adds at most 1.46 times its points over all
        // rounds where it has 256 or more (1.07 on the fixtures), and at most
        // 521 points on any face (3.07 times on the coarse cylinder's 136 at
        // 30 degrees). A face that reaches either is meshed unrefined and
        // warned.
        const auto unrefined_points = static_cast<std::int64_t>(rF.mInterior.size() + pl.mTotal);
        // A size field asks for about its own count, the area over an
        // equilateral triangle of the local size, per two triangles a point.
        std::int64_t sized_points = 0;
        if (p_refine_size || by_metric) {
            double count = 0.0;
            for (const auto& r_t : cdt.InsideTriangles()) {
                std::array<std::int64_t, 3> ids{};
                for (int k = 0; k < 3; ++k)
                    ids[static_cast<std::size_t>(k)] = mesh_of.at(r_t[static_cast<std::size_t>(k)]);
                const Vec3& pa = pos(ids[0]);
                const Vec3& pb = pos(ids[1]);
                const Vec3& pc = pos(ids[2]);
                const Vec3 e1 = detail::vec3_sub(pb, pa);
                const Vec3 n = detail::vec3_cross(e1, detail::vec3_sub(pc, pa));
                const double area = 0.5 * detail::MathUtils::Norm(n);
                // The field integrated over the triangle (Dunavant's 7-point
                // rule), so a layer narrower than the triangle, which its
                // centroid can miss (a size from a field's Hessian, 6.11),
                // still counts.
                static constexpr std::array<std::array<double, 3>, 7> quad_rule = {
                    {{1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0},
                     {0.059715871789769820, 0.470142064105115090, 0.470142064105115090},
                     {0.470142064105115090, 0.059715871789769820, 0.470142064105115090},
                     {0.470142064105115090, 0.470142064105115090, 0.059715871789769820},
                     {0.797426985353087322, 0.101286507323456339, 0.101286507323456339},
                     {0.101286507323456339, 0.797426985353087322, 0.101286507323456339},
                     {0.101286507323456339, 0.101286507323456339, 0.797426985353087322}}};
                static constexpr std::array<double, 7> quad_weight = {0.225,
                                                                      0.132394152788506181,
                                                                      0.132394152788506181,
                                                                      0.132394152788506181,
                                                                      0.125939180544827153,
                                                                      0.125939180544827153,
                                                                      0.125939180544827153};
                // In a metric, its density in the triangle's plane,
                // sqrt(det) of the metric there, in place of 1 / h^2.
                Vec3 t1{}, t2{};
                if (by_metric) {
                    const double l1 = std::sqrt(e1[0] * e1[0] + e1[1] * e1[1] + e1[2] * e1[2]);
                    const double ln = 2.0 * area;
                    if (l1 > 0.0 && ln > 0.0) {
                        t1 = {e1[0] / l1, e1[1] / l1, e1[2] / l1};
                        const Vec3 nn{n[0] / ln, n[1] / ln, n[2] / ln};
                        t2 = detail::MathUtils::Cross(nn, t1);
                    }
                }
                double inverse_area = 0.0;
                for (std::size_t q = 0; q < 7; ++q) {
                    Vec3 xq{};
                    for (std::size_t k = 0; k < 3; ++k)
                        xq[k] = quad_rule[q][0] * pa[k] + quad_rule[q][1] * pb[k] +
                                quad_rule[q][2] * pc[k];
                    if (by_metric) {
                        const std::array<double, 9> m = metric_at(xq, nullptr);
                        const auto form = [&](const Vec3& rU, const Vec3& rV) {
                            double v = 0.0;
                            for (std::size_t r = 0; r < 3; ++r)
                                for (std::size_t c = 0; c < 3; ++c)
                                    v += rU[r] * m[3 * r + c] * rV[c];
                            return v;
                        };
                        const double m11 = form(t1, t1), m12 = form(t1, t2), m22 = form(t2, t2);
                        inverse_area +=
                            quad_weight[q] * std::sqrt(std::max(0.0, m11 * m22 - m12 * m12));
                        continue;
                    }
                    const double hx = p_refine_size->At(xq);
                    inverse_area += quad_weight[q] / (hx * hx);
                }
                count += area * inverse_area / 0.4330127018922193;
            }
            // `count` is the triangles the field asks for: half as many points.
            sized_points = static_cast<std::int64_t>(std::ceil(0.5 * count));
        }
        // A size field asks for a bounded count of points, but each round
        // meshes the face again and re-spends them: a meshing may spend four
        // times the count (twice its triangles), and the rounds together
        // sixteen times it, where a face sized down to a narrow layer needs
        // ten (the 6.11 probe; nine meshes it unrefined).
        const std::int64_t cap_total =
            std::max<std::int64_t>({1024, 2 * unrefined_points, 16 * sized_points}) -
            rF.mRefinedSoFar;
        const std::int64_t cap_left =
            sized_points > 0
                ? std::min(cap_total,
                           std::max<std::int64_t>({1024, 2 * unrefined_points, 4 * sized_points}))
                : cap_total;
        if (cap_left <= 0)
            rF.mRefineBudgetReached = true;
        ro.mMaxPoints = std::min<std::int64_t>(
            std::max<std::int64_t>(0,
                                   (rO.mMaxPoints - static_cast<std::int64_t>(rBoundary.size())) /
                                           std::max<std::int64_t>(1, rQ.mNumFaces) -
                                       static_cast<std::int64_t>(rF.mInterior.size())),
            std::max<std::int64_t>(0, cap_left));
        const double ratio_bound = 1.0 / (2.0 * std::sin(refine_deg * (kMcadPi / 180.0)));
        // A triangle whose longest edge on the surface exceeds the local
        // size (at its centroid) by the slack is bad by its size, reported
        // as worse than the angle bound by that factor so the worst go
        // first (6.3).
        const auto oversize = [&](const std::array<std::int64_t, 3>& rIds) {
            if (by_metric) {
                // The longest edge in the metric against the unit, by the slack.
                const auto t = in_metric(pos(rIds[0]), pos(rIds[1]), pos(rIds[2]));
                const double longest = std::max({detail::vec3_norm(detail::vec3_sub(t[1], t[2])),
                                                 detail::vec3_norm(detail::vec3_sub(t[2], t[0])),
                                                 detail::vec3_norm(detail::vec3_sub(t[0], t[1]))});
                const double s = longest / detail::kMeshCadSizeSlack;
                return s > 1.0 ? s : 0.0;
            }
            if (!p_refine_size)
                return 0.0;
            const Vec3& pa = pos(rIds[0]);
            const Vec3& pb = pos(rIds[1]);
            const Vec3& pc = pos(rIds[2]);
            const double longest = std::max({detail::vec3_norm(detail::vec3_sub(pb, pc)),
                                             detail::vec3_norm(detail::vec3_sub(pc, pa)),
                                             detail::vec3_norm(detail::vec3_sub(pa, pb))});
            const Vec3 centre{(pa[0] + pb[0] + pc[0]) / 3.0, (pa[1] + pb[1] + pc[1]) / 3.0,
                              (pa[2] + pb[2] + pc[2]) / 3.0};
            const double s = longest / (detail::kMeshCadSizeSlack * p_refine_size->At(centre));
            return s > 1.0 ? s : 0.0;
        };
        // The circumradius over the shortest edge, in the metric with a source.
        const auto quality_ratio = [&](const std::array<std::int64_t, 3>& rIds) {
            const auto t = in_metric(pos(rIds[0]), pos(rIds[1]), pos(rIds[2]));
            return mcad_ratio(t[0], t[1], t[2]);
        };
        ro.mRatio = [&](const detail::Cdt2d::Tri& rT) {
            std::array<std::int64_t, 3> ids{};
            // A fold first of all, even where the triangles a pole or a
            // stretched region keeps are exempt.
            if (folded(rT)) {
                for (int k = 0; k < 3; ++k)
                    ids[static_cast<std::size_t>(k)] = mesh_of.at(rT[static_cast<std::size_t>(k)]);
                return std::max(mcad_ratio(pos(ids[0]), pos(ids[1]), pos(ids[2])),
                                4.0 * ratio_bound);
            }
            if (exempt(rT, ids))
                return -1.0;
            const double q =
                by_metric ? quality_ratio(ids) : mcad_ratio(pos(ids[0]), pos(ids[1]), pos(ids[2]));
            const double s = oversize(ids);
            return s > 0.0 ? std::max(q, ratio_bound * (1.0 + s)) : q;
        };
        // The point: the lifted triangle's own circumcentre, carried to the
        // plane by the triangle's affine map (its barycentric coordinates
        // on the surface triangle, applied to the plane triangle): the
        // circumcentre in the triangle's own metric. The plane's
        // circumcentre is not that where the surface stretches the plane
        // unevenly (near a pole), and refinement on it need not stop there.
        ro.mCentre = [&](const detail::Cdt2d::Tri& rT) -> detail::Cdt2d::Vec2 {
            // A fold's lifted circumcentre means nothing: its centroid in
            // the plane, always inside it, splits it.
            if (folded(rT)) {
                const auto& xa = cdt.Point(rT[0]);
                const auto& xb = cdt.Point(rT[1]);
                const auto& xc = cdt.Point(rT[2]);
                return {(xa[0] + xb[0] + xc[0]) / 3.0, (xa[1] + xb[1] + xc[1]) / 3.0};
            }
            // With a metric source, the circumcentre in its space.
            const auto t = by_metric
                               ? in_metric(pos(mesh_of.at(rT[0])), pos(mesh_of.at(rT[1])),
                                           pos(mesh_of.at(rT[2])))
                               : std::array<Vec3, 3>{pos(mesh_of.at(rT[0])), pos(mesh_of.at(rT[1])),
                                                     pos(mesh_of.at(rT[2]))};
            const Vec3& pa = t[0];
            const Vec3& pb = t[1];
            const Vec3& pc = t[2];
            const Vec3 e1{pb[0] - pa[0], pb[1] - pa[1], pb[2] - pa[2]};
            const Vec3 e2{pc[0] - pa[0], pc[1] - pa[1], pc[2] - pa[2]};
            const double g11 = e1[0] * e1[0] + e1[1] * e1[1] + e1[2] * e1[2];
            const double g12 = e1[0] * e2[0] + e1[1] * e2[1] + e1[2] * e2[2];
            const double g22 = e2[0] * e2[0] + e2[1] * e2[1] + e2[2] * e2[2];
            const double det = g11 * g22 - g12 * g12;
            if (!(det > 0.0))
                return {std::numeric_limits<double>::quiet_NaN(), 0.0};
            // (O - A) . e_i = |e_i|^2 / 2 for O = A + al e1 + be e2.
            const double al = 0.5 * g22 * (g11 - g12) / det;
            const double be = 0.5 * g11 * (g22 - g12) / det;
            const auto& xa = cdt.Point(rT[0]);
            const auto& xb = cdt.Point(rT[1]);
            const auto& xc = cdt.Point(rT[2]);
            return {xa[0] + al * (xb[0] - xa[0]) + be * (xc[0] - xa[0]),
                    xa[1] + al * (xb[1] - xa[1]) + be * (xc[1] - xa[1])};
        };
        // Ruppert's insertion radii, which bound how close refinement puts
        // points (Ruppert 1995; Shewchuk 2002): with B the ratio bound and l
        // a skinny triangle's shortest edge, its circumcentre lies at least
        // its circumradius (at least B l) from every vertex of its cavity,
        // and the midpoint of a subsegment it encroaches at least B l /
        // sqrt(2) from that subsegment's ends. In a plane that is the
        // surface these always hold, and on a curved one nearly; where the
        // plane's Delaunay cavity is not the surface's (one affine map
        // cannot follow a metric that varies too much, as near a pole) a
        // point can land much closer: below half the radius it is declined,
        // so points do not pile up there, and the triangle is reported.
        const double slack = 0.5;
        // Where the surface stretches the plane, no point closer than h / 4
        // (see `stretched`), wherever its triangle is: refinement there does
        // not make the triangles it would then have to leave.
        const auto stretched_floor = [&](const detail::Cdt2d::Vec2& rX) {
            return !varying && stretched_at(rX) ? 0.25 * h : 0.0;
        };
        // A triangle bad by its size alone keeps its new point a third of
        // the local size from every vertex of its cavity, which its
        // circumcentre, at least half its longest edge from its corners,
        // meets.
        const auto size_only = [&](const detail::Cdt2d::Tri& rT) {
            if (!p_refine_size && !by_metric)
                return false;
            std::array<std::int64_t, 3> ids{};
            for (int k = 0; k < 3; ++k)
                ids[static_cast<std::size_t>(k)] = mesh_of.at(rT[static_cast<std::size_t>(k)]);
            const double q =
                by_metric ? quality_ratio(ids) : mcad_ratio(pos(ids[0]), pos(ids[1]), pos(ids[2]));
            return oversize(ids) > 0.0 && !(q > ratio_bound);
        };
        // A distance in the metric at a triangle's centroid (with a source).
        const auto triangle_metric = [&](const detail::Cdt2d::Tri& rT) {
            const Vec3& pa = pos(mesh_of.at(rT[0]));
            const Vec3& pb = pos(mesh_of.at(rT[1]));
            const Vec3& pc = pos(mesh_of.at(rT[2]));
            return metric_at({(pa[0] + pb[0] + pc[0]) / 3.0, (pa[1] + pb[1] + pc[1]) / 3.0,
                              (pa[2] + pb[2] + pc[2]) / 3.0},
                             nullptr);
        };
        const auto metric_dist = [](const std::array<double, 9>& rM, const Vec3& rA,
                                    const Vec3& rB) {
            const Vec3 d{rB[0] - rA[0], rB[1] - rA[1], rB[2] - rA[2]};
            double v = 0.0;
            for (std::size_t r = 0; r < 3; ++r)
                for (std::size_t c = 0; c < 3; ++c)
                    v += d[r] * rM[3 * r + c] * d[c];
            return std::sqrt(std::max(0.0, v));
        };
        ro.mAccept = [&](const detail::Cdt2d::Tri& rT, const detail::Cdt2d::Vec2& rC,
                         const std::vector<std::int64_t>& rAround) {
            if (by_metric && !folded(rT)) {
                // As below, every length in the metric: a third of the unit
                // for a triangle bad by its size alone.
                const std::array<double, 9> m = triangle_metric(rT);
                const Vec3& pa = pos(mesh_of.at(rT[0]));
                const Vec3& pb = pos(mesh_of.at(rT[1]));
                const Vec3& pc = pos(mesh_of.at(rT[2]));
                const double shortest = std::min(
                    {metric_dist(m, pa, pb), metric_dist(m, pb, pc), metric_dist(m, pc, pa)});
                const Vec3 x = lift(rC);
                const double radius = size_only(rT) ? 1.0 / 3.0 : slack * ratio_bound * shortest;
                for (const std::int64_t w : rAround) {
                    const auto it = mesh_of.find(w);
                    if (it != mesh_of.end() && metric_dist(m, pos(it->second), x) < radius)
                        return false;
                }
                return true;
            }
            const Vec3& pa = pos(mesh_of.at(rT[0]));
            const Vec3& pb = pos(mesh_of.at(rT[1]));
            const Vec3& pc = pos(mesh_of.at(rT[2]));
            const double shortest = std::min({detail::vec3_norm(detail::vec3_sub(pa, pb)),
                                              detail::vec3_norm(detail::vec3_sub(pb, pc)),
                                              detail::vec3_norm(detail::vec3_sub(pc, pa))});
            const Vec3 x = lift(rC);
            // A fold's centroid keeps a quarter of its shortest edge from
            // the cavity's vertices.
            const double radius =
                folded(rT)      ? std::max(0.25 * shortest, stretched_floor(rC))
                : size_only(rT) ? std::max(p_refine_size->At(x) / 3.0, stretched_floor(rC))
                                : std::max(slack * ratio_bound * shortest, stretched_floor(rC));
            for (const std::int64_t w : rAround) {
                const auto it = mesh_of.find(w);
                if (it != mesh_of.end() &&
                    detail::vec3_norm(detail::vec3_sub(pos(it->second), x)) < radius)
                    return false;
            }
            return true;
        };
        ro.mAcceptSplit = [&](std::int64_t A, std::int64_t B, const detail::Cdt2d::Tri& rT) {
            // A fold whose centroid encroaches a boundary piece splits it,
            // down to a quarter of the fold's shortest edge.
            if (folded(rT)) {
                const Vec3& pa = pos(mesh_of.at(rT[0]));
                const Vec3& pb = pos(mesh_of.at(rT[1]));
                const Vec3& pc = pos(mesh_of.at(rT[2]));
                const double shortest = std::min({detail::vec3_norm(detail::vec3_sub(pa, pb)),
                                                  detail::vec3_norm(detail::vec3_sub(pb, pc)),
                                                  detail::vec3_norm(detail::vec3_sub(pc, pa))});
                const auto& xa = cdt.Point(A);
                const auto& xb = cdt.Point(B);
                const detail::Cdt2d::Vec2 mid{0.5 * (xa[0] + xb[0]), 0.5 * (xa[1] + xb[1])};
                return 0.5 * detail::vec3_norm(
                                 detail::vec3_sub(pos(mesh_of.at(A)), pos(mesh_of.at(B)))) >=
                       std::max(0.25 * shortest, stretched_floor(mid));
            }
            if (by_metric) {
                // As below, every length in the metric at the triangle.
                const std::array<double, 9> m = triangle_metric(rT);
                const Vec3& r_a = pos(mesh_of.at(A));
                const Vec3& r_b = pos(mesh_of.at(B));
                if (size_only(rT))
                    return metric_dist(m, r_a, r_b) > detail::kMeshCadSizeSlack;
                const Vec3& pa = pos(mesh_of.at(rT[0]));
                const Vec3& pb = pos(mesh_of.at(rT[1]));
                const Vec3& pc = pos(mesh_of.at(rT[2]));
                const double shortest = std::min(
                    {metric_dist(m, pa, pb), metric_dist(m, pb, pc), metric_dist(m, pc, pa)});
                return 0.5 * metric_dist(m, r_a, r_b) >=
                       slack * ratio_bound * shortest / std::numbers::sqrt2;
            }
            // A boundary piece is sized by the field already: a triangle bad
            // by its size alone asks to split one only when the piece is
            // itself half again too long.
            if (size_only(rT)) {
                const Vec3& r_a = pos(mesh_of.at(A));
                const Vec3& r_b = pos(mesh_of.at(B));
                const Vec3 mid{0.5 * (r_a[0] + r_b[0]), 0.5 * (r_a[1] + r_b[1]),
                               0.5 * (r_a[2] + r_b[2])};
                return detail::vec3_norm(detail::vec3_sub(r_a, r_b)) >
                       detail::kMeshCadSizeSlack * p_refine_size->At(mid);
            }
            const Vec3& pa = pos(mesh_of.at(rT[0]));
            const Vec3& pb = pos(mesh_of.at(rT[1]));
            const Vec3& pc = pos(mesh_of.at(rT[2]));
            const double shortest = std::min({detail::vec3_norm(detail::vec3_sub(pa, pb)),
                                              detail::vec3_norm(detail::vec3_sub(pb, pc)),
                                              detail::vec3_norm(detail::vec3_sub(pc, pa))});
            const auto& xa = cdt.Point(A);
            const auto& xb = cdt.Point(B);
            const detail::Cdt2d::Vec2 mid{0.5 * (xa[0] + xb[0]), 0.5 * (xa[1] + xb[1])};
            return 0.5 * detail::vec3_norm(
                             detail::vec3_sub(pos(mesh_of.at(A)), pos(mesh_of.at(B)))) >=
                   std::max(slack * ratio_bound * shortest / std::numbers::sqrt2,
                            stretched_floor(mid));
        };
        ro.mMinAngle = [&](const detail::Cdt2d::Tri& rT) {
            std::array<std::int64_t, 3> ids{};
            for (int k = 0; k < 3; ++k)
                ids[static_cast<std::size_t>(k)] = mesh_of.at(rT[static_cast<std::size_t>(k)]);
            return by_metric ? quality_angle(pos(ids[0]), pos(ids[1]), pos(ids[2]))
                             : mcad_min_angle(pos(ids[0]), pos(ids[1]), pos(ids[2]));
        };
        // Points enter the map as they are inserted, so the measures can
        // lift them: refinement inserts, then asks the ratio of its star.
        std::int64_t next_lift = cdt.NumVertices();
        const auto catch_up = [&]() {
            for (; next_lift < cdt.NumVertices(); ++next_lift) {
                mesh_of[next_lift] = -(1 + static_cast<std::int64_t>(rF.mInterior.size()));
                rF.mInterior.push_back(lift(cdt.Point(next_lift)));
            }
        };
        const auto ratio = ro.mRatio;
        ro.mRatio = [&, ratio](const detail::Cdt2d::Tri& rT) {
            catch_up();
            return ratio(rT);
        };
        const auto min_angle = ro.mMinAngle;
        ro.mMinAngle = [&, min_angle](const detail::Cdt2d::Tri& rT) {
            catch_up();
            return min_angle(rT);
        };
        // Corner lopping (6.2.3): the input points are the ends of the
        // face's edges and any acute kink inside one (a pole's aside, which
        // has its own handling), their balls measured on the
        // surface, in 3-D, and carried from the earlier meshings, so a ball
        // only shrinks; each flip cycle carries them to the next.
        std::map<std::int64_t, double> lop_radius;  // cdt vertex -> radius
        if (rQ.mLopCorners) {
            std::set<std::int64_t> ends;
            const auto add_ends = [&](std::size_t U) {
                const auto& r_ids = rUses[U].mIds;
                if (!r_ids.empty()) {
                    ends.insert(r_ids.front());
                    ends.insert(r_ids.back());
                }
            };
            for (const auto& r_loop : rF.mLoops)
                for (const std::size_t u : r_loop)
                    add_ends(u);
            for (const std::size_t u : rF.mEmbedded)
                add_ends(u);
            for (const auto& [v, id] : mesh_of) {
                if (id >= 0 && pole_near(id) >= 0)
                    ro.mLopSkip.push_back(v);
                else if (id >= 0 && ends.count(id) != 0)
                    ro.mCorners.push_back(v);
            }
            std::sort(ro.mCorners.begin(), ro.mCorners.end());
            std::sort(ro.mLopSkip.begin(), ro.mLopSkip.end());
            // No corner but poles: nothing to lop (an empty list would make
            // every boundary sample an input point).
            ro.mLopCorners = !ro.mCorners.empty();
            if (rQ.pLopRadius)
                for (const std::int64_t v : ro.mCorners) {
                    const auto it = rQ.pLopRadius->find(pos(mesh_of.at(v)));
                    if (it != rQ.pLopRadius->end())
                        lop_radius[v] = it->second;
                }
            ro.mDistance = [&](std::int64_t P, std::int64_t V, const detail::Cdt2d::Vec2& rX) {
                catch_up();
                return detail::vec3_norm(
                    detail::vec3_sub(pos(mesh_of.at(P)), V >= 0 ? pos(mesh_of.at(V)) : lift(rX)));
            };
        }
        std::set<detail::Cdt2dSplitRequest> asked;
        for (int cycle = 0; cycle < 8; ++cycle) {
            ro.mLopRadius.assign(lop_radius.begin(), lop_radius.end());
            refined = cdt.Refine(ro);
            catch_up();
            for (const auto& r_l : refined.mLopped)
                lop_radius[r_l.mVertex] = r_l.mRadius;
            asked.insert(refined.mRequests.begin(), refined.mRequests.end());
            r_rec.mNumRefinementPoints += refined.mNumCircumcentres;
            rF.mRefinedSoFar += refined.mNumCircumcentres;
            ro.mMaxPoints -= refined.mNumCircumcentres;
            if (refined.mBudgetReached && refined.mNumCircumcentres > 0)
                rF.mRefineBudgetReached = true;
            if (ro.mMaxPoints <= 0 || surface_flips() == 0)
                break;
        }
        refined.mRequests.assign(asked.begin(), asked.end());
        for (const auto& r_q : refined.mRequests) {
            const auto it = origin.find(seg_key(r_q.mA, r_q.mB));
            if (it == origin.end() || pole_near(mesh_of.at(r_q.mA)) >= 0 ||
                pole_near(mesh_of.at(r_q.mB)) >= 0)
                continue;
            const Origin& r_o = it->second;
            const McadUse& r_u = rUses[r_o.mUse];
            const std::size_t n = r_u.mParams.size();
            const std::size_t piece = r_u.mSame ? r_o.mK : n - 2 - r_o.mK;
            std::size_t end = 0;
            if (r_q.mApex >= 0) {
                // The apex at the use's sample k is its piece's start when
                // the use runs with the master.
                const bool at_k = r_o.mStart == r_q.mApex;
                end = (at_k == r_u.mSame) ? 1 : 2;
            }
            if (r_q.mDistance > 0.0) {
                // At the ball's last radius: balls only shrink, so a piece
                // that reached past it at the ask still does.
                const auto it_r = lop_radius.find(r_q.mApex);
                rF.mLopAsks.push_back({static_cast<std::size_t>(r_u.mEdge), piece, end,
                                       it_r != lop_radius.end() ? it_r->second : r_q.mDistance});
                continue;
            }
            rF.mAsks.push_back({static_cast<std::size_t>(r_u.mEdge), piece, end});
        }
        for (const auto& [r_t, apex] : refined.mForced) {
            std::array<std::int64_t, 3> ids{};
            for (int k = 0; k < 3; ++k)
                ids[static_cast<std::size_t>(k)] = mesh_of.at(r_t[static_cast<std::size_t>(k)]);
            std::sort(ids.begin(), ids.end());
            forced.insert(ids);
            (void)apex;
        }
        for (const auto& r_a : refined.mSmallAngles) {
            const std::int64_t id = mesh_of.at(r_a.mVertex);
            corner_angle[id] = r_a.mAngleDeg;
            corner_x[id] = cdt.Point(r_a.mVertex);
        }
    }

    // Guarded smoothing (6.2.5): each interior point toward its star's
    // centroid (Laplacian) or area-weighted circumcentre (ODT, Chen and Xu
    // 2004), in the plane, kept only when no triangle of its star inverts
    // (MoveVertex's exact orient2d) and the star's smallest angle on the
    // surface does not drop (Field 1988). Lawson's flips follow, judged on
    // the surface (the larger smallest angle), so a pass never undoes what
    // the guard kept. Boundary points stay, so shared edges stay shared; a
    // star within h of a pole is left.
    const std::int64_t smooth_passes =
        rQ.mDeferSmoothing && !(rF.mAsks.empty() && rF.mLopAsks.empty()) ? 0 : rQ.mSmoothIterations;
    rF.mSmoothingDeferred = smooth_passes < rQ.mSmoothIterations;
    for (std::int64_t pass = 0; pass < smooth_passes; ++pass) {
        for (std::int64_t v = detail::Cdt2d::kFirstVertex; v < cdt.NumVertices(); ++v) {
            const auto it = mesh_of.find(v);
            if (it == mesh_of.end() || it->second >= 0 || cdt.OnConstraint(v))
                continue;
            const std::vector<detail::Cdt2d::Tri> star = cdt.Star(v);
            bool skip = false;
            double before = 180.0;
            for (const auto& r_t : star) {
                std::array<std::int64_t, 3> ids{};
                if (exempt(r_t, ids)) {
                    skip = true;
                    break;
                }
                before = std::min(before, quality_angle(pos(ids[0]), pos(ids[1]), pos(ids[2])));
            }
            if (skip || star.empty())
                continue;
            detail::Cdt2d::Vec2 target{0.0, 0.0};
            if (rQ.mSmoothMethod == MeshCadSmoothing::Laplacian) {
                const std::vector<std::int64_t> nbrs = cdt.Neighbours(v);
                for (const std::int64_t w : nbrs) {
                    target[0] += cdt.Point(w)[0];
                    target[1] += cdt.Point(w)[1];
                }
                target[0] /= double(nbrs.size());
                target[1] /= double(nbrs.size());
            } else {
                double total = 0.0;
                for (const auto& r_t : star) {
                    const auto& a = cdt.Point(r_t[0]);
                    const auto& b = cdt.Point(r_t[1]);
                    const auto& c = cdt.Point(r_t[2]);
                    const double bx = b[0] - a[0], by = b[1] - a[1];
                    const double cx = c[0] - a[0], cy = c[1] - a[1];
                    const double d = 2.0 * (bx * cy - by * cx);
                    if (!(d > 0.0))
                        continue;
                    const double b2 = bx * bx + by * by;
                    const double c2 = cx * cx + cy * cy;
                    const double area = 0.25 * d;
                    target[0] += area * (a[0] + (cy * b2 - by * c2) / d);
                    target[1] += area * (a[1] + (bx * c2 - cx * b2) / d);
                    total += area;
                }
                if (!(total > 0.0))
                    continue;
                target[0] /= total;
                target[1] /= total;
            }
            const Vec3 moved = lift(target);
            const std::int64_t self = it->second;
            double after = 180.0;
            for (const auto& r_t : star) {
                Vec3 p[3];
                for (int k = 0; k < 3; ++k)
                    p[k] = r_t[static_cast<std::size_t>(k)] == v
                               ? moved
                               : pos(mesh_of.at(r_t[static_cast<std::size_t>(k)]));
                after = std::min(after, quality_angle(p[0], p[1], p[2]));
            }
            if (!(after >= before) || !cdt.MoveVertex(v, target, false))
                continue;
            rF.mInterior[static_cast<std::size_t>(-self - 1)] = moved;
            ++r_rec.mNumSmoothed;
        }
        sides_upto = -1;  // points moved
        surface_flips();
    }

    // A fold refinement could not remove fails the face as degenerate
    // rather than being written folded. The boundary splits it asked for
    // are kept: the next round meshes it again on them, and only a fold
    // left after the last round (one past the face's points, or that no
    // split reaches) stays a failure.
    {
        std::int64_t folds = 0;
        for (const auto& r_t : cdt.InsideTriangles())
            if (folded(r_t))
                ++folds;
        if (folds > 0) {
            std::vector<std::array<std::size_t, 3>> asks = std::move(rF.mAsks);
            std::vector<McadLopAsk> lop_asks = std::move(rF.mLopAsks);
            fail(MeshCadFaceStatus::Degenerate,
                 std::to_string(folds) +
                     " triangles fold on the surface (their normals turn more than 120 "
                     "degrees from the surface's)");
            rF.mAsks = std::move(asks);
            rF.mLopAsks = std::move(lop_asks);
            rF.mFolded = true;
            return;
        }
    }

    // Lift, drop what a pole collapses, orient along the face's normal.
    double min_angle = 180.0;
    double max_angle = 0.0;
    double min_edge = std::numeric_limits<double>::infinity();
    double max_edge = 0.0;
    // The corners that keep triangles under the bound: refinement's small
    // input angles and the poles; the smallest angle each one forces, and
    // that of the rest (the bound the face reached).
    std::map<std::int64_t, double> pole_min;
    double bound = 180.0;
    // Curved elements (6.6): an interior edge's nodes are the surface at the
    // parameter points between its ends (1/2, or 1/3 and 2/3), kept once per
    // edge (by its plane vertices, in key order) for both its triangles; the
    // plane is a linear image of the parameters, so the fractions are the
    // parameters' too.
    // At a pole the parameters collapse: its plane vertices lie along a
    // degenerate segment, each with a parameter that means nothing on the
    // surface. An edge or element there takes the pole's parameters as the
    // point of that segment nearest the other end's (on a sphere, that end's
    // meridian), or its parameter midpoint would twist the element.
    const int order = rO.mOrder;
    std::map<std::int64_t, std::array<Vec2, 2>> pole_segment;
    if (order > 1) {
        std::map<std::int64_t, std::vector<Vec2>> at_pole;
        for (std::int64_t v = detail::Cdt2d::kFirstVertex; v < cdt.NumVertices(); ++v) {
            const auto it = mesh_of.find(v);
            if (it != mesh_of.end() && pole(it->second))
                at_pole[it->second].push_back(pl.ToUv(cdt.Point(v)));
        }
        for (const auto& [id, r_uv] : at_pole) {
            std::array<Vec2, 2> seg{r_uv.front(), r_uv.front()};
            double far = -1.0;
            for (std::size_t i = 0; i < r_uv.size(); ++i)
                for (std::size_t j = i + 1; j < r_uv.size(); ++j) {
                    const double d = std::hypot(r_uv[i][0] - r_uv[j][0], r_uv[i][1] - r_uv[j][1]);
                    if (d > far) {
                        far = d;
                        seg = {r_uv[i], r_uv[j]};
                    }
                }
            pole_segment.emplace(id, seg);
        }
    }
    const auto param_of = [&](std::int64_t V) { return pl.ToUv(cdt.Point(V)); };
    // The parameters of plane vertex `V`, seen from parameters `rToward`.
    const auto param_toward = [&](std::int64_t V, const Vec2& rToward) {
        const auto it = pole_segment.find(mesh_of.at(V));
        if (it == pole_segment.end())
            return param_of(V);
        const Vec2& a = it->second[0];
        const Vec2& b = it->second[1];
        const double dx = b[0] - a[0], dy = b[1] - a[1];
        const double len2 = dx * dx + dy * dy;
        if (!(len2 > 0.0))
            return a;
        const double t =
            std::clamp(((rToward[0] - a[0]) * dx + (rToward[1] - a[1]) * dy) / len2, 0.0, 1.0);
        return Vec2{a[0] + t * dx, a[1] + t * dy};
    };
    // A curved element's node at parameters `rUv`; in a flattening (6.4.4)
    // `rUv` is the flattening's, carried by the coarse triangle holding it
    // to its owner's parameters, so the node lies on that face's surface.
    const auto surface_at = [&](const Vec2& rUv) {
        Vec3 x{};
        if (pl.pDisc) {
            const detail::McadDisc::Hit hit = pl.pDisc->Locate(rUv);
            pl.pDisc->mSurfaces[static_cast<std::size_t>(hit.mOwner)]->Eval(
                hit.mUv[0], hit.mUv[1], x.data(), nullptr, nullptr);
        } else {
            r_s.Eval(rUv[0], rUv[1], x.data(), nullptr, nullptr);
        }
        return x;
    };
    // Untangling (6.6.3) moves nodes in their face's own parameters: a
    // flattened face's nodes have the flattening's, so it keeps none.
    const bool keep_uv = pl.pDisc == nullptr;
    detail::ArenaMap<std::pair<std::int64_t, std::int64_t>, std::array<std::int64_t, 2>> edge_nodes(
        arena);
    // The boundary pieces by their mesh points too, with the point each
    // starts at: at a pole (one point, several vertices along its segment)
    // a triangle can run along a piece from another of the pole's vertices,
    // and its nodes are still the piece's (built when first asked for).
    detail::ArenaMap<std::pair<std::int64_t, std::int64_t>, std::pair<Origin, std::int64_t>>
        origin_by_id(arena);
    bool origin_by_id_built = false;
    const auto find_by_id = [&](std::int64_t A,
                                std::int64_t B) -> const std::pair<Origin, std::int64_t>* {
        if (!origin_by_id_built) {
            for (const auto& [key, r_o] : origin) {
                const std::int64_t ia = mesh_of.at(key.first), ib = mesh_of.at(key.second);
                if (ia != ib)
                    origin_by_id.emplace(seg_key(ia, ib),
                                         std::make_pair(r_o, mesh_of.at(r_o.mStart)));
            }
            origin_by_id_built = true;
        }
        const auto it = origin_by_id.find(seg_key(mesh_of.at(A), mesh_of.at(B)));
        return it == origin_by_id.end() ? nullptr : &it->second;
    };
    // Keyed by mesh points, not vertices: at a pole (one point, several
    // vertices along its segment) or across a seam two triangles can share
    // an edge through different vertices of one point, and share its nodes.
    const auto interior_nodes = [&](std::int64_t A, std::int64_t B) {
        const std::int64_t ia = mesh_of.at(A), ib = mesh_of.at(B);
        const auto key = seg_key(ia, ib);
        auto it = edge_nodes.find(key);
        if (it == edge_nodes.end()) {
            std::array<std::int64_t, 2> ids{-1, -1};
            // The vertices at the key's first and second points.
            const std::int64_t va = ia == key.first ? A : B;
            const std::int64_t vb = ia == key.first ? B : A;
            const Vec2 ua = param_toward(va, param_of(vb));
            const Vec2 ub = param_toward(vb, param_of(va));
            for (int j = 1; j < order; ++j) {
                const double f = double(j) / order;
                ids[static_cast<std::size_t>(j - 1)] =
                    static_cast<std::int64_t>(rF.mHighOrder.size());
                const Vec2 uv{ua[0] + f * (ub[0] - ua[0]), ua[1] + f * (ub[1] - ua[1])};
                rF.mHighOrder.push_back(surface_at(uv));
                if (keep_uv)
                    rF.mHighOrderUv.push_back(uv);
            }
            it = edge_nodes.emplace(key, ids).first;
        }
        std::array<std::int64_t, 2> ids = it->second;
        if (ia != key.first && order == 3)
            std::swap(ids[0], ids[1]);
        return ids;
    };
    const std::vector<detail::Cdt2d::Tri> last = cdt.InsideTriangles();
    rF.mTriangles.reserve(rF.mTriangles.size() + last.size());
    for (const auto& r_t : last) {
        std::array<std::int64_t, 3> tri{};
        for (int k = 0; k < 3; ++k)
            tri[static_cast<std::size_t>(k)] = mesh_of.at(r_t[static_cast<std::size_t>(k)]);
        if (tri[0] == tri[1] || tri[1] == tri[2] || tri[0] == tri[2]) {
            ++r_rec.mNumDegenerateDropped;
            continue;
        }
        {
            const auto ang = mcad_angles(pos(tri[0]), pos(tri[1]), pos(tri[2]));
            for (const double a : ang)
                ++rF.mHistogram[std::min<std::size_t>(kMeshCadAngleBins - 1,
                                                      static_cast<std::size_t>(a / 10.0))];
            const double m = std::min({ang[0], ang[1], ang[2]});
            std::array<std::int64_t, 3> key = tri;
            std::sort(key.begin(), key.end());
            bool at_corner = forced.count(key) > 0;
            for (const std::int64_t id : tri) {
                const std::int64_t p = pole_near(id);
                if (p >= 0) {
                    auto [it, fresh] = pole_min.emplace(p, m);
                    if (!fresh)
                        it->second = std::min(it->second, m);
                    at_corner = true;
                }
                at_corner = at_corner || corner_angle.count(id) > 0;
            }
            if (!at_corner && !varying && rQ.mMinAngleDeg > 0.0 && m < rQ.mMinAngleDeg &&
                stretched(r_t)) {
                at_corner = true;
                ++rF.mNumStretched;
            }
            if (!at_corner)
                bound = std::min(bound, m);
            if (rQ.mMinAngleDeg > 0.0 && m < rQ.mMinAngleDeg)
                r_rec.mBelowBound = true;
        }
        std::array<std::int64_t, 3> cv = r_t;
        if (rBrepFace.mSwappedNormal) {
            std::swap(tri[1], tri[2]);
            std::swap(cv[1], cv[2]);
        }
        if (order > 1) {
            std::array<McadFace::CurvedEdge, 3> ce{};
            for (std::size_t k = 0; k < 3; ++k) {
                const std::int64_t a = cv[k];
                const std::int64_t b = cv[(k + 1) % 3];
                const auto it = origin.find(seg_key(a, b));
                const std::pair<Origin, std::int64_t>* p_id =
                    it == origin.end() ? find_by_id(a, b) : nullptr;
                if (it != origin.end() || p_id) {
                    // A boundary piece: the triangle runs from the use's
                    // sample k to k + 1 when it starts at mStart, and the
                    // use runs with the master when mSame.
                    const Origin& r_o = p_id ? p_id->first : it->second;
                    const McadUse& r_u = rUses[r_o.mUse];
                    const std::size_t n = r_u.mParams.size();
                    ce[k].mEdge = static_cast<std::int64_t>(r_u.mEdge);
                    ce[k].mPiece = static_cast<std::int64_t>(r_u.mSame ? r_o.mK : n - 2 - r_o.mK);
                    const bool at_start = p_id ? mesh_of.at(a) == p_id->second : a == r_o.mStart;
                    ce[k].mReversed = at_start != r_u.mSame;
                } else {
                    ce[k].mNodes = interior_nodes(a, b);
                }
            }
            for (std::size_t k = 0; k < 3; ++k)
                if (ce[k].mEdge >= 0 && ce[k].mEdge == ce[(k + 2) % 3].mEdge)
                    rF.mStraightCorner = true;
            // The centroid's parameters, a pole corner taken toward the
            // other two.
            Vec2 uv{0.0, 0.0};
            std::array<Vec2, 3> corner_uv{};
            for (std::size_t k = 0; k < 3; ++k) {
                const Vec2 ob = param_of(cv[(k + 1) % 3]);
                const Vec2 oc = param_of(cv[(k + 2) % 3]);
                const Vec2 c = param_toward(cv[k], {0.5 * (ob[0] + oc[0]), 0.5 * (ob[1] + oc[1])});
                corner_uv[k] = c;
                uv[0] += c[0] / 3.0;
                uv[1] += c[1] / 3.0;
            }
            Vec3 xs{}, nrm{};
            if (pl.pDisc) {
                // In a flattening: the corners' owner parameters (what the
                // all-quad centres start from), the centre lifted through
                // the coarse mesh, and the element's sign taken against its
                // corners' own normal, since a merged face's triangles can
                // lie on surfaces of either orientation.
                for (Vec2& r_c : corner_uv)
                    r_c = pl.pDisc->Locate(r_c).mUv;
                xs = surface_at(uv);
                const Vec3& pt0 = pos(tri[0]);
                const Vec3& pt1 = pos(tri[1]);
                const Vec3& pt2 = pos(tri[2]);
                const Vec3 a{pt1[0] - pt0[0], pt1[1] - pt0[1], pt1[2] - pt0[2]};
                const Vec3 b{pt2[0] - pt0[0], pt2[1] - pt0[1], pt2[2] - pt0[2]};
                nrm = detail::MathUtils::Cross(a, b);
            } else {
                Vec3 su{}, sv{};
                r_s.Eval(uv[0], uv[1], xs.data(), su.data(), sv.data());
                nrm = detail::MathUtils::Cross(su, sv);
                if (rBrepFace.mSwappedNormal)
                    nrm = {-nrm[0], -nrm[1], -nrm[2]};
            }
            rF.mCurvedCornerUv.push_back(corner_uv);
            rF.mCurvedEdges.push_back(ce);
            rF.mCurvedNormal.push_back(nrm);
            if (order == 3) {
                rF.mCurvedCentre.push_back(static_cast<std::int64_t>(rF.mHighOrder.size()));
                rF.mHighOrder.push_back(xs);
                if (keep_uv)
                    rF.mHighOrderUv.push_back(uv);
            }
        }
        for (int k = 0; k < 3; ++k) {
            const Vec3& o = pos(tri[static_cast<std::size_t>(k)]);
            const Vec3& p = pos(tri[static_cast<std::size_t>((k + 1) % 3)]);
            const Vec3& q = pos(tri[static_cast<std::size_t>((k + 2) % 3)]);
            const double ang =
                detail::MathUtils::AngleDeg(detail::vec3_sub(p, o), detail::vec3_sub(q, o));
            min_angle = std::min(min_angle, ang);
            max_angle = std::max(max_angle, ang);
            const double e = detail::vec3_norm(detail::vec3_sub(o, p));
            min_edge = std::min(min_edge, e);
            max_edge = std::max(max_edge, e);
        }
        rF.mTriangles.push_back(tri);
        // Merged faces (6.5.2): which face's coarse triangle holds it.
        if (pl.pDisc && pl.pDisc->mSurfaces.size() > 1) {
            const auto& xa = cdt.Point(r_t[0]);
            const auto& xb = cdt.Point(r_t[1]);
            const auto& xc = cdt.Point(r_t[2]);
            rF.mTriOwner.push_back(pl.pDisc
                                       ->Locate(pl.ToUv({(xa[0] + xb[0] + xc[0]) / 3.0,
                                                         (xa[1] + xb[1] + xc[1]) / 3.0}))
                                       .mOwner);
        }
    }
    if (rF.mTriangles.empty()) {
        // A face smaller than h whose loops are poles and a seam (a small
        // surface of revolution, roadmap 6.5.7) has no lattice point, and
        // every triangle of its boundary alone touches a pole or the seam
        // twice: the driver meshes it once more with an interior grid.
        rF.mCollapsed = true;
        return fail(MeshCadFaceStatus::Empty, "every triangle collapses on the surface");
    }
    r_rec.mNumTriangles = static_cast<std::int64_t>(rF.mTriangles.size());
    r_rec.mNumInteriorPoints = static_cast<std::int64_t>(rF.mInterior.size());
    r_rec.mMinAngleDeg = min_angle;
    r_rec.mMaxAngleDeg = max_angle;
    r_rec.mMinEdge = min_edge;
    r_rec.mMaxEdge = max_edge;
    r_rec.mBoundDeg = bound;
    if (rQ.mCollectSizes) {
        // Every point of the face once, in vertex order, with the surface's
        // outward normal and largest principal curvature where it sits.
        std::vector<char> seen(static_cast<std::size_t>(cdt.NumVertices()), 0);
        for (const auto& r_t : cdt.InsideTriangles())
            for (const std::int64_t v : r_t) {
                if (seen[static_cast<std::size_t>(v)])
                    continue;
                seen[static_cast<std::size_t>(v)] = 1;
                const std::int64_t id = mesh_of.at(v);
                Vec3 x{}, su{}, sv{};
                surface_x(cdt.Point(v), x.data(), su.data(), sv.data());
                detail::MeshCadSizeSample smp;
                smp.mX = pos(id);
                smp.mFace = r_rec.mFace;
                Vec3 n = detail::MathUtils::Cross(su, sv);
                const double len = detail::MathUtils::Norm(n);
                if (len > 0.0)
                    for (double& r_c : n)
                        r_c *= (rBrepFace.mSwappedNormal ? -1.0 : 1.0) / len;
                smp.mNormal = len > 0.0 ? n : Vec3{0.0, 0.0, 0.0};
                const auto [p_surface, uv] = params_x(cdt.Point(v));
                smp.mCurvature = p_surface->MaxCurvature(uv[0], uv[1]);
                rF.mSizeSamples.push_back(smp);
            }
    }
    if (!refined.mLopped.empty()) {
        // Corner lopping's corners (6.2.3), with what Pav and Walkington
        // (2005) state of them: Corollary 3's bound for the most any
        // boundary piece of the face turns (sampled tangents, in 3-D), on a
        // planar face, and whether the run is under it, finished, and kept
        // every triangle under min_angle within twice a ball's radius of its
        // corner (Lemma 7).
        double turning = 0.0;
        const auto add_turning = [&](std::size_t U) {
            const auto& r_tr = rTraces[U];
            const auto& r_p = rUses[U].mParams;
            if (!r_tr)
                return;
            for (std::size_t k = 0; k + 1 < r_p.size(); ++k)
                turning = std::max(turning, mcad_piece_turning(*r_tr, r_p[k], r_p[k + 1]));
        };
        for (const auto& r_loop : rF.mLoops)
            for (const std::size_t u : r_loop)
                add_turning(u);
        for (const std::size_t u : rF.mEmbedded)
            add_turning(u);
        // Planar: no principal curvature over a 7 by 7 grid of the patch
        // past one in a billion target sizes.
        bool planar = true;
        if (rF.pSurface) {
            const auto& r_box = rF.pSurface->Box();
            for (int i = 0; i <= 6 && planar; ++i)
                for (int j = 0; j <= 6 && planar; ++j)
                    planar =
                        !(rF.pSurface->MaxCurvature(r_box[0] + (r_box[1] - r_box[0]) * i / 6.0,
                                                    r_box[2] + (r_box[3] - r_box[2]) * j / 6.0) *
                              h >
                          1e-9);
        }
        const double inner_bound = planar ? detail::cdt2d_lop_bound_deg(turning) : 0.0;
        for (const auto& r_l : refined.mLopped) {
            MeshCadLoppedCorner c;
            c.mFace = r_rec.mFace;
            c.mPoint = mesh_of.at(r_l.mVertex);
            c.mAngleDeg = r_l.mAngleDeg;
            c.mLfs0 = r_l.mLfs0;
            c.mLopRadius = r_l.mRadius;
            c.mTurningDeg = turning * (180.0 / kMcadPi);
            c.mStatedBoundDeg = inner_bound;
            c.mNumForced = r_l.mNumForced;
            c.mMinForcedDeg = r_l.mMinForcedDeg;
            c.mWithinTwoRadii = r_l.mWithinTwoRadii;
            if (!planar)
                c.mReason = "the face is curved; Corollary 3 is proved for a planar domain";
            else if (!(inner_bound > 0.0))
                c.mReason = "a boundary piece turns more than 60 degrees";
            else if (!(rQ.mMinAngleDeg < inner_bound))
                c.mReason = "min_angle is not under the bound for the face's turning";
            else if (rF.mRefineBudgetReached || refined.mBudgetReached ||
                     refined.mNumUnresolved > 0)
                c.mReason = "refinement did not finish";
            else if (!r_l.mWithinTwoRadii)
                c.mReason = "a triangle under min_angle reaches past twice the ball's radius";
            c.mGuaranteed = c.mReason.empty();
            rF.mLopped.emplace_back(pos(c.mPoint), c);
            if (rQ.mMinAngleDeg > 0.0 && r_l.mAngleDeg < 60.0) {
                // Still a small input angle, as concentric shells report one.
                corner_angle[c.mPoint] = r_l.mAngleDeg;
                corner_x[c.mPoint] = cdt.Point(r_l.mVertex);
            }
        }
    }
    if (rQ.mMinAngleDeg > 0.0) {
        // The corners, in mesh-point order: small input angles with the
        // smallest angle of the triangles they force on the surface, and
        // the poles the face's triangles touch.
        std::map<std::int64_t, double> forced_min;
        for (const auto& [r_t, apex] : refined.mForced) {
            std::array<std::int64_t, 3> ids{};
            for (int k = 0; k < 3; ++k)
                ids[static_cast<std::size_t>(k)] = mesh_of.at(r_t[static_cast<std::size_t>(k)]);
            const double m = mcad_min_angle(pos(ids[0]), pos(ids[1]), pos(ids[2]));
            auto [it, fresh] = forced_min.emplace(mesh_of.at(apex), m);
            if (!fresh)
                it->second = std::min(it->second, m);
        }
        for (const auto& [id, deg] : corner_angle) {
            MeshCadCorner c;
            c.mFace = r_rec.mFace;
            c.mPoint = id;
            const Vec2 uv = params_x(corner_x.at(id)).second;
            c.mU = uv[0];
            c.mV = uv[1];
            c.mX = pos(id);
            c.mAngleDeg = deg;
            const auto it = forced_min.find(id);
            if (it != forced_min.end())
                c.mMinForcedDeg = it->second;
            r_rec.mMinInputAngleDeg = std::min(r_rec.mMinInputAngleDeg, deg);
            r_rec.mSmallAngleCorners.push_back(c);
        }
        for (const auto& [id, m] : pole_min) {
            MeshCadCorner c;
            c.mFace = r_rec.mFace;
            c.mPoint = id;
            for (const auto& r_poly : loops)
                for (const McadEntry& r_e : r_poly)
                    if (r_e.mId == id) {
                        c.mU = r_e.mUv[0];
                        c.mV = r_e.mUv[1];
                    }
            c.mX = pos(id);
            c.mMinForcedDeg = m;
            c.mReach = pole_reach;
            c.mPole = true;
            r_rec.mSmallAngleCorners.push_back(c);
        }
        std::sort(
            r_rec.mSmallAngleCorners.begin(), r_rec.mSmallAngleCorners.end(),
            [](const MeshCadCorner& rA, const MeshCadCorner& rB) { return rA.mPoint < rB.mPoint; });
    }
}

}  // namespace meshioplusplus::detail::mcad_detail
