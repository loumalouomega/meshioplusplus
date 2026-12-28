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

/// The elements marked in @p rStraight, appended to @p rFolds.
void mcad_note_folds(const std::vector<char>& rStraight, const double* pX,
                     const std::vector<std::size_t>& rFace,
                     const std::function<std::vector<std::int64_t>(std::size_t)>& rCorners,
                     std::vector<McadFold>& rFolds) {
    for (std::size_t e = 0; e < rStraight.size(); ++e) {
        if (!rStraight[e])
            continue;
        const std::vector<std::int64_t> corners = rCorners(e);
        const auto at = [&](std::size_t I) {
            const double* p = pX + 3 * corners[I % corners.size()];
            return Vec3{p[0], p[1], p[2]};
        };
        McadFold fold;
        fold.mFace = rFace[e];
        for (std::size_t i = 0; i < corners.size(); ++i) {
            fold.mX = detail::vec3_add(
                fold.mX, detail::vec3_scale(at(i), 1.0 / static_cast<double>(corners.size())));
            fold.mSize =
                std::max(fold.mSize, detail::vec3_norm(detail::vec3_sub(at(i + 1), at(i))));
        }
        rFolds.push_back(fold);
    }
}

MeshCadSurfaceResult mcad_assemble_and_curve(McadAssembleInput& rIn) {
    const MeshCadSurfaceOptions& options = rIn.rOptions;
    const MeshCadSurfaceExtras& extras = rIn.rExtras;
    MeshCadSurfaceExtrasReport* extras_report = rIn.pExtrasReport;
    const detail::MeshCadMetricField* metric = rIn.pMetric;
    const int in_quad_order = rIn.mQuadOrder;
    MeshCadSurfaceResult& result = rIn.rResult;
    std::vector<McadFace>& faces = rIn.rFaces;
    const std::size_t nf = faces.size();
    const std::vector<McadUse>& uses = rIn.rUses;
    const std::vector<std::optional<detail::TrimTrace>>& traces = rIn.rTraces;
    const std::vector<McadEdge>& edges = rIn.rEdges;
    const std::vector<Vec3>& boundary = rIn.rBoundary;
    const std::vector<char>& suppressed = rIn.rSuppressed;
    const std::vector<MeshCadMergedFace>& merged_found = rIn.rMergedFound;
    const std::int64_t boundary_refinement = rIn.mBoundaryRefinement;
    const double tol = rIn.mTol;
    const detail::MeshCadSizeField* size_field = rIn.pSize;
    std::vector<detail::MeshCadSizeSample>* size_samples = rIn.pSamples;
    std::vector<std::vector<std::int64_t>>* chains = rIn.pChains;
    const auto warn = [&](const std::string& rMsg) {
        log::warn("mesh_cad_surface: {}", rMsg);
        result.mWarnings.push_back(rMsg);
    };
    (void)tol;
    (void)size_field;
    (void)size_samples;
    (void)chains;
    (void)metric;
    (void)in_quad_order;
    (void)extras_report;
    (void)suppressed;
    (void)merged_found;
    (void)boundary_refinement;
    const std::vector<double>& edge_tol = rIn.rEdgeTol;
    auto& tol_accepted = rIn.rTolAccepted;
    const std::vector<double>& projection_accepted = rIn.rProjectionAccepted;
    const auto accepted = [&](std::int64_t E, double Gap, const char* pWhere, double Declared) {
        if (E < 0)
            return;
        auto& r_g = tol_accepted[{static_cast<std::size_t>(E), pWhere}];
        r_g.first = std::max(r_g.first, Gap);
        r_g.second = std::max(r_g.second, Declared);
    };
    (void)warn;
    (void)accepted;

    // Assemble in face order.
    std::size_t np = boundary.size();
    std::vector<std::int64_t> interior_base(nf, 0);
    for (std::size_t f = 0; f < nf; ++f) {
        interior_base[f] = static_cast<std::int64_t>(np);
        if (faces[f].mRecord.mStatus == MeshCadFaceStatus::Ok)
            np += faces[f].mInterior.size();
    }
    // Curved elements (6.6): after the points above, each edge piece's own
    // nodes (on the edge, by arc length, shared by every face and line that
    // runs along it), then each face's (the surface at parameter points).
    const int order = options.mOrder;
    const std::size_t np_linear = np;
    std::vector<std::vector<std::int64_t>> piece_base(edges.size());
    std::vector<Vec3> piece_points;
    // Each piece node's edge, its arc-length fraction on the master's trace
    // and the fractions it may slide between when untangling (6.6.3).
    std::vector<std::size_t> piece_edge;
    std::vector<std::array<double, 3>> piece_frac;
    std::vector<std::int64_t> high_base(nf, 0);
    if (order > 1) {
        for (std::size_t e = 0; e < edges.size(); ++e) {
            const McadEdge& r_e = edges[e];
            if (r_e.mFail != MeshCadFaceStatus::Ok || r_e.mSamples.mDegenerate)
                continue;
            const std::vector<std::int64_t>& r_ids = uses[r_e.mMaster].mIds;
            const auto pts = detail::edge_piece_points(*traces[r_e.mMaster], r_e.mSamples, order);
            piece_base[e].assign(r_ids.size() - 1, -1);
            for (std::size_t k = 0; k + 1 < r_ids.size(); ++k) {
                if (r_ids[k] == r_ids[k + 1])
                    continue;
                piece_base[e][k] = static_cast<std::int64_t>(np + piece_points.size());
                const double f0 = r_e.mSamples.mFractions[k];
                const double d = r_e.mSamples.mFractions[k + 1] - f0;
                for (int j = 0; j + 1 < order; ++j) {
                    piece_points.push_back(
                        pts[k * static_cast<std::size_t>(order - 1) + static_cast<std::size_t>(j)]);
                    piece_edge.push_back(e);
                    // Order 3's two nodes keep their order: each slides in
                    // its own half of the piece.
                    const double inner_lo = order == 3 && j == 1 ? 0.5 : 0.05;
                    const double inner_hi = order == 3 && j == 0 ? 0.5 : 0.95;
                    piece_frac.push_back({f0 + d * double(j + 1) / double(order), f0 + inner_lo * d,
                                          f0 + inner_hi * d});
                }
            }
        }
        np += piece_points.size();
        for (std::size_t f = 0; f < nf; ++f) {
            high_base[f] = static_cast<std::int64_t>(np);
            if (faces[f].mRecord.mStatus == MeshCadFaceStatus::Ok)
                np += faces[f].mHighOrder.size();
        }
    }
    if (static_cast<std::int64_t>(np) > options.mMaxPoints)
        throw std::length_error(std::string(kMcadPrefix) + "the mesh would have more than " +
                                std::to_string(options.mMaxPoints) + " points");
    NDArray points = NDArray::Uninit(DType::Float64, {np, std::size_t{3}});
    double* px = points.As<double>();
    for (std::size_t i = 0; i < boundary.size(); ++i)
        for (int k = 0; k < 3; ++k)
            px[3 * i + static_cast<std::size_t>(k)] = boundary[i][static_cast<std::size_t>(k)];
    for (std::size_t i = 0; i < piece_points.size(); ++i)
        for (std::size_t k = 0; k < 3; ++k)
            px[3 * (np_linear + i) + k] = piece_points[i][k];
    // A curved element's nodes, in triangle6 / triangle10 order, and the
    // normal its Jacobian is signed against.
    std::vector<std::array<std::int64_t, 10>> curved;
    std::vector<Vec3> curved_normal;
    std::vector<std::size_t> curved_face;
    std::vector<std::array<Vec2, 3>> curved_uv;
    // Each curved element's sides' edges (-1 inside the face), corner k to
    // corner k + 1.
    std::vector<std::array<std::int64_t, 3>> curved_side;
    std::int64_t untangled = 0;
    std::vector<std::array<std::int64_t, 3>> tris;
    std::vector<std::int64_t> tri_face;
    std::vector<std::vector<std::int64_t>> face_cells(nf);
    result.mMinAngleDeg = 180.0;
    result.mMinEdge = std::numeric_limits<double>::infinity();
    // A merged pair's records (6.5.2): the triangles, angles and edges of
    // each face's own share of the host's meshing.
    std::vector<char> dropped_edge(edges.size(), 0);
    for (std::size_t f = 0; f < nf; ++f) {
        McadFace& r_h = faces[f];
        if (r_h.mMergedSlivers.empty())
            continue;
        if (r_h.mRecord.mStatus != MeshCadFaceStatus::Ok) {
            // The slivers share their host's outcome.
            for (const std::size_t s : r_h.mMergedSlivers) {
                MeshCadFaceRecord& r_sr = faces[s].mRecord;
                r_sr.mStatus = r_h.mRecord.mStatus;
                r_sr.mReason = "meshed with face " + std::to_string(f) + ": " + r_h.mRecord.mReason;
            }
            continue;
        }
        for (const auto& r_shared : r_h.mSharedEdges)
            for (const std::size_t e : r_shared)
                dropped_edge[e] = 1;
        // Per owner: the host first, then its slivers in the order they joined.
        const std::size_t members = r_h.mMergedSlivers.size() + 1;
        std::vector<MeshCadFaceRecord*> rec{&r_h.mRecord};
        for (const std::size_t s : r_h.mMergedSlivers)
            rec.push_back(&faces[s].mRecord);
        std::vector<std::int64_t> count(members, 0);
        std::vector<double> amin(members, 180.0), amax(members, 0.0);
        std::vector<double> emin(members, std::numeric_limits<double>::infinity());
        std::vector<double> emax(members, 0.0);
        for (std::size_t t = 0; t < r_h.mTriangles.size(); ++t) {
            std::size_t o =
                t < r_h.mTriOwner.size() ? static_cast<std::size_t>(r_h.mTriOwner[t]) : 0;
            if (o >= members)
                o = 0;
            const auto& r_t = r_h.mTriangles[t];
            const auto at = [&](std::int64_t Id) -> const Vec3& {
                return Id >= 0 ? boundary[static_cast<std::size_t>(Id)]
                               : r_h.mInterior[static_cast<std::size_t>(-Id - 1)];
            };
            const auto ang = mcad_angles(at(r_t[0]), at(r_t[1]), at(r_t[2]));
            ++count[o];
            for (std::size_t k = 0; k < 3; ++k) {
                amin[o] = std::min(amin[o], ang[k]);
                amax[o] = std::max(amax[o], ang[k]);
                const double e =
                    detail::vec3_norm(detail::vec3_sub(at(r_t[k]), at(r_t[(k + 1) % 3])));
                emin[o] = std::min(emin[o], e);
                emax[o] = std::max(emax[o], e);
            }
        }
        const MeshCadFaceRecord whole = r_h.mRecord;
        for (std::size_t o = 0; o < members; ++o) {
            if (count[o] == 0) {
                // Its share is empty: the pair's own extremes.
                rec[o]->mMinAngleDeg = whole.mMinAngleDeg;
                rec[o]->mMaxAngleDeg = whole.mMaxAngleDeg;
                rec[o]->mMinEdge = whole.mMinEdge;
                rec[o]->mMaxEdge = whole.mMaxEdge;
                rec[o]->mBoundDeg = whole.mBoundDeg;
                rec[o]->mNumTriangles = 0;
                continue;
            }
            rec[o]->mNumTriangles = count[o];
            rec[o]->mMinAngleDeg = amin[o];
            rec[o]->mMaxAngleDeg = amax[o];
            rec[o]->mMinEdge = emin[o];
            rec[o]->mMaxEdge = emax[o];
        }
        for (std::size_t o = 1; o < members; ++o) {
            rec[o]->mBoundDeg = count[o] > 0 ? amin[o] : whole.mBoundDeg;
            rec[o]->mBelowBound =
                options.mMinAngleDeg > 0.0 && count[o] > 0 && amin[o] < options.mMinAngleDeg;
        }
    }
    for (std::size_t f = 0; f < nf; ++f) {
        McadFace& r_f = faces[f];
        for (const auto& [u, r_why] : r_f.mSkipped)
            warn("face " + std::to_string(f) + ": an embedded edge (trim " +
                 std::to_string(uses[u].mTrimIndex) + ") is not meshed: " + r_why);
        if (r_f.mMeanMetric)
            warn("face " + std::to_string(f) +
                 ": folded in the varying metric, so meshed in its mean metric "
                 "(roadmap 6.4.1)");
        if (r_f.mRoute == McadFace::Route::Declined)
            warn("face " + std::to_string(f) + ": not reparametrised (condition number " +
                 std::to_string(r_f.mRouteCond) + "): " + r_f.mRouteWhy + " (roadmap 6.4.4)");
        if (extras_report &&
            (r_f.mRoute == McadFace::Route::Taken || r_f.mRoute == McadFace::Route::Declined)) {
            MeshCadReparamFace rec;
            rec.mFace = static_cast<std::int64_t>(f);
            rec.mConditionNumber = r_f.mRouteCond;
            rec.mConditionNumberDisc = r_f.mRouteCondDisc;
            rec.mTaken = r_f.mRoute == McadFace::Route::Taken;
            rec.mMethod = rec.mTaken ? r_f.mRouteMethod : 0;
            rec.mReason = rec.mTaken ? std::string() : r_f.mRouteWhy;
            extras_report->mReparametrised.push_back(std::move(rec));
        }
        if (r_f.mNumStretched > 0)
            warn("face " + std::to_string(f) + ": " + std::to_string(r_f.mNumStretched) +
                 " triangles stay under min_angle where its parameters stretch the surface "
                 "more than twofold against the face's plane; metric = \"varying\" meshes them "
                 "in the surface's own metric (roadmap 6.4.1)");
        if (r_f.mRecord.mStatus != MeshCadFaceStatus::Ok) {
            ++result.mNumFailed;
            if (r_f.mRecord.mStatus == MeshCadFaceStatus::Empty && r_f.mRecord.mReason.empty())
                r_f.mRecord.mReason = "nothing to mesh";
            warn("face " + std::to_string(f) + " is not meshed (" +
                 mesh_cad_face_status_name(r_f.mRecord.mStatus) + "): " + r_f.mRecord.mReason);
            continue;
        }
        const std::int64_t base = interior_base[f];
        for (std::size_t i = 0; i < r_f.mInterior.size(); ++i)
            for (int k = 0; k < 3; ++k)
                px[3 * (static_cast<std::size_t>(base) + i) + static_cast<std::size_t>(k)] =
                    r_f.mInterior[i][static_cast<std::size_t>(k)];
        if (order > 1)
            for (std::size_t i = 0; i < r_f.mHighOrder.size(); ++i)
                for (std::size_t k = 0; k < 3; ++k)
                    px[3 * (static_cast<std::size_t>(high_base[f]) + i) + k] = r_f.mHighOrder[i][k];
        face_cells[f].reserve(face_cells[f].size() + r_f.mTriangles.size());
        for (std::size_t t = 0; t < r_f.mTriangles.size(); ++t) {
            auto tri = r_f.mTriangles[t];
            for (std::int64_t& r_v : tri)
                if (r_v < 0)
                    r_v = base + (-r_v - 1);
            // A merged pair's triangle (6.5.2) keeps the face it lies in.
            const std::size_t o = !r_f.mMergedSlivers.empty() && t < r_f.mTriOwner.size()
                                      ? static_cast<std::size_t>(r_f.mTriOwner[t])
                                      : 0;
            const std::size_t owner =
                o >= 1 && o <= r_f.mMergedSlivers.size() ? r_f.mMergedSlivers[o - 1] : f;
            face_cells[owner].push_back(static_cast<std::int64_t>(tris.size()));
            tris.push_back(tri);
            tri_face.push_back(static_cast<std::int64_t>(owner));
            if (order == 1)
                continue;
            std::array<std::int64_t, 10> elem{};
            elem.fill(-1);
            std::size_t inner_slot = 0;
            for (; inner_slot < 3; ++inner_slot)
                elem[inner_slot] = tri[inner_slot];
            for (std::size_t k = 0; k < 3; ++k) {
                const McadFace::CurvedEdge& r_c = r_f.mCurvedEdges[t][k];
                std::array<std::int64_t, 2> ids{-1, -1};
                if (r_c.mEdge >= 0) {
                    const std::int64_t first = piece_base[static_cast<std::size_t>(r_c.mEdge)]
                                                         [static_cast<std::size_t>(r_c.mPiece)];
                    if (first < 0)
                        throw std::logic_error(std::string(kMcadPrefix) +
                                               "internal error: a curved element runs along "
                                               "a collapsed piece");
                    for (int j = 0; j + 1 < order; ++j)
                        ids[static_cast<std::size_t>(j)] = first + j;
                    if (r_c.mReversed && order == 3)
                        std::swap(ids[0], ids[1]);
                } else {
                    for (int j = 0; j + 1 < order; ++j)
                        ids[static_cast<std::size_t>(j)] =
                            high_base[f] + r_c.mNodes[static_cast<std::size_t>(j)];
                }
                for (int j = 0; j + 1 < order; ++j)
                    elem[inner_slot++] = ids[static_cast<std::size_t>(j)];
            }
            if (order == 3)
                elem[inner_slot] = high_base[f] + r_f.mCurvedCentre[t];
            curved.push_back(elem);
            curved_normal.push_back(r_f.mCurvedNormal[t]);
            // The face whose surface holds it: a merged pair's triangle
            // (6.5.2) its own face's.
            curved_face.push_back(owner);
            curved_uv.push_back(t < r_f.mCurvedCornerUv.size() ? r_f.mCurvedCornerUv[t]
                                                               : std::array<Vec2, 3>{});
            curved_side.push_back({r_f.mCurvedEdges[t][0].mEdge, r_f.mCurvedEdges[t][1].mEdge,
                                   r_f.mCurvedEdges[t][2].mEdge});
        }
        result.mNumDegenerateDropped += r_f.mRecord.mNumDegenerateDropped;
        result.mNumRefinementPoints += r_f.mRecord.mNumRefinementPoints;
        result.mNumSmoothed += r_f.mRecord.mNumSmoothed;
        result.mNumFacesBelowBound += r_f.mRecord.mBelowBound ? 1 : 0;
        for (std::size_t b = 0; b < kMeshCadAngleBins; ++b)
            result.mAngleHistogram[b] += r_f.mHistogram[b];
        result.mMinAngleDeg = std::min(result.mMinAngleDeg, r_f.mRecord.mMinAngleDeg);
        result.mMaxAngleDeg = std::max(result.mMaxAngleDeg, r_f.mRecord.mMaxAngleDeg);
        result.mMinEdge = std::min(result.mMinEdge, r_f.mRecord.mMinEdge);
        result.mMaxEdge = std::max(result.mMaxEdge, r_f.mRecord.mMaxEdge);
    }
    if (tris.empty()) {
        result.mMinAngleDeg = 0.0;
        result.mMinEdge = 0.0;
    }

    // Quadrilaterals (6.8): each face's triangles recombined, best pair
    // first, into a quad block beside the triangles left; or, all-quad, the
    // quad-dominant mesh of twice the size (meshed at order 2, so every edge
    // has its midpoint on the geometry, shared by the faces beside it) split
    // through those midpoints and a centre lifted from the corners'
    // parameters: a quad into four and a triangle into three.
    const bool all_quads = extras.mQuads == MeshCadQuads::All && order == 2;
    const bool dominant = extras.mQuads == MeshCadQuads::Dominant;
    // Curved quads (6.8.3): all-quad at order 2 or 3 (quad9, quad16, split
    // from the order-2 coarse mesh), or quad-dominant at order 2 or 3, whose
    // quads and the triangles left are curved alike. They are judged, and
    // untangled, once built, below.
    const int quad_order = all_quads ? in_quad_order : (dominant ? order : 1);
    const bool curved_quads = quad_order >= 2;
    if (order > 1 && !curved_quads) {
        // Untangling (6.6.3) first: face by face, each moving only its own
        // nodes (the edges' are shared and stay), so faces run in parallel.
        // Straightening an element left invalid moves nodes its neighbours
        // share, so the result is kept only when it straightens fewer
        // elements than straightening alone would; it never straightens
        // more.
        std::vector<double> plain;
        std::vector<char> straight, plain_straight;
        std::int64_t plain_count = 0, plain_still = 0;
        if (extras.mUntangle) {
            plain.assign(px, px + 3 * np);
            plain_count = mcad_straighten(order, curved, curved_normal, plain.data(), plain_still,
                                          &plain_straight);
        }
        if (extras.mUntangle && plain_count > 0) {
            std::vector<std::vector<std::size_t>> elems_of(nf);
            for (std::size_t e = 0; e < curved.size(); ++e)
                elems_of[curved_face[e]].push_back(e);
            std::vector<std::int64_t> fixed(nf, 0);
            parallel_for(
                nf,
                [&](std::size_t f) {
                    McadFace& r_f = faces[f];
                    if (elems_of[f].empty() || r_f.mHighOrderUv.size() != r_f.mHighOrder.size())
                        return;
                    std::vector<detail::CurvedUntangleElement> els;
                    els.reserve(elems_of[f].size());
                    for (const std::size_t e : elems_of[f])
                        els.push_back(
                            detail::curved_untangle_triangle(curved[e], curved_normal[e]));
                    std::vector<std::int64_t> free(r_f.mHighOrder.size());
                    for (std::size_t i = 0; i < free.size(); ++i)
                        free[i] = high_base[f] + static_cast<std::int64_t>(i);
                    std::vector<std::array<double, 2>> uv(r_f.mHighOrderUv.begin(),
                                                          r_f.mHighOrderUv.end());
                    const detail::BrepSurfaceEval& r_s = *r_f.pSurface;
                    const auto rep = detail::curved_untangle(
                        order, els, px, free, uv, [&](const std::array<double, 2>& rUv) {
                            Vec3 x{};
                            r_s.Eval(rUv[0], rUv[1], x.data(), nullptr, nullptr);
                            return x;
                        });
                    fixed[f] = rep.mInvalidBefore - rep.mInvalidAfter;
                    for (std::size_t i = 0; i < uv.size(); ++i)
                        r_f.mHighOrderUv[i] = uv[i];
                },
                1);
            for (const std::int64_t n : fixed)
                untangled += n;
            mcad_untangle_edges(order, curved, curved_normal, px, faces, high_base, edges, traces,
                                np_linear, piece_edge, piece_frac);
        }
        std::int64_t still = 0;
        result.mNumCurvedStraightened =
            mcad_straighten(order, curved, curved_normal, px, still, &straight);
        if (extras.mUntangle) {
            if (result.mNumCurvedStraightened >= plain_count) {
                std::copy(plain.begin(), plain.end(), px);
                still = plain_still;
                straight.swap(plain_straight);
                result.mNumCurvedStraightened = plain_count;
                untangled = 0;
            } else {
                untangled = plain_count - result.mNumCurvedStraightened;
            }
        }
        if (rIn.pFolds)
            mcad_note_folds(
                straight, px, curved_face,
                [&](std::size_t E) {
                    return std::vector<std::int64_t>(curved[E].begin(), curved[E].begin() + 3);
                },
                *rIn.pFolds);
        if (untangled > 0)
            log::debug("mesh_cad_surface: {} curved elements untangled", untangled);
        if (result.mNumCurvedStraightened > 0)
            warn(std::to_string(result.mNumCurvedStraightened) +
                 " curved elements had a Jacobian that is not positive everywhere and are kept "
                 "straight-sided");
        if (still > 0)
            warn(std::to_string(still) +
                 " elements stay invalid even straight-sided against their face's normal");
    }
    // Curved quads: each quad's nodes 4.. in quad9 / quad16 order, and each
    // sub-edge's nodes (a coarse edge's half, a spoke from a coarse edge's
    // midpoint to its cell's centre, or a quad-dominant quad's edge, the
    // triangles' own) by its two ends, listed from the key's first end.
    std::vector<std::array<std::int64_t, 4>> quads;
    std::vector<std::int64_t> quad_face;
    std::vector<std::size_t> quad_geo;  ///< the face whose surface holds it
    std::vector<std::array<std::int64_t, 12>> quad_hi;
    std::vector<Vec3> quad_normal;
    detail::ScopedArena arena;
    detail::ArenaMap<std::pair<std::int64_t, std::int64_t>, std::array<std::int64_t, 2>> sub_edge(
        arena);
    std::vector<Vec3> centres;
    // The points made inside a face for curved quads, with their face and
    // parameters: untangling moves them there.
    detail::ArenaMap<std::int64_t, std::pair<std::size_t, Vec2>> made_uv(arena);
    const auto sub_nodes_of = [&](std::int64_t A, std::int64_t B) {
        const auto key = std::minmax(A, B);
        std::array<std::int64_t, 2> n = sub_edge.at({key.first, key.second});
        if (A != key.first && quad_order == 3)
            std::swap(n[0], n[1]);
        return n;
    };
    // The coarse elements' corners, faces and parameters, for untangling
    // the curved quads by their corners inside a face.
    std::vector<std::array<std::int64_t, 3>> coarse_corners;
    std::vector<std::size_t> coarse_face;
    std::vector<std::array<Vec2, 3>> coarse_uv;
    if (curved_quads && extras.mUntangle)
        for (std::size_t t = 0; t < curved.size(); ++t) {
            coarse_corners.push_back({curved[t][0], curved[t][1], curved[t][2]});
            coarse_face.push_back(curved_face[t]);
            coarse_uv.push_back(curved_uv[t]);
        }
    if (extras.mQuads != MeshCadQuads::None && !tris.empty()) {
        // Curved quads (6.8.3): the edge each triangle's side runs along, so
        // no quad has both sides at a corner on one curve, a straight angle
        // where a curved element's Jacobian vanishes.
        // The model's edges (a seam among them, whose two sides a face's
        // triangles share): no pair merges across one, since its line cells
        // would cross the quad. A merged pair's shared edges are inside it.
        detail::ArenaSet<std::pair<std::int64_t, std::int64_t>> model_edges(arena);
        for (std::size_t e = 0; e < edges.size(); ++e) {
            const McadEdge& r_e = edges[e];
            if (r_e.mFail != MeshCadFaceStatus::Ok || dropped_edge[e])
                continue;
            const std::vector<std::int64_t>& r_ids = uses[r_e.mMaster].mIds;
            for (std::size_t k = 0; k + 1 < r_ids.size(); ++k)
                if (r_ids[k] != r_ids[k + 1])
                    model_edges.insert(std::minmax(r_ids[k], r_ids[k + 1]));
        }
        // All-quad: each coarse edge's midpoint, through which pairs split.
        detail::ArenaMap<std::pair<std::int64_t, std::int64_t>, std::int64_t> mid_of(arena);
        if (all_quads && curved.size() == tris.size())
            for (const auto& r_el : curved)
                for (std::size_t k = 0; k < 3; ++k)
                    mid_of.emplace(std::minmax(r_el[k], r_el[(k + 1) % 3]), r_el[3 + k]);
        const detail::QuadRecombineResult rec = detail::quad_recombine(
            tris, tri_face, px, kMcadQuadFloor,
            extras.mQuadPairs == MeshCadQuadPairs::Matching ? detail::QuadPairing::Matching
                                                            : detail::QuadPairing::Greedy,
            curved_quads && curved_side.size() == tris.size() ? &curved_side : nullptr,
            &model_edges, all_quads ? &mid_of : nullptr);
        // A cell's centre: the mean of its edges' midpoints projected on
        // face F by Gauss-Newton from the mean of one triangle's corner
        // parameters (a pair can straddle a seam, where the parameters
        // of its two triangles do not average).
        const auto project = [&](std::size_t F, Vec2 uv, const Vec3& p) {
            const detail::BrepSurfaceEval& r_s = *faces[F].pSurface;
            Vec3 x{}, su{}, sv{};
            for (int it = 0; it < 12; ++it) {
                r_s.Eval(uv[0], uv[1], x.data(), su.data(), sv.data());
                const Vec3 d{x[0] - p[0], x[1] - p[1], x[2] - p[2]};
                const double a11 = su[0] * su[0] + su[1] * su[1] + su[2] * su[2];
                const double a12 = su[0] * sv[0] + su[1] * sv[1] + su[2] * sv[2];
                const double a22 = sv[0] * sv[0] + sv[1] * sv[1] + sv[2] * sv[2];
                const double g1 = su[0] * d[0] + su[1] * d[1] + su[2] * d[2];
                const double g2 = sv[0] * d[0] + sv[1] * d[1] + sv[2] * d[2];
                const double det = a11 * a22 - a12 * a12;
                if (!(det > 1e-300))
                    break;
                const double du = -(a22 * g1 - a12 * g2) / det;
                const double dv = -(a11 * g2 - a12 * g1) / det;
                uv = {uv[0] + du, uv[1] + dv};
                if (std::fabs(du) + std::fabs(dv) <
                    1e-14 * (1.0 + std::fabs(uv[0]) + std::fabs(uv[1])))
                    break;
            }
            return uv;
        };
        const auto add_point = [&](std::size_t F, const Vec2& rUv) {
            Vec3 x{};
            faces[F].pSurface->Eval(rUv[0], rUv[1], x.data(), nullptr, nullptr);
            centres.push_back(x);
            const auto id = static_cast<std::int64_t>(np + centres.size() - 1);
            made_uv[id] = {F, rUv};
            return id;
        };
        const auto point_at = [&](std::int64_t Id) {
            const auto i = static_cast<std::size_t>(Id);
            return i < np ? Vec3{px[3 * i], px[3 * i + 1], px[3 * i + 2]} : centres[i - np];
        };
        // A cell's centre (and its parameters).
        const auto centre = [&](std::size_t F, const std::array<Vec2, 3>& rUv,
                                std::initializer_list<std::int64_t> Mids) {
            Vec3 p{0.0, 0.0, 0.0};
            for (const std::int64_t m : Mids)
                for (std::size_t k = 0; k < 3; ++k)
                    p[k] += px[3 * static_cast<std::size_t>(m) + k] / double(Mids.size());
            const Vec2 uv = project(F,
                                    {(rUv[0][0] + rUv[1][0] + rUv[2][0]) / 3.0,
                                     (rUv[0][1] + rUv[1][1] + rUv[2][1]) / 3.0},
                                    p);
            return std::pair<std::int64_t, Vec2>{add_point(F, uv), uv};
        };
        // A sub-quad's or a quad's nodes (6.8.3): its edges' (the edges'
        // shares below, or, inside a face, the surface's points nearest the
        // chord's points between the two ends) and its inside's (nearest
        // its corners' mean, or for quad16 nearest the transfinite blend
        // of its edges' nodes). Each is found by Gauss-Newton from every
        // parameter point the cell's triangles hold, keeping the nearest:
        // one chart need not hold them all across a seam.
        std::vector<Vec2> starts;
        // A point's parameters on face F: the nearest of the projections
        // from every start, or, with `pFrom`, the projection continued from
        // those parameters, so a cell's points share one chart.
        const auto param_near = [&](std::size_t F, const Vec3& rP, const Vec2* pFrom) {
            if (pFrom)
                return project(F, *pFrom, rP);
            Vec2 best{0.0, 0.0};
            double best_d = std::numeric_limits<double>::infinity();
            for (const Vec2& r_s : starts) {
                const Vec2 uv = project(F, r_s, rP);
                Vec3 x{};
                faces[F].pSurface->Eval(uv[0], uv[1], x.data(), nullptr, nullptr);
                const double d = (x[0] - rP[0]) * (x[0] - rP[0]) + (x[1] - rP[1]) * (x[1] - rP[1]) +
                                 (x[2] - rP[2]) * (x[2] - rP[2]);
                if (d < best_d) {
                    best_d = d;
                    best = uv;
                }
            }
            return best;
        };
        const auto nearest = [&](std::size_t F, const Vec3& rP) {
            return add_point(F, param_near(F, rP, nullptr));
        };
        // A made point moved to parameters `rUv` of face F.
        const auto place = [&](std::int64_t Id, std::size_t F, const Vec2& rUv) {
            Vec3 x{};
            faces[F].pSurface->Eval(rUv[0], rUv[1], x.data(), nullptr, nullptr);
            centres[static_cast<std::size_t>(Id) - np] = x;
            made_uv[Id] = {F, rUv};
        };
        // quad16 (6.8.3): the sub-edges placed by their parameters, and per
        // quad whether its inside was and the starts its cell's chart had,
        // so a quad the parameters fold is placed again by projection.
        detail::ArenaSet<std::pair<std::int64_t, std::int64_t>> param_edges(arena);
        std::vector<char> quad_param;
        std::vector<std::vector<Vec2>> quad_starts;
        // Inside face F's knot box: a chart continued past a seam or a pole
        // leaves it, where the patch is not the surface.
        // and away from a pole, where a parameter collapses and the
        // lattice with it.
        const auto in_box = [&](std::size_t F, const Vec2& rUv) {
            const detail::BrepSurfaceEval& r_s = *faces[F].pSurface;
            const auto& r_b = r_s.Box();
            const double tu = 1e-9 * (1.0 + std::fabs(r_b[1] - r_b[0]));
            const double tv = 1e-9 * (1.0 + std::fabs(r_b[3] - r_b[2]));
            if (!(rUv[0] >= r_b[0] - tu && rUv[0] <= r_b[1] + tu && rUv[1] >= r_b[2] - tv &&
                  rUv[1] <= r_b[3] + tv))
                return false;
            Vec3 x{}, su{}, sv{};
            r_s.Eval(rUv[0], rUv[1], x.data(), su.data(), sv.data());
            const double nu = std::sqrt(su[0] * su[0] + su[1] * su[1] + su[2] * su[2]);
            const double nv = std::sqrt(sv[0] * sv[0] + sv[1] * sv[1] + sv[2] * sv[2]);
            const Vec3 c = detail::vec3_cross(su, sv);
            const double nc = std::sqrt(c[0] * c[0] + c[1] * c[1] + c[2] * c[2]);
            return nc > 1e-6 * r_s.Scale() * r_s.Scale() && nc > 1e-3 * nu * nv;
        };
        const auto seed = [&](std::int64_t A, std::int64_t B,
                              const std::array<std::int64_t, 2>& rN) {
            // rN runs from A to B.
            std::array<std::int64_t, 2> n = rN;
            if (A > B && quad_order == 3)
                std::swap(n[0], n[1]);
            sub_edge.emplace(std::pair<std::int64_t, std::int64_t>{std::min(A, B), std::max(A, B)},
                             n);
        };
        const auto sub_nodes = [&](std::int64_t A, std::int64_t B, std::size_t S) {
            const auto key = std::minmax(A, B);
            if (sub_edge.count({key.first, key.second}) == 0) {
                const Vec3 a = point_at(key.first), b = point_at(key.second);
                std::array<std::int64_t, 2> n{-1, -1};
                // quad16: at the thirds of the parameters between its ends,
                // in one chart, so every node is the image of one lattice
                // under the surface's map, which a cubic's accuracy rests on
                // (as the curved triangles' edges, 6.6.2); where that chart
                // leaves the knot box, and for quad9, the surface's points
                // nearest the chord's.
                Vec2 ua{0.0, 0.0}, ub{0.0, 0.0};
                bool by_param = false;
                if (quad_order == 3) {
                    ua = param_near(S, a, nullptr);
                    ub = param_near(S, b, &ua);
                    by_param = in_box(S, ua) && in_box(S, ub);
                    if (by_param)
                        param_edges.insert({key.first, key.second});
                }
                for (int j = 1; j < quad_order; ++j) {
                    const double t = double(j) / quad_order;
                    n[static_cast<std::size_t>(j - 1)] =
                        by_param ? add_point(S, {ua[0] + t * (ub[0] - ua[0]),
                                                 ua[1] + t * (ub[1] - ua[1])})
                                 : nearest(S, {a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1]),
                                               a[2] + t * (b[2] - a[2])});
                }
                sub_edge.emplace(std::pair<std::int64_t, std::int64_t>{key.first, key.second}, n);
            }
            return sub_nodes_of(A, B);
        };
        const auto add = [&](std::array<std::int64_t, 4> Q, std::int64_t F, std::size_t S,
                             const Vec3& rN) {
            quads.push_back(Q);
            quad_face.push_back(F);
            quad_geo.push_back(S);
            if (!curved_quads)
                return;
            std::array<std::int64_t, 12> inner_hi{};
            inner_hi.fill(-1);
            bool by_param_inside = false;
            Vec3 mean{0.0, 0.0, 0.0};
            std::size_t inner_slot = 0;
            for (std::size_t k = 0; k < 4; ++k) {
                const Vec3 a = point_at(Q[k]);
                for (std::size_t c = 0; c < 3; ++c)
                    mean[c] += 0.25 * a[c];
                const auto n = sub_nodes(Q[k], Q[(k + 1) % 4], S);
                for (int j = 0; j + 1 < quad_order; ++j)
                    inner_hi[inner_slot++] = n[static_cast<std::size_t>(j)];
            }
            if (quad_order == 2) {
                inner_hi[inner_slot] = nearest(S, mean);
            } else {
                // The transfinite (Coons) blend at (i / 3, j / 3) of the
                // edges' nodes' parameters, in one chart, inside in quad16
                // order.
                std::array<Vec2, 4> c{};
                c[0] = param_near(S, point_at(Q[0]), nullptr);
                bool by_param = in_box(S, c[0]);
                for (std::size_t k = 1; k < 4; ++k) {
                    c[k] = param_near(S, point_at(Q[k]), &c[0]);
                    by_param = by_param && in_box(S, c[k]);
                }
                std::array<Vec2, 8> e{};
                for (std::size_t k = 0; k < 8; ++k) {
                    e[k] = param_near(S, point_at(inner_hi[k]), &c[0]);
                    by_param = by_param && in_box(S, e[k]);
                }
                std::array<Vec3, 4> cx{};
                std::array<Vec3, 8> ex{};
                for (std::size_t k = 0; k < 4; ++k)
                    cx[k] = point_at(Q[k]);
                for (std::size_t k = 0; k < 8; ++k)
                    ex[k] = point_at(inner_hi[k]);
                // Each side's points at 1/3 and 2/3 of its parameter: the
                // bottom and top in u, the left and right in v.
                for (const auto& r_ij : {std::array<int, 2>{1, 1}, std::array<int, 2>{2, 1},
                                         std::array<int, 2>{2, 2}, std::array<int, 2>{1, 2}}) {
                    const double u = r_ij[0] / 3.0, v = r_ij[1] / 3.0;
                    const auto i = static_cast<std::size_t>(r_ij[0] - 1);
                    const auto j = static_cast<std::size_t>(r_ij[1] - 1);
                    const auto blend = [&](const auto& rC, const auto& rE, std::size_t D) {
                        // rE in hi's order: bottom 0, 1; right 2, 3; top
                        // 5, 4; left 7, 6, each at 1/3 then 2/3.
                        const std::array<std::size_t, 2> bottom{0, 1}, right{2, 3}, top{5, 4},
                            left{7, 6};
                        return (1.0 - v) * rE[bottom[i]][D] + v * rE[top[i]][D] +
                               (1.0 - u) * rE[left[j]][D] + u * rE[right[j]][D] -
                               ((1.0 - u) * (1.0 - v) * rC[0][D] + u * (1.0 - v) * rC[1][D] +
                                u * v * rC[2][D] + (1.0 - u) * v * rC[3][D]);
                    };
                    by_param_inside = by_param;
                    if (by_param) {
                        inner_hi[inner_slot++] = add_point(S, {blend(c, e, 0), blend(c, e, 1)});
                    } else {
                        inner_hi[inner_slot++] =
                            nearest(S, {blend(cx, ex, 0), blend(cx, ex, 1), blend(cx, ex, 2)});
                    }
                }
            }
            quad_hi.push_back(inner_hi);
            quad_normal.push_back(rN);
            if (quad_order == 3) {
                quad_param.push_back(by_param_inside ? 1 : 0);
                quad_starts.push_back(starts);
            }
        };
        const auto chart = [&](const Vec2& rUc, std::initializer_list<std::size_t> Tris) {
            starts.clear();
            if (!curved_quads)
                return;
            starts.push_back(rUc);
            for (const std::size_t t : Tris)
                for (const Vec2& r_uv : curved_uv[t])
                    starts.push_back(r_uv);
        };
        if (!all_quads) {
            // Quad-dominant: a curved quad keeps its two triangles' outer
            // edges and their nodes.
            if (curved_quads)
                for (const auto& r_el : curved) {
                    std::size_t inner_slot = 3;
                    for (std::size_t k = 0; k < 3; ++k) {
                        std::array<std::int64_t, 2> n{-1, -1};
                        for (int j = 0; j + 1 < order; ++j)
                            n[static_cast<std::size_t>(j)] = r_el[inner_slot++];
                        seed(r_el[k], r_el[(k + 1) % 3], n);
                    }
                }
            for (std::size_t i = 0; i < rec.mQuads.size(); ++i) {
                const std::size_t t1 = rec.mPairs[i][0], t2 = rec.mPairs[i][1];
                if (curved_quads) {
                    const auto& r_u = curved_uv[t1];
                    chart({(r_u[0][0] + r_u[1][0] + r_u[2][0]) / 3.0,
                           (r_u[0][1] + r_u[1][1] + r_u[2][1]) / 3.0},
                          {t1, t2});
                    add(rec.mQuads[i], tri_face[t1], curved_face[t1], curved_normal[t1]);
                } else {
                    quads.push_back(rec.mQuads[i]);
                    quad_face.push_back(tri_face[t1]);
                    quad_geo.push_back(order > 1 ? curved_face[t1] : 0);
                }
            }
            std::vector<std::array<std::int64_t, 3>> left;
            std::vector<std::int64_t> left_face;
            for (const std::size_t t : rec.mLeft) {
                left.push_back(tris[t]);
                left_face.push_back(tri_face[t]);
            }
            if (curved_quads) {
                std::vector<std::array<std::int64_t, 10>> c;
                std::vector<Vec3> c_normal;
                std::vector<std::size_t> c_face;
                std::vector<std::array<Vec2, 3>> c_uv;
                std::vector<std::array<std::int64_t, 3>> c_side;
                for (const std::size_t t : rec.mLeft) {
                    c.push_back(curved[t]);
                    c_normal.push_back(curved_normal[t]);
                    c_face.push_back(curved_face[t]);
                    c_uv.push_back(curved_uv[t]);
                    c_side.push_back(curved_side[t]);
                }
                curved_side = std::move(c_side);
                curved = std::move(c);
                curved_normal = std::move(c_normal);
                curved_face = std::move(c_face);
                curved_uv = std::move(c_uv);
            }
            tris = std::move(left);
            tri_face = std::move(left_face);
        } else {
            // The edges' halves (6.8.3): each piece's points at its
            // quarters (quad9) or sixths (quad16), on the edge by arc
            // length as its midpoint is, shared by every face.
            if (curved_quads)
                for (std::size_t e = 0; e < edges.size(); ++e) {
                    const McadEdge& r_e = edges[e];
                    if (r_e.mFail != MeshCadFaceStatus::Ok || r_e.mSamples.mDegenerate ||
                        piece_base[e].empty())
                        continue;
                    const std::vector<std::int64_t>& r_ids = uses[r_e.mMaster].mIds;
                    const int divisions = 2 * quad_order;
                    const auto stride = static_cast<std::size_t>(divisions - 1);
                    const auto pts =
                        detail::edge_piece_points(*traces[r_e.mMaster], r_e.mSamples, divisions);
                    for (std::size_t k = 0; k + 1 < r_ids.size(); ++k) {
                        const std::int64_t m = piece_base[e][k];
                        if (m < 0)
                            continue;
                        for (const int inner_h : {0, 1}) {
                            std::array<std::int64_t, 2> n{-1, -1};
                            for (int j = 0; j + 1 < quad_order; ++j) {
                                centres.push_back(pts[stride * k + static_cast<std::size_t>(
                                                                       inner_h * quad_order + j)]);
                                n[static_cast<std::size_t>(j)] =
                                    static_cast<std::int64_t>(np + centres.size() - 1);
                            }
                            // The first half runs from the piece's start
                            // to its midpoint, the second on to its end.
                            if (inner_h == 0)
                                seed(r_ids[k], m, n);
                            else
                                seed(m, r_ids[k + 1], n);
                        }
                    }
                }
            const auto corner_of = [&](std::size_t T, std::int64_t P) {
                for (std::size_t k = 0; k < 3; ++k)
                    if (tris[T][k] == P)
                        return k;
                throw std::logic_error(std::string(kMcadPrefix) +
                                       "internal error: a recombined quad lost its corner");
            };
            for (std::size_t i = 0; i < rec.mQuads.size(); ++i) {
                const std::size_t t1 = rec.mPairs[i][0], t2 = rec.mPairs[i][1];
                const auto& q = rec.mQuads[i];               // (a, d, b, c)
                const std::size_t k1 = corner_of(t1, q[0]);  // (a, b, c)
                const std::size_t k2 = corner_of(t2, q[2]);  // (b, a, d)
                const std::int64_t m_bc = curved[t1][3 + (k1 + 1) % 3];
                const std::int64_t m_ca = curved[t1][3 + (k1 + 2) % 3];
                const std::int64_t m_ad = curved[t2][3 + (k2 + 1) % 3];
                const std::int64_t m_db = curved[t2][3 + (k2 + 2) % 3];
                const std::size_t f = curved_face[t1];
                const auto [c, uc] = centre(f, curved_uv[t1], {m_ad, m_db, m_bc, m_ca});
                const std::int64_t of = tri_face[t1];
                chart(uc, {t1, t2});
                const Vec3& r_n = curved_normal[t1];
                add({q[0], m_ad, c, m_ca}, of, f, r_n);
                add({m_ad, q[1], m_db, c}, of, f, r_n);
                add({c, m_db, q[2], m_bc}, of, f, r_n);
                add({m_ca, c, m_bc, q[3]}, of, f, r_n);
            }
            for (const std::size_t t : rec.mLeft) {
                const auto& r_t = tris[t];
                const std::array<std::int64_t, 3> m{curved[t][3], curved[t][4], curved[t][5]};
                const auto [c, uc] = centre(curved_face[t], curved_uv[t], {m[0], m[1], m[2]});
                chart(uc, {t});
                for (std::size_t k = 0; k < 3; ++k)
                    add({r_t[k], m[k], c, m[(k + 2) % 3]}, tri_face[t], curved_face[t],
                        curved_normal[t]);
            }
            tris.clear();
            tri_face.clear();
        }
        // A quad16 its parameters fold (a cell where the parameters vary
        // too fast, near a pole) has its own nodes placed again as quad9's
        // are, by projection: its sub-edges placed by parameters (and so
        // its neighbour's side, judged again) and its inside, from the
        // transfinite blend of its edges' nodes in space.
        if (quad_order == 3) {
            const auto pos = [&](std::int64_t Id) {
                const auto i = static_cast<std::size_t>(Id);
                return i < np ? Vec3{px[3 * i], px[3 * i + 1], px[3 * i + 2]} : centres[i - np];
            };
            std::vector<char> redone(quads.size(), 0);
            for (int round = 0; round < 8; ++round) {
                bool changed = false;
                for (std::size_t q = 0; q < quads.size(); ++q) {
                    if (redone[q])
                        continue;
                    std::array<detail::CurvedVec3, 16> x{};
                    for (std::size_t k = 0; k < 4; ++k)
                        x[k] = pos(quads[q][k]);
                    for (std::size_t k = 0; k < 12; ++k)
                        x[4 + k] = pos(quad_hi[q][k]);
                    if (detail::curved_quad_check(3, x.data(), quad_normal[q]).mValid)
                        continue;
                    bool any = quad_param[q] != 0;
                    for (std::size_t k = 0; k < 4 && !any; ++k)
                        any =
                            param_edges.count(std::minmax(quads[q][k], quads[q][(k + 1) % 4])) > 0;
                    if (!any)
                        continue;
                    redone[q] = 1;
                    changed = true;
                    starts = quad_starts[q];
                    const std::size_t sf = quad_geo[q];
                    for (std::size_t k = 0; k < 4; ++k) {
                        const auto key = std::minmax(quads[q][k], quads[q][(k + 1) % 4]);
                        if (param_edges.erase({key.first, key.second}) == 0)
                            continue;
                        const Vec3 a = pos(key.first), b = pos(key.second);
                        const auto& r_n = sub_edge.at({key.first, key.second});
                        for (int j = 1; j < 3; ++j) {
                            const double t = double(j) / 3.0;
                            place(r_n[static_cast<std::size_t>(j - 1)], sf,
                                  param_near(sf,
                                             {a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1]),
                                              a[2] + t * (b[2] - a[2])},
                                             nullptr));
                        }
                    }
                    std::array<Vec3, 4> c{};
                    std::array<Vec3, 8> e{};
                    for (std::size_t k = 0; k < 4; ++k)
                        c[k] = pos(quads[q][k]);
                    for (std::size_t k = 0; k < 8; ++k)
                        e[k] = pos(quad_hi[q][k]);
                    const std::array<std::size_t, 2> bottom{0, 1}, right{2, 3}, top{5, 4},
                        left{7, 6};
                    std::size_t inner_slot = 8;
                    for (const auto& r_ij : {std::array<int, 2>{1, 1}, std::array<int, 2>{2, 1},
                                             std::array<int, 2>{2, 2}, std::array<int, 2>{1, 2}}) {
                        const double u = r_ij[0] / 3.0, v = r_ij[1] / 3.0;
                        const auto i = static_cast<std::size_t>(r_ij[0] - 1);
                        const auto j = static_cast<std::size_t>(r_ij[1] - 1);
                        Vec3 p{};
                        for (std::size_t d = 0; d < 3; ++d)
                            p[d] = (1.0 - v) * e[bottom[i]][d] + v * e[top[i]][d] +
                                   (1.0 - u) * e[left[j]][d] + u * e[right[j]][d] -
                                   ((1.0 - u) * (1.0 - v) * c[0][d] + u * (1.0 - v) * c[1][d] +
                                    u * v * c[2][d] + (1.0 - u) * v * c[3][d]);
                        place(quad_hi[q][inner_slot++], sf, param_near(sf, p, nullptr));
                    }
                }
                if (!changed)
                    break;
            }
        }
        if (!centres.empty()) {
            if (static_cast<std::int64_t>(np + centres.size()) > options.mMaxPoints)
                throw std::length_error(std::string(kMcadPrefix) +
                                        "the mesh would have more than " +
                                        std::to_string(options.mMaxPoints) + " points");
            NDArray grown = NDArray::Uninit(DType::Float64, {np + centres.size(), std::size_t{3}});
            double* pg = grown.As<double>();
            std::copy(px, px + 3 * np, pg);
            for (std::size_t i = 0; i < centres.size(); ++i)
                for (std::size_t k = 0; k < 3; ++k)
                    pg[3 * (np + i) + k] = centres[i][k];
            np += centres.size();
            points = std::move(grown);
            px = points.As<double>();
        }
        if (curved_quads) {
            // The curved elements written: the triangles left (quad-dominant)
            // and the quads, judged together since they share nodes.
            std::vector<detail::CurvedUntangleElement> els;
            std::vector<std::size_t> els_face;
            if (!all_quads)
                for (std::size_t t = 0; t < curved.size(); ++t) {
                    els.push_back(detail::curved_untangle_triangle(curved[t], curved_normal[t]));
                    els_face.push_back(curved_face[t]);
                }
            for (std::size_t q = 0; q < quads.size(); ++q) {
                detail::CurvedUntangleElement e;
                e.mQuad = true;
                e.mNormal = quad_normal[q];
                for (std::size_t k = 0; k < 4; ++k)
                    e.mNodes[k] = quads[q][k];
                const std::size_t nh = detail::curved_quad_num_nodes(quad_order) - 4;
                for (std::size_t k = 0; k < nh; ++k)
                    e.mNodes[4 + k] = quad_hi[q][k];
                els.push_back(e);
                els_face.push_back(quad_geo[q]);
            }
            // Untangling (6.6.3) as for triangles: each face's nodes inside
            // it (its own, the points made for its quads, and its corners
            // inside it), in its parameters, the result kept only when it
            // straightens fewer elements.
            std::vector<double> plain;
            std::vector<char> straight, plain_straight;
            std::int64_t plain_count = 0, plain_still = 0;
            if (extras.mUntangle) {
                plain.assign(px, px + 3 * np);
                plain_count = mcad_straighten_mixed(quad_order, els, plain.data(), plain_still,
                                                    &plain_straight);
            }
            if (extras.mUntangle && plain_count > 0) {
                // Each node inside a face: its parameters.
                std::vector<std::map<std::int64_t, Vec2>> inside(nf);
                for (const auto& [id, r_fu] : made_uv)
                    inside[r_fu.first].emplace(id, r_fu.second);
                for (std::size_t f = 0; f < nf; ++f) {
                    const McadFace& r_f = faces[f];
                    if (r_f.mHighOrderUv.size() != r_f.mHighOrder.size())
                        continue;
                    for (std::size_t i = 0; i < r_f.mHighOrderUv.size(); ++i)
                        inside[f].emplace(high_base[f] + static_cast<std::int64_t>(i),
                                          r_f.mHighOrderUv[i]);
                }
                for (std::size_t t = 0; t < coarse_uv.size(); ++t)
                    for (std::size_t k = 0; k < 3; ++k) {
                        const std::int64_t id = coarse_corners[t][k];
                        const std::size_t f = coarse_face[t];
                        if (id >= interior_base[f] &&
                            id < interior_base[f] +
                                     static_cast<std::int64_t>(faces[f].mInterior.size()))
                            inside[f].emplace(id, coarse_uv[t][k]);
                    }
                std::vector<std::vector<std::size_t>> els_of(nf);
                for (std::size_t e = 0; e < els.size(); ++e)
                    els_of[els_face[e]].push_back(e);
                std::vector<std::int64_t> fixed(nf, 0);
                parallel_for(
                    nf,
                    [&](std::size_t f) {
                        if (els_of[f].empty() || inside[f].empty())
                            return;
                        std::vector<detail::CurvedUntangleElement> mine;
                        std::set<std::int64_t> used;
                        for (const std::size_t e : els_of[f]) {
                            mine.push_back(els[e]);
                            const std::size_t nn =
                                els[e].mQuad ? detail::curved_quad_num_nodes(quad_order)
                                             : static_cast<std::size_t>(
                                                   detail::curved_triangle_num_nodes(quad_order));
                            for (std::size_t i = 0; i < nn; ++i)
                                used.insert(els[e].mNodes[i]);
                        }
                        std::vector<std::int64_t> free;
                        std::vector<std::array<double, 2>> uv;
                        for (const auto& [id, r_uv] : inside[f])
                            if (used.count(id) > 0) {
                                free.push_back(id);
                                uv.push_back({r_uv[0], r_uv[1]});
                            }
                        const detail::BrepSurfaceEval& r_s = *faces[f].pSurface;
                        const auto rep = detail::curved_untangle(
                            quad_order, mine, px, free, uv, [&](const std::array<double, 2>& rUv) {
                                Vec3 x{};
                                r_s.Eval(rUv[0], rUv[1], x.data(), nullptr, nullptr);
                                return x;
                            });
                        fixed[f] = rep.mInvalidBefore - rep.mInvalidAfter;
                    },
                    1);
            }
            std::int64_t still = 0;
            result.mNumCurvedStraightened =
                mcad_straighten_mixed(quad_order, els, px, still, &straight);
            if (extras.mUntangle) {
                if (result.mNumCurvedStraightened >= plain_count) {
                    std::copy(plain.begin(), plain.end(), px);
                    still = plain_still;
                    straight.swap(plain_straight);
                    result.mNumCurvedStraightened = plain_count;
                    untangled = 0;
                } else {
                    untangled = plain_count - result.mNumCurvedStraightened;
                }
            }
            if (rIn.pFolds)
                mcad_note_folds(
                    straight, px, els_face,
                    [&](std::size_t E) {
                        const auto& r_n = els[E].mNodes;
                        return std::vector<std::int64_t>(r_n.begin(),
                                                         r_n.begin() + (els[E].mQuad ? 4 : 3));
                    },
                    *rIn.pFolds);
            if (untangled > 0)
                log::debug("mesh_cad_surface: {} curved elements untangled", untangled);
            if (result.mNumCurvedStraightened > 0)
                warn(std::to_string(result.mNumCurvedStraightened) +
                     " curved elements had a Jacobian that is not positive everywhere and are "
                     "kept straight-sided");
            if (still > 0)
                warn(std::to_string(still) +
                     " elements stay invalid even straight-sided against their face's normal");
        }
        // The face regions: the triangles left, then the quads.
        for (auto& r_c : face_cells)
            r_c.clear();
        for (std::size_t t = 0; t < tris.size(); ++t)
            face_cells[static_cast<std::size_t>(tri_face[t])].push_back(
                static_cast<std::int64_t>(t));
        for (std::size_t q = 0; q < quads.size(); ++q)
            face_cells[static_cast<std::size_t>(quad_face[q])].push_back(
                static_cast<std::int64_t>(tris.size() + q));
    }
    // Points no cell uses (6.8.3): a curved quad-dominant pair's diagonal
    // nodes and cubic centres, and an all-quad pair's diagonal midpoints,
    // are dropped and the rest renumbered in order.
    std::vector<std::int64_t> renum;
    if (extras.mQuads != MeshCadQuads::None && (curved_quads || all_quads)) {
        std::vector<char> used(np, 0);
        for (const auto& r_t : tris)
            for (const std::int64_t v : r_t)
                used[static_cast<std::size_t>(v)] = 1;
        if (order > 1 && !all_quads)
            for (const auto& r_el : curved)
                for (int k = 0; k < detail::curved_triangle_num_nodes(order); ++k)
                    used[static_cast<std::size_t>(r_el[static_cast<std::size_t>(k)])] = 1;
        for (const auto& r_q : quads)
            for (const std::int64_t v : r_q)
                used[static_cast<std::size_t>(v)] = 1;
        for (const auto& r_h : quad_hi)
            for (const std::int64_t v : r_h)
                if (v >= 0)
                    used[static_cast<std::size_t>(v)] = 1;
        // And every point the line cells below will name: the edges' samples
        // and pieces' nodes (the all-quad halves' are the quads' own).
        if (options.mEdges) {
            for (std::size_t e = 0; e < edges.size(); ++e) {
                const McadEdge& r_e = edges[e];
                if (r_e.mFail != MeshCadFaceStatus::Ok || dropped_edge[e])
                    continue;
                for (const std::int64_t v : uses[r_e.mMaster].mIds)
                    used[static_cast<std::size_t>(v)] = 1;
                for (const std::int64_t b : piece_base[e])
                    for (int j = 0; b >= 0 && j + 1 < order; ++j)
                        used[static_cast<std::size_t>(b + j)] = 1;
            }
        }
        if (std::find(used.begin(), used.end(), 0) != used.end()) {
            renum.assign(np, -1);
            std::size_t kept = 0;
            for (std::size_t i = 0; i < np; ++i)
                if (used[i])
                    renum[i] = static_cast<std::int64_t>(kept++);
            NDArray packed = NDArray::Uninit(DType::Float64, {kept, std::size_t{3}});
            double* pk = packed.As<double>();
            for (std::size_t i = 0; i < np; ++i)
                if (used[i])
                    for (std::size_t k = 0; k < 3; ++k)
                        pk[3 * static_cast<std::size_t>(renum[i]) + k] = px[3 * i + k];
            const auto re = [&](std::int64_t& rV) {
                if (rV >= 0)
                    rV = renum[static_cast<std::size_t>(rV)];
            };
            for (auto& r_t : tris)
                for (std::int64_t& r_v : r_t)
                    re(r_v);
            for (auto& r_el : curved)
                for (std::int64_t& r_v : r_el)
                    re(r_v);
            for (auto& r_q : quads)
                for (std::int64_t& r_v : r_q)
                    re(r_v);
            for (auto& r_h : quad_hi)
                for (std::int64_t& r_v : r_h)
                    re(r_v);
            np = kept;
            points = std::move(packed);
            px = points.As<double>();
        }
    }
    const bool tri_block = extras.mQuads == MeshCadQuads::None || !tris.empty();
    Mesh& r_m = result.mMesh;
    r_m.AssignPoints(std::move(points));
    if (all_quads) {
        // No triangles left: the quads below.
    } else if (order == 1) {
        if (tri_block) {
            NDArray conn = NDArray::Uninit(DType::Int64, {tris.size(), std::size_t{3}});
            std::int64_t* pc = conn.As<std::int64_t>();
            for (std::size_t t = 0; t < tris.size(); ++t)
                for (int k = 0; k < 3; ++k)
                    pc[3 * t + static_cast<std::size_t>(k)] = tris[t][static_cast<std::size_t>(k)];
            r_m.AddCellBlock("triangle", std::move(conn));
        }
    } else {
        const auto nn = static_cast<std::size_t>(detail::curved_triangle_num_nodes(order));
        NDArray conn = NDArray::Uninit(DType::Int64, {curved.size(), nn});
        std::int64_t* pc = conn.As<std::int64_t>();
        for (std::size_t t = 0; t < curved.size(); ++t)
            for (std::size_t k = 0; k < nn; ++k)
                pc[nn * t + k] = curved[t][k];
        r_m.AddCellBlock(order == 2 ? "triangle6" : "triangle10", std::move(conn));
    }
    if (!quads.empty()) {
        const std::size_t nq = curved_quads ? detail::curved_quad_num_nodes(quad_order) : 4;
        NDArray conn = NDArray::Uninit(DType::Int64, {quads.size(), nq});
        std::int64_t* pc = conn.As<std::int64_t>();
        for (std::size_t q = 0; q < quads.size(); ++q)
            for (std::size_t k = 0; k < nq; ++k)
                pc[nq * q + k] = k < 4 ? quads[q][k] : quad_hi[q][k - 4];
        r_m.AddCellBlock(!curved_quads     ? "quad"
                         : quad_order == 2 ? "quad9"
                                           : "quad16",
                         std::move(conn));
    }
    std::vector<std::array<std::int64_t, 4>> segs;
    std::vector<std::int64_t> seg_edge;
    if (options.mEdges) {
        for (std::size_t e = 0; e < edges.size(); ++e) {
            const McadEdge& r_e = edges[e];
            // An edge a merged pair shares (6.5.2) is inside their mesh.
            if (r_e.mFail != MeshCadFaceStatus::Ok || dropped_edge[e])
                continue;
            const std::vector<std::int64_t>& r_ids = uses[r_e.mMaster].mIds;
            for (std::size_t k = 0; k + 1 < r_ids.size(); ++k) {
                if (r_ids[k] == r_ids[k + 1])
                    continue;
                std::array<std::int64_t, 4> seg{r_ids[k], r_ids[k + 1], -1, -1};
                for (int j = 0; j + 1 < order; ++j)
                    seg[static_cast<std::size_t>(2 + j)] = piece_base[e][k] + j;
                segs.push_back(seg);
                seg_edge.push_back(r_e.mBrepEdge);
            }
        }
        // A suppressed corner (6.5.2): its two line cells become one, the
        // first edge's, straight across it.
        if (!suppressed.empty()) {
            std::map<std::int64_t, std::vector<std::size_t>> at_corner;
            for (std::size_t k = 0; k < segs.size(); ++k)
                for (int j = 0; j < 2; ++j)
                    if (segs[k][static_cast<std::size_t>(j)] >= 0 &&
                        static_cast<std::size_t>(segs[k][static_cast<std::size_t>(j)]) <
                            suppressed.size() &&
                        suppressed[static_cast<std::size_t>(segs[k][static_cast<std::size_t>(j)])])
                        at_corner[segs[k][static_cast<std::size_t>(j)]].push_back(k);
            std::vector<char> dropped(segs.size(), 0);
            for (const auto& [c, r_k] : at_corner) {
                if (r_k.size() != 2)
                    continue;
                auto& r_a = segs[r_k[0]];
                const auto& r_b = segs[r_k[1]];
                const std::int64_t far = r_b[0] == c ? r_b[1] : r_b[0];
                (r_a[0] == c ? r_a[0] : r_a[1]) = far;
                dropped[r_k[1]] = 1;
            }
            std::vector<std::array<std::int64_t, 4>> kept;
            std::vector<std::int64_t> kept_edge;
            for (std::size_t k = 0; k < segs.size(); ++k)
                if (!dropped[k]) {
                    kept.push_back(segs[k]);
                    kept_edge.push_back(seg_edge[k]);
                }
            segs = std::move(kept);
            seg_edge = std::move(kept_edge);
        }
        // All-quad: each line3 is the two lines its midpoint splits it into.
        const int line_order = all_quads ? quad_order : order;
        if (all_quads) {
            std::vector<std::array<std::int64_t, 4>> halves;
            std::vector<std::int64_t> halves_edge;
            // A half's nodes, from its first end: line3's midpoint, or
            // line4's two.
            const auto half = [&](std::int64_t A, std::int64_t B) {
                std::array<std::int64_t, 4> inner_h{A, B, -1, -1};
                if (curved_quads) {
                    const auto n = sub_nodes_of(A, B);
                    inner_h[2] = n[0];
                    inner_h[3] = n[1];
                }
                return inner_h;
            };
            for (std::size_t k = 0; k < segs.size(); ++k) {
                halves.push_back(half(segs[k][0], segs[k][2]));
                halves.push_back(half(segs[k][2], segs[k][1]));
                halves_edge.push_back(seg_edge[k]);
                halves_edge.push_back(seg_edge[k]);
            }
            segs = std::move(halves);
            seg_edge = std::move(halves_edge);
        }
        const auto nn = static_cast<std::size_t>(line_order + 1);
        NDArray lines = NDArray::Uninit(DType::Int64, {segs.size(), nn});
        std::int64_t* pl = lines.As<std::int64_t>();
        for (std::size_t s = 0; s < segs.size(); ++s)
            for (std::size_t k = 0; k < nn; ++k)
                pl[nn * s + k] =
                    renum.empty() ? segs[s][k] : renum[static_cast<std::size_t>(segs[s][k])];
        r_m.AddCellBlock(line_order == 1   ? "line"
                         : line_order == 2 ? "line3"
                                           : "line4",
                         std::move(lines));
    }
    const auto column = [](const std::vector<std::int64_t>& rV) {
        NDArray a = NDArray::Uninit(DType::Int64, {rV.size()});
        std::copy(rV.begin(), rV.end(), a.As<std::int64_t>());
        return a;
    };
    // In block order: the triangles (or curved elements), the quads, the
    // lines.
    const bool elem_block = !all_quads && (order > 1 || tri_block);
    const std::size_t num_elems = order > 1 ? curved.size() : tris.size();
    if (options.mRecordFaceIds) {
        std::vector<NDArray> blocks;
        if (elem_block)
            blocks.push_back(column(tri_face));
        if (!quads.empty())
            blocks.push_back(column(quad_face));
        if (options.mEdges)
            blocks.push_back(column(std::vector<std::int64_t>(segs.size(), -1)));
        r_m.AddCellData(kMeshCadFaceName, std::move(blocks));
    }
    if (options.mEdges) {
        std::vector<NDArray> blocks;
        if (elem_block)
            blocks.push_back(column(std::vector<std::int64_t>(num_elems, -1)));
        if (!quads.empty())
            blocks.push_back(column(std::vector<std::int64_t>(quads.size(), -1)));
        blocks.push_back(column(seg_edge));
        r_m.AddCellData(kMeshCadEdgeName, std::move(blocks));
    }
    if (options.mRecordFaceIds)
        for (std::size_t f = 0; f < nf; ++f)
            r_m.AddRegion(Region(kMeshCadFaceRegionPrefix + std::to_string(f), RegionKind::Cell, 2,
                                 -1, column(face_cells[f])));

    // Conformity: every triangle edge's uses.
    std::vector<std::pair<std::uint64_t, std::int8_t>> edge_uses;
    edge_uses.reserve(3 * tris.size() + 4 * quads.size());
    const auto use_edge = [&](std::int64_t A, std::int64_t B) {
        const auto key = (static_cast<std::uint64_t>(std::min(A, B)) << 32) ^
                         static_cast<std::uint64_t>(std::max(A, B));
        edge_uses.emplace_back(key, static_cast<std::int8_t>(A < B ? 1 : -1));
    };
    for (const auto& r_t : tris)
        for (int k = 0; k < 3; ++k)
            use_edge(r_t[static_cast<std::size_t>(k)], r_t[static_cast<std::size_t>((k + 1) % 3)]);
    for (const auto& r_q : quads)
        for (std::size_t k = 0; k < 4; ++k)
            use_edge(r_q[k], r_q[(k + 1) % 4]);
    std::sort(edge_uses.begin(), edge_uses.end(),
              [](const auto& rA, const auto& rB) { return rA.first < rB.first; });
    for (std::size_t i = 0; i < edge_uses.size();) {
        const std::uint64_t key = edge_uses[i].first;
        std::int64_t count = 0;
        std::int64_t net_dir = 0;
        while (i < edge_uses.size() && edge_uses[i].first == key) {
            ++count;
            net_dir += edge_uses[i].second;
            ++i;
        }
        if (count == 1)
            ++result.mNumOpenEdges;
        else if (count > 2)
            ++result.mNumNonManifoldEdges;
        else if (net_dir != 0)
            ++result.mNumMisorientedEdges;
    }
    result.mNumRefinementPoints += boundary_refinement;
    result.mNumPoints = static_cast<std::int64_t>(np);
    result.mNumTriangles = static_cast<std::int64_t>(tris.size());
    result.mNumEdgeSegments = static_cast<std::int64_t>(segs.size());
    result.mNumFaces = static_cast<std::int64_t>(nf);
    result.mNumEdges = static_cast<std::int64_t>(edges.size());
    for (McadFace& r_f : faces) {
        result.mFaces.push_back(std::move(r_f.mRecord));
        if (size_samples)
            size_samples->insert(size_samples->end(), r_f.mSizeSamples.begin(),
                                 r_f.mSizeSamples.end());
    }
    if (extras_report) {
        extras_report->mNumUntangled = untangled;
        extras_report->mNumQuads = static_cast<std::int64_t>(quads.size());
        extras_report->mNumLeftoverTriangles =
            extras.mQuads == MeshCadQuads::None ? 0 : static_cast<std::int64_t>(tris.size());
        if (!quads.empty()) {
            const double* pp = r_m.Points().As<double>();
            double sj = std::numeric_limits<double>::infinity();
            for (const auto& r_q : quads)
                sj = std::min(sj, detail::quad_scaled_jacobian(pp, r_q));
            extras_report->mMinQuadScaledJacobian = sj;
        }
        // The angles in the metric (6.10.2): each cell's corners mapped by
        // the root of the metric at its centroid, the cells in parallel and
        // the least kept, which does not depend on their order.
        if (metric && (!tris.empty() || !quads.empty())) {
            const double* pp = r_m.Points().As<double>();
            const std::size_t nt = tris.size();
            std::vector<double> least(nt + quads.size(), 180.0);
            parallel_for(nt + quads.size(), [&](std::size_t c) {
                const bool quad = c >= nt;
                const std::size_t nc = quad ? 4 : 3;
                std::array<Vec3, 4> x{};
                Vec3 mid{0.0, 0.0, 0.0};
                for (std::size_t k = 0; k < nc; ++k) {
                    const auto id = static_cast<std::size_t>(quad ? quads[c - nt][k] : tris[c][k]);
                    for (std::size_t d = 0; d < 3; ++d) {
                        x[k][d] = pp[3 * id + d];
                        mid[d] += x[k][d] / double(nc);
                    }
                }
                std::array<double, 9> m{}, root{};
                metric->At(mid, size_field ? size_field->At(mid) : options.mTargetSize, m, &root);
                std::array<Vec3, 4> y{};
                for (std::size_t k = 0; k < nc; ++k)
                    for (std::size_t a = 0; a < 3; ++a)
                        for (std::size_t b = 0; b < 3; ++b)
                            y[k][a] += root[3 * a + b] * x[k][b];
                for (std::size_t k = 0; k < nc; ++k) {
                    const Vec3& o = y[k];
                    const Vec3& p = y[(k + 1) % nc];
                    const Vec3& q = y[(k + nc - 1) % nc];
                    const Vec3 a{p[0] - o[0], p[1] - o[1], p[2] - o[2]};
                    const Vec3 b{q[0] - o[0], q[1] - o[1], q[2] - o[2]};
                    const Vec3 cr = detail::vec3_cross(a, b);
                    least[c] = std::min(
                        least[c],
                        std::atan2(std::sqrt(cr[0] * cr[0] + cr[1] * cr[1] + cr[2] * cr[2]),
                                   a[0] * b[0] + a[1] * b[1] + a[2] * b[2]) *
                            (180.0 / kMcadPi));
                }
            });
            extras_report->mMinMetricAngleDeg = *std::min_element(least.begin(), least.end());
        }
        // Where a declared tolerance accepted what the global one would not
        // (6.5.1), in (edge, where) order.
        for (std::size_t e = 0; e < edges.size(); ++e)
            if (projection_accepted[e] > 0.0)
                accepted(static_cast<std::int64_t>(e), projection_accepted[e], "projection",
                         edge_tol[e]);
        for (const auto& [key, acc] : tol_accepted) {
            MeshCadToleranceUse use;
            use.mEdge = edges[key.first].mBrepEdge;
            use.mDeclared = acc.second;
            use.mGap = acc.first;
            use.mWhere = key.second;
            extras_report->mToleranceUses.push_back(std::move(use));
        }
        // The slivers found (6.5.2): a merge undone later says why.
        for (MeshCadMergedFace rec : merged_found) {
            if (rec.mMerged) {
                const McadFace& r_h = faces[static_cast<std::size_t>(rec.mHost)];
                // A chain's widest face hosts itself: it stays merged while
                // its group does.
                const bool kept =
                    rec.mHost == rec.mSliver
                        ? !r_h.mMergedSlivers.empty()
                        : std::find(r_h.mMergedSlivers.begin(), r_h.mMergedSlivers.end(),
                                    static_cast<std::size_t>(rec.mSliver)) !=
                              r_h.mMergedSlivers.end();
                if (!kept) {
                    rec.mMerged = false;
                    rec.mReason = r_h.mMergeWhy;
                }
            }
            extras_report->mMergedFaces.push_back(std::move(rec));
        }
        // The corners lopped (6.2.3), by face then point, as each face's
        // last meshing left them.
        for (const McadFace& r_f : faces)
            if (r_f.mRecord.mStatus == MeshCadFaceStatus::Ok)
                for (const auto& r_l : r_f.mLopped)
                    extras_report->mLoppedCorners.push_back(r_l.second);
        std::sort(extras_report->mLoppedCorners.begin(), extras_report->mLoppedCorners.end(),
                  [](const MeshCadLoppedCorner& rA, const MeshCadLoppedCorner& rB) {
                      return rA.mFace != rB.mFace ? rA.mFace < rB.mFace : rA.mPoint < rB.mPoint;
                  });
    }
    if (options.mStrict && result.mNumFailed > 0)
        for (const MeshCadFaceRecord& r_r : result.mFaces)
            if (r_r.mStatus != MeshCadFaceStatus::Ok)
                throw std::runtime_error(std::string(kMcadPrefix) + "face " +
                                         std::to_string(r_r.mFace) + " is not meshed (" +
                                         mesh_cad_face_status_name(r_r.mStatus) +
                                         "): " + r_r.mReason);
    // `result` is a reference into the caller's input, so name the move: a KRATOS
    // mesh is not copy-constructible.
    return std::move(result);
}

}  // namespace meshioplusplus::detail::mcad_detail
