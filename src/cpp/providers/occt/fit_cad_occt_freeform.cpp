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
// The freeform faces of the OpenCASCADE fit_cad backend: B-spline fits, tiles,
// patch networks and the re-segmentation rung. See fit_cad_occt_internal.hpp.

#ifdef MESHIOPLUSPLUS_HAS_OCCT

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <unordered_map>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/operations/fit_cad.hpp"

// Project includes (private, not installed)
#include "detail/bspline_fit.hpp"
#include "detail/closed_facets.hpp"
#include "detail/cut_graph.hpp"
#include "detail/fit_cad_native.hpp"
#include "detail/freeform_adaptive.hpp"
#include "detail/param_disc.hpp"
#include "detail/patch_flatten.hpp"
#include "detail/patch_network.hpp"
#include "detail/quad_layout.hpp"
#include "detail/step_brep.hpp"
#include "fit_cad_occt_internal.hpp"

// External includes (OpenCASCADE)
#include <Approx_ParametrizationType.hxx>
#include <GeomAPI_PointsToBSplineSurface.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_Surface.hxx>
#include <Standard_Failure.hxx>
#include <TColgp_Array2OfPnt.hxx>
#include <gp_Pnt.hxx>

namespace meshioplusplus::detail::fco_detail {

namespace {

gp_Pnt fc_pnt(const detail::PatchVec& rV) {
    return gp_Pnt(rV[0], rV[1], rV[2]);
}

// A B-spline face surface for a patch no primitive explains, or a null handle.
// @p rTris: the patch's triangles as local vertex indices; @p rPts: its points.
FcHandle<Geom_Surface> fc_freeform(const std::vector<gp_Pnt>& rPts,
                                   const std::vector<std::array<std::size_t, 3>>& rTris, double Tol,
                                   int Degree, std::int64_t MaxControl,
                                   FcRowInfo* pInfo = nullptr) {
    const std::size_t nt = rTris.size();
    if (rPts.size() < 4 || nt < 2) {
        if (pInfo)
            pInfo->mReason = static_cast<std::uint8_t>(FitCadDemotionReason::TooSmall);
        return {};
    }
    std::vector<detail::PatchVec> pts(rPts.size());
    for (std::size_t i = 0; i < rPts.size(); ++i)
        pts[i] = {rPts[i].X(), rPts[i].Y(), rPts[i].Z()};
    std::vector<detail::PatchVec> normals;
    std::vector<double> areas;
    detail::patch_normals(pts, rTris, normals, areas);
    // Boundary edges: those one triangle has.
    std::map<std::pair<std::size_t, std::size_t>, int> edge_count;
    for (const auto& t : rTris)
        for (int k = 0; k < 3; ++k) {
            const std::size_t a = t[static_cast<std::size_t>(k)];
            const std::size_t b = t[static_cast<std::size_t>((k + 1) % 3)];
            ++edge_count[{std::min(a, b), std::max(a, b)}];
        }
    std::vector<std::pair<std::size_t, std::size_t>> boundary;
    for (const auto& kv : edge_count)
        if (kv.second == 1)
            boundary.push_back(kv.first);

    // Why no surface came out, for the patch's record: every flattening
    // folds, until one does not.
    if (pInfo)
        pInfo->mReason = static_cast<std::uint8_t>(FitCadDemotionReason::ParamNotInjective);
    for (int kind = 0; kind < 2; ++kind) {
        detail::PatchFlat flat;
        if (!detail::patch_flatten(kind, pts, normals, areas, flat))
            continue;
        // A fold (triangles of both orientations) means this flattening is not
        // a parametrisation of the patch.
        if (detail::patch_flat_folds(flat, rTris)) {
            log::debug("fit_cad: a freeform patch folds over its {}", kind ? "cylinder" : "plane");
            continue;
        }
        if (pInfo)
            pInfo->mReason = static_cast<std::uint8_t>(FitCadDemotionReason::BudgetExceeded);
        double s0 = flat.mS[0], s1 = s0, t0 = flat.mT[0], t1 = t0;
        for (std::size_t i = 0; i < rPts.size(); ++i) {
            s0 = std::min(s0, flat.mS[i]);
            s1 = std::max(s1, flat.mS[i]);
            t0 = std::min(t0, flat.mT[i]);
            t1 = std::max(t1, flat.mT[i]);
        }
        if (!(s1 > s0) || !(t1 > t0))
            continue;
        // Bins over the triangles in (s, t), for locating grid points.
        const std::size_t nb =
            std::max<std::size_t>(1, static_cast<std::size_t>(std::sqrt(static_cast<double>(nt))));
        std::vector<std::vector<std::size_t>> bins(nb * nb);
        auto bin = [&](double S, double T, std::size_t& rI, std::size_t& rJ) {
            rI = std::min(nb - 1, static_cast<std::size_t>(std::max(
                                      0.0, (S - s0) / (s1 - s0) * static_cast<double>(nb))));
            rJ = std::min(nb - 1, static_cast<std::size_t>(std::max(
                                      0.0, (T - t0) / (t1 - t0) * static_cast<double>(nb))));
        };
        for (std::size_t t = 0; t < nt; ++t) {
            double ls = flat.mS[rTris[t][0]], hs = ls, lt = flat.mT[rTris[t][0]], ht = lt;
            for (std::size_t k = 1; k < 3; ++k) {
                ls = std::min(ls, flat.mS[rTris[t][k]]);
                hs = std::max(hs, flat.mS[rTris[t][k]]);
                lt = std::min(lt, flat.mT[rTris[t][k]]);
                ht = std::max(ht, flat.mT[rTris[t][k]]);
            }
            std::size_t i0, j0, i1, j1;
            bin(ls, lt, i0, j0);
            bin(hs, ht, i1, j1);
            for (std::size_t j = j0; j <= j1; ++j)
                for (std::size_t i = i0; i <= i1; ++i)
                    bins[j * nb + i].push_back(t);
        }
        // The offset at (S, T): interpolated inside the patch, else that of the
        // nearest boundary point.
        auto height = [&](double S, double T) {
            std::size_t bi, bj;
            bin(S, T, bi, bj);
            for (std::size_t t : bins[bj * nb + bi]) {
                const auto& tr = rTris[t];
                const double x0 = flat.mS[tr[0]], y0 = flat.mT[tr[0]];
                const double ax = flat.mS[tr[1]] - x0, ay = flat.mT[tr[1]] - y0;
                const double bx = flat.mS[tr[2]] - x0, by = flat.mT[tr[2]] - y0;
                const double det = ax * by - ay * bx;
                if (det == 0.0)
                    continue;
                const double l1 = ((S - x0) * by - (T - y0) * bx) / det;
                const double l2 = (ax * (T - y0) - ay * (S - x0)) / det;
                const double l0 = 1.0 - l1 - l2;
                const double eps = -1e-12;
                if (l0 >= eps && l1 >= eps && l2 >= eps)
                    return l0 * flat.mH[tr[0]] + l1 * flat.mH[tr[1]] + l2 * flat.mH[tr[2]];
            }
            double best = std::numeric_limits<double>::infinity(), h = 0.0;
            for (const auto& e : boundary) {
                const double x0 = flat.mS[e.first], y0 = flat.mT[e.first];
                const double dx = flat.mS[e.second] - x0, dy = flat.mT[e.second] - y0;
                const double len2 = dx * dx + dy * dy;
                double u = len2 > 0.0 ? ((S - x0) * dx + (T - y0) * dy) / len2 : 0.0;
                u = std::clamp(u, 0.0, 1.0);
                const double qx = x0 + u * dx - S, qy = y0 + u * dy - T;
                const double d2 = qx * qx + qy * qy;
                if (d2 < best) {
                    best = d2;
                    h = (1.0 - u) * flat.mH[e.first] + u * flat.mH[e.second];
                }
            }
            return h;
        };
        const double aspect = (t1 - t0) / (s1 - s0);
        const std::int64_t g_min = std::max<std::int64_t>(Degree + 1, 4);
        std::int64_t g = std::clamp<std::int64_t>(
            static_cast<std::int64_t>(std::sqrt(static_cast<double>(rPts.size()))), g_min,
            MaxControl);
        for (;; g = std::min(MaxControl, 2 * g)) {
            const std::int64_t nu = std::clamp<std::int64_t>(
                static_cast<std::int64_t>(std::lround(static_cast<double>(g) / std::sqrt(aspect))),
                g_min, MaxControl);
            const std::int64_t nv = std::clamp<std::int64_t>(
                static_cast<std::int64_t>(std::lround(static_cast<double>(g) * std::sqrt(aspect))),
                g_min, MaxControl);
            TColgp_Array2OfPnt grid(1, static_cast<int>(nu), 1, static_cast<int>(nv));
            for (std::int64_t j = 0; j < nv; ++j)
                for (std::int64_t i = 0; i < nu; ++i) {
                    const double S =
                        s0 + (s1 - s0) * static_cast<double>(i) / static_cast<double>(nu - 1);
                    const double T =
                        t0 + (t1 - t0) * static_cast<double>(j) / static_cast<double>(nv - 1);
                    grid.SetValue(static_cast<int>(i) + 1, static_cast<int>(j) + 1,
                                  fc_pnt(flat.At(S, T, height(S, T))));
                }
            try {
                // Iso-parametric: the grid's (i, j) are the surface's
                // parameters, so (s, t) maps to (u, v) affinely and a point is
                // checked by one evaluation instead of a projection.
                GeomAPI_PointsToBSplineSurface fit(grid, Approx_IsoParametric, std::min(3, Degree),
                                                   Degree, GeomAbs_C2, 0.1 * Tol);
                if (fit.IsDone()) {
                    FcHandle<Geom_Surface> surf(fit.Surface());
                    double u0 = 0.0, u1 = 0.0, v0 = 0.0, v1 = 0.0;
                    surf->Bounds(u0, u1, v0, v1);
                    // Within half the tolerance at every vertex, and within it
                    // at every facet centre (the surface point at the same
                    // (s, t), no nearer than the closest one): the face is held
                    // to the tolerance between vertices later, where a smooth
                    // surface is a facet's chordal error away from it, so a fit
                    // loose there would only be demoted. `worst` is the
                    // excess over each point's allowance, in tolerances.
                    double worst = 0.0;
                    for (std::size_t k = 0; k < rPts.size() + nt && worst <= 1.0; ++k) {
                        gp_Pnt p;
                        double S = 0.0, T = 0.0;
                        if (k < rPts.size()) {
                            p = rPts[k];
                            S = flat.mS[k];
                            T = flat.mT[k];
                        } else {
                            const auto& tr = rTris[k - rPts.size()];
                            S = (flat.mS[tr[0]] + flat.mS[tr[1]] + flat.mS[tr[2]]) / 3.0;
                            T = (flat.mT[tr[0]] + flat.mT[tr[1]] + flat.mT[tr[2]]) / 3.0;
                            p = gp_Pnt((rPts[tr[0]].XYZ() + rPts[tr[1]].XYZ() + rPts[tr[2]].XYZ()) /
                                       3.0);
                        }
                        const double u = u0 + (S - s0) / (s1 - s0) * (u1 - u0);
                        const double v = v0 + (T - t0) / (t1 - t0) * (v1 - v0);
                        const double allowance = k < rPts.size() ? 0.5 * Tol : Tol;
                        worst = std::max(worst, surf->Value(u, v).Distance(p) / allowance);
                    }
                    if (worst <= 1.0) {
                        if (pInfo) {
                            pInfo->mReason = 0;
                            pInfo->mParam =
                                kind ? FitCadParamMethod::Cylinder : FitCadParamMethod::Plane;
                            pInfo->mNumControl = static_cast<std::int64_t>(
                                fit.Surface()->NbUPoles() * fit.Surface()->NbVPoles());
                        }
                        return surf;
                    }
                    log::debug(
                        "fit_cad: a {}x{} freeform grid leaves the patch {} of its "
                        "allowance away",
                        nu, nv, worst);
                }
            } catch (const Standard_Failure&) {
            }
            if (g >= MaxControl)
                break;
        }
    }
    return {};
}

// The adaptive freeform face (v17.12.0, outside the legacy mode): the
// OpenCASCADE-free detail/freeform_adaptive fit (the parametrisation ladder,
// the noise allowance, budgeted refinement and re-parametrisation rungs, and
// surface-sampling validation), OpenCASCADE given only its poles and knots.
FcHandle<Geom_Surface> fc_freeform_adaptive(const std::vector<gp_Pnt>& rPts,
                                            const std::vector<std::array<std::size_t, 3>>& rTris,
                                            double Tol, const FitCadOptions& rOptions,
                                            FcRowInfo& rInfo) {
    std::vector<detail::PatchVec> pts(rPts.size());
    for (std::size_t i = 0; i < rPts.size(); ++i)
        pts[i] = {rPts[i].X(), rPts[i].Y(), rPts[i].Z()};
    const std::vector<detail::PatchTri> tris(rTris.begin(), rTris.end());
    const detail::FreeformAdaptiveOptions o = detail::native_adaptive_options(rOptions, Tol);
    const detail::FreeformAdaptiveResult fit = detail::freeform_adaptive_fit(pts, tris, o);
    rInfo.mParam = fit.mParam;
    rInfo.mIterations = fit.mIterations;
    rInfo.mRefinements = fit.mRefinements;
    rInfo.mEscalations += fit.mEscalations;
    rInfo.mNumControl =
        static_cast<std::int64_t>(fit.mNumDofs > 0 ? fit.mNumDofs : fit.mSurface.NumPoles());
    rInfo.mMaxDist = fit.mMaxDist;
    rInfo.mRmsDist = fit.mRmsDist;
    rInfo.mReverseMaxDist = fit.mReverseMaxDist;
    rInfo.mAllowance = fit.mAllowance;
    rInfo.mReason = static_cast<std::uint8_t>(fit.mReason);
    log::debug(
        "fit_cad: adaptive freeform fit of a {}-triangle patch: {}, {} pole(s), vertex {} / "
        "centroid {} / samples {}, allowance {} (noise {}), {} escalation(s)",
        tris.size(), fit.mOk ? "accepted" : "rejected", fit.mSurface.NumPoles(), fit.mMaxDist,
        fit.mMaxCentroidDist, fit.mReverseMaxDist, fit.mAllowance, fit.mSigma, fit.mEscalations);
    if (!fit.mOk)
        return {};
    return fc_occt_bspline(fit.mSurface);
}

// The general freeform face (v17.11.0): the patch parametrised as a disc
// (detail/param_disc) and fitted by the iterative B-spline fit
// (detail/bspline_fit), OpenCASCADE given only the final poles and knots.
// Null when the patch is no disc, the fit misses its target, or the surface
// fails the test every freeform face passes (half the tolerance at a vertex,
// the tolerance at a facet centre, by projection).
FcHandle<Geom_Surface> fc_freeform_general(const std::vector<gp_Pnt>& rPts,
                                           const std::vector<std::array<std::size_t, 3>>& rTris,
                                           double Tol, const FitCadOptions& rOptions,
                                           std::int64_t& rRefinements, std::size_t& rPoles,
                                           FcRowInfo* pInfo = nullptr) {
    std::vector<detail::PatchVec> pts(rPts.size());
    for (std::size_t i = 0; i < rPts.size(); ++i)
        pts[i] = {rPts[i].X(), rPts[i].Y(), rPts[i].Z()};
    const std::vector<detail::PatchTri> tris(rTris.begin(), rTris.end());
    const detail::DiscParam par = detail::param_disc(pts, tris);
    if (!par.mOk) {
        log::debug("fit_cad: a {}-triangle patch is no disc (or folds in every parametrisation)",
                   tris.size());
        if (pInfo)
            pInfo->mReason =
                static_cast<std::uint8_t>(par.mDisc ? FitCadDemotionReason::ParamNotInjective
                                                    : FitCadDemotionReason::NonDisc);
        return {};
    }
    detail::BsplineFitOptions o;
    // A quarter of the tolerance at the vertices by default, so the face meets
    // the half-tolerance acceptance with room for its edges and the re-mesh;
    // a facet centre is held to the tolerance itself, its chordal sag allowed.
    o.mTolerance = rOptions.mFreeformTolerance > 0.0 ? rOptions.mFreeformTolerance : 0.25 * Tol;
    o.mCentroidTolerance = std::max(Tol, 2.0 * o.mTolerance);
    o.mSmoothing = rOptions.mFreeformSmoothing;
    o.mMaxPoles = static_cast<std::size_t>(rOptions.mMaxFreeformPoles);
    o.mMaxIterations = static_cast<int>(rOptions.mMaxFreeformIterations);
    o.mSchedule = static_cast<int>(rOptions.mFreeformFitSchedule);
    o.mObjective = static_cast<int>(rOptions.mFreeformObjective);
    const detail::BsplineFitResult fit = detail::bspline_fit_patch(pts, tris, par.mU, par.mV, o);
    log::debug(
        "fit_cad: general freeform fit of a {}-triangle patch: {} after {} iteration(s), "
        "{}x{} poles, vertex {} / centroid {} for a target of {}",
        tris.size(), fit.mOk ? "met" : "missed", fit.mIterations, fit.mSurface.mNu,
        fit.mSurface.mNv, fit.mMaxVertexError, fit.mMaxCentroidError, o.mTolerance);
    if (pInfo) {
        pInfo->mParam = par.mMethod == 1 ? FitCadParamMethod::Lscm : FitCadParamMethod::MeanValue;
        pInfo->mIterations = fit.mIterations;
        pInfo->mRefinements = fit.mRefinements;
        pInfo->mNumControl = static_cast<std::int64_t>(fit.mSurface.NumPoles());
        pInfo->mMaxDist = fit.mMaxVertexError;
        pInfo->mRmsDist = fit.mRmsError;
    }
    if (!fit.mOk) {
        if (pInfo)
            pInfo->mReason = static_cast<std::uint8_t>(FitCadDemotionReason::BudgetExceeded);
        return {};
    }
    if (rOptions.mValidationAcceptance) {
        // The validation measures (unreleased): the surface sampled inside
        // its trim and its normal at the facet centres, as the adaptive faces
        // are held to them.
        std::vector<double> fu = fit.mU, fv = fit.mV;
        const detail::FreeformAcceptance acc = detail::freeform_accept(
            fit.mSurface, pts, tris, fu, fv, Tol, 0.0, true, kFitCadValidationNormalDeg);
        if (!acc.mOk) {
            log::debug(
                "fit_cad: the general freeform surface fails the validation measures "
                "(samples {}, normals {} deg)",
                acc.mReverseMaxDist, acc.mNormalDeg);
            if (pInfo)
                pInfo->mReason = static_cast<std::uint8_t>(FitCadDemotionReason::HausdorffExceeded);
            return {};
        }
    }
    FcHandle<Geom_Surface> surf = fc_occt_bspline(fit.mSurface);
    // Through the cached projector: a projector per point samples the whole
    // surface each time.
    if (!fc_surface_fits(surf, rPts, rTris, Tol, false, true)) {
        log::debug("fit_cad: the general freeform surface strays from its patch on projection");
        if (pInfo)
            pInfo->mReason = static_cast<std::uint8_t>(FitCadDemotionReason::HausdorffExceeded);
        return {};
    }
    rRefinements = fit.mRefinements;
    rPoles = fit.mSurface.NumPoles();
    return surf;
}

}  // namespace

// The patch network (v17.12.0; network mode before the freeform faces,
// auto mode for the patches they leave): the rows grouped into regions,
// each laid out and fitted as one network, as the native backend does
// (`detail::native_networks`). A region with a layout gives every layout patch a row
// of its own: one within the tolerance with its surface, the rest for the
// freeform faces (`network`) or as facets with their reason (`auto`).
// Neighbouring patches share their boundary curves exactly, so the edges
// between them are built from surfaces that meet.
std::vector<std::size_t> FcRun::RunNetwork(const std::vector<std::size_t>& rRows, bool AsFacets) {
    std::vector<std::size_t> failed;
    std::vector<std::vector<std::size_t>> items;
    for (std::size_t r : rRows)
        items.push_back(mFacetsOf[r]);
    for (const detail::FcnRegionNetwork& reg :
         detail::native_networks(mrFacets, items, mrOptions, mTol)) {
        if (!reg.mLayout.mOk)
            continue;
        bool any = false;
        for (const detail::NetworkPatch& np : reg.mNet.mPatches)
            any = any || np.mOk;
        // Auto: a region the network fits nowhere keeps the adaptive
        // faces' rows and reasons.
        if (!any && AsFacets)
            continue;
        const std::size_t first = rRows[reg.mItems.front()];
        const double ptol = mSkin.mPatches[first].mTolerance;
        const std::int64_t escalations = fc_row(mRowInfo, first).mEscalations + 1;
        for (std::size_t i : reg.mItems)
            mFacetsOf[rRows[i]].clear();
        for (std::size_t i = 0; i < reg.mLayout.mPatches.size(); ++i) {
            const std::vector<std::size_t>& pf = reg.mPatchFacets[i];
            if (pf.empty())
                continue;
            const detail::NetworkPatch& np = reg.mNet.mPatches[i];
            const std::size_t row = AppendPiece(pf, ptol, 0, 0);
            mNetworkRow.resize(row + 1, 0);
            mNetworkTried.resize(row + 1, 1);
            mFeature.resize(row + 1, 0);
            FcRowInfo& info = fc_row(mRowInfo, row);
            info.mEscalations = escalations;
            FcHandle<Geom_Surface> s;
            if (np.mOk) {
                try {
                    s = fc_occt_bspline(np.mSurface);
                } catch (const Standard_Failure& rErr) {
                    log::debug("fit_cad: network patch {} has no OpenCASCADE surface: {}",
                               mSkin.mPatches[row].mLabel, rErr.GetMessageString());
                }
            }
            if (s.IsNull()) {
                if (AsFacets) {
                    info.mTried = true;
                    info.mReason =
                        static_cast<std::uint8_t>(np.mReason == FitCadDemotionReason::None
                                                      ? FitCadDemotionReason::HausdorffExceeded
                                                      : np.mReason);
                    failed.push_back(row);
                }
                continue;
            }
            AcceptFreeform(row, s);
            mFeature[row] = kFcAdaptive;
            mNetworkRow[row] = 1;
            info.mTried = true;
            info.mParam = FitCadParamMethod::Square;
            info.mNumControl = static_cast<std::int64_t>(np.mSurface.NumPoles());
            info.mIterations = np.mIterations;
            info.mRefinements = np.mRefinements;
            info.mMaxDist = np.mMaxDist;
            info.mRmsDist = np.mRmsDist;
            info.mReverseMaxDist = np.mReverseMaxDist;
            info.mMaxG1AngleDeg = np.mMaxG1AngleDeg;
            info.mAllowance = np.mAllowance > mTol ? np.mAllowance : 0.0;
        }
        if (any) {
            for (std::size_t c = 0; c < reg.mLayout.mChains.size(); ++c) {
                if (reg.mNet.mChains[c].mPoles.size() < 2)
                    continue;
                detail::StepEdgeCurve ec;
                for (std::size_t v : reg.mLayout.mChains[c].mVerts)
                    ec.mVerts.push_back(reg.mGlobal[v]);
                ec.mParams = reg.mNet.mChainParams[c];
                ec.mCurve = reg.mNet.mChains[c];
                mNetworkCurves.push_back(std::move(ec));
            }
            mNumNetworkEdges += static_cast<std::int64_t>(reg.mNet.mNumEdges);
            mNumNetworkEv += static_cast<std::int64_t>(reg.mNet.mNumExtraordinary);
            mNetworkG1 = std::max(mNetworkG1, reg.mNet.mMaxG1AngleDeg);
            mNetworkG1Away = std::max(mNetworkG1Away, reg.mNet.mMaxG1AngleAwayDeg);
            mNetworkG1Ev = std::max(mNetworkG1Ev, reg.mNet.mMaxG1AngleAtEvDeg);
            mNetworkCoupled += reg.mNet.mCoupledKept ? 1 : 0;
        }
    }
    return failed;
}

// The rows without a face no primitive explains; with @p Tried, those already
// tried as one.
std::vector<std::size_t> FcRun::FreeformRows(bool Tried) const {
    std::vector<std::size_t> rows;
    for (std::size_t r = 0; r < mSkin.mPatches.size(); ++r) {
        if (mFacetsOf[r].empty() || !Unexplained(r))
            continue;
        if (!Tried || (r < mRowInfo.size() && mRowInfo[r].mTried))
            rows.push_back(r);
    }
    return rows;
}

// A row (a piece of a demoted face, a patch of a network) fitted as an
// adaptive face; true when it is one.
bool FcRun::RefitRow(std::size_t R, std::int64_t Escalations) {
    std::vector<gp_Pnt> ppts;
    std::vector<std::array<std::size_t, 3>> ptris;
    std::vector<detail::PatchVec> pflat;
    PatchMesh(R, ppts, ptris, pflat);
    FcRowInfo info;
    info.mEscalations = Escalations;
    FcHandle<Geom_Surface> srf;
    try {
        srf = fc_freeform_adaptive(ppts, ptris, mTol, mrOptions, info);
    } catch (const Standard_Failure& rErr) {
        log::debug("fit_cad: no adaptive face for patch {}: {}", mSkin.mPatches[R].mLabel,
                   rErr.GetMessageString());
    }
    info.mTried = true;
    if (srf.IsNull()) {
        if (!info.mReason)
            info.mReason = static_cast<std::uint8_t>(FitCadDemotionReason::HausdorffExceeded);
        fc_row(mRowInfo, R) = info;
        return false;
    }
    fc_row(mRowInfo, R) = info;
    AcceptFreeform(R, srf);
    mFeature.resize(std::max(mFeature.size(), R + 1), 0);
    mFeature[R] = kFcAdaptive;
    return true;
}

// Facets halved across their longest extent: the pieces, and the facets
// of the pieces under the size floor left out (false: no halving).
bool FcRun::BisectFacets(const std::vector<std::size_t>& rFacets,
                         std::vector<std::vector<std::size_t>>& rPieces,
                         std::vector<std::size_t>& rKept) const {
    std::unordered_map<std::int64_t, std::size_t> local;
    std::vector<detail::PatchVec> flat;
    std::vector<std::array<std::size_t, 3>> tris;
    const auto vid = [&](std::int64_t V) {
        auto ins = local.emplace(V, flat.size());
        if (ins.second) {
            const std::size_t v = static_cast<std::size_t>(V);
            flat.push_back(
                {mrFacets.mXyz[v * 3], mrFacets.mXyz[v * 3 + 1], mrFacets.mXyz[v * 3 + 2]});
        }
        return ins.first->second;
    };
    for (std::size_t f : rFacets) {
        const std::int64_t b = mrFacets.mStart[f], n = mrFacets.mStart[f + 1] - b;
        const std::size_t a0 = vid(mrFacets.mNodes[static_cast<std::size_t>(b)]);
        for (std::int64_t k = 1; k + 1 < n; ++k)
            tris.push_back({a0, vid(mrFacets.mNodes[static_cast<std::size_t>(b + k)]),
                            vid(mrFacets.mNodes[static_cast<std::size_t>(b + k + 1)])});
    }
    std::size_t num = 0;
    const std::vector<std::int64_t> piece =
        detail::patch_bisect(flat, tris, kFcTileMinTriangles, num);
    if (num < 2)
        return false;
    // A facet goes with its first triangle's piece.
    rPieces.assign(num, {});
    std::size_t t = 0;
    for (std::size_t f : rFacets) {
        const std::int64_t n = mrFacets.mStart[f + 1] - mrFacets.mStart[f];
        const std::int64_t at = piece[t];
        if (at >= 0)
            rPieces[static_cast<std::size_t>(at)].push_back(f);
        else
            rKept.push_back(f);
        t += static_cast<std::size_t>(std::max<std::int64_t>(n - 2, 0));
    }
    return true;
}

// An adaptive face the checks demote, cut across its longest extent into
// halves and those again into quarters where they are large enough, each
// piece fitted in turn (v17.12.0): the tiles of the general faces,
// reached from the checks rather than the fit, two tile levels a round.
void FcRun::HalveAndRefit(std::size_t R) {
    if (R >= mTileDepth.size() || mTileDepth[R] >= kFcTileMaxDepth)
        return;
    std::vector<std::vector<std::size_t>> halves, pf;
    std::vector<std::size_t> kept;
    if (!BisectFacets(mFacetsOf[R], halves, kept))
        return;
    std::uint8_t depth = static_cast<std::uint8_t>(mTileDepth[R] + 1);
    for (std::vector<std::size_t>& h : halves) {
        std::vector<std::vector<std::size_t>> quarters;
        if (depth < kFcTileMaxDepth && BisectFacets(h, quarters, kept)) {
            for (std::vector<std::size_t>& q : quarters)
                pf.push_back(std::move(q));
        } else {
            pf.push_back(std::move(h));
        }
    }
    if (pf.size() > halves.size())
        depth = static_cast<std::uint8_t>(depth + 1);
    mFacetsOf[R] = std::move(kept);
    fc_row(mRowInfo, R).mReason = static_cast<std::uint8_t>(FitCadDemotionReason::TooSmall);
    const std::int64_t escalations = fc_row(mRowInfo, R).mEscalations + 1;
    for (std::vector<std::size_t>& facets : pf) {
        if (facets.empty())
            continue;
        const std::size_t row =
            AppendPiece(std::move(facets), mSkin.mPatches[R].mTolerance, depth, mGeneralDepth[R]);
        mFeature.resize(row + 1, 0);
        mNetworkRow.resize(row + 1, 0);
        mNetworkTried.resize(row + 1, 1);
        ++mResult.mNumSplitPatches;
        RefitRow(row, escalations);
    }
}

// A row with no face fitted again as it is; failing that, halved.
void FcRun::RefitOrHalve(std::size_t R) {
    if (!RefitRow(R, fc_row(mRowInfo, R).mEscalations + 1))
        HalveAndRefit(R);
}

// The re-segmentation rung (v17.12.0): a row left as facets cut by its
// normals (detail::native_resegment) and each piece fitted as an adaptive face, at
// most `mResegmentRounds` cuts deep; true when it was cut.
bool FcRun::ResegmentAndRefit(std::size_t R) {
    const std::uint8_t depth = R < mResegDepth.size() ? mResegDepth[R] : 0;
    if (depth >= mrOptions.mResegmentRounds || mFacetsOf[R].empty())
        return false;
    std::vector<std::vector<std::size_t>> cut = detail::native_resegment(mrFacets, mFacetsOf[R], 2);
    if (cut.empty())
        return false;
    log::debug("fit_cad: patch {} re-segmented into {} piece(s)", mSkin.mPatches[R].mLabel,
               cut.size());
    ++mResult.mNumResegmented;
    mFacetsOf[R].clear();
    const std::int64_t escalations = fc_row(mRowInfo, R).mEscalations + 1;
    for (std::vector<std::size_t>& facets : cut) {
        const std::size_t row = AppendPiece(std::move(facets), mSkin.mPatches[R].mTolerance,
                                            mTileDepth[R], mGeneralDepth[R]);
        mFeature.resize(row + 1, 0);
        mNetworkRow.resize(row + 1, 0);
        mNetworkTried.resize(row + 1, 1);
        mResegDepth.resize(row + 1, 0);
        mResegDepth[row] = static_cast<std::uint8_t>(depth + 1);
        RefitRow(row, escalations);
    }
    return true;
}

// A new row for a piece of a split patch, @p TileDepth tiles and
// @p GeneralDepth general halvings deep; its index.
std::size_t FcRun::AppendPiece(std::vector<std::size_t> Facets, double Tolerance,
                               std::uint8_t TileDepth, std::int64_t GeneralDepth) {
    const std::size_t row = AppendRow(std::move(Facets), Tolerance);
    mIsPiece.push_back(1);
    mTileDepth.push_back(TileDepth);
    mGeneralDepth.push_back(GeneralDepth);
    return row;
}

// Row @p R becomes the B-spline face @p rS.
void FcRun::AcceptFreeform(std::size_t R, const FcHandle<Geom_Surface>& rS) {
    mSurfaces[R] = Orient(R, rS);
    mAnalytic[R] = 1;
    mSkin.mPatches[R].mType = static_cast<std::int32_t>(kFitCadBsplineType);
    mSkin.mPatches[R].mAccepted = true;
}

// The general freeform face, only where the plane and the unrolled cylinder
// fall short, so every earlier face stays; outside the legacy mode, the
// adaptive one (v17.12.0). Null when there is none.
FcHandle<Geom_Surface> FcRun::GeneralSurface(std::size_t R, const FcFreeformPatch& rP,
                                             FcRowInfo& rInfo) {
    const bool adaptive = mrOptions.mFreeformMode != FitCadFreeformMode::Legacy;
    std::int64_t refinements = 0;
    std::size_t poles = 0;
    FcHandle<Geom_Surface> s;
    if (adaptive) {
        const std::int64_t escalated = rInfo.mEscalations;
        rInfo = FcRowInfo{};
        rInfo.mEscalations = escalated;
        s = fc_freeform_adaptive(rP.mPts, rP.mTris, mTol, mrOptions, rInfo);
    } else {
        s = fc_freeform_general(rP.mPts, rP.mTris, mTol, mrOptions, refinements, poles, &rInfo);
    }
    if (s.IsNull())
        return s;
    mFeature.resize(mSkin.mPatches.size(), 0);
    mFeature[R] = static_cast<std::uint8_t>(mFeature[R] | (adaptive ? kFcAdaptive : kFcGeneral));
    mGeneralRefinements.resize(mSkin.mPatches.size(), 0);
    mGeneralPoles.resize(mSkin.mPatches.size(), 0);
    mGeneralRefinements[R] = refinements;
    mGeneralPoles[R] = static_cast<std::int64_t>(poles);
    return s;
}

// A patch with no general freeform face halved along its normals' spread, its
// halves appended as rows; outside the legacy mode, a patch that is not a disc
// is first cut along its topology into discs. True when it was split.
bool FcRun::SplitGeneral(std::size_t R, const FcFreeformPatch& rP, std::int64_t Escalations) {
    if (mGeneralDepth[R] >= mrOptions.mMaxFreeformSplits || rP.mTris.size() < 32)
        return false;
    const bool adaptive = mrOptions.mFreeformMode != FitCadFreeformMode::Legacy;
    std::size_t num_pieces = 0;
    std::vector<std::int64_t> piece;
    const std::uint8_t cuts = R < mEarlyCut.size() ? mEarlyCut[R] : 0;
    bool cut_here = false;
    if (adaptive && cuts < mrOptions.mResegmentRounds) {
        // Across sharp edges, cut along them first (at most
        // `mResegmentRounds` times in its line: the re-segmentation rung);
        // the pieces keep the halvings left.
        num_pieces = detail::native_resegment_pieces(mrFacets, mFacetsOf[R], rP.mTriFacet, piece);
        if (num_pieces > 0) {
            cut_here = true;
            ++mResult.mNumResegmented;
        }
    }
    if (adaptive && num_pieces < 2)
        piece = detail::patch_split_to_discs(rP.mFlat, rP.mTris, kFcTileMinTriangles, num_pieces);
    if (num_pieces < 2)
        piece = detail::patch_bisect(rP.mFlat, rP.mTris, num_pieces);
    if (num_pieces < 2)
        return false;
    // A facet goes with its first triangle's piece.
    std::vector<std::vector<std::size_t>> piece_facets(num_pieces);
    for (std::size_t t = 0; t < rP.mTris.size(); ++t) {
        if (t > 0 && rP.mTriFacet[t] == rP.mTriFacet[t - 1])
            continue;
        piece_facets[static_cast<std::size_t>(piece[t])].push_back(rP.mTriFacet[t]);
    }
    log::debug("fit_cad: patch {} has no general freeform face; halved into {} piece(s)",
               mSkin.mPatches[R].mLabel, num_pieces);
    mFacetsOf[R].clear();
    // The split is a rung of the ladder its pieces inherit.
    const std::int64_t escalations = Escalations + (adaptive ? 1 : 0);
    for (std::vector<std::size_t>& pf : piece_facets) {
        // A piece is as deep in tiles as its parent (the depth was missing
        // here before v17.12.0).
        const std::size_t row = AppendPiece(std::move(pf), mSkin.mPatches[R].mTolerance,
                                            mTileDepth[R], mGeneralDepth[R] + (cut_here ? 0 : 1));
        mEarlyCut.resize(row + 1, 0);
        mEarlyCut[row] = static_cast<std::uint8_t>(cuts + (cut_here ? 1 : 0));
        fc_row(mRowInfo, row).mEscalations = escalations;
    }
    mResult.mNumSplitPatches += static_cast<std::int64_t>(num_pieces);
    return true;
}

// A patch that folds over both flattenings is split into pieces one of them
// parametrises; one that flattens, or a piece, but that no single B-spline
// follows within the tolerance is halved across its longest extent, and each
// half is tried in turn, to a depth: a tile.
void FcRun::SplitIntoTiles(std::size_t R, const FcFreeformPatch& rP) {
    std::size_t num_pieces = 0;
    std::vector<std::int64_t> piece;
    std::uint8_t piece_depth = mTileDepth[R];
    const bool folds = !mIsPiece[R] && !detail::patch_flattenable(rP.mFlat, rP.mTris);
    if (folds) {
        piece = detail::patch_split_until_flat(rP.mFlat, rP.mTris, {}, num_pieces);
    } else if (mrOptions.mFreeformGeneral && mTileDepth[R] < kFcTileMaxDepth) {
        piece = detail::patch_bisect(rP.mFlat, rP.mTris, kFcTileMinTriangles, num_pieces);
        piece_depth = static_cast<std::uint8_t>(mTileDepth[R] + 1);
    }
    if (num_pieces == 0)
        return;
    // A facet goes with its first triangle's piece.
    std::vector<std::vector<std::size_t>> piece_facets(num_pieces);
    std::vector<std::size_t> kept;
    for (std::size_t t = 0; t < rP.mTris.size(); ++t) {
        if (t > 0 && rP.mTriFacet[t] == rP.mTriFacet[t - 1])
            continue;
        if (piece[t] >= 0)
            piece_facets[static_cast<std::size_t>(piece[t])].push_back(rP.mTriFacet[t]);
        else
            kept.push_back(rP.mTriFacet[t]);
    }
    log::debug(
        "fit_cad: patch {} {}; split into {} piece(s), {} facet(s) left", mSkin.mPatches[R].mLabel,
        folds ? "folds over every flattening" : "has no single B-spline within the tolerance",
        num_pieces, kept.size());
    mFacetsOf[R] = std::move(kept);
    // What the pieces leave behind is under their size floor.
    fc_row(mRowInfo, R).mReason = static_cast<std::uint8_t>(FitCadDemotionReason::TooSmall);
    for (std::vector<std::size_t>& pf : piece_facets)
        AppendPiece(std::move(pf), mSkin.mPatches[R].mTolerance, piece_depth, mGeneralDepth[R]);
    mResult.mNumSplitPatches += static_cast<std::int64_t>(num_pieces);
}

// Row @p R tried as a freeform face, split when it has none; false when there
// is nothing to try.
bool FcRun::FitFreeformRow(std::size_t R) {
    if (mFacetsOf[R].empty() || !Unexplained(R))
        return false;
    // The patch as local triangles (polygons fanned), points renumbered.
    FcFreeformPatch p;
    detail::native_local_triangles(mrFacets, mFacetsOf[R], p.mFlat, p.mTris, p.mTriFacet);
    p.mPts.reserve(p.mFlat.size());
    for (const detail::PatchVec& q : p.mFlat)
        p.mPts.emplace_back(q[0], q[1], q[2]);
    fc_row(mRowInfo, R).mTried = true;
    try {
        FcRowInfo info;
        info.mEscalations = fc_row(mRowInfo, R).mEscalations;
        FcHandle<Geom_Surface> s = fc_freeform(p.mPts, p.mTris, mTol, mrOptions.mFreeformDegree,
                                               mrOptions.mFreeformMaxControl, &info);
        if (s.IsNull() && mrOptions.mFreeformGeneral) {
            s = GeneralSurface(R, p, info);
            if (s.IsNull() && SplitGeneral(R, p, info.mEscalations))
                return true;
        }
        info.mTried = true;
        fc_row(mRowInfo, R) = info;
        if (!s.IsNull())
            AcceptFreeform(R, s);
        else if (mrOptions.mFreeformSplit)
            SplitIntoTiles(R, p);
    } catch (const Standard_Failure& rErr) {
        log::debug("fit_cad: no freeform face for patch {}: {}", mSkin.mPatches[R].mLabel,
                   rErr.GetMessageString());
    }
    return true;
}

// Freeform faces (roadmap 6.3.2): a B-spline for each patch no primitive
// explains, oriented like the analytic ones. A patch that folds over both
// its flattenings is split, and the pieces, appended as new rows, are
// fitted in turn by this same loop.
void FcRun::FitFreeform() {
    std::int64_t num_freeform_tried = 0;
    mIsPiece.assign(mNumRows, 0);
    mTileDepth.assign(mNumRows, 0);
    mGeneralDepth.assign(mNumRows, 0);
    mGeneralRefinements.assign(mNumRows, 0);
    mGeneralPoles.assign(mNumRows, 0);
    mNetworkRow.assign(mNumRows, 0);
    mNetworkTried.assign(mNumRows, 0);
    if (mrOptions.mFreeform && mrOptions.mFreeformMode == FitCadFreeformMode::Network)
        RunNetwork(FreeformRows(false), false);
    for (std::size_t r = 0; mrOptions.mFreeform && r < mSkin.mPatches.size(); ++r)
        num_freeform_tried += FitFreeformRow(r) ? 1 : 0;
    if (mrOptions.mFreeform && mrOptions.mFreeformMode == FitCadFreeformMode::Auto) {
        const std::vector<std::size_t> rows = FreeformRows(true);
        mNetworkTried.resize(mSkin.mPatches.size(), 0);
        for (std::size_t r : rows)
            mNetworkTried[r] = 1;
        // A patch of the network that misses is a cleaner piece than the
        // tile it came from: fitted as an adaptive face, or halved, first.
        if (!rows.empty())
            for (std::size_t r : RunNetwork(rows, true))
                RefitOrHalve(r);
    }
    // What the adaptive faces and the network leave as facets is re-segmented
    // and fitted again; a piece that fails is cut again, up to the rounds.
    if (mrOptions.mFreeform && mrOptions.mFreeformMode != FitCadFreeformMode::Legacy)
        for (const std::size_t r0 : FreeformRows(true))
            for (std::vector<std::size_t> todo{r0}; !todo.empty();) {
                const std::size_t r = todo.back();
                todo.pop_back();
                if (mAnalytic[r] || (r < mNetworkRow.size() && mNetworkRow[r]))
                    continue;
                const std::size_t from = mSkin.mPatches.size();
                if (ResegmentAndRefit(r))
                    for (std::size_t q = mSkin.mPatches.size(); q-- > from;)
                        todo.push_back(q);
            }
    mNumRows = mSkin.mPatches.size();
    if (num_freeform_tried > 0)
        log::debug("fit_cad: {} patch(es) tried as freeform B-spline faces", num_freeform_tried);
    mFeature.resize(mNumRows, 0);
    mNetworkRow.resize(mNumRows, 0);
    mNetworkTried.resize(mNumRows, 0);
}

}  // namespace meshioplusplus::detail::fco_detail

#endif  // MESHIOPLUSPLUS_HAS_OCCT
