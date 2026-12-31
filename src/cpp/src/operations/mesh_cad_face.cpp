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

// A face of mesh_cad_surface: its plane, points, flips and smoothing
// (mesh_cad_face_mesh.hpp).

// System includes
#include <numbers>

// Project includes
#include "mesh_cad_face_mesh.hpp"

namespace meshioplusplus::detail::mcad_detail {

void mcad_fail_face(McadFace& rF, MeshCadFaceStatus S, const std::string& rWhy) {
    MeshCadFaceRecord& r_rec = rF.mRecord;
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
}

namespace {

/// Whether the plane of a face can be meshed; the face fails when not.
bool mcad_check_plane(McadFace& rF, const std::vector<McadUse>& rUses, const McadPlane& rPl) {
    const auto fail = [&](MeshCadFaceStatus S, const std::string& rWhy) {
        mcad_fail_face(rF, S, rWhy);
        return false;
    };
    if (rPl.mTotal < 3)
        return fail(MeshCadFaceStatus::Empty, "its loops have fewer than three points");
    if (!rPl.mInRange)
        return fail(MeshCadFaceStatus::Unsupported,
                    "its parameters lie outside the range the exact predicates hold in");
    // The surface exists on its knot range only: past it the patch is
    // evaluated clamped, so a trim that leaves the range by more than a
    // thousandth of it would put points off the face.
    const auto& r_box = rF.pSurface->Box();
    const double du = 1e-3 * (r_box[1] - r_box[0]);
    const double dv = 1e-3 * (r_box[3] - r_box[2]);
    for (const auto& r_poly : rPl.mLoops)
        for (const McadEntry& r_e : r_poly)
            if (static_cast<std::int64_t>(rUses[r_e.mUse].mFace) == rF.mRecord.mFace &&
                !(r_e.mUv[0] >= r_box[0] - du && r_e.mUv[0] <= r_box[1] + du &&
                  r_e.mUv[1] >= r_box[2] - dv && r_e.mUv[1] <= r_box[3] + dv))
                return fail(MeshCadFaceStatus::Unsupported,
                            "its trims leave its surface's parameter range");
    return true;
}

}  // namespace

void mcad_mesh_face(McadFace& rF, const BrepFace& rBrepFace, const std::vector<McadUse>& rUses,
                    const std::vector<std::optional<detail::TrimTrace>>& rTraces,
                    const std::vector<Vec3>& rBoundary, const MeshCadSurfaceOptions& rO,
                    const McadQuality& rQ, detail::McadCoarseMesh* pSnapshot,
                    const detail::McadDisc* pDisc) {
    for (const auto& r_loop : rF.mLoops)
        for (const std::size_t u : r_loop)
            if (rUses[u].mFail != MeshCadFaceStatus::Ok)
                return mcad_fail_face(rF, rUses[u].mFail, rUses[u].mWhy);
    rF.mPoleRingsPlaced = false;
    rF.mCollapsed = false;
    rF.mStraightCorner = false;
    rF.mFolded = false;
    McadPlane pl = mcad_face_plane(rF, rUses, rTraces);
    if (pDisc && pl.mTotal >= 3 && !mcad_disc_plane(pl, *pDisc))
        return mcad_fail_face(rF, MeshCadFaceStatus::Other,
                              "a loop sample is not in its coarse mesh");
    if (!mcad_check_plane(rF, rUses, pl))
        return;
    McadFaceMesh mesh(rF, rBrepFace, rUses, rTraces, rBoundary, rO, rQ, pl);
    mesh.Run(pSnapshot);
}

void McadFaceMesh::Run(detail::McadCoarseMesh* pSnapshot) {
    SetMetric();
    if (!InsertLoops())
        return;
    // Embedded edges, after the classification so the even-odd rule counted
    // the loops alone.
    for (const std::size_t u : mrFace.mEmbedded)
        if (mrTraces[u] && !InsertEmbeddedUse(u, pSnapshot != nullptr))
            return;
    if (!AddInteriorPoints(pSnapshot != nullptr))
        return;
    if (pSnapshot) {
        Snapshot(*pSnapshot);
        return;
    }
    FindPoles();
    // A face that folds is refined even with no angle or size sought: a
    // folded triangle is bad, split at its centroid in the plane, until none
    // is left (the real STEP models of doc/benchmarks.md#cad-corpus fold on
    // small fillets and holes; none of the fixtures does).
    const bool fold_refine = AnyFold();
    mrFace.mNeedsRounds = mrFace.mNeedsRounds || fold_refine;
    if (mrQuality.mMinAngleDeg > 0.0 || mpRefineSize || mByMetric || fold_refine)
        Refine();
    Smooth();
    if (!CheckFolds() || !AddTriangles())
        return;
    if (mrQuality.mCollectSizes)
        CollectSizes();
    if (!mRefined.mLopped.empty())
        ReportLopped();
    if (mrQuality.mMinAngleDeg > 0.0)
        ReportCorners();
}

bool McadFaceMesh::AnyFold() {
    for (const auto& r_t : mCdt.InsideTriangles())
        if (Folded(r_t))
            return true;
    return false;
}

void McadFaceMesh::SetMetric() {
    if (!mVarying)
        return;
    mCdt.SetMetric([this](const detail::Cdt2d::Vec2& rX) {
        const Vec2 uv = mrPlane.ToUv(rX);
        Vec3 x{}, su{}, sv{};
        mrSurface.Eval(uv[0], uv[1], x.data(), su.data(), sv.data());
        Vec3 c1{}, c2{};
        for (std::size_t k = 0; k < 3; ++k) {
            c1[k] = su[k] / mrPlane.mL11;
            c2[k] = sv[k] / mrPlane.mL22 - su[k] * mrPlane.mL12 / (mrPlane.mL11 * mrPlane.mL22);
        }
        if (mrQuality.pMetric) {
            const std::array<double, 9> m = MetricAt(x, nullptr);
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
}

bool McadFaceMesh::InsertLoops() {
    mLoopVertex = mCdt.InsertBatch(mrPlane.mXs);
    std::size_t at = 0;
    for (const auto& r_poly : mrPlane.mLoops)
        for (const McadEntry& r_e : r_poly) {
            const auto [it, fresh] = mMeshOf.emplace(mLoopVertex[at++], r_e.mId);
            if (!fresh && it->second != r_e.mId)
                return Fail(MeshCadFaceStatus::Degenerate,
                            "two distinct boundary points have the same parameters");
        }
    if (!InsertSegments())
        return false;
    if (mCdt.Classify() != detail::Cdt2dStatus::Ok)
        return Fail(MeshCadFaceStatus::OpenLoop, "its loops do not bound a domain consistently");
    if (mCdt.InsideTriangles().empty())
        return Fail(MeshCadFaceStatus::Empty, "its loops enclose no area");
    return true;
}

bool McadFaceMesh::InsertSegments() {
    std::size_t at = 0;
    for (const auto& r_poly : mrPlane.mLoops) {
        for (std::size_t i = 0; i < r_poly.size(); ++i) {
            const std::int64_t a = mLoopVertex[at + i];
            const std::int64_t b = mLoopVertex[at + (i + 1) % r_poly.size()];
            if (a == b)
                continue;
            // A use walked backwards runs from its sample k to k - 1.
            if (r_poly[i].mReversed)
                mOrigin.emplace(mcad_seg_key(a, b),
                                McadOrigin{r_poly[i].mUse, r_poly[i].mK - 1, b});
            else
                mOrigin.emplace(mcad_seg_key(a, b), McadOrigin{r_poly[i].mUse, r_poly[i].mK, a});
            const detail::Cdt2dStatus st = mCdt.InsertSegment(a, b);
            if (st == detail::Cdt2dStatus::SelfIntersecting)
                return Fail(MeshCadFaceStatus::SelfIntersecting,
                            "its boundary crosses itself in the face's parameters at this "
                            "target size");
            if (st != detail::Cdt2dStatus::Ok)
                return Fail(MeshCadFaceStatus::Other, detail::cdt2d_status_name(st));
        }
        at += r_poly.size();
    }
    return true;
}

/// Its samples in the plane: false unless every one lies strictly inside the
/// domain or on the loop vertex that is its own mesh point.
bool McadFaceMesh::EmbeddedPoints(std::size_t U, std::vector<Vec2>& rXs) {
    const McadUse& r_u = mrUses[U];
    bool inside = true;
    for (std::size_t j = 0; j < r_u.mIds.size() && inside; ++j) {
        if (mrPlane.pDisc) {
            // Its samples are vertices of the coarse mesh, or it was left
            // out there.
            const auto it = mrPlane.pDisc->pCoarse->mOfSample.find({U, j});
            if (it == mrPlane.pDisc->pCoarse->mOfSample.end()) {
                inside = false;
                break;
            }
            rXs.push_back(mrPlane.ToX(mrPlane.pDisc->mP[it->second]));
        } else {
            // NOLINTNEXTLINE(bugprone-unchecked-optional-access): every use of a face is traced
            rXs.push_back(mrPlane.ToX(mrTraces[U]->Uv(r_u.mParams[j])));
        }
        if (!detail::cdt2d_in_range(rXs.back()[0]) || !detail::cdt2d_in_range(rXs.back()[1])) {
            inside = false;
            break;
        }
        const detail::Cdt2dWhere w = mCdt.Where(rXs.back());
        if (w.mPlace == detail::Cdt2dPlace::OnVertex) {
            const auto it = mMeshOf.find(w.mVertex);
            inside = it != mMeshOf.end() && it->second == r_u.mIds[j];
        } else {
            inside = w.mPlace == detail::Cdt2dPlace::Inside;
        }
    }
    return inside;
}

/// An embedded edge recovered as constrained segments like the loops (Anglada
/// 1997). One that leaves the domain is left out, and the face is meshed
/// without it.
bool McadFaceMesh::InsertEmbeddedUse(std::size_t U, bool KeepVertices) {
    const McadUse& r_u = mrUses[U];
    if (r_u.mFail != MeshCadFaceStatus::Ok) {
        mrFace.mSkipped.emplace_back(U, r_u.mWhy);
        return true;
    }
    std::vector<Vec2> xs;
    if (!EmbeddedPoints(U, xs)) {
        mrFace.mSkipped.emplace_back(U,
                                     "it leaves the face's domain, or meets its boundary "
                                     "away from a corner");
        return true;
    }
    std::int64_t prev = -1;
    for (std::size_t j = 0; j < xs.size(); ++j) {
        const std::int64_t v = mCdt.Insert(xs[j]);
        if (KeepVertices)
            mEmbeddedVertex.emplace(
                std::make_pair(U, j),
                // NOLINTNEXTLINE(bugprone-unchecked-optional-access): every use of a face is traced
                std::make_pair(v, mrTraces[U]->Uv(r_u.mParams[j])));
        const auto [it, fresh] = mMeshOf.emplace(v, r_u.mIds[j]);
        if (!fresh && it->second != r_u.mIds[j])
            return Fail(MeshCadFaceStatus::Other,
                        "an embedded edge has two points at one place in the parameters");
        if (prev >= 0 && v != prev && mCdt.InsertSegment(prev, v) != detail::Cdt2dStatus::Ok)
            return Fail(MeshCadFaceStatus::Other, "an embedded edge could not be recovered");
        if (prev >= 0 && v != prev)
            mOrigin.emplace(mcad_seg_key(prev, v), McadOrigin{U, j - 1, prev});
        if (j > 0)
            mEmbeddedSegments.push_back({mrBoundary[static_cast<std::size_t>(r_u.mIds[j - 1])],
                                         mrBoundary[static_cast<std::size_t>(r_u.mIds[j])]});
        prev = v;
    }
    return true;
}

/// The largest stretch of the surface against the plane's map: the largest
/// singular value of J L^-1 on the samples.
double McadFaceMesh::Stretch() const {
    double kappa = 0.0;
    for (const auto& r_j : mrPlane.mJac) {
        Vec3 c1{};
        Vec3 c2{};
        for (std::size_t k = 0; k < 3; ++k) {
            c1[k] = r_j[0][k] / mrPlane.mL11;
            c2[k] =
                r_j[1][k] / mrPlane.mL22 - r_j[0][k] * mrPlane.mL12 / (mrPlane.mL11 * mrPlane.mL22);
        }
        const double a = c1[0] * c1[0] + c1[1] * c1[1] + c1[2] * c1[2];
        const double b = c1[0] * c2[0] + c1[1] * c2[1] + c1[2] * c2[2];
        const double d = c2[0] * c2[0] + c2[1] * c2[1] + c2[2] * c2[2];
        const double lmax = 0.5 * (a + d + std::sqrt((a - d) * (a - d) + 4.0 * b * b));
        kappa = std::max(kappa, std::sqrt(lmax));
    }
    return kappa;
}

/// Interior points: an equilateral lattice in the mapped plane, its
/// spacing h over the largest stretch of the surface against the map (the
/// largest singular value of J L^-1 on the samples), so no lattice step is
/// longer than h on the surface.
bool McadFaceMesh::AddInteriorPoints(bool Coarse) {
    const double kappa = Stretch();
    if (!(kappa > 0.0 && mrPlane.mXhi[0] > mrPlane.mXlo[0] && mrPlane.mXhi[1] > mrPlane.mXlo[1]))
        return true;
    const double dx = mH / kappa;
    const double dy = dx * std::numbers::sqrt3 / 2.0;
    const double rows = std::floor((mrPlane.mXhi[1] - mrPlane.mXlo[1]) / dy);
    const double cols = std::floor((mrPlane.mXhi[0] - mrPlane.mXlo[0]) / dx) + 1.0;
    if (rows * cols > double(mrOptions.mMaxPoints))
        return Fail(MeshCadFaceStatus::BudgetExceeded,
                    "its interior lattice would exceed max_points");
    McadGrid grid(mH);
    FillGrid(grid);
    std::vector<std::pair<Vec3, double>> ring_band;
    // Not in a coarse mesh (it would depend on them) nor in a
    // flattening, which has no pole.
    if (mrOptions.mPoleRings > 0 && !Coarse && !mrPlane.pDisc)
        AddPoleRings(grid, ring_band);
    mrFace.mPoleRingsPlaced = !ring_band.empty();
    AddLattice(dx, dy, static_cast<std::int64_t>(rows), static_cast<std::int64_t>(cols), grid,
               ring_band);
    if (mrFace.mForceInterior)
        AddForcedPoints(grid);
    return true;
}

void McadFaceMesh::FillGrid(McadGrid& rGrid) const {
    std::size_t samples = mEmbeddedSegments.size();
    for (const auto& r_poly : mrPlane.mLoops)
        samples += r_poly.size();
    rGrid.Reserve(2 * samples, samples);
    for (const auto& r_poly : mrPlane.mLoops)
        for (std::size_t i = 0; i < r_poly.size(); ++i) {
            const Vec3& a = mrBoundary[static_cast<std::size_t>(r_poly[i].mId)];
            const Vec3& b =
                mrBoundary[static_cast<std::size_t>(r_poly[(i + 1) % r_poly.size()].mId)];
            rGrid.AddPoint(a);
            rGrid.AddSegment(a, b);
        }
    for (const auto& r_seg : mEmbeddedSegments) {
        rGrid.AddPoint(r_seg[0]);
        rGrid.AddPoint(r_seg[1]);
        rGrid.AddSegment(r_seg[0], r_seg[1]);
    }
}

/// Graded poles (6.4.2): rings of points at 3-D distances h, 2h, ...
/// from each pole, along the face's parameter lines out of the pole's
/// degenerate segment, each as many points as its length holds at h,
/// so the pole is the centre of a star of near-equilateral triangles
/// instead of a fan's apex. The lattice keeps out of the rings' band.
void McadFaceMesh::AddPoleRings(McadGrid& rGrid, std::vector<std::pair<Vec3, double>>& rBand) {
    std::map<std::int64_t, std::vector<Vec2>> pole_uv;
    Vec2 lo{std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity()};
    Vec2 hi{-lo[0], -lo[1]};
    Vec2 centre{0.0, 0.0};
    double count = 0.0;
    for (const auto& r_poly : mrPlane.mLoops)
        for (const McadEntry& r_e : r_poly) {
            for (int d = 0; d < 2; ++d) {
                lo[static_cast<std::size_t>(d)] =
                    std::min(lo[static_cast<std::size_t>(d)], r_e.mUv[static_cast<std::size_t>(d)]);
                hi[static_cast<std::size_t>(d)] =
                    std::max(hi[static_cast<std::size_t>(d)], r_e.mUv[static_cast<std::size_t>(d)]);
                centre[static_cast<std::size_t>(d)] += r_e.mUv[static_cast<std::size_t>(d)];
            }
            count += 1.0;
            if (r_e.mId >= 0 && static_cast<std::size_t>(r_e.mId) < mrQuality.mPole.size() &&
                mrQuality.mPole[static_cast<std::size_t>(r_e.mId)] != 0)
                pole_uv[r_e.mId].push_back(r_e.mUv);
        }
    centre = {centre[0] / count, centre[1] / count};
    for (const auto& [id, r_uv] : pole_uv)
        AddRingsOf(id, r_uv, lo, hi, centre, rGrid, rBand);
}

void McadFaceMesh::AddRingsOf(std::int64_t Id, const std::vector<Vec2>& rUv0, const Vec2& rLo,
                              const Vec2& rHi, const Vec2& rCentre, McadGrid& rGrid,
                              std::vector<std::pair<Vec3, double>>& rBand) {
    // The degenerate segment, and the way into the face across it.
    Vec2 a = rUv0.front(), b = rUv0.front();
    double far = 0.0;
    for (std::size_t i = 0; i < rUv0.size(); ++i)
        for (std::size_t j = i + 1; j < rUv0.size(); ++j) {
            const double d = std::hypot(rUv0[i][0] - rUv0[j][0], rUv0[i][1] - rUv0[j][1]);
            if (d > far) {
                far = d;
                a = rUv0[i];
                b = rUv0[j];
            }
        }
    if (!(far > 0.0))
        return;  // a pole at one parameter point has no lines out of it
    Vec2 in{-(b[1] - a[1]) / far, (b[0] - a[0]) / far};
    const Vec2 mid{0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])};
    if (in[0] * (rCentre[0] - mid[0]) + in[1] * (rCentre[1] - mid[1]) < 0.0)
        in = {-in[0], -in[1]};
    double t_max = std::numeric_limits<double>::infinity();
    for (int d = 0; d < 2; ++d) {
        if (in[static_cast<std::size_t>(d)] > 0.0)
            t_max = std::min(
                t_max, (rHi[static_cast<std::size_t>(d)] -
                        std::min(a[static_cast<std::size_t>(d)], b[static_cast<std::size_t>(d)])) /
                           in[static_cast<std::size_t>(d)]);
        else if (in[static_cast<std::size_t>(d)] < 0.0)
            t_max = std::min(
                t_max, (rLo[static_cast<std::size_t>(d)] -
                        std::max(a[static_cast<std::size_t>(d)], b[static_cast<std::size_t>(d)])) /
                           in[static_cast<std::size_t>(d)]);
    }
    if (!(t_max > 0.0) || !std::isfinite(t_max))
        return;
    const Vec3& r_p = mrBoundary[static_cast<std::size_t>(Id)];
    const double hp = mrQuality.pSize ? mrQuality.pSize->At(r_p) : mH;
    const auto at = [&](double S, double T) {
        return Vec2{a[0] + S * (b[0] - a[0]) + T * in[0], a[1] + S * (b[1] - a[1]) + T * in[1]};
    };
    const auto surface = [&](const Vec2& rUv) {
        Vec3 x{};
        mrSurface.Eval(rUv[0], rUv[1], x.data(), nullptr, nullptr);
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
                    if (detail::vec3_norm(detail::vec3_sub(surface(at(S, tm)), r_p)) >= R)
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
    for (std::int32_t k = 1; k <= mrOptions.mPoleRings; ++k) {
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
                cum.push_back(cum.back() + detail::vec3_norm(detail::vec3_sub(prev, x)));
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
                (double(i) + (span > 0.0 ? (target - cum[i]) / span : 0.0)) / trace_count;
            const double t = offset(sv, r);
            if (!std::isfinite(t))
                continue;
            const Vec2 uv = at(sv, t);
            const Vec3 x = surface(uv);
            if (rGrid.Near(x, 0.4 * hp, 0.3 * hp))
                continue;
            const std::int64_t v_id = mCdt.InsertSteiner(mrPlane.ToX(uv));
            if (v_id < 0)
                continue;
            AddInterior(v_id, x, rGrid);
        }
        placed = k;
    }
    if (placed > 0)
        rBand.emplace_back(r_p, (double(placed) + 0.5) * hp);
}

void McadFaceMesh::AddLattice(double Dx, double Dy, std::int64_t Rows, std::int64_t Cols,
                              McadGrid& rGrid, const std::vector<std::pair<Vec3, double>>& rBand) {
    for (std::int64_t j = 1; j <= Rows; ++j) {
        const double y = mrPlane.mXlo[1] + double(j) * Dy;
        for (std::int64_t i = 0; i <= Cols; ++i) {
            const Vec2 xp{mrPlane.mXlo[0] + (double(i) + 0.5 * double(j % 2)) * Dx, y};
            if (!(xp[0] > mrPlane.mXlo[0] && xp[0] < mrPlane.mXhi[0]))
                continue;
            Vec3 x{};
            if (!SurfaceX(xp, x.data(), nullptr, nullptr))
                continue;  // outside a flattening's coarse mesh
            const double hx = mrQuality.pSize ? mrQuality.pSize->At(x) : mH;
            if (rGrid.Near(x, 0.5 * hx, 0.4 * hx))
                continue;
            if (std::any_of(rBand.begin(), rBand.end(), [&](const auto& rB) {
                    return detail::vec3_norm(detail::vec3_sub(x, rB.first)) < rB.second;
                }))
                continue;
            const std::int64_t v_id = mCdt.InsertSteiner(xp);
            if (v_id < 0)
                continue;
            AddInterior(v_id, x, rGrid);
        }
    }
}

/// After a meshing in which every triangle collapsed: three by three
/// points at the quarters of the plane's box, whatever h, so the face
/// has an inside (those outside its domain are not inserted).
void McadFaceMesh::AddForcedPoints(McadGrid& rGrid) {
    for (int j = 1; j <= 3; ++j)
        for (int i = 1; i <= 3; ++i) {
            const Vec2 xp{mrPlane.mXlo[0] + 0.25 * double(i) * (mrPlane.mXhi[0] - mrPlane.mXlo[0]),
                          mrPlane.mXlo[1] + 0.25 * double(j) * (mrPlane.mXhi[1] - mrPlane.mXlo[1])};
            const std::int64_t v_id = mCdt.InsertSteiner(xp);
            if (v_id < 0 || mMeshOf.count(v_id) > 0)
                continue;
            const Vec3 x = Lift(xp);
            AddInterior(v_id, x, rGrid);
        }
}

void McadFaceMesh::AddInterior(std::int64_t V, const Vec3& rX, McadGrid& rGrid) {
    mMeshOf[V] = -(1 + static_cast<std::int64_t>(mrFace.mInterior.size()));
    mrFace.mInterior.push_back(rX);
    rGrid.AddPoint(rX);
}

/// The coarse mesh (6.4.4): this unrefined triangulation, each
/// triangle with its corners' own parameters. The consecutive loop
/// samples of one mesh point (a pole: a degenerate trim's two ends)
/// are one vertex, the triangle they collapse is dropped, and the
/// pole's degenerate segment is kept for the collapsed coordinates;
/// the seam's two copies of a point stay apart, as in the parameters.
void McadFaceMesh::Snapshot(detail::McadCoarseMesh& rCoarse) {
    rCoarse = detail::McadCoarseMesh{};
    rCoarse.mL11 = mrPlane.mL11;
    rCoarse.mL12 = mrPlane.mL12;
    rCoarse.mL22 = mrPlane.mL22;
    const std::size_t nv = static_cast<std::size_t>(mCdt.NumVertices());
    std::vector<std::int64_t> rep(nv, -1);  // vertex -> its run's first vertex
    std::vector<char> exact(nv, 0);
    std::vector<Vec2> uv_of(nv);
    std::map<std::int64_t, std::vector<Vec2>> run_uv;  // run vertex -> its parameters
    {
        std::size_t at = 0;
        for (const auto& r_poly : mrPlane.mLoops) {
            const std::size_t n = r_poly.size();
            for (std::size_t i = 0; i < n; ++i) {
                const auto v = static_cast<std::size_t>(mLoopVertex[at + i]);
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
                const std::int64_t head = mLoopVertex[at + a];
                for (std::size_t j = 0; j < len; ++j) {
                    const std::int64_t w = mLoopVertex[at + (a + j) % n];
                    rep[static_cast<std::size_t>(w)] = head;
                    if (len > 1)
                        run_uv[head].push_back(r_poly[(a + j) % n].mUv);
                }
                i += len;
            }
            at += n;
        }
    }
    for (const auto& [key, r_v] : mEmbeddedVertex) {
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
            r_slot = static_cast<std::int64_t>(rCoarse.mX.size());
            const std::int64_t id = mMeshOf.at(r);
            rCoarse.mX.push_back(Pos(id));
            rCoarse.mId.push_back(id);
        }
        return static_cast<std::size_t>(r_slot);
    };
    for (const auto& r_t : mCdt.InsideTriangles()) {
        std::array<std::size_t, 3> tri{};
        std::array<Vec2, 3> uv{};
        std::int8_t pole_corner = -1;
        int poles = 0;
        for (std::size_t k = 0; k < 3; ++k) {
            tri[k] = vertex(r_t[k]);
            const auto w = static_cast<std::size_t>(r_t[k]);
            uv[k] = exact[w] ? uv_of[w] : mrPlane.ToUv(mCdt.Point(r_t[k]));
            const std::int64_t r = rep[w] < 0 ? r_t[k] : rep[w];
            if (run_uv.count(r)) {
                pole_corner = static_cast<std::int8_t>(k);
                ++poles;
            }
        }
        if (tri[0] == tri[1] || tri[1] == tri[2] || tri[0] == tri[2])
            continue;  // a pole collapses it
        if (poles > 1) {
            rCoarse.mWhy = "a triangle of its coarse mesh touches two poles";
            pole_corner = -1;
        }
        rCoarse.mTris.push_back(tri);
        rCoarse.mCornerUv.push_back(uv);
        rCoarse.mOwner.push_back(0);
        rCoarse.mPoleCorner.push_back(pole_corner);
    }
    rCoarse.mReversed = {0};
    for (const auto& [head, r_uv] : run_uv) {
        const std::int64_t c = coarse_of[static_cast<std::size_t>(head)];
        if (c >= 0)
            rCoarse.mPoleSegment[{0, static_cast<std::size_t>(c)}] = mcad_pole_segment(r_uv);
    }
    {
        std::size_t at = 0;
        for (const auto& r_poly : mrPlane.mLoops) {
            const auto coarse_at = [&](std::size_t I) {
                const std::int64_t w = mLoopVertex[at + I];
                const std::int64_t r =
                    rep[static_cast<std::size_t>(w)] < 0 ? w : rep[static_cast<std::size_t>(w)];
                return coarse_of[static_cast<std::size_t>(r)];
            };
            for (std::size_t i = 0; i < r_poly.size(); ++i) {
                const std::int64_t c = coarse_at(i);
                if (c >= 0)
                    rCoarse.mOfSample[{r_poly[i].mUse, r_poly[i].mK}] = static_cast<std::size_t>(c);
                // A use's last sample is the next use's first (a loop
                // walked against its uses reads it, 6.5.2).
                const std::size_t next = (i + 1) % r_poly.size();
                const std::int64_t cn = coarse_at(next);
                if (r_poly[next].mUse != r_poly[i].mUse && cn >= 0)
                    rCoarse.mOfSample[{r_poly[i].mUse, mrUses[r_poly[i].mUse].mIds.size() - 1}] =
                        static_cast<std::size_t>(cn);
            }
            at += r_poly.size();
        }
    }
    for (const auto& [key, r_v] : mEmbeddedVertex) {
        const std::int64_t c = coarse_of[static_cast<std::size_t>(r_v.first)];
        if (c >= 0)
            rCoarse.mOfSample[key] = static_cast<std::size_t>(c);
    }
    // A pole corner whose segment is a point needs no collapsed
    // coordinates.
    for (std::size_t t = 0; t < rCoarse.mTris.size(); ++t) {
        const int c = rCoarse.mPoleCorner[t];  // NOLINT(bugprone-signed-char-misuse,cert-str34-c):
                                               // signed -1..2 corner sentinel
        if (c >= 0 &&
            !rCoarse.mPoleSegment.count({0, rCoarse.mTris[t][static_cast<std::size_t>(c)]}))
            rCoarse.mPoleCorner[t] = -1;
    }
    rCoarse.mFilled = true;
}

void McadFaceMesh::FindPoles() {
    for (const auto& r_poly : mrPlane.mLoops)
        for (const McadEntry& r_e : r_poly)
            if (IsPole(r_e.mId) &&
                std::find(mFacePoles.begin(), mFacePoles.end(), r_e.mId) == mFacePoles.end())
                mFacePoles.push_back(r_e.mId);
    std::sort(mFacePoles.begin(), mFacePoles.end());
    mPoleReach = mH;
    if (mrFace.mPoleRingsPlaced) {
        // Its rings make a pole a star's centre: only the triangles at the
        // pole itself, whose third corners the rings place, are left alone.
        mPoleReach = 0.5 * mH;
    } else if (!mFacePoles.empty())
        for (std::size_t k = 0; k < mrPlane.mJac.size(); ++k) {
            if (!mcad_stretched(mrPlane.mJac[k][0], mrPlane.mJac[k][1], mrPlane))
                continue;
            double nearest = std::numeric_limits<double>::infinity();
            for (const std::int64_t p : mFacePoles)
                nearest = std::min(nearest,
                                   detail::vec3_norm(detail::vec3_sub(mrPlane.mJacAt[k], Pos(p))));
            mPoleReach = std::max(mPoleReach, nearest);
        }
}

/// Delaunay in the plane is not Delaunay on the surface where the
/// face's metric departs from its mean: an edge whose flip raises the
/// smaller of its two triangles' smallest angles on the surface is
/// flipped (when the plane quadrilateral is convex, exact orient2d),
/// and refinement runs again on the new triangles.
std::int64_t McadFaceMesh::SurfaceFlips() {
    std::int64_t flips = 0;
    if (mSidesUpto < 0) {
        const std::vector<detail::Cdt2d::Tri> inside = mCdt.InsideTriangles();
        mSides.clear();
        mSides.reserve(2 * inside.size());
        mPending.clear();
        mPending.reserve(3 * inside.size());
        for (const auto& r_t : inside)
            WriteSides(r_t);
    } else {
        for (std::int64_t v = mSidesUpto; v < mCdt.NumVertices(); ++v)
            for (const auto& r_t : mCdt.InsideStar(v))
                WriteSides(r_t);
    }
    mSidesUpto = mCdt.NumVertices();
    const auto fixed = mCdt.ConstrainedEdges();
    for (int sweep = 0; sweep < 32; ++sweep) {
        JudgeSides(fixed);
        flips += static_cast<std::int64_t>(mFlipped.size());
        if (mFlipped.empty())
            break;
        // The next sweep's sides: a flipped edge is gone, and its two new
        // triangles (the new diagonal and the four sides of its
        // quadrilateral) are written again. Those are the only edges a
        // flip changes, and no two flips of a sweep share a triangle (an
        // edge both of whose ends a flip touched is put off).
        for (const auto& r_q : mFlipped)
            mSides.erase(mcad_seg_key(r_q[0], r_q[1]));
        for (const auto& r_q : mFlipped) {
            WriteSides({r_q[2], r_q[0], r_q[3]});
            WriteSides({r_q[2], r_q[3], r_q[1]});
        }
    }
    if (!mPending.empty())
        mSidesUpto = -1;
    return flips;
}

void McadFaceMesh::WriteSides(const detail::Cdt2d::Tri& rT) {
    for (int k = 0; k < 3; ++k) {
        const std::int64_t x = rT[static_cast<std::size_t>((k + 1) % 3)];
        const std::int64_t y = rT[static_cast<std::size_t>((k + 2) % 3)];
        const auto ek = mcad_seg_key(x, y);
        mSides[ek].mApex[x < y ? 0 : 1] = rT[static_cast<std::size_t>(k)];
        mPending.push_back(ek);
    }
}

/// One sweep over the edges to judge.
void McadFaceMesh::JudgeSides(const std::vector<std::array<std::int64_t, 2>>& rFixed) {
    // A flip changes the two triangles beside its edge, so the sides
    // recorded for the other edges of its quadrilateral are stale
    // until the next sweep.
    const auto nv_cdt = static_cast<std::size_t>(mCdt.NumVertices());
    mTouched.assign(nv_cdt, 0);
    const auto was_touched = [&](std::int64_t V) {
        return V >= 0 && static_cast<std::size_t>(V) < mTouched.size() &&
               mTouched[static_cast<std::size_t>(V)] != 0;
    };
    mFlipped.clear();
    std::sort(mPending.begin(), mPending.end());
    mPending.erase(std::unique(mPending.begin(), mPending.end()), mPending.end());
    mJudge.swap(mPending);
    mPending.clear();
    for (const auto& r_e : mJudge) {
        const auto sit = mSides.find(r_e);
        if (sit == mSides.end())
            continue;
        McadSide& r_side = sit->second;
        const auto& inner_r_s = r_side.mApex;
        if (was_touched(r_e.first) && was_touched(r_e.second)) {
            mPending.push_back(r_e);
            continue;
        }
        const std::array<std::int64_t, 4> quad{r_e.first, r_e.second, inner_r_s[0], inner_r_s[1]};
        if (r_side.mKept == quad)
            continue;
        if (inner_r_s[0] < 0 || inner_r_s[1] < 0 ||
            std::binary_search(rFixed.begin(), rFixed.end(),
                               std::array<std::int64_t, 2>{r_e.first, r_e.second})) {
            r_side.mKept = quad;
            continue;
        }
        const detail::Cdt2d::Tri t1{inner_r_s[0], r_e.first, r_e.second};
        const detail::Cdt2d::Tri t2{inner_r_s[1], r_e.second, r_e.first};
        const detail::Cdt2d::Tri n1{inner_r_s[0], r_e.first, inner_r_s[1]};
        const detail::Cdt2d::Tri n2{inner_r_s[0], inner_r_s[1], r_e.second};
        std::array<std::int64_t, 3> i1{}, i2{}, j1{}, j2{};
        if (FlipExempt(t1, i1) || FlipExempt(t2, i2) || FlipExempt(n1, j1) || FlipExempt(n2, j2)) {
            r_side.mKept = quad;
            continue;
        }
        const double now = std::min(QualityAngle(Pos(i1[0]), Pos(i1[1]), Pos(i1[2])),
                                    QualityAngle(Pos(i2[0]), Pos(i2[1]), Pos(i2[2])));
        const double then = std::min(QualityAngle(Pos(j1[0]), Pos(j1[1]), Pos(j1[2])),
                                     QualityAngle(Pos(j2[0]), Pos(j2[1]), Pos(j2[2])));
        if (then > now + 1e-9 && mCdt.FlipEdge(r_e.first, r_e.second)) {
            mFlipped.push_back(quad);
            for (const std::int64_t v : quad)
                if (v >= 0 && static_cast<std::size_t>(v) < mTouched.size())
                    mTouched[static_cast<std::size_t>(v)] = 1;
        } else {
            r_side.mKept = quad;
        }
    }
}

/// Guarded smoothing (6.2.5): each interior point toward its star's
/// centroid (Laplacian) or area-weighted circumcentre (ODT, Chen and Xu
/// 2004), in the plane, kept only when no triangle of its star inverts
/// (MoveVertex's exact orient2d) and the star's smallest angle on the
/// surface does not drop (Field 1988). Lawson's flips follow, judged on
/// the surface (the larger smallest angle), so a pass never undoes what
/// the guard kept. Boundary points stay, so shared edges stay shared; a
/// star within h of a pole is left.
void McadFaceMesh::Smooth() {
    const std::int64_t smooth_passes =
        mrQuality.mDeferSmoothing && !(mrFace.mAsks.empty() && mrFace.mLopAsks.empty())
            ? 0
            : mrQuality.mSmoothIterations;
    mrFace.mSmoothingDeferred = smooth_passes < mrQuality.mSmoothIterations;
    for (std::int64_t pass = 0; pass < smooth_passes; ++pass) {
        for (std::int64_t v = detail::Cdt2d::kFirstVertex; v < mCdt.NumVertices(); ++v) {
            const auto it = mMeshOf.find(v);
            if (it == mMeshOf.end() || it->second >= 0 || mCdt.OnConstraint(v))
                continue;
            SmoothPoint(v, it->second);
        }
        mSidesUpto = -1;  // points moved
        SurfaceFlips();
    }
}

void McadFaceMesh::SmoothPoint(std::int64_t V, std::int64_t Id) {
    const std::vector<detail::Cdt2d::Tri> star = mCdt.Star(V);
    bool skip = false;
    double before = 180.0;
    for (const auto& r_t : star) {
        std::array<std::int64_t, 3> ids{};
        if (Exempt(r_t, ids)) {
            skip = true;
            break;
        }
        before = std::min(before, QualityAngle(Pos(ids[0]), Pos(ids[1]), Pos(ids[2])));
    }
    if (skip || star.empty())
        return;
    detail::Cdt2d::Vec2 target{0.0, 0.0};
    if (!SmoothTarget(V, star, target))
        return;
    const Vec3 moved = Lift(target);
    double after = 180.0;
    for (const auto& r_t : star) {
        Vec3 p[3];
        for (int k = 0; k < 3; ++k)
            p[k] = r_t[static_cast<std::size_t>(k)] == V
                       ? moved
                       : Pos(mMeshOf.at(r_t[static_cast<std::size_t>(k)]));
        after = std::min(after, QualityAngle(p[0], p[1], p[2]));
    }
    if (!(after >= before) || !mCdt.MoveVertex(V, target, false))
        return;
    mrFace.mInterior[static_cast<std::size_t>(-Id - 1)] = moved;
    ++mrRecord.mNumSmoothed;
}

bool McadFaceMesh::SmoothTarget(std::int64_t V, const std::vector<detail::Cdt2d::Tri>& rStar,
                                detail::Cdt2d::Vec2& rTarget) const {
    if (mrQuality.mSmoothMethod == MeshCadSmoothing::Laplacian) {
        const std::vector<std::int64_t> nbrs = mCdt.Neighbours(V);
        for (const std::int64_t w : nbrs) {
            rTarget[0] += mCdt.Point(w)[0];
            rTarget[1] += mCdt.Point(w)[1];
        }
        rTarget[0] /= double(nbrs.size());
        rTarget[1] /= double(nbrs.size());
    } else {
        double total = 0.0;
        for (const auto& r_t : rStar) {
            const auto& a = mCdt.Point(r_t[0]);
            const auto& b = mCdt.Point(r_t[1]);
            const auto& c = mCdt.Point(r_t[2]);
            const double bx = b[0] - a[0], by = b[1] - a[1];
            const double cx = c[0] - a[0], cy = c[1] - a[1];
            const double d = 2.0 * (bx * cy - by * cx);
            if (!(d > 0.0))
                continue;
            const double b2 = bx * bx + by * by;
            const double c2 = cx * cx + cy * cy;
            const double area = 0.25 * d;
            rTarget[0] += area * (a[0] + (cy * b2 - by * c2) / d);
            rTarget[1] += area * (a[1] + (bx * c2 - cx * b2) / d);
            total += area;
        }
        if (!(total > 0.0))
            return false;
        rTarget[0] /= total;
        rTarget[1] /= total;
    }
    return true;
}

/// A fold refinement could not remove fails the face as degenerate
/// rather than being written folded. The boundary splits it asked for
/// are kept: the next round meshes it again on them, and only a fold
/// left after the last round (one past the face's points, or that no
/// split reaches) stays a failure.
bool McadFaceMesh::CheckFolds() {
    std::int64_t folds = 0;
    for (const auto& r_t : mCdt.InsideTriangles())
        if (Folded(r_t))
            ++folds;
    if (folds > 0) {
        std::vector<std::array<std::size_t, 3>> asks = std::move(mrFace.mAsks);
        std::vector<McadLopAsk> lop_asks = std::move(mrFace.mLopAsks);
        (void)Fail(MeshCadFaceStatus::Degenerate,
                   std::to_string(folds) +
                       " triangles fold on the surface (their normals turn more than 120 "
                       "degrees from the surface's)");
        mrFace.mAsks = std::move(asks);
        mrFace.mLopAsks = std::move(lop_asks);
        mrFace.mFolded = true;
        return false;
    }
    return true;
}

}  // namespace meshioplusplus::detail::mcad_detail
