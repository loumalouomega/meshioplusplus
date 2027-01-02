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

// A face of mesh_cad_surface: Ruppert's refinement, judged on the surface
// (mesh_cad_face_mesh.hpp).

// System includes
#include <numbers>

// Project includes
#include "mesh_cad_face_mesh.hpp"

namespace meshioplusplus::detail::mcad_detail {

namespace {

/// Ruppert's insertion radii, which bound how close refinement puts
/// points (Ruppert 1995; Shewchuk 2002): with B the ratio bound and l
/// a skinny triangle's shortest edge, its circumcentre lies at least
/// its circumradius (at least B l) from every vertex of its cavity,
/// and the midpoint of a subsegment it encroaches at least B l /
/// sqrt(2) from that subsegment's ends. In a plane that is the
/// surface these always hold, and on a curved one nearly; where the
/// plane's Delaunay cavity is not the surface's (one affine map
/// cannot follow a metric that varies too much, as near a pole) a
/// point can land much closer: below half the radius it is declined,
/// so points do not pile up there, and the triangle is reported.
constexpr double kMcadRefineSlack = 0.5;

/// A distance in the metric `rM`.
double mcad_metric_dist(const std::array<double, 9>& rM, const Vec3& rA, const Vec3& rB) {
    const Vec3 d{rB[0] - rA[0], rB[1] - rA[1], rB[2] - rA[2]};
    double v = 0.0;
    for (std::size_t r = 0; r < 3; ++r)
        for (std::size_t c = 0; c < 3; ++c)
            v += d[r] * rM[3 * r + c] * d[c];
    return std::sqrt(std::max(0.0, v));
}

}  // namespace

/// Ruppert's refinement in the plane, every triangle judged on the
/// surface (Chew 1993; Boissonnat and Oudot 2005): the plane is only
/// where the point is found. The boundary is the edges', shared with
/// other faces, so its splits are asked for, not made.
void McadFaceMesh::Refine() {
    detail::Cdt2dRefineOptions ro;
    ro.mMinAngleDeg = mRefineDeg;
    ro.mSplitSegments = false;
    ro.mMaxPoints = RefineBudget();
    // Points enter the map as they are inserted, so the measures can lift
    // them: refinement inserts, then asks the ratio of its star.
    mNextLift = mCdt.NumVertices();
    ro.mRatio = [this](const detail::Cdt2d::Tri& rT) {
        CatchUp();
        return Ratio(rT);
    };
    ro.mCentre = [this](const detail::Cdt2d::Tri& rT) { return Centre(rT); };
    ro.mAccept = [this](const detail::Cdt2d::Tri& rT, const detail::Cdt2d::Vec2& rC,
                        const std::vector<std::int64_t>& rAround) {
        return Accept(rT, rC, rAround);
    };
    ro.mAcceptSplit = [this](std::int64_t A, std::int64_t B, const detail::Cdt2d::Tri& rT) {
        return AcceptSplit(A, B, rT);
    };
    ro.mMinAngle = [this](const detail::Cdt2d::Tri& rT) {
        CatchUp();
        return TriangleAngle(rT);
    };
    if (mrQuality.mLopCorners)
        SetLopping(ro);
    RunCycles(ro);
    CollectAsks();
    for (const auto& [r_t, apex] : mRefined.mForced) {
        std::array<std::int64_t, 3> ids = IdsOf(r_t);
        std::sort(ids.begin(), ids.end());
        mForced.insert(ids);
        (void)apex;
    }
    for (const auto& r_a : mRefined.mSmallAngles) {
        const std::int64_t id = mMeshOf.at(r_a.mVertex);
        mCornerAngle[id] = r_a.mAngleDeg;
        mCornerX[id] = mCdt.Point(r_a.mVertex);
    }
}

/// About how many triangles the size asks for in place of one.
double McadFaceMesh::SizedTriangles(const Vec3& rA, const Vec3& rB, const Vec3& rC) const {
    const Vec3 e1 = detail::vec3_sub(rB, rA);
    const Vec3 n = detail::vec3_cross(e1, detail::vec3_sub(rC, rA));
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
    if (mByMetric) {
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
            xq[k] = quad_rule[q][0] * rA[k] + quad_rule[q][1] * rB[k] + quad_rule[q][2] * rC[k];
        if (mByMetric) {
            const std::array<double, 9> m = MetricAt(xq, nullptr);
            const auto form = [&](const Vec3& rU, const Vec3& rV) {
                double v = 0.0;
                for (std::size_t r = 0; r < 3; ++r)
                    for (std::size_t c = 0; c < 3; ++c)
                        v += rU[r] * m[3 * r + c] * rV[c];
                return v;
            };
            const double m11 = form(t1, t1), m12 = form(t1, t2), m22 = form(t2, t2);
            inverse_area += quad_weight[q] * std::sqrt(std::max(0.0, m11 * m22 - m12 * m12));
            continue;
        }
        const double hx = mpRefineSize->At(xq);
        inverse_area += quad_weight[q] / (hx * hx);
    }
    return area * inverse_area / 0.4330127018922193;
}

/// A size field asks for about its own count, the area over an
/// equilateral triangle of the local size, per two triangles a point.
std::int64_t McadFaceMesh::SizedPoints() const {
    if (!mpRefineSize && !mByMetric)
        return 0;
    double count = 0.0;
    for (const auto& r_t : mCdt.InsideTriangles()) {
        const std::array<std::int64_t, 3> ids = IdsOf(r_t);
        count += SizedTriangles(Pos(ids[0]), Pos(ids[1]), Pos(ids[2]));
    }
    // `count` is the triangles the field asks for: half as many points.
    return static_cast<std::int64_t>(std::ceil(0.5 * count));
}

/// An equal share of what max_points leaves after the boundary, so
/// the faces together stay within it whatever each one needs; and at
/// most twice the face's unrefined points (1024 at least) summed over
/// every round, since each round meshes the face again. On a surface
/// termination is not the plane's theorem, and a face that runs away
/// (the sphere at 30 degrees, past the 20.7 Ruppert guarantees) would
/// otherwise fill max_points, 50 million by default, in every round.
/// A face that converges adds at most 1.46 times its points over all
/// rounds where it has 256 or more (1.07 on the fixtures), and at most
/// 521 points on any face (3.07 times on the coarse cylinder's 136 at
/// 30 degrees). A face that reaches either is meshed unrefined and
/// warned.
std::int64_t McadFaceMesh::RefineBudget() {
    const auto unrefined_points =
        static_cast<std::int64_t>(mrFace.mInterior.size() + mrPlane.mTotal);
    const std::int64_t sized_points = SizedPoints();
    // A size field asks for a bounded count of points, but each round
    // meshes the face again and re-spends them: a meshing may spend four
    // times the count (twice its triangles), and the rounds together
    // sixteen times it, where a face sized down to a narrow layer needs
    // ten (the 6.11 probe; nine meshes it unrefined).
    const std::int64_t cap_total =
        std::max<std::int64_t>({1024, 2 * unrefined_points, 16 * sized_points}) -
        mrFace.mRefinedSoFar;
    const std::int64_t cap_left =
        sized_points > 0
            ? std::min(cap_total,
                       std::max<std::int64_t>({1024, 2 * unrefined_points, 4 * sized_points}))
            : cap_total;
    if (cap_left <= 0)
        mrFace.mRefineBudgetReached = true;
    return std::min<std::int64_t>(
        std::max<std::int64_t>(
            0, (mrOptions.mMaxPoints - static_cast<std::int64_t>(mrBoundary.size())) /
                       std::max<std::int64_t>(1, mrQuality.mNumFaces) -
                   static_cast<std::int64_t>(mrFace.mInterior.size())),
        std::max<std::int64_t>(0, cap_left));
}

/// A triangle whose longest edge on the surface exceeds the local
/// size (at its centroid) by the slack is bad by its size, reported
/// as worse than the angle bound by that factor so the worst go
/// first (6.3).
double McadFaceMesh::Oversize(const std::array<std::int64_t, 3>& rIds) const {
    if (mByMetric) {
        // The longest edge in the metric against the unit, by the slack.
        const auto t = InMetric(Pos(rIds[0]), Pos(rIds[1]), Pos(rIds[2]));
        const double longest = std::max({detail::vec3_norm(detail::vec3_sub(t[1], t[2])),
                                         detail::vec3_norm(detail::vec3_sub(t[2], t[0])),
                                         detail::vec3_norm(detail::vec3_sub(t[0], t[1]))});
        const double s = longest / detail::kMeshCadSizeSlack;
        return s > 1.0 ? s : 0.0;
    }
    if (!mpRefineSize)
        return 0.0;
    const Vec3& pa = Pos(rIds[0]);
    const Vec3& pb = Pos(rIds[1]);
    const Vec3& pc = Pos(rIds[2]);
    const double longest = std::max({detail::vec3_norm(detail::vec3_sub(pb, pc)),
                                     detail::vec3_norm(detail::vec3_sub(pc, pa)),
                                     detail::vec3_norm(detail::vec3_sub(pa, pb))});
    const Vec3 centre{(pa[0] + pb[0] + pc[0]) / 3.0, (pa[1] + pb[1] + pc[1]) / 3.0,
                      (pa[2] + pb[2] + pc[2]) / 3.0};
    const double s = longest / (detail::kMeshCadSizeSlack * mpRefineSize->At(centre));
    return s > 1.0 ? s : 0.0;
}

/// The circumradius over the shortest edge, in the metric with a source.
double McadFaceMesh::QualityRatio(const std::array<std::int64_t, 3>& rIds) const {
    const auto t = InMetric(Pos(rIds[0]), Pos(rIds[1]), Pos(rIds[2]));
    return mcad_ratio(t[0], t[1], t[2]);
}

double McadFaceMesh::Ratio(const detail::Cdt2d::Tri& rT) {
    std::array<std::int64_t, 3> ids{};
    // A fold first of all, even where the triangles a pole or a
    // stretched region keeps are exempt.
    if (Folded(rT)) {
        ids = IdsOf(rT);
        return std::max(mcad_ratio(Pos(ids[0]), Pos(ids[1]), Pos(ids[2])), 4.0 * mRatioBound);
    }
    if (Exempt(rT, ids))
        return -1.0;
    const double q =
        mByMetric ? QualityRatio(ids) : mcad_ratio(Pos(ids[0]), Pos(ids[1]), Pos(ids[2]));
    const double s = Oversize(ids);
    return s > 0.0 ? std::max(q, mRatioBound * (1.0 + s)) : q;
}

/// The point: the lifted triangle's own circumcentre, carried to the
/// plane by the triangle's affine map (its barycentric coordinates
/// on the surface triangle, applied to the plane triangle): the
/// circumcentre in the triangle's own metric. The plane's
/// circumcentre is not that where the surface stretches the plane
/// unevenly (near a pole), and refinement on it need not stop there.
detail::Cdt2d::Vec2 McadFaceMesh::Centre(const detail::Cdt2d::Tri& rT) {
    // A fold's lifted circumcentre means nothing: its centroid in
    // the plane, always inside it, splits it.
    if (Folded(rT)) {
        const auto& xa = mCdt.Point(rT[0]);
        const auto& xb = mCdt.Point(rT[1]);
        const auto& xc = mCdt.Point(rT[2]);
        return {(xa[0] + xb[0] + xc[0]) / 3.0, (xa[1] + xb[1] + xc[1]) / 3.0};
    }
    // With a metric source, the circumcentre in its space.
    const auto t =
        mByMetric ? InMetric(Pos(mMeshOf.at(rT[0])), Pos(mMeshOf.at(rT[1])), Pos(mMeshOf.at(rT[2])))
                  : std::array<Vec3, 3>{Pos(mMeshOf.at(rT[0])), Pos(mMeshOf.at(rT[1])),
                                        Pos(mMeshOf.at(rT[2]))};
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
    const auto& xa = mCdt.Point(rT[0]);
    const auto& xb = mCdt.Point(rT[1]);
    const auto& xc = mCdt.Point(rT[2]);
    return {xa[0] + al * (xb[0] - xa[0]) + be * (xc[0] - xa[0]),
            xa[1] + al * (xb[1] - xa[1]) + be * (xc[1] - xa[1])};
}

/// Where the surface stretches the plane, no point closer than h / 4
/// (see `Stretched`), wherever its triangle is: refinement there does
/// not make the triangles it would then have to leave.
double McadFaceMesh::StretchedFloor(const detail::Cdt2d::Vec2& rX) const {
    return !mVarying && StretchedAt(rX) ? 0.25 * mH : 0.0;
}

/// A triangle bad by its size alone keeps its new point a third of
/// the local size from every vertex of its cavity, which its
/// circumcentre, at least half its longest edge from its corners,
/// meets.
bool McadFaceMesh::SizeOnly(const detail::Cdt2d::Tri& rT) const {
    if (!mpRefineSize && !mByMetric)
        return false;
    const std::array<std::int64_t, 3> ids = IdsOf(rT);
    const double q =
        mByMetric ? QualityRatio(ids) : mcad_ratio(Pos(ids[0]), Pos(ids[1]), Pos(ids[2]));
    return Oversize(ids) > 0.0 && !(q > mRatioBound);
}

/// The metric at a triangle's centroid.
std::array<double, 9> McadFaceMesh::TriangleMetric(const detail::Cdt2d::Tri& rT) const {
    const Vec3& pa = Pos(mMeshOf.at(rT[0]));
    const Vec3& pb = Pos(mMeshOf.at(rT[1]));
    const Vec3& pc = Pos(mMeshOf.at(rT[2]));
    return MetricAt({(pa[0] + pb[0] + pc[0]) / 3.0, (pa[1] + pb[1] + pc[1]) / 3.0,
                     (pa[2] + pb[2] + pc[2]) / 3.0},
                    nullptr);
}

/// A triangle's shortest edge in the metric `rM`, and on the surface.
double McadFaceMesh::ShortestIn(const std::array<double, 9>& rM,
                                const detail::Cdt2d::Tri& rT) const {
    const Vec3& pa = Pos(mMeshOf.at(rT[0]));
    const Vec3& pb = Pos(mMeshOf.at(rT[1]));
    const Vec3& pc = Pos(mMeshOf.at(rT[2]));
    return std::min(
        {mcad_metric_dist(rM, pa, pb), mcad_metric_dist(rM, pb, pc), mcad_metric_dist(rM, pc, pa)});
}

double McadFaceMesh::Shortest(const detail::Cdt2d::Tri& rT) const {
    const Vec3& pa = Pos(mMeshOf.at(rT[0]));
    const Vec3& pb = Pos(mMeshOf.at(rT[1]));
    const Vec3& pc = Pos(mMeshOf.at(rT[2]));
    return std::min({detail::vec3_norm(detail::vec3_sub(pa, pb)),
                     detail::vec3_norm(detail::vec3_sub(pb, pc)),
                     detail::vec3_norm(detail::vec3_sub(pc, pa))});
}

bool McadFaceMesh::AcceptInMetric(const detail::Cdt2d::Tri& rT, const detail::Cdt2d::Vec2& rC,
                                  const std::vector<std::int64_t>& rAround) const {
    // As Accept, every length in the metric: a third of the unit
    // for a triangle bad by its size alone.
    const std::array<double, 9> m = TriangleMetric(rT);
    const double shortest = ShortestIn(m, rT);
    const Vec3 x = Lift(rC);
    const double radius = SizeOnly(rT) ? 1.0 / 3.0 : kMcadRefineSlack * mRatioBound * shortest;
    for (const std::int64_t w : rAround) {
        const auto it = mMeshOf.find(w);
        if (it != mMeshOf.end() && mcad_metric_dist(m, Pos(it->second), x) < radius)
            return false;
    }
    return true;
}

bool McadFaceMesh::Accept(const detail::Cdt2d::Tri& rT, const detail::Cdt2d::Vec2& rC,
                          const std::vector<std::int64_t>& rAround) {
    if (mByMetric && !Folded(rT))
        return AcceptInMetric(rT, rC, rAround);
    const double shortest = Shortest(rT);
    const Vec3 x = Lift(rC);
    // A fold's centroid keeps a quarter of its shortest edge from
    // the cavity's vertices.
    const double radius =
        Folded(rT)     ? std::max(0.25 * shortest, StretchedFloor(rC))
        : SizeOnly(rT) ? std::max(mpRefineSize->At(x) / 3.0, StretchedFloor(rC))
                       : std::max(kMcadRefineSlack * mRatioBound * shortest, StretchedFloor(rC));
    for (const std::int64_t w : rAround) {
        const auto it = mMeshOf.find(w);
        if (it != mMeshOf.end() && detail::vec3_norm(detail::vec3_sub(Pos(it->second), x)) < radius)
            return false;
    }
    return true;
}

bool McadFaceMesh::AcceptSplit(std::int64_t A, std::int64_t B, const detail::Cdt2d::Tri& rT) {
    // A fold whose centroid encroaches a boundary piece splits it,
    // down to a quarter of the fold's shortest edge.
    if (Folded(rT)) {
        const double shortest = Shortest(rT);
        const auto& xa = mCdt.Point(A);
        const auto& xb = mCdt.Point(B);
        const detail::Cdt2d::Vec2 mid{0.5 * (xa[0] + xb[0]), 0.5 * (xa[1] + xb[1])};
        return 0.5 * detail::vec3_norm(detail::vec3_sub(Pos(mMeshOf.at(A)), Pos(mMeshOf.at(B)))) >=
               std::max(0.25 * shortest, StretchedFloor(mid));
    }
    if (mByMetric) {
        // As below, every length in the metric at the triangle.
        const std::array<double, 9> m = TriangleMetric(rT);
        const Vec3& r_a = Pos(mMeshOf.at(A));
        const Vec3& r_b = Pos(mMeshOf.at(B));
        if (SizeOnly(rT))
            return mcad_metric_dist(m, r_a, r_b) > detail::kMeshCadSizeSlack;
        const double shortest = ShortestIn(m, rT);
        return 0.5 * mcad_metric_dist(m, r_a, r_b) >=
               kMcadRefineSlack * mRatioBound * shortest / std::numbers::sqrt2;
    }
    // A boundary piece is sized by the field already: a triangle bad
    // by its size alone asks to split one only when the piece is
    // itself half again too long.
    if (SizeOnly(rT)) {
        const Vec3& r_a = Pos(mMeshOf.at(A));
        const Vec3& r_b = Pos(mMeshOf.at(B));
        const Vec3 mid{0.5 * (r_a[0] + r_b[0]), 0.5 * (r_a[1] + r_b[1]), 0.5 * (r_a[2] + r_b[2])};
        return detail::vec3_norm(detail::vec3_sub(r_a, r_b)) >
               detail::kMeshCadSizeSlack * mpRefineSize->At(mid);
    }
    const double shortest = Shortest(rT);
    const auto& xa = mCdt.Point(A);
    const auto& xb = mCdt.Point(B);
    const detail::Cdt2d::Vec2 mid{0.5 * (xa[0] + xb[0]), 0.5 * (xa[1] + xb[1])};
    return 0.5 * detail::vec3_norm(detail::vec3_sub(Pos(mMeshOf.at(A)), Pos(mMeshOf.at(B)))) >=
           std::max(kMcadRefineSlack * mRatioBound * shortest / std::numbers::sqrt2,
                    StretchedFloor(mid));
}

double McadFaceMesh::TriangleAngle(const detail::Cdt2d::Tri& rT) const {
    const std::array<std::int64_t, 3> ids = IdsOf(rT);
    return mByMetric ? QualityAngle(Pos(ids[0]), Pos(ids[1]), Pos(ids[2]))
                     : mcad_min_angle(Pos(ids[0]), Pos(ids[1]), Pos(ids[2]));
}

void McadFaceMesh::CatchUp() {
    for (; mNextLift < mCdt.NumVertices(); ++mNextLift) {
        mMeshOf[mNextLift] = -(1 + static_cast<std::int64_t>(mrFace.mInterior.size()));
        mrFace.mInterior.push_back(Lift(mCdt.Point(mNextLift)));
    }
}

/// Corner lopping (6.2.3): the input points are the ends of the
/// face's edges and any acute kink inside one (a pole's aside, which
/// has its own handling), their balls measured on the
/// surface, in 3-D, and carried from the earlier meshings, so a ball
/// only shrinks; each flip cycle carries them to the next.
void McadFaceMesh::SetLopping(detail::Cdt2dRefineOptions& rRefine) {
    std::set<std::int64_t> ends;
    const auto add_ends = [&](std::size_t U) {
        const auto& r_ids = mrUses[U].mIds;
        if (!r_ids.empty()) {
            ends.insert(r_ids.front());
            ends.insert(r_ids.back());
        }
    };
    for (const auto& r_loop : mrFace.mLoops)
        for (const std::size_t u : r_loop)
            add_ends(u);
    for (const std::size_t u : mrFace.mEmbedded)
        add_ends(u);
    for (const auto& [v, id] : mMeshOf) {
        if (id >= 0 && PoleNear(id) >= 0)
            rRefine.mLopSkip.push_back(v);
        else if (id >= 0 && ends.count(id) != 0)
            rRefine.mCorners.push_back(v);
    }
    std::sort(rRefine.mCorners.begin(), rRefine.mCorners.end());
    std::sort(rRefine.mLopSkip.begin(), rRefine.mLopSkip.end());
    // No corner but poles: nothing to lop (an empty list would make
    // every boundary sample an input point).
    rRefine.mLopCorners = !rRefine.mCorners.empty();
    if (mrQuality.pLopRadius)
        for (const std::int64_t v : rRefine.mCorners) {
            const auto it = mrQuality.pLopRadius->find(Pos(mMeshOf.at(v)));
            if (it != mrQuality.pLopRadius->end())
                mLopRadius[v] = it->second;
        }
    rRefine.mDistance = [this](std::int64_t P, std::int64_t V, const detail::Cdt2d::Vec2& rX) {
        CatchUp();
        return detail::vec3_norm(
            detail::vec3_sub(Pos(mMeshOf.at(P)), V >= 0 ? Pos(mMeshOf.at(V)) : Lift(rX)));
    };
}

void McadFaceMesh::RunCycles(detail::Cdt2dRefineOptions& rRefine) {
    std::set<detail::Cdt2dSplitRequest> asked;
    for (int cycle = 0; cycle < 8; ++cycle) {
        rRefine.mLopRadius.assign(mLopRadius.begin(), mLopRadius.end());
        mRefined = mCdt.Refine(rRefine);
        CatchUp();
        for (const auto& r_l : mRefined.mLopped)
            mLopRadius[r_l.mVertex] = r_l.mRadius;
        asked.insert(mRefined.mRequests.begin(), mRefined.mRequests.end());
        mrRecord.mNumRefinementPoints += mRefined.mNumCircumcentres;
        mrFace.mRefinedSoFar += mRefined.mNumCircumcentres;
        rRefine.mMaxPoints -= mRefined.mNumCircumcentres;
        if (mRefined.mBudgetReached && mRefined.mNumCircumcentres > 0)
            mrFace.mRefineBudgetReached = true;
        if (rRefine.mMaxPoints <= 0 || SurfaceFlips() == 0)
            break;
    }
    mRefined.mRequests.assign(asked.begin(), asked.end());
}

/// The boundary splits refinement asked for, by the piece of the edge.
void McadFaceMesh::CollectAsks() {
    for (const auto& r_q : mRefined.mRequests) {
        const auto it = mOrigin.find(mcad_seg_key(r_q.mA, r_q.mB));
        if (it == mOrigin.end() || PoleNear(mMeshOf.at(r_q.mA)) >= 0 ||
            PoleNear(mMeshOf.at(r_q.mB)) >= 0)
            continue;
        const McadOrigin& r_o = it->second;
        const McadUse& r_u = mrUses[r_o.mUse];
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
            const auto it_r = mLopRadius.find(r_q.mApex);
            mrFace.mLopAsks.push_back({static_cast<std::size_t>(r_u.mEdge), piece, end,
                                       it_r != mLopRadius.end() ? it_r->second : r_q.mDistance});
            continue;
        }
        mrFace.mAsks.push_back({static_cast<std::size_t>(r_u.mEdge), piece, end});
    }
}

}  // namespace meshioplusplus::detail::mcad_detail
