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

// A face of mesh_cad_surface: its triangles on the surface, their curved nodes
// and what is reported of them (mesh_cad_face_mesh.hpp).

#include "mesh_cad_face_mesh.hpp"

namespace meshioplusplus::detail::mcad_detail {

/// Lift, drop what a pole collapses, orient along the face's normal.
bool McadFaceMesh::AddTriangles() {
    if (mOrder > 1)
        FindPoleSegments();
    const std::vector<detail::Cdt2d::Tri> last = mCdt.InsideTriangles();
    mrFace.mTriangles.reserve(mrFace.mTriangles.size() + last.size());
    for (const auto& r_t : last) {
        std::array<std::int64_t, 3> tri{};
        for (int k = 0; k < 3; ++k)
            tri[static_cast<std::size_t>(k)] = mMeshOf.at(r_t[static_cast<std::size_t>(k)]);
        if (tri[0] == tri[1] || tri[1] == tri[2] || tri[0] == tri[2]) {
            ++mrRecord.mNumDegenerateDropped;
            continue;
        }
        JudgeTriangle(r_t, tri);
        std::array<std::int64_t, 3> cv = r_t;
        if (mrBrepFace.mSwappedNormal) {
            std::swap(tri[1], tri[2]);
            std::swap(cv[1], cv[2]);
        }
        if (mOrder > 1)
            AddCurvedElement(cv, tri);
        MeasureTriangle(tri);
        mrFace.mTriangles.push_back(tri);
        // Merged faces (6.5.2): which face's coarse triangle holds it.
        if (mrPlane.pDisc && mrPlane.pDisc->mSurfaces.size() > 1) {
            const auto& xa = mCdt.Point(r_t[0]);
            const auto& xb = mCdt.Point(r_t[1]);
            const auto& xc = mCdt.Point(r_t[2]);
            mrFace.mTriOwner.push_back(mrPlane.pDisc
                                           ->Locate(mrPlane.ToUv({(xa[0] + xb[0] + xc[0]) / 3.0,
                                                                  (xa[1] + xb[1] + xc[1]) / 3.0}))
                                           .mOwner);
        }
    }
    if (mrFace.mTriangles.empty()) {
        // A face smaller than h whose loops are poles and a seam (a small
        // surface of revolution, roadmap 6.5.7) has no lattice point, and
        // every triangle of its boundary alone touches a pole or the seam
        // twice: the driver meshes it once more with an interior grid.
        mrFace.mCollapsed = true;
        return Fail(MeshCadFaceStatus::Empty, "every triangle collapses on the surface");
    }
    mrRecord.mNumTriangles = static_cast<std::int64_t>(mrFace.mTriangles.size());
    mrRecord.mNumInteriorPoints = static_cast<std::int64_t>(mrFace.mInterior.size());
    mrRecord.mMinAngleDeg = mMinAngle;
    mrRecord.mMaxAngleDeg = mMaxAngle;
    mrRecord.mMinEdge = mMinEdge;
    mrRecord.mMaxEdge = mMaxEdge;
    mrRecord.mBoundDeg = mBound;
    return true;
}

void McadFaceMesh::FindPoleSegments() {
    std::map<std::int64_t, std::vector<Vec2>> at_pole;
    for (std::int64_t v = detail::Cdt2d::kFirstVertex; v < mCdt.NumVertices(); ++v) {
        const auto it = mMeshOf.find(v);
        if (it != mMeshOf.end() && IsPole(it->second))
            at_pole[it->second].push_back(mrPlane.ToUv(mCdt.Point(v)));
    }
    for (const auto& [id, r_uv] : at_pole)
        mPoleSegment.emplace(id, mcad_pole_segment(r_uv));
}

/// Its angles counted, and its smallest one charged to the corner that forces it.
void McadFaceMesh::JudgeTriangle(const detail::Cdt2d::Tri& rT,
                                 const std::array<std::int64_t, 3>& rIds) {
    const auto ang = mcad_angles(Pos(rIds[0]), Pos(rIds[1]), Pos(rIds[2]));
    for (const double a : ang)
        ++mrFace.mHistogram[std::min<std::size_t>(kMeshCadAngleBins - 1,
                                                  static_cast<std::size_t>(a / 10.0))];
    const double m = std::min({ang[0], ang[1], ang[2]});
    std::array<std::int64_t, 3> key = rIds;
    std::sort(key.begin(), key.end());
    bool at_corner = mForced.count(key) > 0;
    for (const std::int64_t id : rIds) {
        const std::int64_t p = PoleNear(id);
        if (p >= 0) {
            auto [it, fresh] = mPoleMin.emplace(p, m);
            if (!fresh)
                it->second = std::min(it->second, m);
            at_corner = true;
        }
        at_corner = at_corner || mCornerAngle.count(id) > 0;
    }
    if (!at_corner && !mVarying && mrQuality.mMinAngleDeg > 0.0 && m < mrQuality.mMinAngleDeg &&
        Stretched(rT)) {
        at_corner = true;
        ++mrFace.mNumStretched;
    }
    if (!at_corner)
        mBound = std::min(mBound, m);
    if (mrQuality.mMinAngleDeg > 0.0 && m < mrQuality.mMinAngleDeg)
        mrRecord.mBelowBound = true;
}

void McadFaceMesh::MeasureTriangle(const std::array<std::int64_t, 3>& rTri) {
    for (int k = 0; k < 3; ++k) {
        const Vec3& o = Pos(rTri[static_cast<std::size_t>(k)]);
        const Vec3& p = Pos(rTri[static_cast<std::size_t>((k + 1) % 3)]);
        const Vec3& q = Pos(rTri[static_cast<std::size_t>((k + 2) % 3)]);
        const double ang =
            detail::MathUtils::AngleDeg(detail::vec3_sub(p, o), detail::vec3_sub(q, o));
        mMinAngle = std::min(mMinAngle, ang);
        mMaxAngle = std::max(mMaxAngle, ang);
        const double e = detail::vec3_norm(detail::vec3_sub(o, p));
        mMinEdge = std::min(mMinEdge, e);
        mMaxEdge = std::max(mMaxEdge, e);
    }
}

/// The side of a curved element from `A` to `B`: along a boundary piece, or
/// with nodes of the face's own.
McadFace::CurvedEdge McadFaceMesh::CurvedSide(std::int64_t A, std::int64_t B) {
    McadFace::CurvedEdge side;
    const auto it = mOrigin.find(mcad_seg_key(A, B));
    const std::pair<McadOrigin, std::int64_t>* p_id =
        it == mOrigin.end() ? FindById(A, B) : nullptr;
    if (it != mOrigin.end() || p_id) {
        // A boundary piece: the triangle runs from the use's
        // sample k to k + 1 when it starts at mStart, and the
        // use runs with the master when mSame.
        const McadOrigin& r_o = p_id ? p_id->first : it->second;
        const McadUse& r_u = mrUses[r_o.mUse];
        const std::size_t n = r_u.mParams.size();
        side.mEdge = static_cast<std::int64_t>(r_u.mEdge);
        side.mPiece = static_cast<std::int64_t>(r_u.mSame ? r_o.mK : n - 2 - r_o.mK);
        const bool at_start = p_id ? mMeshOf.at(A) == p_id->second : A == r_o.mStart;
        side.mReversed = at_start != r_u.mSame;
    } else {
        side.mNodes = InteriorNodes(A, B);
    }
    return side;
}

void McadFaceMesh::AddCurvedElement(const std::array<std::int64_t, 3>& rVertices,
                                    const std::array<std::int64_t, 3>& rTri) {
    std::array<McadFace::CurvedEdge, 3> ce{};
    for (std::size_t k = 0; k < 3; ++k)
        ce[k] = CurvedSide(rVertices[k], rVertices[(k + 1) % 3]);
    for (std::size_t k = 0; k < 3; ++k)
        if (ce[k].mEdge >= 0 && ce[k].mEdge == ce[(k + 2) % 3].mEdge)
            mrFace.mStraightCorner = true;
    // The centroid's parameters, a pole corner taken toward the
    // other two.
    Vec2 uv{0.0, 0.0};
    std::array<Vec2, 3> corner_uv{};
    for (std::size_t k = 0; k < 3; ++k) {
        const Vec2 ob = ParamOf(rVertices[(k + 1) % 3]);
        const Vec2 oc = ParamOf(rVertices[(k + 2) % 3]);
        const Vec2 c = ParamToward(rVertices[k], {0.5 * (ob[0] + oc[0]), 0.5 * (ob[1] + oc[1])});
        corner_uv[k] = c;
        uv[0] += c[0] / 3.0;
        uv[1] += c[1] / 3.0;
    }
    Vec3 xs{}, nrm{};
    if (mrPlane.pDisc) {
        // In a flattening: the corners' owner parameters (what the
        // all-quad centres start from), the centre lifted through
        // the coarse mesh, and the element's sign taken against its
        // corners' own normal, since a merged face's triangles can
        // lie on surfaces of either orientation.
        for (Vec2& r_c : corner_uv)
            r_c = mrPlane.pDisc->Locate(r_c).mUv;
        xs = SurfaceAt(uv);
        const Vec3& pt0 = Pos(rTri[0]);
        const Vec3& pt1 = Pos(rTri[1]);
        const Vec3& pt2 = Pos(rTri[2]);
        const Vec3 a{pt1[0] - pt0[0], pt1[1] - pt0[1], pt1[2] - pt0[2]};
        const Vec3 b{pt2[0] - pt0[0], pt2[1] - pt0[1], pt2[2] - pt0[2]};
        nrm = detail::MathUtils::Cross(a, b);
    } else {
        Vec3 su{}, sv{};
        mrSurface.Eval(uv[0], uv[1], xs.data(), su.data(), sv.data());
        nrm = detail::MathUtils::Cross(su, sv);
        if (mrBrepFace.mSwappedNormal)
            nrm = {-nrm[0], -nrm[1], -nrm[2]};
    }
    mrFace.mCurvedCornerUv.push_back(corner_uv);
    mrFace.mCurvedEdges.push_back(ce);
    mrFace.mCurvedNormal.push_back(nrm);
    if (mOrder == 3) {
        mrFace.mCurvedCentre.push_back(static_cast<std::int64_t>(mrFace.mHighOrder.size()));
        mrFace.mHighOrder.push_back(xs);
        if (mKeepUv)
            mrFace.mHighOrderUv.push_back(uv);
    }
}

/// The parameters of plane vertex `V`, seen from parameters `rToward`.
Vec2 McadFaceMesh::ParamToward(std::int64_t V, const Vec2& rToward) const {
    const auto it = mPoleSegment.find(mMeshOf.at(V));
    if (it == mPoleSegment.end())
        return ParamOf(V);
    const Vec2& a = it->second[0];
    const Vec2& b = it->second[1];
    const double dx = b[0] - a[0], dy = b[1] - a[1];
    const double len2 = dx * dx + dy * dy;
    if (!(len2 > 0.0))
        return a;
    const double t =
        std::clamp(((rToward[0] - a[0]) * dx + (rToward[1] - a[1]) * dy) / len2, 0.0, 1.0);
    return Vec2{a[0] + t * dx, a[1] + t * dy};
}

/// A curved element's node at parameters `rUv`; in a flattening (6.4.4)
/// `rUv` is the flattening's, carried by the coarse triangle holding it
/// to its owner's parameters, so the node lies on that face's surface.
Vec3 McadFaceMesh::SurfaceAt(const Vec2& rUv) const {
    Vec3 x{};
    if (mrPlane.pDisc) {
        const detail::McadDisc::Hit hit = mrPlane.pDisc->Locate(rUv);
        mrPlane.pDisc->mSurfaces[static_cast<std::size_t>(hit.mOwner)]->Eval(
            hit.mUv[0], hit.mUv[1], x.data(), nullptr, nullptr);
    } else {
        mrSurface.Eval(rUv[0], rUv[1], x.data(), nullptr, nullptr);
    }
    return x;
}

const std::pair<McadOrigin, std::int64_t>* McadFaceMesh::FindById(std::int64_t A, std::int64_t B) {
    if (!mOriginByIdBuilt) {
        for (const auto& [key, r_o] : mOrigin) {
            const std::int64_t ia = mMeshOf.at(key.first), ib = mMeshOf.at(key.second);
            if (ia != ib)
                mOriginById.emplace(mcad_seg_key(ia, ib),
                                    std::make_pair(r_o, mMeshOf.at(r_o.mStart)));
        }
        mOriginByIdBuilt = true;
    }
    const auto it = mOriginById.find(mcad_seg_key(mMeshOf.at(A), mMeshOf.at(B)));
    return it == mOriginById.end() ? nullptr : &it->second;
}

/// Curved elements (6.6): an interior edge's nodes are the surface at the
/// parameter points between its ends (1/2, or 1/3 and 2/3), kept once per
/// edge (by its plane vertices, in key order) for both its triangles; the
/// plane is a linear image of the parameters, so the fractions are the
/// parameters' too.
std::array<std::int64_t, 2> McadFaceMesh::InteriorNodes(std::int64_t A, std::int64_t B) {
    const std::int64_t ia = mMeshOf.at(A), ib = mMeshOf.at(B);
    const auto key = mcad_seg_key(ia, ib);
    auto it = mEdgeNodes.find(key);
    if (it == mEdgeNodes.end()) {
        std::array<std::int64_t, 2> ids{-1, -1};
        // The vertices at the key's first and second points.
        const std::int64_t va = ia == key.first ? A : B;
        const std::int64_t vb = ia == key.first ? B : A;
        const Vec2 ua = ParamToward(va, ParamOf(vb));
        const Vec2 ub = ParamToward(vb, ParamOf(va));
        for (int j = 1; j < mOrder; ++j) {
            const double f = double(j) / mOrder;
            ids[static_cast<std::size_t>(j - 1)] =
                static_cast<std::int64_t>(mrFace.mHighOrder.size());
            const Vec2 uv{ua[0] + f * (ub[0] - ua[0]), ua[1] + f * (ub[1] - ua[1])};
            mrFace.mHighOrder.push_back(SurfaceAt(uv));
            if (mKeepUv)
                mrFace.mHighOrderUv.push_back(uv);
        }
        it = mEdgeNodes.emplace(key, ids).first;
    }
    std::array<std::int64_t, 2> ids = it->second;
    if (ia != key.first && mOrder == 3)
        std::swap(ids[0], ids[1]);
    return ids;
}

/// Every point of the face once, in vertex order, with the surface's
/// outward normal and largest principal curvature where it sits.
void McadFaceMesh::CollectSizes() {
    std::vector<char> seen(static_cast<std::size_t>(mCdt.NumVertices()), 0);
    for (const auto& r_t : mCdt.InsideTriangles())
        for (const std::int64_t v : r_t) {
            if (seen[static_cast<std::size_t>(v)])
                continue;
            seen[static_cast<std::size_t>(v)] = 1;
            const std::int64_t id = mMeshOf.at(v);
            Vec3 x{}, su{}, sv{};
            SurfaceX(mCdt.Point(v), x.data(), su.data(), sv.data());
            detail::MeshCadSizeSample smp;
            smp.mX = Pos(id);
            smp.mFace = mrRecord.mFace;
            Vec3 n = detail::MathUtils::Cross(su, sv);
            const double len = detail::MathUtils::Norm(n);
            if (len > 0.0)
                for (double& r_c : n)
                    r_c *= (mrBrepFace.mSwappedNormal ? -1.0 : 1.0) / len;
            smp.mNormal = len > 0.0 ? n : Vec3{0.0, 0.0, 0.0};
            const auto [p_surface, uv] = ParamsX(mCdt.Point(v));
            smp.mCurvature = p_surface->MaxCurvature(uv[0], uv[1]);
            mrFace.mSizeSamples.push_back(smp);
        }
}

/// The most any boundary piece of the face turns (sampled tangents, in 3-D).
double McadFaceMesh::LargestTurning() const {
    double turning = 0.0;
    const auto add_turning = [&](std::size_t U) {
        const auto& r_tr = mrTraces[U];
        const auto& r_p = mrUses[U].mParams;
        if (!r_tr)
            return;
        for (std::size_t k = 0; k + 1 < r_p.size(); ++k)
            turning = std::max(turning, mcad_piece_turning(*r_tr, r_p[k], r_p[k + 1]));
    };
    for (const auto& r_loop : mrFace.mLoops)
        for (const std::size_t u : r_loop)
            add_turning(u);
    for (const std::size_t u : mrFace.mEmbedded)
        add_turning(u);
    return turning;
}

/// Planar: no principal curvature over a 7 by 7 grid of the patch
/// past one in a billion target sizes.
bool McadFaceMesh::PlanarSurface() const {
    bool planar = true;
    if (mrFace.pSurface) {
        const auto& r_box = mrFace.pSurface->Box();
        for (int i = 0; i <= 6 && planar; ++i)
            for (int j = 0; j <= 6 && planar; ++j)
                planar =
                    !(mrFace.pSurface->MaxCurvature(r_box[0] + (r_box[1] - r_box[0]) * i / 6.0,
                                                    r_box[2] + (r_box[3] - r_box[2]) * j / 6.0) *
                          mH >
                      1e-9);
    }
    return planar;
}

/// Corner lopping's corners (6.2.3), with what Pav and Walkington
/// (2005) state of them: Corollary 3's bound for the most any
/// boundary piece of the face turns (sampled tangents, in 3-D), on a
/// planar face, and whether the run is under it, finished, and kept
/// every triangle under min_angle within twice a ball's radius of its
/// corner (Lemma 7).
void McadFaceMesh::ReportLopped() {
    const double turning = LargestTurning();
    const bool planar = PlanarSurface();
    const double inner_bound = planar ? detail::cdt2d_lop_bound_deg(turning) : 0.0;
    for (const auto& r_l : mRefined.mLopped) {
        MeshCadLoppedCorner c;
        c.mFace = mrRecord.mFace;
        c.mPoint = mMeshOf.at(r_l.mVertex);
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
        else if (!(mrQuality.mMinAngleDeg < inner_bound))
            c.mReason = "min_angle is not under the bound for the face's turning";
        else if (mrFace.mRefineBudgetReached || mRefined.mBudgetReached ||
                 mRefined.mNumUnresolved > 0)
            c.mReason = "refinement did not finish";
        else if (!r_l.mWithinTwoRadii)
            c.mReason = "a triangle under min_angle reaches past twice the ball's radius";
        c.mGuaranteed = c.mReason.empty();
        mrFace.mLopped.emplace_back(Pos(c.mPoint), c);
        if (mrQuality.mMinAngleDeg > 0.0 && r_l.mAngleDeg < 60.0) {
            // Still a small input angle, as concentric shells report one.
            mCornerAngle[c.mPoint] = r_l.mAngleDeg;
            mCornerX[c.mPoint] = mCdt.Point(r_l.mVertex);
        }
    }
}

/// The corners, in mesh-point order: small input angles with the
/// smallest angle of the triangles they force on the surface, and
/// the poles the face's triangles touch.
void McadFaceMesh::ReportCorners() {
    std::map<std::int64_t, double> forced_min;
    for (const auto& [r_t, apex] : mRefined.mForced) {
        const std::array<std::int64_t, 3> ids = IdsOf(r_t);
        const double m = mcad_min_angle(Pos(ids[0]), Pos(ids[1]), Pos(ids[2]));
        auto [it, fresh] = forced_min.emplace(mMeshOf.at(apex), m);
        if (!fresh)
            it->second = std::min(it->second, m);
    }
    for (const auto& [id, deg] : mCornerAngle) {
        MeshCadCorner c;
        c.mFace = mrRecord.mFace;
        c.mPoint = id;
        const Vec2 uv = ParamsX(mCornerX.at(id)).second;
        c.mU = uv[0];
        c.mV = uv[1];
        c.mX = Pos(id);
        c.mAngleDeg = deg;
        const auto it = forced_min.find(id);
        if (it != forced_min.end())
            c.mMinForcedDeg = it->second;
        mrRecord.mMinInputAngleDeg = std::min(mrRecord.mMinInputAngleDeg, deg);
        mrRecord.mSmallAngleCorners.push_back(c);
    }
    for (const auto& [id, m] : mPoleMin) {
        MeshCadCorner c;
        c.mFace = mrRecord.mFace;
        c.mPoint = id;
        for (const auto& r_poly : mrPlane.mLoops)
            for (const McadEntry& r_e : r_poly)
                if (r_e.mId == id) {
                    c.mU = r_e.mUv[0];
                    c.mV = r_e.mUv[1];
                }
        c.mX = Pos(id);
        c.mMinForcedDeg = m;
        c.mReach = mPoleReach;
        c.mPole = true;
        mrRecord.mSmallAngleCorners.push_back(c);
    }
    std::sort(
        mrRecord.mSmallAngleCorners.begin(), mrRecord.mSmallAngleCorners.end(),
        [](const MeshCadCorner& rA, const MeshCadCorner& rB) { return rA.mPoint < rB.mPoint; });
}

}  // namespace meshioplusplus::detail::mcad_detail
