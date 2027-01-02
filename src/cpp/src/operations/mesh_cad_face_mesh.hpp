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

#pragma once

/**
 * @file operations/mesh_cad_face_mesh.hpp
 * @brief One face of mesh_cad_surface being meshed: the state its phases share.
 *
 * Operation-private (not installed). The phases are in mesh_cad_face.cpp (its
 * points, flips and smoothing), mesh_cad_face_refine.cpp (Ruppert's refinement)
 * and mesh_cad_face_lift.cpp (its triangles, curved nodes and report); what a
 * triangle is judged by, asked for each one many times, is inline here.
 */

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "mesh_cad_internal.hpp"

namespace meshioplusplus::detail::mcad_detail {

/// The use and sample each boundary segment starts at, by its vertices:
/// where a split refinement asks for goes.
struct McadOrigin {
    std::size_t mUse;
    std::size_t mK;
    std::int64_t mStart;  ///< the vertex at sample k
};

using McadSegment = std::pair<std::int64_t, std::int64_t>;

inline McadSegment mcad_seg_key(std::int64_t A, std::int64_t B) {
    return std::make_pair(std::min(A, B), std::max(A, B));
}

/// The two of a pole's parameters farthest apart: the ends of the degenerate
/// segment it is there.
inline std::array<Vec2, 2> mcad_pole_segment(const std::vector<Vec2>& rUv) {
    std::array<Vec2, 2> seg{rUv.front(), rUv.front()};
    double far = -1.0;
    for (std::size_t i = 0; i < rUv.size(); ++i)
        for (std::size_t j = i + 1; j < rUv.size(); ++j) {
            const double d = std::hypot(rUv[i][0] - rUv[j][0], rUv[i][1] - rUv[j][1]);
            if (d > far) {
                far = d;
                seg = {rUv[i], rUv[j]};
            }
        }
    return seg;
}

/// A verdict on a triangle, kept by its sorted vertices.
class McadTriBoolCache {
public:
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

private:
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
};

/// An inside edge's two apices, and the quadrilateral last judged across it.
struct McadSide {
    std::array<std::int64_t, 2> mApex{-1, -1};
    std::array<std::int64_t, 4> mKept{-1, -1, -1, -1};
};

struct McadSideHash {
    std::size_t operator()(const std::pair<std::int64_t, std::int64_t>& rE) const {
        return std::hash<std::int64_t>()(rE.first) * 1099511628211ull ^
               std::hash<std::int64_t>()(rE.second);
    }
};

/// `rF` as a face that failed: what it holds of its mesh is dropped.
void mcad_fail_face(McadFace& rF, MeshCadFaceStatus S, const std::string& rWhy);

class McadFaceMesh {
public:
    McadFaceMesh(McadFace& rF, const BrepFace& rBrepFace, const std::vector<McadUse>& rUses,
                 const std::vector<std::optional<detail::TrimTrace>>& rTraces,
                 const std::vector<Vec3>& rBoundary, const MeshCadSurfaceOptions& rO,
                 const McadQuality& rQ, const McadPlane& rPlane)
        : mrFace(rF),
          mrBrepFace(rBrepFace),
          mrUses(rUses),
          mrTraces(rTraces),
          mrBoundary(rBoundary),
          mrOptions(rO),
          mrQuality(rQ),
          mrPlane(rPlane),
          mrSurface(*rF.pSurface),
          mrRecord(rF.mRecord),
          mH(rO.mTargetSize),
          mVarying((rO.mMetric == MeshCadMetric::Varying || rQ.pMetric) && !rF.mMeanMetric &&
                   !rPlane.pDisc),
          mpRefineSize(rQ.mNoSizeRefine ? nullptr : rQ.pSize),
          mByMetric(rQ.pMetric && !rQ.mNoSizeRefine),
          mRefineDeg(rQ.mMinAngleDeg > 0.0 ? rQ.mMinAngleDeg : 1e-3),
          mRatioBound(1.0 / (2.0 * std::sin(mRefineDeg * (kMcadPi / 180.0)))),
          mOrder(rO.mOrder),
          mKeepUv(rPlane.pDisc == nullptr),
          mCdt(rPlane.mXlo[0], rPlane.mXlo[1], rPlane.mXhi[0], rPlane.mXhi[1]) {}

    /// Mesh the face, or with `pSnapshot` only its coarse mesh (6.4.4).
    void Run(detail::McadCoarseMesh* pSnapshot);

private:
    // mesh_cad_face.cpp
    void SetMetric();
    bool InsertLoops();
    bool InsertSegments();
    bool InsertEmbeddedUse(std::size_t U, bool KeepVertices);
    bool EmbeddedPoints(std::size_t U, std::vector<Vec2>& rXs);
    double Stretch() const;
    bool AddInteriorPoints(bool Coarse);
    void FillGrid(McadGrid& rGrid) const;
    void AddPoleRings(McadGrid& rGrid, std::vector<std::pair<Vec3, double>>& rBand);
    void AddRingsOf(std::int64_t Id, const std::vector<Vec2>& rUv0, const Vec2& rLo,
                    const Vec2& rHi, const Vec2& rCentre, McadGrid& rGrid,
                    std::vector<std::pair<Vec3, double>>& rBand);
    void AddLattice(double Dx, double Dy, std::int64_t Rows, std::int64_t Cols, McadGrid& rGrid,
                    const std::vector<std::pair<Vec3, double>>& rBand);
    void AddForcedPoints(McadGrid& rGrid);
    void AddInterior(std::int64_t V, const Vec3& rX, McadGrid& rGrid);
    void Snapshot(detail::McadCoarseMesh& rCoarse);
    void FindPoles();
    std::int64_t SurfaceFlips();
    void WriteSides(const detail::Cdt2d::Tri& rT);
    void JudgeSides(const std::vector<std::array<std::int64_t, 2>>& rFixed);
    void Smooth();
    void SmoothPoint(std::int64_t V, std::int64_t Id);
    bool SmoothTarget(std::int64_t V, const std::vector<detail::Cdt2d::Tri>& rStar,
                      detail::Cdt2d::Vec2& rTarget) const;
    bool AnyFold();
    bool CheckFolds();
    // mesh_cad_face_refine.cpp
    void Refine();
    double SizedTriangles(const Vec3& rA, const Vec3& rB, const Vec3& rC) const;
    std::int64_t SizedPoints() const;
    std::int64_t RefineBudget();
    double Oversize(const std::array<std::int64_t, 3>& rIds) const;
    double QualityRatio(const std::array<std::int64_t, 3>& rIds) const;
    double Ratio(const detail::Cdt2d::Tri& rT);
    detail::Cdt2d::Vec2 Centre(const detail::Cdt2d::Tri& rT);
    double StretchedFloor(const detail::Cdt2d::Vec2& rX) const;
    bool SizeOnly(const detail::Cdt2d::Tri& rT) const;
    std::array<double, 9> TriangleMetric(const detail::Cdt2d::Tri& rT) const;
    double ShortestIn(const std::array<double, 9>& rM, const detail::Cdt2d::Tri& rT) const;
    double Shortest(const detail::Cdt2d::Tri& rT) const;
    bool Accept(const detail::Cdt2d::Tri& rT, const detail::Cdt2d::Vec2& rC,
                const std::vector<std::int64_t>& rAround);
    bool AcceptInMetric(const detail::Cdt2d::Tri& rT, const detail::Cdt2d::Vec2& rC,
                        const std::vector<std::int64_t>& rAround) const;
    bool AcceptSplit(std::int64_t A, std::int64_t B, const detail::Cdt2d::Tri& rT);
    double TriangleAngle(const detail::Cdt2d::Tri& rT) const;
    void CatchUp();
    void SetLopping(detail::Cdt2dRefineOptions& rRefine);
    void RunCycles(detail::Cdt2dRefineOptions& rRefine);
    void CollectAsks();
    // mesh_cad_face_lift.cpp
    bool AddTriangles();
    void FindPoleSegments();
    void JudgeTriangle(const detail::Cdt2d::Tri& rT, const std::array<std::int64_t, 3>& rIds);
    void MeasureTriangle(const std::array<std::int64_t, 3>& rTri);
    void AddCurvedElement(const std::array<std::int64_t, 3>& rVertices,
                          const std::array<std::int64_t, 3>& rTri);
    McadFace::CurvedEdge CurvedSide(std::int64_t A, std::int64_t B);
    Vec2 ParamOf(std::int64_t V) const { return mrPlane.ToUv(mCdt.Point(V)); }
    Vec2 ParamToward(std::int64_t V, const Vec2& rToward) const;
    Vec3 SurfaceAt(const Vec2& rUv) const;
    const std::pair<McadOrigin, std::int64_t>* FindById(std::int64_t A, std::int64_t B);
    std::array<std::int64_t, 2> InteriorNodes(std::int64_t A, std::int64_t B);
    void CollectSizes();
    double LargestTurning() const;
    bool PlanarSurface() const;
    void ReportLopped();
    void ReportCorners();

    bool Fail(MeshCadFaceStatus S, const std::string& rWhy) {
        mcad_fail_face(mrFace, S, rWhy);
        return false;
    }

    // What a point or triangle is judged by.
    /// The surface at a point of the plane, and its derivatives along the
    /// plane's coordinates before L: in the parameters, or, in a flattening
    /// (6.4.4), through the coarse triangle holding the point to its owner's
    /// parameters, the derivatives by the chain rule. False when a flattening
    /// has no triangle there (the nearest one's clamped values are used).
    bool SurfaceX(const detail::Cdt2d::Vec2& rX, double* pX, double* pSu, double* pSv) const {
        const Vec2 q = mrPlane.ToUv(rX);
        if (!mrPlane.pDisc) {
            mrSurface.Eval(q[0], q[1], pX, pSu, pSv);
            return true;
        }
        const detail::McadDisc::Hit hit = mrPlane.pDisc->Locate(q);
        Vec3 su{}, sv{};
        mrPlane.pDisc->mSurfaces[static_cast<std::size_t>(hit.mOwner)]->Eval(
            hit.mUv[0], hit.mUv[1], pX, pSu ? su.data() : nullptr, pSv ? sv.data() : nullptr);
        if (pSu && pSv)
            for (std::size_t k = 0; k < 3; ++k) {
                pSu[k] = su[k] * hit.mD[0] + sv[k] * hit.mD[2];
                pSv[k] = su[k] * hit.mD[1] + sv[k] * hit.mD[3];
            }
        return hit.mInside;
    }

    /// The surface and parameters at a point of the plane (its owner's, in a
    /// flattening).
    std::pair<const detail::BrepSurfaceEval*, Vec2> ParamsX(const detail::Cdt2d::Vec2& rX) const {
        const Vec2 q = mrPlane.ToUv(rX);
        if (!mrPlane.pDisc)
            return {&mrSurface, q};
        const detail::McadDisc::Hit hit = mrPlane.pDisc->Locate(q);
        return {mrPlane.pDisc->mSurfaces[static_cast<std::size_t>(hit.mOwner)], hit.mUv};
    }

    /// The metric source at a point, its sizes clamped to the local size;
    /// and its square root, which maps the surface to the metric's space.
    std::array<double, 9> MetricAt(const Vec3& rX, std::array<double, 9>* pRoot) const {
        std::array<double, 9> m{};
        mrQuality.pMetric->At(rX, mrQuality.pSize ? mrQuality.pSize->At(rX) : mH, m, pRoot);
        return m;
    }

    /// A triangle in the metric's space: its corners mapped by the square
    /// root of the metric at its centroid (the identity without a source).
    std::array<Vec3, 3> InMetric(const Vec3& rA, const Vec3& rB, const Vec3& rC) const {
        std::array<Vec3, 3> out{rA, rB, rC};
        if (!mrQuality.pMetric)
            return out;
        const Vec3 g{(rA[0] + rB[0] + rC[0]) / 3.0, (rA[1] + rB[1] + rC[1]) / 3.0,
                     (rA[2] + rB[2] + rC[2]) / 3.0};
        std::array<double, 9> root{};
        (void)MetricAt(g, &root);
        for (auto& r_p : out) {
            const Vec3 d{r_p[0] - g[0], r_p[1] - g[1], r_p[2] - g[2]};
            r_p = {root[0] * d[0] + root[1] * d[1] + root[2] * d[2],
                   root[3] * d[0] + root[4] * d[1] + root[5] * d[2],
                   root[6] * d[0] + root[7] * d[1] + root[8] * d[2]};
        }
        return out;
    }

    /// The smallest angle flips and smoothing raise: on the surface, or in the
    /// metric source's space.
    double QualityAngle(const Vec3& rA, const Vec3& rB, const Vec3& rC) const {
        if (!mrQuality.pMetric)
            return mcad_min_angle(rA, rB, rC);
        const auto t = InMetric(rA, rB, rC);
        return mcad_min_angle(t[0], t[1], t[2]);
    }

    /// The point of a mesh id: < 0, -(1 + its index in the face's interior).
    const Vec3& Pos(std::int64_t Id) const {
        return Id >= 0 ? mrBoundary[static_cast<std::size_t>(Id)]
                       : mrFace.mInterior[static_cast<std::size_t>(-Id - 1)];
    }

    std::array<std::int64_t, 3> IdsOf(const detail::Cdt2d::Tri& rT) const {
        return {mMeshOf.at(rT[0]), mMeshOf.at(rT[1]), mMeshOf.at(rT[2])};
    }

    Vec3 Lift(const detail::Cdt2d::Vec2& rX) const {
        Vec3 x{};
        SurfaceX(rX, x.data(), nullptr, nullptr);
        return x;
    }

    /// A flattening (6.4.4) has no pole: the pole is one vertex of it.
    bool IsPole(std::int64_t Id) const {
        return !mrPlane.pDisc && Id >= 0 && static_cast<std::size_t>(Id) < mrQuality.mPole.size() &&
               mrQuality.mPole[static_cast<std::size_t>(Id)] != 0;
    }

    /// The nearest pole within its reach of a point, or -1.
    std::int64_t PoleNear(std::int64_t Id) const {
        std::int64_t best = -1;
        double best_d = std::numeric_limits<double>::infinity();
        for (const std::int64_t p : mFacePoles) {
            const double d = Id == p ? 0.0 : detail::vec3_norm(detail::vec3_sub(Pos(Id), Pos(p)));
            if (d <= mPoleReach && d < best_d) {
                best = p;
                best_d = d;
            }
        }
        return best;
    }

    bool StretchedAt(const detail::Cdt2d::Vec2& rX) const {
        Vec3 x{};
        Vec3 su{};
        Vec3 sv{};
        SurfaceX(rX, x.data(), su.data(), sv.data());
        return mcad_stretched(su, sv, mrPlane);
    }

    /// Whether a triangle lies where the surface stretches its plane more
    /// than twofold (at its centroid). There a point placed for the surface
    /// can leave triangles as bad on the surface as the one it replaced,
    /// each smaller, and refinement need not stop (a planar bilinear patch
    /// whose corner stretches 2.4-fold ran away to max_points). Such a
    /// triangle is refined only while its shortest edge on the surface is
    /// h / 4 or more, and no point it adds there lands closer than h / 4 to
    /// its cavity: finitely many such points fit, and what stays under the
    /// bound there is reported, until a varying metric (6.4.1).
    bool Stretched(const detail::Cdt2d::Tri& rT) {
        std::array<std::int64_t, 3> key = rT;
        std::sort(key.begin(), key.end());
        const std::int8_t cached = mStretchedCache.Find(key);
        if (cached >= 0)
            return cached != 0;
        const auto& xa = mCdt.Point(rT[0]);
        const auto& xb = mCdt.Point(rT[1]);
        const auto& xc = mCdt.Point(rT[2]);
        const bool out =
            StretchedAt({(xa[0] + xb[0] + xc[0]) / 3.0, (xa[1] + xb[1] + xc[1]) / 3.0});
        mStretchedCache.Insert(key, out);
        return out;
    }

    bool LeftStretched(const detail::Cdt2d::Tri& rT, const std::array<std::int64_t, 3>& rIds) {
        if (!(mrQuality.mMinAngleDeg > 0.0) || mVarying)
            return false;
        const double shortest =
            std::min({detail::vec3_norm(detail::vec3_sub(Pos(rIds[0]), Pos(rIds[1]))),
                      detail::vec3_norm(detail::vec3_sub(Pos(rIds[1]), Pos(rIds[2]))),
                      detail::vec3_norm(detail::vec3_sub(Pos(rIds[2]), Pos(rIds[0])))});
        return shortest < 0.25 * mH && Stretched(rT);
    }

    /// A triangle judged on the surface; one a pole collapses, within h of a
    /// pole, or under h / 4 where the surface stretches the plane, is exempt
    /// (negative).
    bool Exempt(const detail::Cdt2d::Tri& rT, std::array<std::int64_t, 3>& rIds) {
        rIds = IdsOf(rT);
        if (rIds[0] == rIds[1] || rIds[1] == rIds[2] || rIds[0] == rIds[2] ||
            PoleNear(rIds[0]) >= 0 || PoleNear(rIds[1]) >= 0 || PoleNear(rIds[2]) >= 0)
            return true;
        return LeftStretched(rT, rIds);
    }

    /// With pole rings a pole is a star's centre whose triangles flips may
    /// improve on the surface: only those it collapses are left alone.
    bool FlipExempt(const detail::Cdt2d::Tri& rT, std::array<std::int64_t, 3>& rIds) {
        if (!mrFace.mPoleRingsPlaced)
            return Exempt(rT, rIds);
        rIds = IdsOf(rT);
        if (rIds[0] == rIds[1] || rIds[1] == rIds[2] || rIds[0] == rIds[2])
            return true;
        return LeftStretched(rT, rIds);
    }

    /// The surface's normal at a vertex's point, once per vertex.
    const Vec3& NormalAt(std::int64_t V) {
        if (mCornerNormal.size() < static_cast<std::size_t>(mCdt.NumVertices()))
            mCornerNormal.resize(static_cast<std::size_t>(mCdt.NumVertices()));
        auto& r_slot = mCornerNormal[static_cast<std::size_t>(V)];
        if (!r_slot) {
            Vec3 x{}, su{}, sv{};
            SurfaceX(mCdt.Point(V), x.data(), su.data(), sv.data());
            r_slot = detail::MathUtils::Cross(su, sv);
        }
        return *r_slot;
    }

    /// Folds (6.4.3): on a small, strongly curved face a triangle valid in
    /// the plane can lift with its normal against S_u x S_v (both taken with
    /// the plane's counter-clockwise winding, which the plane's map keeps).
    /// One that turns more than 120 degrees from the surface's normal at its
    /// centroid is folded; the margin keeps a sliver across a narrow strip,
    /// whose normal is near perpendicular to the surface's, from counting on
    /// rounding. A pole's collapsed triangles are not folds.
    bool Folded(const detail::Cdt2d::Tri& rT) {
        const std::array<std::int64_t, 3> ids = IdsOf(rT);
        if (ids[0] == ids[1] || ids[1] == ids[2] || ids[0] == ids[2])
            return false;
        std::array<std::int64_t, 3> key = rT;
        std::sort(key.begin(), key.end());
        const std::int8_t hit = mFoldedCache.Find(key);
        if (hit >= 0)
            return hit != 0;
        const Vec3& pa = Pos(ids[0]);
        const Vec3& pb = Pos(ids[1]);
        const Vec3& pc = Pos(ids[2]);
        const Vec3 nt = detail::GeometryUtils::TriangleNormal(pa, pb, pc);
        const double nt2 = detail::MathUtils::NormSq(nt);
        const auto against = [&](const Vec3& ns) {
            return detail::MathUtils::Dot(nt, ns) <
                   -0.5 * std::sqrt(nt2 * detail::MathUtils::NormSq(ns));
        };
        const auto& xa = mCdt.Point(rT[0]);
        const auto& xb = mCdt.Point(rT[1]);
        const auto& xc = mCdt.Point(rT[2]);
        // Against the surface at its centroid in the parameters, or at every
        // corner: a triangle spanning most of a closed curve can lift onto
        // the short way round, backwards there, while its parameter
        // centroid lies on the far side.
        const Vec2 centre{(xa[0] + xb[0] + xc[0]) / 3.0, (xa[1] + xb[1] + xc[1]) / 3.0};
        Vec3 cx{}, csu{}, csv{};
        SurfaceX(centre, cx.data(), csu.data(), csv.data());
        const Vec3 cns = detail::vec3_cross(csu, csv);
        const bool out = against(cns) || (against(NormalAt(rT[0])) && against(NormalAt(rT[1])) &&
                                          against(NormalAt(rT[2])));
        mFoldedCache.Insert(key, out);
        return out;
    }

    McadFace& mrFace;
    const BrepFace& mrBrepFace;
    const std::vector<McadUse>& mrUses;
    const std::vector<std::optional<detail::TrimTrace>>& mrTraces;
    const std::vector<Vec3>& mrBoundary;
    const MeshCadSurfaceOptions& mrOptions;
    const McadQuality& mrQuality;
    const McadPlane& mrPlane;
    const detail::BrepSurfaceEval& mrSurface;
    MeshCadFaceRecord& mrRecord;
    const double mH;  ///< the target size
    /// A varying metric (6.4.1): Lawson's flips decide in the surface's own
    /// metric at each edge, the first fundamental form in the plane's
    /// coordinates, (J L^-1)^T (J L^-1); the size is a scale the in-circle
    /// test does not see. A flattening (6.4.4) is meshed in its mean metric:
    /// it is close to conformal, which an in-circle test does not see either.
    /// A metric source (6.10.2) composes with the surface as (J L^-1)^T M
    /// (J L^-1), the same tests taking it unchanged.
    const bool mVarying;
    /// A face meshed unrefined after spending its points is not refined for
    /// its size either (only a fold still is).
    const detail::MeshCadSizeField* const mpRefineSize;
    /// A metric source (6.10.2) judges every triangle by its lengths and
    /// angles in the metric, which already holds the size field.
    const bool mByMetric;
    /// A size field refines too (6.3): with no angle sought, a bound so
    /// small no triangle misses it, so only size makes a triangle bad.
    const double mRefineDeg;
    const double mRatioBound;  ///< circumradius over shortest edge at `mRefineDeg`
    const int mOrder;
    /// Untangling (6.6.3) moves nodes in their face's own parameters: a
    /// flattened face's nodes have the flattening's, so it keeps none.
    const bool mKeepUv;

    detail::Cdt2d mCdt;
    std::vector<std::int64_t> mLoopVertex;  ///< the loops' samples, loop after loop
    detail::ScopedArena mArena;
    /// Each triangulation vertex is one mesh point: a boundary vertex holds
    /// its id, an interior one -(1 + its index in mInterior).
    detail::ArenaUnorderedMap<std::int64_t, std::int64_t> mMeshOf{mArena};
    detail::ArenaMap<McadSegment, McadOrigin> mOrigin{mArena};
    std::vector<std::array<Vec3, 2>> mEmbeddedSegments;
    /// (use, sample) of each embedded sample: its vertex and parameters, for
    /// the coarse mesh.
    detail::ArenaMap<std::pair<std::size_t, std::size_t>, std::pair<std::int64_t, Vec2>>
        mEmbeddedVertex{mArena};

    /// A pole is a fan's apex, where the face's parameters collapse: the
    /// triangles within h of it (on the surface) are left to graded poles
    /// (roadmap 6.4.2) and reported with the pole. Refinement there only
    /// crowds the pole with points, since no point in the plane makes the
    /// fan's thin triangles round.
    std::vector<std::int64_t> mFacePoles;
    /// The reach of a pole: h, or farther where the surface's metric departs
    /// more than twofold from the plane's (the condition number of J L^-1
    /// over 2 on the Jacobian samples), the region one affine map cannot
    /// follow (a varying metric, roadmap 6.4.1, is what can).
    double mPoleReach = 0.0;
    McadTriBoolCache mStretchedCache;
    /// Every inside edge (a < b): the apex left of a->b and the apex right,
    /// and the last quadrilateral judged and not flipped across it, which is
    /// judged the same until one of its corners moves.
    /// Kept from one call to the next: refinement only inserts points, and
    /// every triangle it makes lies around a point it inserted (insertion
    /// and Lawson's flips make only those), so the stars of the points
    /// inserted since the last call hold every edge whose quadrilateral
    /// changed, and only those are written again. An edge refinement
    /// removed keeps a stale entry nothing reads.
    detail::ArenaUnorderedMap<McadSegment, McadSide, McadSideHash> mSides{mArena};
    /// The edges a sweep judges, in key order: those written since they were
    /// last judged, then those written again or put off; every other edge's
    /// quadrilateral is kept, so a sweep over every edge judges the same
    /// edges in the same order.
    std::vector<McadSegment> mPending;
    std::vector<McadSegment> mJudge;
    std::vector<char> mTouched;
    std::vector<std::array<std::int64_t, 4>> mFlipped;
    /// The points the sides describe; -1: build them from every triangle (at
    /// first, after smoothing moves points, and after a call that stopped
    /// with edges still pending, which refinement may since have removed).
    std::int64_t mSidesUpto = -1;
    /// The fold verdict of a triangle depends on its vertices alone, and the
    /// surface normal at a vertex on that vertex alone, so both are kept for
    /// this meshing: refinement judges a triangle several times (its first
    /// pass, its last, the fold check) and a corner is shared by its star.
    McadTriBoolCache mFoldedCache;
    std::vector<std::optional<Vec3>> mCornerNormal;

    detail::Cdt2dRefineReport mRefined;
    std::set<std::array<std::int64_t, 3>> mForced;  ///< mesh ids, ascending
    std::map<std::int64_t, double> mCornerAngle;    ///< mesh point -> plane angle
    std::map<std::int64_t, detail::Cdt2d::Vec2> mCornerX;
    std::int64_t mNextLift = 0;                 ///< the first vertex not lifted yet
    std::map<std::int64_t, double> mLopRadius;  ///< corner lopping: vertex -> radius

    double mMinAngle = 180.0;
    double mMaxAngle = 0.0;
    double mMinEdge = std::numeric_limits<double>::infinity();
    double mMaxEdge = 0.0;
    /// The corners that keep triangles under the bound: refinement's small
    /// input angles and the poles; the smallest angle each one forces, and
    /// that of the rest (the bound the face reached).
    std::map<std::int64_t, double> mPoleMin;
    double mBound = 180.0;
    /// At a pole the parameters collapse: its plane vertices lie along a
    /// degenerate segment, each with a parameter that means nothing on the
    /// surface. An edge or element there takes the pole's parameters as the
    /// point of that segment nearest the other end's (on a sphere, that end's
    /// meridian), or its parameter midpoint would twist the element.
    std::map<std::int64_t, std::array<Vec2, 2>> mPoleSegment;
    /// Keyed by mesh points, not vertices: at a pole (one point, several
    /// vertices along its segment) or across a seam two triangles can share
    /// an edge through different vertices of one point, and share its nodes.
    detail::ArenaMap<McadSegment, std::array<std::int64_t, 2>> mEdgeNodes{mArena};
    /// The boundary pieces by their mesh points too, with the point each
    /// starts at: at a pole (one point, several vertices along its segment)
    /// a triangle can run along a piece from another of the pole's vertices,
    /// and its nodes are still the piece's (built when first asked for).
    detail::ArenaMap<McadSegment, std::pair<McadOrigin, std::int64_t>> mOriginById{mArena};
    bool mOriginByIdBuilt = false;
};

}  // namespace meshioplusplus::detail::mcad_detail
