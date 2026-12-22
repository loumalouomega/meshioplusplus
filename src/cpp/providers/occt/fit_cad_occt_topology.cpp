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
// The solid of the OpenCASCADE fit_cad backend: edges, wires, faces, sewing,
// the checks and the demotion loop. See fit_cad_occt_internal.hpp.

#ifdef MESHIOPLUSPLUS_HAS_OCCT

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/operations/fit_cad.hpp"

// Project includes (private, not installed)
#include "detail/closed_facets.hpp"
#include "detail/feature_fit.hpp"
#include "detail/patch_flatten.hpp"
#include "detail/primitive_geom.hpp"
#include "detail/step_brep.hpp"
#include "fit_cad_occt_internal.hpp"

// External includes (OpenCASCADE)
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_Sewing.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepCheck_ListOfStatus.hxx>
#include <BRepCheck_Result.hxx>
#include <BRepGProp.hxx>
#include <BRepMesh_IncrementalMesh.hxx>
#include <BRepTools.hxx>
#include <BRepTools_History.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <GProp_GProps.hxx>
#include <Geom2dAPI_Interpolate.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <GeomAPI_IntSS.hxx>
#include <GeomAPI_PointsToBSpline.hxx>
#include <GeomAPI_ProjectPointOnCurve.hxx>
#include <GeomAPI_ProjectPointOnSurf.hxx>
#include <GeomAbs_Shape.hxx>
#include <GeomLib.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_BoundedSurface.hxx>
#include <Geom_Curve.hxx>
#include <Geom_Plane.hxx>
#include <Geom_Surface.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <Precision.hxx>
#include <ShapeFix_Face.hxx>
#include <ShapeFix_Solid.hxx>
#include <ShapeUpgrade_UnifySameDomain.hxx>
#include <Standard_Failure.hxx>
#include <Standard_Version.hxx>
#include <TColgp_Array1OfPnt.hxx>
#include <TopAbs_ShapeEnum.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopLoc_Location.hxx>
#include <TopTools_IndexedDataMapOfShapeListOfShape.hxx>
#include <TopTools_ListOfShape.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Iterator.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Solid.hxx>
#include <TopoDS_Vertex.hxx>
#include <TopoDS_Wire.hxx>
#include <gp_Pln.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>
#if OCC_VERSION_MAJOR < 8
#include <TColStd_HArray1OfReal.hxx>
#include <TColgp_HArray1OfPnt2d.hxx>
#else
#include <NCollection_HArray1.hxx>
#endif

namespace meshioplusplus::detail::fco_detail {

namespace {

// OpenCASCADE 8.0 deprecates the HArray classes in favour of NCollection_HArray1.
#if OCC_VERSION_MAJOR < 8
using FcPnt2dArray = TColgp_HArray1OfPnt2d;
using FcRealArray = TColStd_HArray1OfReal;
#else
using FcPnt2dArray = NCollection_HArray1<gp_Pnt2d>;
using FcRealArray = NCollection_HArray1<double>;
#endif

// Give every edge of @p rWires a parameter-space curve on @p rFace that is
// continuous around each loop and across loops, in one period window. Left to
// itself, ShapeFix projects each edge into the surface's own [0, 2 pi) window,
// so a loop running along a seam (a cylinder's boundary through its u = 0
// line, a fillet's tangent circle on a torus's v = 0 equator) comes out in
// pieces a period apart, and the missing-seam repair then drops a whole wire.
void fc_set_pcurves(const TopoDS_Face& rFace, const std::vector<TopoDS_Wire>& rWires,
                    const FcHandle<Geom_Surface>& rS, double Tol) {
    const double uper = rS->IsUPeriodic() ? rS->UPeriod() : 0.0;
    const double vper = rS->IsVPeriodic() ? rS->VPeriod() : 0.0;
    auto nearest_copy = [](double X, double Ref, double Per) {
        return Per > 0.0 ? X + Per * std::round((Ref - X) / Per) : X;
    };
    constexpr int kSamples = 33;
    BRep_Builder builder;
    bool have_prev = false;
    double pu = 0.0, pv = 0.0;
    for (const TopoDS_Wire& w : rWires)
        for (TopoDS_Iterator it(w); it.More(); it.Next()) {
            const TopoDS_Edge e = TopoDS::Edge(it.Value());
            double a = 0.0, b = 0.0;
            const FcHandle<Geom_Curve> c = BRep_Tool::Curve(e, a, b);
            if (c.IsNull())
                throw Standard_Failure("an edge has no 3-D curve");
            const bool rev = e.Orientation() == TopAbs_REVERSED;
            std::vector<gp_Pnt2d> uv(kSamples);
            for (int k = 0; k < kSamples; ++k) {
                const int j = rev ? kSamples - 1 - k : k;  // walk in loop order
                const double t = a + (b - a) * j / (kSamples - 1);
                GeomAPI_ProjectPointOnSurf proj(c->Value(t), rS);
                if (!proj.IsDone() || proj.NbPoints() == 0)
                    throw Standard_Failure("an edge does not project onto its face");
                double u = 0.0, v = 0.0;
                proj.LowerDistanceParameters(u, v);
                if (have_prev) {
                    u = nearest_copy(u, pu, uper);
                    v = nearest_copy(v, pv, vper);
                }
                pu = u;
                pv = v;
                have_prev = true;
                uv[static_cast<std::size_t>(j)] = gp_Pnt2d(u, v);
            }
            FcHandle<FcPnt2dArray> pts = new FcPnt2dArray(1, kSamples);
            FcHandle<FcRealArray> par = new FcRealArray(1, kSamples);
            for (int k = 0; k < kSamples; ++k) {
                pts->SetValue(k + 1, uv[static_cast<std::size_t>(k)]);
                par->SetValue(k + 1, a + (b - a) * k / (kSamples - 1));
            }
            Geom2dAPI_Interpolate interp(pts, par, Standard_False, 1e-12);
            interp.Perform();
            if (!interp.IsDone())
                throw Standard_Failure("no parameter-space curve through an edge");
            builder.UpdateEdge(e, interp.Curve(), rFace,
                               std::max(BRep_Tool::Tolerance(e), 1e-3 * Tol));
        }
}

// The B-rep check's complaints about @p rShape and its sub-shapes, for the
// debug log; empty when it is valid.
std::string fc_check_report(const TopoDS_Shape& rShape) {
    BRepCheck_Analyzer check(rShape);
    if (check.IsValid())
        return {};
    std::string out;
    for (TopAbs_ShapeEnum kind : {TopAbs_FACE, TopAbs_WIRE, TopAbs_EDGE, TopAbs_VERTEX})
        for (TopExp_Explorer ex(rShape, kind); ex.More(); ex.Next()) {
            const FcHandle<BRepCheck_Result> res = check.Result(ex.Current());
            if (res.IsNull())
                continue;
            for (BRepCheck_ListIteratorOfListOfStatus it(res->Status()); it.More(); it.Next())
                if (it.Value() != BRepCheck_NoError)
                    out += " " + std::to_string(static_cast<int>(kind)) + ":" +
                           std::to_string(static_cast<int>(it.Value()));
        }
    return out;
}

// A chain of patch-boundary mesh edges between two vertices that become B-rep
// vertices, with the two groups on either side.
struct FcChain {
    std::vector<std::int64_t> mVerts;
    std::int64_t mGroupFwd = -1;  // the group whose facets walk mVerts forwards
    std::int64_t mGroupBwd = -1;
    TopoDS_Edge mEdge;
    bool mFromStart = true;  // the edge's first vertex is mVerts.front()
    bool mOk = false;
};

// What one build reads.
struct FcBuildInput {
    const FcSkin& mrSkin;
    const std::vector<FcHandle<Geom_Surface>>& mrSurfaces;
    const std::vector<std::uint8_t>& mrAnalytic;
    const std::vector<std::uint8_t>& mrNoMerge;
    const FitCadOptions& mrOptions;
    double mTol;
    const std::vector<FcHandle<Geom_Surface>>* mpExtended;
    const std::vector<detail::StepEdgeCurve>* mpNetworkCurves;
    const std::vector<std::uint8_t>* mpNetworkRow;
};

// One build of the solid for one choice of analytic patches. A group is a
// patch row (below `mNumPatches`) or a coplanar facet group
// (`mNumPatches` + its seed facet).
class FcBuilder {
public:
    explicit FcBuilder(const FcBuildInput& rIn)
        : mrSkin(rIn.mrSkin),
          mrFacets(rIn.mrSkin.mFacets),
          mrXyz(rIn.mrSkin.mFacets.mXyz),
          mrSurface(rIn.mrSurfaces),
          mrAnalytic(rIn.mrAnalytic),
          mrNoMerge(rIn.mrNoMerge),
          mrOptions(rIn.mrOptions),
          mTol(rIn.mTol),
          mFreeformApprox(rIn.mrOptions.mFreeformMode != FitCadFreeformMode::Legacy),
          mpExtended(rIn.mpExtended),
          mpNetworkCurves(rIn.mpNetworkCurves),
          mpNetworkRow(rIn.mpNetworkRow),
          mNumFacets(mrFacets.NumFacets()),
          mNumPatches(static_cast<std::int64_t>(mrSkin.mPatches.size())),
          mNumPoints(mrXyz.size() / 3),
          mFlatGroup(mNumFacets, -1),
          mCurveAt(rIn.mpNetworkCurves) {
        mOut.mBadRow.assign(mrSkin.mPatches.size(), 0);
    }

    FcBuild Build();

private:
    std::int64_t GroupOf(std::size_t F) const;
    bool IsAnalytic(std::int64_t G) const { return G >= 0 && G < mNumPatches; }
    void MarkBad(std::int64_t G, FitCadDemotionReason Why, const char* pWhy);
    bool AnyBad() const;
    void GroupFlatFacets();
    void FindChains();
    std::vector<std::int64_t> GroupsAt(std::int64_t V) const;
    bool SnapVertex(std::int64_t V, const gp_Pnt& rP,
                    const std::vector<FcHandle<Geom_Surface>>& rSurfaces, double VertexTol);
    void PlaceVertices();
    void FitVertex(const TopoDS_Vertex& rV, const gp_Pnt& rOn);
    bool NetworkGroup(std::int64_t G) const;
    bool Swept(std::int64_t G) const;
    bool WantsExactEdge(const FcChain& rC) const;
    bool NetworkEdge(FcChain& rC);
    void FacetEdge(FcChain& rC);
    bool ExactEdge(FcChain& rC, const std::vector<gp_Pnt>& rPts);
    bool TrimBranch(FcChain& rC, const std::vector<gp_Pnt>& rPts,
                    const FcHandle<Geom_Curve>& rCurve, bool Extended);
    void ApproximateEdge(FcChain& rC, const std::vector<gp_Pnt>& rPts);
    void MakeEdges();
    std::int64_t Walker(std::int64_t U, std::int64_t V) const;
    std::int64_t FanNext(std::int64_t G, std::int64_t X, std::int64_t V) const;
    bool LinkWires(std::int64_t G, const std::vector<std::pair<std::size_t, bool>>& rUses,
                   std::vector<TopoDS_Wire>& rWires);
    void MakeAnalyticFace(std::int64_t G, const std::vector<TopoDS_Wire>& rWires);
    void MakeFlatFace(std::int64_t G, const std::vector<TopoDS_Wire>& rWires);
    void MakeFaces();
    void MakeUnboundedFaces();
    std::int64_t FaceGroup(const TopoDS_Shape& rFace) const;
    void BlameSewing(BRepBuilderAPI_Sewing& rSew);
    bool Sew();
    void MakeSolids();
    void Merge();
    std::int64_t NearestGroup(const TopoDS_Face& rFace) const;
    void NameFaces();
    void Check();

    const FcSkin& mrSkin;
    const detail::ClosedFacets& mrFacets;
    const std::vector<double>& mrXyz;
    const std::vector<FcHandle<Geom_Surface>>& mrSurface;
    const std::vector<std::uint8_t>& mrAnalytic;
    const std::vector<std::uint8_t>& mrNoMerge;
    const FitCadOptions& mrOptions;
    double mTol;
    bool mFreeformApprox;
    const std::vector<FcHandle<Geom_Surface>>* mpExtended;
    const std::vector<detail::StepEdgeCurve>* mpNetworkCurves;
    const std::vector<std::uint8_t>* mpNetworkRow;
    std::size_t mNumFacets;
    std::int64_t mNumPatches;
    std::size_t mNumPoints;

    FcBuild mOut;
    BRep_Builder mBuilder;
    std::vector<std::int64_t> mFlatGroup;  // per facet: its coplanar group, or -1
    // The groups around every point (sorted pairs, and each point's start),
    // and whether a facet group is among them.
    std::vector<std::pair<std::int64_t, std::int64_t>> mPointGroups;
    std::vector<std::int64_t> mPointGroupStart;
    std::vector<std::uint8_t> mTouchesFacet;
    std::vector<FcChain> mChains;
    std::unordered_map<std::int64_t, TopoDS_Vertex> mVertex;
    // The patch networks' shared curves, by the mesh edges they run along
    // (v17.12.0): the edge between two network patches is a piece of one.
    detail::StepCurveIndex mCurveAt;
    std::vector<std::pair<TopoDS_Face, std::int64_t>> mFaces;  // with their group
    TopoDS_Shape mSewed;
    std::unordered_map<const void*, std::int64_t> mGroupOfFace;
    std::vector<TopoDS_Solid> mSolids;
    std::unordered_map<const void*, std::int64_t> mMergedGroup;
    bool mMerged = false;
};

// The facets outside every analytic face, gathered into edge-connected
// coplanar groups -- largest facet first, every corner within 1e-6 of the
// skin's diagonal of that facet's plane -- each one planar face named
// `np + its seed facet`, so a demoted or unexplained flat patch is one
// polygon (holes and all), not a face per triangle.
void FcBuilder::GroupFlatFacets() {
    auto analytic_facet = [&](std::size_t F) {
        const std::int64_t r = mrSkin.mRow[F];
        return r >= 0 && mrAnalytic[static_cast<std::size_t>(r)];
    };
    std::vector<double> area(mNumFacets, 0.0);
    for (std::size_t f = 0; f < mNumFacets; ++f) {
        const std::int64_t b = mrFacets.mStart[f], n = mrFacets.mStart[f + 1] - b;
        gp_XYZ twice(0.0, 0.0, 0.0);
        for (std::int64_t k = 0; k < n; ++k)
            twice +=
                fc_point(mrXyz, mrFacets.mNodes[static_cast<std::size_t>(b + k)])
                    .XYZ()
                    .Crossed(
                        fc_point(mrXyz, mrFacets.mNodes[static_cast<std::size_t>(b + (k + 1) % n)])
                            .XYZ());
        area[f] = 0.5 * twice.Modulus();
    }
    std::vector<std::size_t> order(mNumFacets);
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::stable_sort(order.begin(), order.end(),
                     [&](std::size_t A, std::size_t B) { return area[A] > area[B]; });
    const double eps = 1e-6 * mrSkin.mScale;
    std::vector<std::size_t> queue;
    for (std::size_t seed : order) {
        if (mFlatGroup[seed] != -1 || analytic_facet(seed))
            continue;
        const std::int64_t id = mNumPatches + static_cast<std::int64_t>(seed);
        if (mrNoMerge[seed]) {
            mFlatGroup[seed] = id;
            continue;
        }
        const gp_XYZ p0 =
            fc_point(mrXyz, mrFacets.mNodes[static_cast<std::size_t>(mrFacets.mStart[seed])]).XYZ();
        const gp_XYZ n0(mrFacets.mNormals[seed * 3], mrFacets.mNormals[seed * 3 + 1],
                        mrFacets.mNormals[seed * 3 + 2]);
        mFlatGroup[seed] = id;
        queue.assign(1, seed);
        for (std::size_t q = 0; q < queue.size(); ++q) {
            const std::size_t f = queue[q];
            const std::int64_t b = mrFacets.mStart[f], n = mrFacets.mStart[f + 1] - b;
            for (std::int64_t k = 0; k < n; ++k) {
                const std::int64_t u = mrFacets.mNodes[static_cast<std::size_t>(b + k)];
                const std::int64_t v = mrFacets.mNodes[static_cast<std::size_t>(b + (k + 1) % n)];
                auto it = mrSkin.mEdgeFacets.find({std::min(u, v), std::max(u, v)});
                if (it == mrSkin.mEdgeFacets.end())
                    continue;
                const std::int64_t other =
                    it->second[0] == static_cast<std::int64_t>(f) ? it->second[1] : it->second[0];
                if (other < 0)
                    continue;
                const std::size_t o = static_cast<std::size_t>(other);
                if (mFlatGroup[o] != -1 || analytic_facet(o) || mrNoMerge[o])
                    continue;
                if (gp_XYZ(mrFacets.mNormals[o * 3], mrFacets.mNormals[o * 3 + 1],
                           mrFacets.mNormals[o * 3 + 2])
                        .Dot(n0) <= 0.0)
                    continue;
                bool flat = true;
                for (std::int64_t j = mrFacets.mStart[o]; j < mrFacets.mStart[o + 1] && flat; ++j)
                    flat =
                        std::fabs(
                            (fc_point(mrXyz, mrFacets.mNodes[static_cast<std::size_t>(j)]).XYZ() -
                             p0)
                                .Dot(n0)) <= eps;
                if (!flat)
                    continue;
                mFlatGroup[o] = id;
                queue.push_back(o);
            }
        }
    }
}

std::int64_t FcBuilder::GroupOf(std::size_t F) const {
    const std::int64_t r = mrSkin.mRow[F];
    return r >= 0 && mrAnalytic[static_cast<std::size_t>(r)] ? r : mFlatGroup[F];
}

// `mBadRow` holds the first `FitCadDemotionReason` a row is blamed for.
void FcBuilder::MarkBad(std::int64_t G, FitCadDemotionReason Why, const char* pWhy) {
    if (!IsAnalytic(G))
        return;
    if (!mOut.mBadRow[static_cast<std::size_t>(G)]) {
        log::debug("fit_cad: demoting patch {}: {}",
                   mrSkin.mPatches[static_cast<std::size_t>(G)].mLabel, pWhy);
        mOut.mBadRow[static_cast<std::size_t>(G)] = static_cast<std::uint8_t>(Why);
    }
}

void FcBuilder::FindChains() {
    // The groups around every point, and whether a facet group is among them.
    mPointGroups.reserve(mrFacets.mNodes.size());
    for (std::size_t f = 0; f < mNumFacets; ++f)
        for (std::int64_t k = mrFacets.mStart[f]; k < mrFacets.mStart[f + 1]; ++k)
            mPointGroups.emplace_back(mrFacets.mNodes[static_cast<std::size_t>(k)], GroupOf(f));
    std::sort(mPointGroups.begin(), mPointGroups.end());
    mPointGroups.erase(std::unique(mPointGroups.begin(), mPointGroups.end()), mPointGroups.end());
    mPointGroupStart.assign(mNumPoints + 1, 0);
    for (const auto& p : mPointGroups)
        ++mPointGroupStart[static_cast<std::size_t>(p.first) + 1];
    for (std::size_t v = 0; v < mNumPoints; ++v)
        mPointGroupStart[v + 1] += mPointGroupStart[v];
    mTouchesFacet.assign(mNumPoints, 0);
    for (const auto& p : mPointGroups)
        if (!IsAnalytic(p.second))
            mTouchesFacet[static_cast<std::size_t>(p.first)] = 1;

    // Boundary edges between groups, deterministic: ascending (lo, hi).
    std::vector<std::pair<std::int64_t, std::int64_t>> bedges;
    for (const auto& kv : mrSkin.mEdgeFacets) {
        const std::int64_t ga = GroupOf(static_cast<std::size_t>(kv.second[0]));
        const std::int64_t gb = GroupOf(static_cast<std::size_t>(kv.second[1]));
        if (ga != gb)
            bedges.push_back(kv.first);
    }
    std::sort(bedges.begin(), bedges.end());
    // Chains: from every junction along unvisited boundary edges, then the
    // closed loops no junction lies on. A chain that closes is split in two.
    auto add_chain = [&](std::vector<std::int64_t> Verts) {
        if (Verts.front() == Verts.back()) {
            const std::size_t mid = Verts.size() / 2;
            FcChain a, b;
            a.mVerts.assign(Verts.begin(), Verts.begin() + static_cast<std::ptrdiff_t>(mid) + 1);
            b.mVerts.assign(Verts.begin() + static_cast<std::ptrdiff_t>(mid), Verts.end());
            mChains.push_back(std::move(a));
            mChains.push_back(std::move(b));
        } else {
            FcChain c;
            c.mVerts = std::move(Verts);
            mChains.push_back(std::move(c));
        }
    };
    detail::step_boundary_chains(
        mNumPoints, bedges,
        [&](std::int64_t V, std::size_t NumNeighbours) {
            const std::size_t v = static_cast<std::size_t>(V);
            return mTouchesFacet[v] || mPointGroupStart[v + 1] - mPointGroupStart[v] >= 3 ||
                   NumNeighbours != 2;
        },
        add_chain);

    // The groups either side of each chain, from the facets of its first edge.
    for (FcChain& c : mChains) {
        const std::int64_t u = c.mVerts[0], w = c.mVerts[1];
        const auto& two = mrSkin.mEdgeFacets.at({std::min(u, w), std::max(u, w)});
        const std::size_t fwd = static_cast<std::size_t>(u < w ? two[0] : two[1]);
        const std::size_t bwd = static_cast<std::size_t>(u < w ? two[1] : two[0]);
        c.mGroupFwd = GroupOf(fwd);
        c.mGroupBwd = GroupOf(bwd);
    }
}

std::vector<std::int64_t> FcBuilder::GroupsAt(std::int64_t V) const {
    std::vector<std::int64_t> g;
    const std::size_t v = static_cast<std::size_t>(V);
    for (std::int64_t k = mPointGroupStart[v]; k < mPointGroupStart[v + 1]; ++k)
        g.push_back(mPointGroups[static_cast<std::size_t>(k)].second);
    return g;
}

// B-rep vertices at the chain ends. A point among analytic faces only is
// moved onto their surfaces; a point beside a facet keeps the mesh position.
void FcBuilder::PlaceVertices() {
    for (const FcChain& c : mChains)
        for (std::int64_t v : {c.mVerts.front(), c.mVerts.back()}) {
            if (mVertex.count(v))
                continue;
            gp_Pnt p = fc_point(mrXyz, v);
            double vtol = Precision::Confusion();
            if (!mTouchesFacet[static_cast<std::size_t>(v)]) {
                std::vector<FcHandle<Geom_Surface>> surfs;
                for (std::int64_t g : GroupsAt(v))
                    surfs.push_back(mrSurface[static_cast<std::size_t>(g)]);
                if (mrOptions.mSnapJunctions && surfs.size() >= 2) {
                    // The least-squares junction point first; the averaged
                    // projection below when it misses the same acceptance.
                    std::vector<detail::ClosestPoint> closest;
                    std::vector<detail::NormalAt> normal;
                    for (const auto& srf : surfs) {
                        closest.emplace_back(
                            [srf](const detail::PatchVec& rX, detail::PatchVec& rFoot) {
                                gp_Pnt f;
                                if (!fc_project(srf, gp_Pnt(rX[0], rX[1], rX[2]), f))
                                    return false;
                                rFoot = {f.X(), f.Y(), f.Z()};
                                return true;
                            });
                        normal.emplace_back(
                            [srf](const detail::PatchVec& rX, detail::PatchVec& rN) {
                                const gp_Vec n = fc_normal_at(srf, gp_Pnt(rX[0], rX[1], rX[2]));
                                const double len = n.Magnitude();
                                if (!(len > 0.0))
                                    return false;
                                rN = {n.X() / len, n.Y() / len, n.Z() / len};
                                return true;
                            });
                    }
                    const detail::JunctionPoint jp = detail::junction_closest(
                        closest, normal, {p.X(), p.Y(), p.Z()}, mrSkin.mScale);
                    const gp_Pnt q(jp.mPoint[0], jp.mPoint[1], jp.mPoint[2]);
                    if (jp.mOk && jp.mMaxDistance <= mTol && q.Distance(p) <= mTol) {
                        mBuilder.MakeVertex(mVertex[v], q, std::max(vtol, 1.5 * jp.mMaxDistance));
                        ++mOut.mNumSnapped;
                        continue;
                    }
                }
                gp_Pnt q = p;
                const double d = fc_onto_all(surfs, q, mrSkin.mScale);
                if (d <= mTol && q.Distance(p) <= mTol) {
                    p = q;
                    vtol = std::max(vtol, 1.5 * d);
                } else {
                    double worst = 0.0;
                    for (const auto& s : surfs) {
                        gp_Pnt r;
                        if (fc_project(s, p, r))
                            worst = std::max(worst, r.Distance(p));
                    }
                    vtol = std::max(vtol, 1.5 * worst);
                }
            }
            TopoDS_Vertex tv;
            mBuilder.MakeVertex(tv, p, vtol);
            mVertex.emplace(v, tv);
        }
}

// A vertex sits on a curve when its tolerance covers the gap.
void FcBuilder::FitVertex(const TopoDS_Vertex& rV, const gp_Pnt& rOn) {
    const double d = BRep_Tool::Pnt(rV).Distance(rOn);
    if (d > BRep_Tool::Tolerance(rV))
        mBuilder.UpdateVertex(rV, 1.01 * d);
}

bool FcBuilder::NetworkGroup(std::int64_t G) const {
    return mpNetworkRow != nullptr && G >= 0 && G < mNumPatches &&
           static_cast<std::size_t>(G) < mpNetworkRow->size() &&
           (*mpNetworkRow)[static_cast<std::size_t>(G)] != 0;
}

// Between two network patches along one shared curve: its exact
// piece, which both patches' boundaries are.
bool FcBuilder::NetworkEdge(FcChain& rC) {
    const TopoDS_Vertex& va = mVertex.at(rC.mVerts.front());
    const TopoDS_Vertex& vb = mVertex.at(rC.mVerts.back());
    std::size_t curve = 0;
    double t0 = 0.0, t1 = 0.0;
    if (!mCurveAt.Empty() && rC.mVerts.front() != rC.mVerts.back() && NetworkGroup(rC.mGroupFwd) &&
        NetworkGroup(rC.mGroupBwd) && mCurveAt.ChainOnCurve(rC.mVerts, curve, t0, t1)) {
        const detail::BsplineCurve piece =
            detail::bspline_curve_segment((*mpNetworkCurves)[curve].mCurve, t0, t1);
        const FcHandle<Geom_Curve> cv = fc_occt_bspline_curve(piece);
        FitVertex(va, cv->Value(piece.T0()));
        FitVertex(vb, cv->Value(piece.T1()));
        BRepBuilderAPI_MakeEdge me(cv, va, vb, piece.T0(), piece.T1());
        if (me.IsDone()) {
            rC.mEdge = me.Edge();
            rC.mFromStart = true;
            rC.mOk = true;
            ++mOut.mNumExact;
            return true;
        }
    }
    return false;
}

// Beside a facet: the mesh edge itself.
void FcBuilder::FacetEdge(FcChain& rC) {
    const TopoDS_Vertex& va = mVertex.at(rC.mVerts.front());
    const TopoDS_Vertex& vb = mVertex.at(rC.mVerts.back());
    if (rC.mVerts.size() != 2)
        throw Standard_Failure("a facet chain spans several mesh edges");
    BRepBuilderAPI_MakeEdge me(va, vb);
    if (!me.IsDone())
        throw Standard_Failure("degenerate facet edge");
    rC.mEdge = me.Edge();
    rC.mOk = true;
}

// A fillet meets its walls tangentially and a thread flank is a
// long B-spline: intersecting either is slow and unstable, so their
// edges go straight to the approximation.
bool FcBuilder::Swept(std::int64_t G) const {
    const std::int32_t t = mrSkin.mPatches[static_cast<std::size_t>(G)].mType;
    return t == kFitCadFilletType || t == kFitCadHelicalType || t == kFitCadVertexBlendType ||
           t == kFitCadChamferType || t == kFitCadExtrusionType || t == kFitCadRevolutionType;
}

// Whether a chain between two analytic faces is tried as their intersection.
bool FcBuilder::WantsExactEdge(const FcChain& rC) const {
    // Two B-splines (a network patch and its freeform neighbours, which
    // meet it tangentially or nearly so, and in the freeform modes any
    // two) intersect slowly and unstably, and their intersection is
    // no truer to the skin than the chain moved onto both: those
    // edges go straight to the approximation.
    const auto bspline = [&](std::int64_t G) {
        return mrSkin.mPatches[static_cast<std::size_t>(G)].mType == kFitCadBsplineType;
    };
    const bool network_pair =
        (mFreeformApprox || NetworkGroup(rC.mGroupFwd) || NetworkGroup(rC.mGroupBwd)) &&
        bspline(rC.mGroupFwd) && bspline(rC.mGroupBwd);
    return mrOptions.mExactEdges && !Swept(rC.mGroupFwd) && !Swept(rC.mGroupBwd) && !network_pair;
}

// The branch of the two surfaces' intersection nearest the chain, kept within
// the tolerance of it; true when the edge was made.
bool FcBuilder::ExactEdge(FcChain& rC, const std::vector<gp_Pnt>& rPts) {
    const auto& s1 = mrSurface[static_cast<std::size_t>(rC.mGroupFwd)];
    const auto& s2 = mrSurface[static_cast<std::size_t>(rC.mGroupBwd)];
    FcHandle<Geom_Curve> best;
    double best_dev = std::numeric_limits<double>::infinity();
    // The intersection branch nearest the chain, kept when nearer
    // than the best so far.
    auto intersect = [&](const FcHandle<Geom_Surface>& rA, const FcHandle<Geom_Surface>& rB) {
        GeomAPI_IntSS inter(rA, rB, Precision::Confusion());
        if (!inter.IsDone())
            return;
        for (int i = 1; i <= inter.NbLines(); ++i) {
            FcHandle<Geom_Curve> cv = inter.Line(i);
            // A trimmed circle or ellipse: its periodic basis, so
            // either arc of a closed boundary can be cut from it.
            while (cv->IsKind(STANDARD_TYPE(Geom_TrimmedCurve)))
                cv = FcHandle<Geom_TrimmedCurve>::DownCast(cv)->BasisCurve();
            double dev = 0.0;
            for (const gp_Pnt& q : rPts) {
                GeomAPI_ProjectPointOnCurve pc(q, cv);
                dev = std::max(dev, pc.NbPoints() > 0 ? pc.LowerDistance()
                                                      : std::numeric_limits<double>::infinity());
                if (dev > best_dev)
                    break;
            }
            if (dev < best_dev) {
                best_dev = dev;
                best = cv;
            }
        }
    };
    intersect(s1, s2);
    bool extended_branch = false;
    if ((best.IsNull() || best_dev > mTol) && mpExtended) {
        // No branch along the chain: a freeform surface may stop
        // short of it. Its extension's branch, when one fits.
        const auto ext = [&](std::int64_t G) {
            const std::size_t g = static_cast<std::size_t>(G);
            return g < mpExtended->size() ? (*mpExtended)[g] : FcHandle<Geom_Surface>();
        };
        const FcHandle<Geom_Surface> e1 = ext(rC.mGroupFwd), e2 = ext(rC.mGroupBwd);
        if (!e1.IsNull() || !e2.IsNull()) {
            intersect(e1.IsNull() ? s1 : e1, e2.IsNull() ? s2 : e2);
            extended_branch = !best.IsNull() && best_dev <= mTol;
        }
    }
    return !best.IsNull() && best_dev <= mTol && TrimBranch(rC, rPts, best, extended_branch);
}

// The edge on the arc of an intersection curve that runs along the chain.
bool FcBuilder::TrimBranch(FcChain& rC, const std::vector<gp_Pnt>& rPts,
                           const FcHandle<Geom_Curve>& rCurve, bool Extended) {
    const TopoDS_Vertex& va = mVertex.at(rC.mVerts.front());
    const TopoDS_Vertex& vb = mVertex.at(rC.mVerts.back());
    const gp_Pnt pa = BRep_Tool::Pnt(va), pb = BRep_Tool::Pnt(vb);
    const auto& s1 = mrSurface[static_cast<std::size_t>(rC.mGroupFwd)];
    const auto& s2 = mrSurface[static_cast<std::size_t>(rC.mGroupBwd)];
    // A point inside the chain picks which arc of a closed
    // curve it is; a single mesh edge has only its midpoint.
    const gp_Pnt mid =
        rPts.size() > 2 ? rPts[rPts.size() / 2] : gp_Pnt((pa.XYZ() + pb.XYZ()) / 2.0);
    GeomAPI_ProjectPointOnCurve ea(pa, rCurve), eb(pb, rCurve), em(mid, rCurve);
    if (ea.NbPoints() > 0 && eb.NbPoints() > 0 && em.NbPoints() > 0) {
        double ua = ea.LowerDistanceParameter(), ub = eb.LowerDistanceParameter();
        double um = em.LowerDistanceParameter();
        bool ok = false, from_start = true;
        double lo = 0.0, hi = 0.0;
        if (rCurve->IsPeriodic()) {
            const double t = rCurve->Period();
            auto wrap = [t](double X) { return X - t * std::floor(X / t); };
            const double span = wrap(ub - ua), inside = wrap(um - ua);
            if (span > Precision::PConfusion()) {
                if (inside < span) {
                    lo = ua;
                    hi = ua + span;
                } else {
                    lo = ub;
                    hi = ub + wrap(ua - ub);
                    from_start = false;
                }
                ok = hi - lo > Precision::PConfusion();
            }
        } else if (ua < um && um < ub) {
            lo = ua;
            hi = ub;
            ok = true;
        } else if (ub < um && um < ua) {
            lo = ub;
            hi = ua;
            from_start = false;
            ok = true;
        }
        // A branch of the extensions is kept only where it
        // stays on both faces' own surfaces: the faces are
        // trimmed on those, not on the extensions.
        for (int k = 0; ok && Extended && k <= 16; ++k) {
            const gp_Pnt at = rCurve->Value(lo + (hi - lo) * k / 16.0);
            for (const auto& srf : {s1, s2}) {
                gp_Pnt on;
                if (!fc_project(srf, at, on) || on.Distance(at) > mTol) {
                    ok = false;
                    break;
                }
            }
        }
        if (ok) {
            const TopoDS_Vertex& v0 = from_start ? va : vb;
            const TopoDS_Vertex& v1 = from_start ? vb : va;
            FitVertex(v0, rCurve->Value(lo));
            FitVertex(v1, rCurve->Value(hi));
            BRepBuilderAPI_MakeEdge me(rCurve, v0, v1, lo, hi);
            if (me.IsDone()) {
                rC.mEdge = me.Edge();
                rC.mFromStart = from_start;
                rC.mOk = true;
                ++mOut.mNumExact;
                mOut.mNumExtended += Extended ? 1 : 0;
                return true;
            }
        }
    }
    return false;
}

// Approximate. A chain along a tangent junction (a fillet meeting a
// wall) zigzags between two rows of mesh points, and the two
// surfaces meet too shallowly for projection to settle it: smooth
// the chain first (the binomial filter cancels an alternating
// zigzag), move it onto both surfaces, fit a low-degree B-spline
// and keep it only if it stays within the tolerance of both.
void FcBuilder::ApproximateEdge(FcChain& rC, const std::vector<gp_Pnt>& rPts) {
    const TopoDS_Vertex& va = mVertex.at(rC.mVerts.front());
    const TopoDS_Vertex& vb = mVertex.at(rC.mVerts.back());
    const gp_Pnt pa = BRep_Tool::Pnt(va), pb = BRep_Tool::Pnt(vb);
    const auto& s1 = mrSurface[static_cast<std::size_t>(rC.mGroupFwd)];
    const auto& s2 = mrSurface[static_cast<std::size_t>(rC.mGroupBwd)];
    const std::vector<FcHandle<Geom_Surface>> both{s1, s2};
    std::vector<gp_Pnt> q = rPts;
    q.front() = pa;
    q.back() = pb;
    for (int pass = 0; pass < 2 && q.size() > 2; ++pass) {
        std::vector<gp_Pnt> r = q;
        for (std::size_t i = 1; i + 1 < q.size(); ++i)
            r[i] = gp_Pnt((q[i - 1].XYZ() + 2.0 * q[i].XYZ() + q[i + 1].XYZ()) / 4.0);
        q.swap(r);
    }
    for (std::size_t i = 1; i + 1 < q.size(); ++i) {
        gp_Pnt on = q[i];
        const double d = fc_onto_all(both, on, mrSkin.mScale,
                                     Swept(rC.mGroupFwd) || Swept(rC.mGroupBwd) ? 0.1 * mTol : 0.0);
        if (d <= mTol && on.Distance(rPts[i]) <= mTol)
            q[i] = on;
    }
    if (q.size() == 2) {
        BRepBuilderAPI_MakeEdge me(va, vb);
        if (!me.IsDone())
            throw Standard_Failure("degenerate edge");
        rC.mEdge = me.Edge();
    } else {
        TColgp_Array1OfPnt arr(1, static_cast<int>(q.size()));
        for (std::size_t i = 0; i < q.size(); ++i)
            arr.SetValue(static_cast<int>(i) + 1, q[i]);
        const int n = static_cast<int>(q.size());
        const int deg_max = std::min(5, n - 1);
        const int deg_min = std::min(3, deg_max);
        const GeomAbs_Shape cont = deg_min >= 3   ? GeomAbs_C2
                                   : deg_min == 2 ? GeomAbs_C1
                                                  : GeomAbs_C0;
        GeomAPI_PointsToBSpline fit(arr, deg_min, deg_max, cont, 0.25 * mTol);
        if (!fit.IsDone())
            throw Standard_Failure("no B-spline through the chain");
        const FcHandle<Geom_Curve> cv(fit.Curve());
        const double f0 = cv->FirstParameter(), f1 = cv->LastParameter();
        for (int k = 0; k <= 64; ++k) {
            const gp_Pnt at = cv->Value(f0 + (f1 - f0) * k / 64.0);
            for (const auto& srf : both) {
                gp_Pnt on;
                if (!fc_project(srf, at, on) || on.Distance(at) > mTol)
                    throw Standard_Failure("the chain's B-spline leaves a surface");
            }
        }
        FitVertex(va, cv->Value(f0));
        FitVertex(vb, cv->Value(f1));
        BRepBuilderAPI_MakeEdge me(cv, va, vb, f0, f1);
        if (!me.IsDone())
            throw Standard_Failure("no edge on the chain's B-spline");
        rC.mEdge = me.Edge();
    }
    rC.mFromStart = true;
    rC.mOk = true;
    ++mOut.mNumApprox;
}

void FcBuilder::MakeEdges() {
    for (FcChain& c : mChains) {
        try {
            if (NetworkEdge(c))
                continue;
            if (!IsAnalytic(c.mGroupFwd) || !IsAnalytic(c.mGroupBwd)) {
                FacetEdge(c);
                continue;
            }
            std::vector<gp_Pnt> pts;
            for (std::int64_t v : c.mVerts)
                pts.push_back(fc_point(mrXyz, v));
            if (WantsExactEdge(c) && ExactEdge(c, pts))
                continue;
            ApproximateEdge(c, pts);
        } catch (const Standard_Failure& rErr) {
            log::debug("fit_cad: no edge on a chain of {} point(s): {}", c.mVerts.size(),
                       rErr.GetMessageString());
            MarkBad(c.mGroupFwd, FitCadDemotionReason::TrimFailed,
                    "an edge on its boundary failed");
            MarkBad(c.mGroupBwd, FitCadDemotionReason::TrimFailed,
                    "an edge on its boundary failed");
        }
    }
}

// The facet walking the edge U -> V, or -1.
std::int64_t FcBuilder::Walker(std::int64_t U, std::int64_t V) const {
    auto it = mrSkin.mEdgeFacets.find({std::min(U, V), std::max(U, V)});
    if (it == mrSkin.mEdgeFacets.end())
        return -1;
    return U < V ? it->second[0] : it->second[1];
}

// Around vertex V, after the boundary edge X -> V of group G (walked that
// way by a facet of G): the vertex W of G's next boundary edge V -> W,
// found by turning through G's facets around V. -1 when the fan breaks.
std::int64_t FcBuilder::FanNext(std::int64_t G, std::int64_t X, std::int64_t V) const {
    return detail::step_fan_next(
        mrFacets.mStart, mrFacets.mNodes, mNumFacets,
        [&](std::int64_t A, std::int64_t B) { return Walker(A, B); },
        [&](std::size_t F) { return GroupOf(F); }, G, X, V);
}

// A group's oriented chains linked into closed wires; false when they do not close.
bool FcBuilder::LinkWires(std::int64_t G, const std::vector<std::pair<std::size_t, bool>>& rUses,
                          std::vector<TopoDS_Wire>& rWires) {
    bool broken = false;
    // start vertex -> unused oriented chains
    std::map<std::int64_t, std::vector<std::size_t>> from;
    auto head = [&](std::size_t K) {
        const auto& u = rUses[K];
        const FcChain& c = mChains[u.first];
        return u.second ? c.mVerts.front() : c.mVerts.back();
    };
    auto tail = [&](std::size_t K) {
        const auto& u = rUses[K];
        const FcChain& c = mChains[u.first];
        return u.second ? c.mVerts.back() : c.mVerts.front();
    };
    auto second = [&](std::size_t K) {
        const auto& u = rUses[K];
        const FcChain& c = mChains[u.first];
        return u.second ? c.mVerts[1] : c.mVerts[c.mVerts.size() - 2];
    };
    auto before_tail = [&](std::size_t K) {
        const auto& u = rUses[K];
        const FcChain& c = mChains[u.first];
        return u.second ? c.mVerts[c.mVerts.size() - 2] : c.mVerts[1];
    };
    for (std::size_t k = 0; k < rUses.size(); ++k)
        from[head(k)].push_back(k);
    std::vector<std::uint8_t> used(rUses.size(), 0);

    for (std::size_t k0 = 0; k0 < rUses.size() && !broken; ++k0) {
        if (used[k0])
            continue;
        TopoDS_Wire w;
        mBuilder.MakeWire(w);
        std::size_t k = k0;
        const std::int64_t first = head(k0);
        for (;;) {
            used[k] = 1;
            const auto& u = rUses[k];
            const FcChain& c = mChains[u.first];
            // Walked forwards along the mesh chain exactly when the edge's
            // orientation agrees with the walk.
            const bool along = u.second == c.mFromStart;
            mBuilder.Add(w, along ? c.mEdge : TopoDS::Edge(c.mEdge.Reversed()));
            const std::int64_t end = tail(k);
            // The next chain leaves `end` along the next boundary edge of
            // this group around the facet fan, so a loop that touches
            // itself at a vertex (a pinch) stays two loops, never a figure
            // of eight.
            const std::int64_t onto = FanNext(G, before_tail(k), end);
            std::size_t next = rUses.size();
            for (std::size_t cand : from[end])
                if (second(cand) == onto) {
                    next = cand;
                    break;
                }
            if (next == k0)
                break;
            if (next == rUses.size() || used[next] || end == first) {
                broken = true;
                break;
            }
            k = next;
        }
        w.Closed(Standard_True);
        rWires.push_back(w);
    }
    return !broken;
}

void FcBuilder::MakeAnalyticFace(std::int64_t G, const std::vector<TopoDS_Wire>& rWires) {
    TopoDS_Face f;
    const FcHandle<Geom_Surface>& surf = mrSurface[static_cast<std::size_t>(G)];
    mBuilder.MakeFace(f, surf, Precision::Confusion());
    for (const TopoDS_Wire& w : rWires)
        mBuilder.Add(f, w);
    // Planes need no parameter-space curves; a sphere's loop around
    // its pole is left to the missing-seam repair, which closes it
    // with a degenerated edge.
    const std::int32_t type = mrSkin.mPatches[static_cast<std::size_t>(G)].mType;
    if (type >= 2)
        fc_set_pcurves(f, rWires, surf, mTol);
    ShapeFix_Face fix(f);
    fix.SetPrecision(Precision::Confusion());
    fix.SetMaxTolerance(mTol);
    fix.FixAddNaturalBoundMode() = 0;
    fix.FixMissingSeamMode() = 1;
    fix.FixOrientationMode() = 1;
    // OpenCASCADE 7.6 can crash fixing the degenerated edge at a
    // cone's apex; a cone face here is trimmed away from it.
    if (type == 4)
        fix.FixPeriodicDegeneratedMode() = 0;
    fix.Perform();
    mFaces.emplace_back(fix.Face(), G);
}

void FcBuilder::MakeFlatFace(std::int64_t G, const std::vector<TopoDS_Wire>& rWires) {
    // A coplanar facet group: a plane through its seed facet,
    // bounded by every loop of the group (holes included).
    const std::size_t facet = static_cast<std::size_t>(G - mNumPatches);
    const gp_Pnt p0 =
        fc_point(mrXyz, mrFacets.mNodes[static_cast<std::size_t>(mrFacets.mStart[facet])]);
    const gp_Dir n(mrFacets.mNormals[facet * 3], mrFacets.mNormals[facet * 3 + 1],
                   mrFacets.mNormals[facet * 3 + 2]);
    if (rWires.size() == 1) {
        BRepBuilderAPI_MakeFace mf(gp_Pln(p0, n), rWires.front(), Standard_True);
        if (!mf.IsDone())
            throw Standard_Failure("no planar facet face");
        mFaces.emplace_back(mf.Face(), G);
    } else {
        TopoDS_Face f;
        mBuilder.MakeFace(f, new Geom_Plane(p0, n), Precision::Confusion());
        for (const TopoDS_Wire& w : rWires)
            mBuilder.Add(f, w);
        ShapeFix_Face fix(f);
        fix.SetPrecision(Precision::Confusion());
        fix.SetMaxTolerance(mTol);
        fix.FixAddNaturalBoundMode() = 0;
        fix.FixOrientationMode() = 1;
        fix.Perform();
        mFaces.emplace_back(fix.Face(), G);
    }
}

void FcBuilder::MakeFaces() {
    // Wires and faces: each group's oriented chains, linked into loops.
    std::map<std::int64_t, std::vector<std::pair<std::size_t, bool>>>
        uses;  // group -> (chain, fwd)
    for (std::size_t i = 0; i < mChains.size(); ++i) {
        uses[mChains[i].mGroupFwd].emplace_back(i, true);
        uses[mChains[i].mGroupBwd].emplace_back(i, false);
    }
    for (const auto& kv : uses) {
        const std::int64_t g = kv.first;
        bool broken = false;
        for (const auto& u : kv.second)
            broken = broken || !mChains[u.first].mOk;
        if (broken) {
            MarkBad(g, FitCadDemotionReason::TrimFailed, "an edge on its boundary failed");
            continue;
        }
        std::vector<TopoDS_Wire> wires;
        if (!LinkWires(g, kv.second, wires)) {
            MarkBad(g, FitCadDemotionReason::TrimFailed, "its boundary does not close into loops");
            continue;
        }
        try {
            if (IsAnalytic(g))
                MakeAnalyticFace(g, wires);
            else
                MakeFlatFace(g, wires);
        } catch (const Standard_Failure&) {
            if (IsAnalytic(g))
                MarkBad(g, FitCadDemotionReason::TrimFailed, "OpenCASCADE could not make its face");
            else
                for (std::size_t f = 0; f < mNumFacets; ++f)
                    if (mFlatGroup[f] == g)
                        mOut.mUnmerge.push_back(f);
        }
    }
}

// A patch with no boundary at all (a whole sphere or torus) is its
// surface's natural face.
void FcBuilder::MakeUnboundedFaces() {
    std::vector<std::uint8_t> bounded(mrSkin.mPatches.size(), 0), present(bounded.size(), 0);
    for (const FcChain& c : mChains)
        for (std::int64_t g : {c.mGroupFwd, c.mGroupBwd})
            if (IsAnalytic(g))
                bounded[static_cast<std::size_t>(g)] = 1;
    for (std::size_t f = 0; f < mNumFacets; ++f)
        if (IsAnalytic(GroupOf(f)))
            present[static_cast<std::size_t>(GroupOf(f))] = 1;
    for (std::int64_t g = 0; g < mNumPatches; ++g) {
        const std::size_t r = static_cast<std::size_t>(g);
        if (!present[r] || bounded[r])
            continue;
        const std::int32_t type = mrSkin.mPatches[r].mType;
        if (type != 2 && type != 5) {
            MarkBad(g, FitCadDemotionReason::TrimFailed,
                    "it has no boundary, and its surface is not closed");
            continue;
        }
        BRepBuilderAPI_MakeFace mf(mrSurface[r], Precision::Confusion());
        if (!mf.IsDone()) {
            MarkBad(g, FitCadDemotionReason::TrimFailed, "OpenCASCADE could not make its face");
            continue;
        }
        mFaces.emplace_back(mf.Face(), g);
    }
}

std::int64_t FcBuilder::FaceGroup(const TopoDS_Shape& rFace) const {
    auto it = mGroupOfFace.find(rFace.TShape().get());
    return it == mGroupOfFace.end() ? -1 : it->second;
}

// The analytic faces a free or multiple edge touches, or else those beside it.
void FcBuilder::BlameSewing(BRepBuilderAPI_Sewing& rSew) {
    TopTools_IndexedDataMapOfShapeListOfShape anc;
    TopExp::MapShapesAndAncestors(mSewed, TopAbs_EDGE, TopAbs_FACE, anc);
    bool any = false;
    auto blame = [&](const TopoDS_Shape& rEdge) {
        const int i = anc.FindIndex(rEdge);
        if (i == 0)
            return;
        for (TopTools_ListOfShape::Iterator it(anc.FindFromIndex(i)); it.More(); it.Next()) {
            const std::int64_t g = FaceGroup(it.Value());
            if (IsAnalytic(g)) {
                MarkBad(g, FitCadDemotionReason::SewFailed,
                        "sewing left a free or multiple edge on it");
                any = true;
            }
        }
    };
    for (int i = 1; i <= rSew.NbFreeEdges(); ++i)
        blame(rSew.FreeEdge(i));
    for (int i = 1; i <= rSew.NbMultipleEdges(); ++i)
        blame(rSew.MultipleEdge(i));
    if (!any) {
        // Free edges among facets only: blame the analytic faces that
        // touch their ends, whose trimming moved those vertices.
        TopTools_IndexedDataMapOfShapeListOfShape vanc;
        TopExp::MapShapesAndAncestors(mSewed, TopAbs_VERTEX, TopAbs_FACE, vanc);
        auto blame_ends = [&](const TopoDS_Shape& rEdge) {
            for (TopExp_Explorer vx(rEdge, TopAbs_VERTEX); vx.More(); vx.Next()) {
                const int i = vanc.FindIndex(vx.Current());
                if (i == 0)
                    continue;
                for (TopTools_ListOfShape::Iterator it(vanc.FindFromIndex(i)); it.More();
                     it.Next()) {
                    const std::int64_t g = FaceGroup(it.Value());
                    if (IsAnalytic(g)) {
                        MarkBad(g, FitCadDemotionReason::SewFailed,
                                "sewing left a free edge beside it");
                        any = true;
                    }
                }
            }
        };
        for (int i = 1; i <= rSew.NbFreeEdges(); ++i)
            blame_ends(rSew.FreeEdge(i));
        for (int i = 1; i <= rSew.NbMultipleEdges(); ++i)
            blame_ends(rSew.MultipleEdge(i));
    }
    if (!any)
        for (std::int64_t r = 0; r < mNumPatches; ++r)
            if (mrAnalytic[static_cast<std::size_t>(r)])
                MarkBad(r, FitCadDemotionReason::SewFailed, "sewing left free edges among facets");
}

// Sew the faces (their edges are shared already; sewing closes what the
// face repair re-made) and close each shell into a solid.
bool FcBuilder::Sew() {
    BRepBuilderAPI_Sewing sew(mrOptions.mSewTolerance > 0.0 ? mrOptions.mSewTolerance : mTol);
    for (const auto& f : mFaces)
        sew.Add(f.first);
    sew.Perform();
    mSewed = sew.SewedShape();
    for (const auto& f : mFaces) {
        const TopoDS_Shape m = sew.IsModified(f.first) ? sew.Modified(f.first) : f.first;
        for (TopExp_Explorer ex(m, TopAbs_FACE); ex.More(); ex.Next())
            mGroupOfFace[ex.Current().TShape().get()] = f.second;
    }
    log::debug("fit_cad: sewing {} face(s): {} free, {} multiple, {} degenerated edge(s)",
               mFaces.size(), sew.NbFreeEdges(), sew.NbMultipleEdges(), sew.NbDegeneratedShapes());
    if (sew.NbFreeEdges() > 0 || sew.NbMultipleEdges() > 0) {
        BlameSewing(sew);
        return !AnyBad();
    }
    return true;
}

void FcBuilder::MakeSolids() {
    // Sewing hands back a lone face (a whole sphere or torus) as it is: give
    // it a shell of its own.
    std::vector<TopoDS_Shell> loose;
    for (TopExp_Explorer ex(mSewed, TopAbs_FACE, TopAbs_SHELL); ex.More(); ex.Next()) {
        TopoDS_Shell sh;
        mBuilder.MakeShell(sh);
        mBuilder.Add(sh, ex.Current());
        sh.Closed(BRep_Tool::IsClosed(sh));
        loose.push_back(sh);
    }
    for (const TopoDS_Shell& sh : loose) {
        ShapeFix_Solid sfs;
        const TopoDS_Solid s = sfs.SolidFromShell(sh);
        if (!s.IsNull())
            mSolids.push_back(s);
    }
    for (TopExp_Explorer ex(mSewed, TopAbs_SHELL); ex.More(); ex.Next()) {
        ShapeFix_Solid sfs;
        const TopoDS_Solid s = sfs.SolidFromShell(TopoDS::Shell(ex.Current()));
        if (!s.IsNull())
            mSolids.push_back(s);
    }
    if (mSolids.size() == 1) {
        mOut.mShape = mSolids.front();
    } else {
        TopoDS_Compound cmp;
        mBuilder.MakeCompound(cmp);
        for (const TopoDS_Solid& s : mSolids)
            mBuilder.Add(cmp, s);
        mOut.mShape = cmp;
    }
}

// Faces on one surface merge (a coplanar facet group into the analytic
// plane beside it, two patches of one cylinder) and collinear edges join:
// kept only when the solid stays valid with the same volume. A merged
// face takes an analytic group over a facet group.
void FcBuilder::Merge() {
    if (mrOptions.mMergeFaces && !mOut.mShape.IsNull()) {
        try {
            ShapeUpgrade_UnifySameDomain usd(mOut.mShape, Standard_True, Standard_True,
                                             Standard_False);
            usd.Build();
            const TopoDS_Shape shape = usd.Shape();
            GProp_GProps before, after;
            BRepGProp::VolumeProperties(mOut.mShape, before);
            BRepGProp::VolumeProperties(shape, after);
            const double v0 = std::fabs(before.Mass());
            if (!shape.IsNull() && BRepCheck_Analyzer(shape).IsValid() &&
                std::fabs(std::fabs(after.Mass()) - v0) <= 1e-6 * std::max(v0, 1e-300)) {
                const FcHandle<BRepTools_History> history = usd.History();
                auto take = [&](const TopoDS_Shape& rFace, std::int64_t G) {
                    auto ins = mMergedGroup.emplace(rFace.TShape().get(), G);
                    if (!ins.second && !IsAnalytic(ins.first->second) && IsAnalytic(G))
                        ins.first->second = G;
                };
                for (TopExp_Explorer ex(mOut.mShape, TopAbs_FACE); ex.More(); ex.Next()) {
                    const std::int64_t g = FaceGroup(ex.Current());
                    const TopTools_ListOfShape& mods = history->Modified(ex.Current());
                    if (mods.IsEmpty() && !history->IsRemoved(ex.Current()))
                        take(ex.Current(), g);
                    for (TopTools_ListOfShape::Iterator it(mods); it.More(); it.Next())
                        take(it.Value(), g);
                }
                mOut.mShape = shape;
                mMerged = true;
            }
        } catch (const Standard_Failure& rErr) {
            log::debug("fit_cad: merging faces on one surface failed: {}", rErr.GetMessageString());
        }
    }
}

// Per face, the group: by the face's own shape, else (a face a repair
// rebuilt) by the facet nearest a point inside it.
std::int64_t FcBuilder::NearestGroup(const TopoDS_Face& rFace) const {
    double u0 = 0.0, u1 = 0.0, v0 = 0.0, v1 = 0.0;
    BRepTools::UVBounds(rFace, u0, u1, v0, v1);
    const FcHandle<Geom_Surface> srf = BRep_Tool::Surface(rFace);
    if (srf.IsNull())
        return -1;
    const gp_Pnt at = srf->Value(0.5 * (u0 + u1), 0.5 * (v0 + v1));
    double best = std::numeric_limits<double>::infinity();
    std::int64_t g = -1;
    for (std::size_t f = 0; f < mNumFacets; ++f) {
        gp_XYZ c(0.0, 0.0, 0.0);
        for (std::int64_t k = mrFacets.mStart[f]; k < mrFacets.mStart[f + 1]; ++k)
            c += fc_point(mrXyz, mrFacets.mNodes[static_cast<std::size_t>(k)]).XYZ();
        c /= static_cast<double>(mrFacets.mStart[f + 1] - mrFacets.mStart[f]);
        const double d = (c - at.XYZ()).SquareModulus();
        if (d < best) {
            best = d;
            g = GroupOf(f);
        }
    }
    return g;
}

void FcBuilder::NameFaces() {
    for (TopExp_Explorer ex(mOut.mShape, TopAbs_FACE); ex.More(); ex.Next()) {
        const TopoDS_Face face = TopoDS::Face(ex.Current());
        mOut.mFaces.push_back(face);
        std::int64_t g = -1;
        if (mMerged) {
            auto it = mMergedGroup.find(face.TShape().get());
            g = it == mMergedGroup.end() ? -1 : it->second;
        } else {
            g = FaceGroup(face);
        }
        mOut.mFaceGroup.push_back(g >= 0 ? g : NearestGroup(face));
    }
}

void FcBuilder::Check() {
    BRepCheck_Analyzer check(mOut.mShape);
    mOut.mValid = check.IsValid() && !mSolids.empty();
    if (!mOut.mValid) {
        bool any = false;
        // A face can pass the check alone and fail it in the solid (its wires
        // unorientable there): ask the solid's own analysis first.
        auto fails = [&](const TopoDS_Face& rFace) {
            const FcHandle<BRepCheck_Result> res = check.Result(rFace);
            if (!res.IsNull())
                for (BRepCheck_ListIteratorOfListOfStatus it(res->Status()); it.More(); it.Next())
                    if (it.Value() != BRepCheck_NoError)
                        return true;
            return !BRepCheck_Analyzer(rFace).IsValid();
        };
        for (std::size_t i = 0; i < mOut.mFaces.size(); ++i) {
            const std::int64_t g = mOut.mFaceGroup[i];
            if (g < 0 || !fails(mOut.mFaces[i]))
                continue;
            log::debug("fit_cad: face {} fails the B-rep check (shape kind:status){}", i,
                       fc_check_report(mOut.mFaces[i]));
            if (IsAnalytic(g)) {
                MarkBad(g, FitCadDemotionReason::BRepCheckFailed, "its face fails the B-rep check");
            } else {
                // A coplanar group's polygon: its facets become faces of
                // their own, as the faceted writer writes them.
                for (std::size_t f = 0; f < mNumFacets; ++f)
                    if (mFlatGroup[f] == g)
                        mOut.mUnmerge.push_back(f);
            }
            any = true;
        }
        if (!mOut.mUnmerge.empty())
            return;
        if (!any)
            for (std::int64_t r = 0; r < mNumPatches; ++r)
                if (mrAnalytic[static_cast<std::size_t>(r)])
                    MarkBad(r, FitCadDemotionReason::BRepCheckFailed,
                            "the solid fails the B-rep check");
    }
}

bool FcBuilder::AnyBad() const {
    return std::any_of(mOut.mBadRow.begin(), mOut.mBadRow.end(),
                       [](std::uint8_t B) { return B != 0; });
}

// Build the solid. Every failure is recorded against the patch rows it
// touches in `mBadRow`, never thrown.
FcBuild FcBuilder::Build() {
    GroupFlatFacets();
    FindChains();
    PlaceVertices();
    MakeEdges();
    MakeFaces();
    MakeUnboundedFaces();
    if (AnyBad() || !mOut.mUnmerge.empty() || !Sew())
        return std::move(mOut);
    MakeSolids();
    Merge();
    NameFaces();
    Check();
    return std::move(mOut);
}

}  // namespace

// How far each face may lie from the skin: the tolerance, or further
// where the skin's own facets lie further from the fitted surface (a
// coarse tessellation's chords sag away from its cylinder by their
// sagitta, measured at each facet's centre and edge midpoints).
void FcRun::SetAllowances() {
    mAllowance.assign(mNumRows, mTol);
    for (std::size_t r = 0; r < mNumRows; ++r) {
        const FcPatch& p = mSkin.mPatches[r];
        if (!p.mAccepted || p.mType < 1 || p.mType > 5 ||
            static_cast<std::size_t>(r) >= mFacetsOf.size())
            continue;
        double sag = 0.0;
        for (std::size_t f : mFacetsOf[r]) {
            const std::int64_t b = mrFacets.mStart[f], n = mrFacets.mStart[f + 1] - b;
            double c[3] = {0.0, 0.0, 0.0};
            for (std::int64_t k = 0; k < n; ++k) {
                const double* a =
                    &mrFacets.mXyz[static_cast<std::size_t>(
                                       mrFacets.mNodes[static_cast<std::size_t>(b + k)]) *
                                   3];
                const double* e =
                    &mrFacets.mXyz[static_cast<std::size_t>(
                                       mrFacets.mNodes[static_cast<std::size_t>(b + (k + 1) % n)]) *
                                   3];
                const double mid[3] = {0.5 * (a[0] + e[0]), 0.5 * (a[1] + e[1]),
                                       0.5 * (a[2] + e[2])};
                sag =
                    std::max(sag, detail::primitive_point_distance(p.mType, p.mParams.data(), mid));
                for (int j = 0; j < 3; ++j)
                    c[j] += a[j] / static_cast<double>(n);
            }
            sag = std::max(sag, detail::primitive_point_distance(p.mType, p.mParams.data(), c));
        }
        if (std::isfinite(sag))
            mAllowance[r] = std::max(mTol, 1.05 * sag);
    }
    // An adaptive freeform face (outside the legacy mode) may lie as far from
    // its patch as the patch's own noise floor allows.
    for (std::size_t r = 0; r < mNumRows && r < mRowInfo.size(); ++r)
        if (mRowInfo[r].mAllowance > mTol)
            mAllowance[r] = mRowInfo[r].mAllowance;
}

// Freeform surfaces run on past their patches, so an edge with a
// neighbour just outside the fitted area is still an intersection; the
// extensions are intersected only where the surfaces themselves find no
// branch along a chain, and each face keeps its own surface.
void FcRun::ExtendSurfaces() {
    if (!mrOptions.mExtendSurfaces)
        return;
    for (std::size_t r = 0; r < mNumRows; ++r) {
        if (mSkin.mPatches[r].mType != kFitCadBsplineType || mSurfaces[r].IsNull() ||
            mFacetsOf[r].empty())
            continue;
        const FcHandle<Geom_BSplineSurface> bs =
            FcHandle<Geom_BSplineSurface>::DownCast(mSurfaces[r]);
        if (bs.IsNull())
            continue;
        double blo[3] = {std::numeric_limits<double>::infinity(),
                         std::numeric_limits<double>::infinity(),
                         std::numeric_limits<double>::infinity()};
        double bhi[3] = {-blo[0], -blo[1], -blo[2]};
        for (std::size_t f : mFacetsOf[r])
            for (std::int64_t k = mrFacets.mStart[f]; k < mrFacets.mStart[f + 1]; ++k) {
                const std::size_t a =
                    static_cast<std::size_t>(mrFacets.mNodes[static_cast<std::size_t>(k)]);
                for (int j = 0; j < 3; ++j) {
                    blo[j] = std::min(blo[j], mrFacets.mXyz[a * 3 + static_cast<std::size_t>(j)]);
                    bhi[j] = std::max(bhi[j], mrFacets.mXyz[a * 3 + static_cast<std::size_t>(j)]);
                }
            }
        const double len = 0.1 * std::sqrt((bhi[0] - blo[0]) * (bhi[0] - blo[0]) +
                                           (bhi[1] - blo[1]) * (bhi[1] - blo[1]) +
                                           (bhi[2] - blo[2]) * (bhi[2] - blo[2]));
        if (!(len > 0.0))
            continue;
        try {
            FcHandle<Geom_BoundedSurface> ext = FcHandle<Geom_BoundedSurface>::DownCast(bs->Copy());
            for (const bool in_u : {true, false}) {
                if (in_u ? (bs->IsUPeriodic() || bs->IsUClosed())
                         : (bs->IsVPeriodic() || bs->IsVClosed()))
                    continue;
                for (const bool after : {true, false})
                    GeomLib::ExtendSurfByLength(ext, len, 1, in_u, after);
            }
            if (!ext.IsNull()) {
                mExtended.resize(mNumRows);
                mExtended[r] = ext;
            }
        } catch (const Standard_Failure& rErr) {
            log::debug("fit_cad: patch {}'s B-spline surface could not be extended: {}",
                       mSkin.mPatches[r].mLabel, rErr.GetMessageString());
        }
    }
}

// One build; a kernel exception blames every analytic row.
void FcRun::BuildOnce() {
    try {
        mBuild = FcBuilder({mSkin, mSurfaces, mAnalytic, mNoMerge, mrOptions, mTol,
                            mExtended.empty() ? nullptr : &mExtended,
                            mNetworkCurves.empty() ? nullptr : &mNetworkCurves, &mNetworkRow})
                     .Build();
    } catch (const Standard_Failure& rErr) {
        mBuild = FcBuild{};
        mBuild.mBadRow.assign(mNumRows, 0);
        for (std::size_t r = 0; r < mNumRows; ++r)
            mBuild.mBadRow[r] =
                mAnalytic[r] ? static_cast<std::uint8_t>(FitCadDemotionReason::Other) : 0;
        log::debug("fit_cad: OpenCASCADE failed building the solid: {}", rErr.GetMessageString());
    }
}

// Rows whose face does not mesh, or lies further from the skin than allowed.
void FcRun::CheckFacesAgainstSkin() {
    if (!mTri.mComplete) {
        for (std::size_t i = 0; i < mBuild.mFaces.size(); ++i) {
            TopLoc_Location loc;
            const std::int64_t g = mBuild.mFaceGroup[i];
            if (BRep_Tool::Triangulation(mBuild.mFaces[i], loc).IsNull() && g >= 0 &&
                g < static_cast<std::int64_t>(mNumRows)) {
                log::debug("fit_cad: demoting patch {}: its face does not mesh",
                           mSkin.mPatches[static_cast<std::size_t>(g)].mLabel);
                mBuild.mBadRow[static_cast<std::size_t>(g)] =
                    static_cast<std::uint8_t>(FitCadDemotionReason::KernelMeshCoarse);
            }
        }
    }
    const std::vector<double> to_skin = fc_unsigned_distances(mSkinMesh, mTri.mXyz);
    for (std::size_t t = 0; t < mTri.mFace.size(); ++t) {
        const std::int64_t g = mBuild.mFaceGroup[static_cast<std::size_t>(mTri.mFace[t])];
        if (g < 0 || g >= static_cast<std::int64_t>(mNumRows))
            continue;
        for (int k = 0; k < 3; ++k) {
            const double d =
                to_skin[static_cast<std::size_t>(mTri.mTri[t * 3 + static_cast<std::size_t>(k)])];
            if (d > mAllowance[static_cast<std::size_t>(g)] &&
                !mBuild.mBadRow[static_cast<std::size_t>(g)]) {
                const auto v =
                    static_cast<std::size_t>(mTri.mTri[t * 3 + static_cast<std::size_t>(k)]);
                log::debug(
                    "fit_cad: demoting patch {}: its face lies {} from the "
                    "skin, at ({}, {}, {})",
                    mSkin.mPatches[static_cast<std::size_t>(g)].mLabel, d, mTri.mXyz[v * 3],
                    mTri.mXyz[v * 3 + 1], mTri.mXyz[v * 3 + 2]);
                mBuild.mBadRow[static_cast<std::size_t>(g)] =
                    static_cast<std::uint8_t>(FitCadDemotionReason::HausdorffExceeded);
            }
        }
    }
}

// Rows whose patch lies further from the solid than allowed.
void FcRun::CheckSkinAgainstFaces() {
    const Mesh solid = fc_triangle_mesh(mTri.mXyz, mTri.mTri);
    const std::vector<double> to_solid = fc_unsigned_distances(solid, mrFacets.mXyz);
    for (std::size_t f = 0; f < mNumFacets; ++f) {
        const std::int64_t r = mSkin.mRow[f];
        if (r < 0 || !mAnalytic[static_cast<std::size_t>(r)])
            continue;
        for (std::int64_t k = mrFacets.mStart[f]; k < mrFacets.mStart[f + 1]; ++k) {
            const double d =
                to_solid[static_cast<std::size_t>(mrFacets.mNodes[static_cast<std::size_t>(k)])];
            const double limit = static_cast<std::size_t>(r) < mRowInfo.size() &&
                                         mRowInfo[static_cast<std::size_t>(r)].mAllowance > mTol
                                     ? mAllowance[static_cast<std::size_t>(r)]
                                     : mTol;
            if (d > limit && !mBuild.mBadRow[static_cast<std::size_t>(r)]) {
                const gp_Pnt at =
                    fc_point(mrFacets.mXyz, mrFacets.mNodes[static_cast<std::size_t>(k)]);
                log::debug(
                    "fit_cad: demoting patch {}: the skin lies {} from it, "
                    "at ({}, {}, {})",
                    mSkin.mPatches[static_cast<std::size_t>(r)].mLabel, d, at.X(), at.Y(), at.Z());
                mBuild.mBadRow[static_cast<std::size_t>(r)] =
                    static_cast<std::uint8_t>(FitCadDemotionReason::HausdorffExceeded);
            }
        }
    }
}

// The rows a failed round demotes; `Widen` takes the neighbours along.
std::vector<std::uint8_t> FcRun::RowsToDrop(bool Widen) const {
    std::vector<std::uint8_t> drop(mBuild.mBadRow.begin(), mBuild.mBadRow.end());
    if (Widen)
        for (const auto& kv : mSkin.mEdgeFacets) {
            const std::int64_t ra = mSkin.mRow[static_cast<std::size_t>(kv.second[0])];
            const std::int64_t rb = mSkin.mRow[static_cast<std::size_t>(kv.second[1])];
            if (ra < 0 || rb < 0 || ra == rb)
                continue;
            // A neighbour taken along keeps its own reason, if it has one.
            constexpr auto kOther = static_cast<std::uint8_t>(FitCadDemotionReason::Other);
            if (mBuild.mBadRow[static_cast<std::size_t>(ra)] && !drop[static_cast<std::size_t>(rb)])
                drop[static_cast<std::size_t>(rb)] = kOther;
            if (mBuild.mBadRow[static_cast<std::size_t>(rb)] && !drop[static_cast<std::size_t>(ra)])
                drop[static_cast<std::size_t>(ra)] = kOther;
        }
    // In the freeform modes, a failing round that involves one of their
    // faces demotes only those first: an analytic neighbour failing with
    // it (on an edge or a sliver they share) usually stands once the
    // freeform face is facets, as it would have in the legacy mode.
    if (mrOptions.mFreeformMode != FitCadFreeformMode::Legacy && !Widen) {
        const auto freeform = [&](std::size_t R) {
            return R < mFeature.size() && (mFeature[R] & (kFcAdaptive | kFcGeneral)) != 0;
        };
        bool any_freeform = false;
        for (std::size_t r = 0; r < mNumRows; ++r)
            any_freeform = any_freeform || (drop[r] && mAnalytic[r] && freeform(r));
        if (any_freeform)
            for (std::size_t r = 0; r < mNumRows; ++r)
                if (!freeform(r))
                    drop[r] = 0;
    }
    return drop;
}

// Outside the legacy mode (v17.12.0), an adaptive face the checks
// demote climbs one more rung before it is facets: under `auto` the
// patch network of its region, then (and in the other modes) its
// halves, each fitted in turn, down to the tile depth. Such a round
// is not a demotion round: each rung is climbed once per row.
// True when it added rows.
bool FcRun::Escalate(const std::vector<std::size_t>& rRows) {
    ++mEscalationRounds;
    const std::size_t before = mSkin.mPatches.size();
    std::vector<std::size_t> halve;
    std::vector<std::size_t> fresh;
    if (mrOptions.mFreeformMode == FitCadFreeformMode::Auto)
        for (std::size_t r : rRows)
            if (!mNetworkTried[r]) {
                mNetworkTried[r] = 1;
                fresh.push_back(r);
            }
    std::vector<std::size_t> missed;
    if (!fresh.empty())
        missed = RunNetwork(fresh, true);
    for (std::size_t r : rRows)
        if (!mFacetsOf[r].empty())
            halve.push_back(r);
    const std::size_t networked = mSkin.mPatches.size();
    for (std::size_t r : halve)
        HalveAndRefit(r);
    for (std::size_t r : missed)
        RefitOrHalve(r);
    mNumRows = mSkin.mPatches.size();
    mAllowance.resize(mNumRows, mTol);
    for (std::size_t r = before; r < mNumRows; ++r)
        if (r < mRowInfo.size() && mRowInfo[r].mAllowance > mTol)
            mAllowance[r] = mRowInfo[r].mAllowance;
    mFeature.resize(mNumRows, 0);
    mNetworkRow.resize(mNumRows, 0);
    mNetworkTried.resize(mNumRows, 1);
    if (mNumRows <= before)
        return false;
    log::debug(
        "fit_cad: {} demoted adaptive face(s) rebuilt as {} network row(s) and {} "
        "half(s)",
        rRows.size(), networked - before, mNumRows - networked);
    return true;
}

// Build, check, demote and rebuild.
void FcRun::BuildAndDemote() {
    mNoMerge.assign(mNumFacets, 0);
    for (std::int64_t round = 0;; ++round) {
        bool any = false;
        for (std::uint8_t a : mAnalytic)
            any = any || a;
        BuildOnce();
        bool bad = false;
        for (std::uint8_t b : mBuild.mBadRow)
            bad = bad || b;
        if (!mBuild.mUnmerge.empty()) {
            // Rebuild with those coplanar groups split into their facets;
            // not a demotion round, and it ends as each pass splits a group.
            bool split = false;
            for (std::size_t f : mBuild.mUnmerge) {
                split = split || !mNoMerge[f];
                mNoMerge[f] = 1;
            }
            if (split) {
                --round;
                continue;
            }
        }
        if (!bad && !mBuild.mShape.IsNull()) {
            BRepMesh_IncrementalMesh mesher(mBuild.mShape, mDeflection, Standard_False, 0.5,
                                            Standard_False);
            mTri = fc_triangulate(mBuild.mFaces);
            if (any) {
                CheckFacesAgainstSkin();
                if (!mTri.mTri.empty())
                    CheckSkinAgainstFaces();
                for (std::uint8_t b : mBuild.mBadRow)
                    bad = bad || b;
            }
        }
        if (!bad || !any)
            break;
        // Each round demotes at least one patch, so the loop ends. Past
        // `max_demotion_rounds` a failing patch takes its analytic neighbours
        // with it, which converges faster than one at a time and still keeps
        // the faces far from any failure.
        const bool widen = round >= mrOptions.mMaxDemotionRounds;
        const std::vector<std::uint8_t> drop = RowsToDrop(widen);
        std::vector<std::size_t> escalate;
        for (std::size_t r = 0; r < mNumRows; ++r)
            if (drop[r] && mAnalytic[r]) {
                mAnalytic[r] = 0;
                fc_row(mRowInfo, r).mReason = drop[r];
                if ((mFeature[r] & kFcAdaptive) != 0 && !mNetworkRow[r])
                    escalate.push_back(r);
            }
        if (mrOptions.mFreeform && mrOptions.mFreeformMode != FitCadFreeformMode::Legacy &&
            !escalate.empty() && mEscalationRounds < mrOptions.mMaxDemotionRounds &&
            Escalate(escalate))
            --round;
    }
    if (mBuild.mShape.IsNull())
        throw std::runtime_error(std::string(kFcPrefix) +
                                 "OpenCASCADE could not build even the faceted solid");
}

}  // namespace meshioplusplus::detail::fco_detail

#endif  // MESHIOPLUSPLUS_HAS_OCCT
