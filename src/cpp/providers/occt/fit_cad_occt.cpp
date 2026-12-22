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

// The OpenCASCADE backend of fit_cad, moved out of operations/fit_cad.cpp so a
// split build can compile it into the meshioplusplus-occt add-on. It reaches
// the core's native helpers through detail/fit_cad_native.hpp.
#ifdef MESHIOPLUSPLUS_HAS_OCCT

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/detail/cell_index.hpp"
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/detail/surface_distance.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/ndarray.hpp"
#include "meshioplusplus/operations/fit_cad.hpp"
#include "meshioplusplus/operations/hausdorff.hpp"
#include "meshioplusplus/operations/refine_patches.hpp"
#include "meshioplusplus/operations/sdf.hpp"
#include "meshioplusplus/providers.hpp"

// Project includes (private, not installed)
#include "detail/closed_facets.hpp"
#include "detail/fit_cad_native.hpp"
#include "detail/library_lock.hpp"
#include "detail/patch_flatten.hpp"
#include "fit_cad_occt_internal.hpp"
#include "occt_brep.hpp"

// External includes (OpenCASCADE)
#include <BRepCheck_Analyzer.hxx>
#include <BRepGProp.hxx>
#include <BRep_Tool.hxx>
#include <GProp_GProps.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_Curve.hxx>
#include <Geom_Surface.hxx>
#include <Message.hxx>
#include <Message_Messenger.hxx>
#include <Poly_Triangulation.hxx>
#include <Standard_Failure.hxx>
#include <TColgp_Array1OfPnt.hxx>
#include <TColgp_Array2OfPnt.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopLoc_Location.hxx>
#include <TopTools_IndexedDataMapOfShapeListOfShape.hxx>
#include <TopTools_ListOfShape.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <gp_Pnt.hxx>

namespace meshioplusplus::detail::fco_detail {

namespace {

// The OpenCASCADE messenger prints transfer statistics to stdout; a library
// must not, so its printers are detached for the duration of the call.
class FcQuietMessenger {
public:
    FcQuietMessenger() : mMessenger(Message::DefaultMessenger()) {
        if (!mMessenger.IsNull()) {
            mSaved = mMessenger->Printers();
            mMessenger->ChangePrinters().Clear();
        }
    }
    FcQuietMessenger(const FcQuietMessenger&) = delete;
    FcQuietMessenger& operator=(const FcQuietMessenger&) = delete;
    ~FcQuietMessenger() {
        if (!mMessenger.IsNull())
            mMessenger->ChangePrinters() = mSaved;
    }

private:
    FcHandle<Message_Messenger> mMessenger;
    detail::OcctPrinters mSaved;
};

// The two-sided distance between each face's re-mesh and the skin: from the
// re-mesh's vertices and triangle centres to the skin, and from the skin's
// vertices and triangle centres to the solid, each skin sample charged to the
// face of the triangle nearest it. Field data `fit_cad:face_hausdorff` (per
// face: solid to skin, skin to solid) and `fit_cad:face_rms`, and the global
// maximum and root mean square on @p rResult.
void fc_face_deviation(const std::vector<double>& rSkinXyz,
                       const std::vector<std::int64_t>& rSkinTri, const FcTriangulation& rTri,
                       std::size_t NumFaces, FitCadResult& rResult) {
    SurfaceDistanceOptions opt;
    opt.mSign = SdfSign::Unsigned;
    opt.mWatertightCheck = SdfWatertightCheck::Off;
    // Every vertex, then every triangle's centre.
    auto samples = [](const std::vector<double>& rXyz, const std::vector<std::int64_t>& rTris) {
        std::vector<detail::Vec3> pts(rXyz.size() / 3);
        for (std::size_t i = 0; i < pts.size(); ++i)
            pts[i] = {rXyz[i * 3], rXyz[i * 3 + 1], rXyz[i * 3 + 2]};
        for (std::size_t t = 0; t + 2 < rTris.size(); t += 3) {
            detail::Vec3 c{0.0, 0.0, 0.0};
            for (std::size_t k = 0; k < 3; ++k)
                for (std::size_t j = 0; j < 3; ++j)
                    c[j] += rXyz[static_cast<std::size_t>(rTris[t + k]) * 3 + j] / 3.0;
            pts.push_back(c);
        }
        return pts;
    };
    auto hits_on = [&](const std::vector<double>& rToXyz, const std::vector<std::int64_t>& rToTri,
                       const std::vector<detail::Vec3>& rPts) {
        const Mesh to = fc_triangle_mesh(rToXyz, rToTri);
        const detail::TriangleSoup soup = detail::build_triangle_soup(to, "");
        const detail::DistanceQuery q = detail::build_distance_query(soup, opt);
        return detail::query_distances(q, rPts, opt);
    };
    std::vector<double> hmax(NumFaces * 2, 0.0), sq(NumFaces, 0.0);
    std::vector<std::size_t> cnt(NumFaces, 0);
    double gmax = 0.0, gsq = 0.0;
    std::size_t gcnt = 0;
    auto add = [&](std::int64_t Face, std::size_t Side, double D) {
        if (Face < 0 || static_cast<std::size_t>(Face) >= NumFaces || !std::isfinite(D))
            return;
        const std::size_t f = static_cast<std::size_t>(Face);
        hmax[f * 2 + Side] = std::max(hmax[f * 2 + Side], D);
        sq[f] += D * D;
        ++cnt[f];
        gmax = std::max(gmax, D);
        gsq += D * D;
        ++gcnt;
    };
    const std::size_t nv = rTri.mXyz.size() / 3, nt = rTri.mFace.size();
    // The solid against the skin; a vertex is charged to its first triangle's face.
    {
        const std::vector<detail::DistanceHit> hits =
            hits_on(rSkinXyz, rSkinTri, samples(rTri.mXyz, rTri.mTri));
        std::vector<std::int64_t> face_of(nv, -1);
        for (std::size_t t = 0; t < nt; ++t)
            for (std::size_t k = 0; k < 3; ++k) {
                const std::size_t v = static_cast<std::size_t>(rTri.mTri[t * 3 + k]);
                if (face_of[v] < 0)
                    face_of[v] = rTri.mFace[t];
            }
        for (std::size_t i = 0; i < nv; ++i)
            add(face_of[i], 0, std::fabs(hits[i].mSignedDistance));
        for (std::size_t t = 0; t < nt; ++t)
            add(rTri.mFace[t], 0, std::fabs(hits[nv + t].mSignedDistance));
    }
    // The skin against the solid, each sample charged to its nearest triangle's face.
    {
        const std::vector<detail::DistanceHit> hits =
            hits_on(rTri.mXyz, rTri.mTri, samples(rSkinXyz, rSkinTri));
        for (const detail::DistanceHit& h : hits)
            if (h.mSourceCell >= 0 && static_cast<std::size_t>(h.mSourceCell) < nt)
                add(rTri.mFace[static_cast<std::size_t>(h.mSourceCell)], 1,
                    std::fabs(h.mSignedDistance));
    }
    NDArray fh = NDArray::Uninit(DType::Float64, {NumFaces, 2});
    NDArray fr = NDArray::Uninit(DType::Float64, {NumFaces});
    for (std::size_t f = 0; f < NumFaces; ++f) {
        fh.As<double>()[f * 2] = hmax[f * 2];
        fh.As<double>()[f * 2 + 1] = hmax[f * 2 + 1];
        fr.As<double>()[f] = cnt[f] > 0 ? std::sqrt(sq[f] / static_cast<double>(cnt[f]))
                                        : std::numeric_limits<double>::quiet_NaN();
    }
    rResult.mMesh.AddFieldData(kFitCadFaceHausdorffName, std::move(fh));
    rResult.mMesh.AddFieldData(kFitCadFaceRmsName, std::move(fr));
    rResult.mHausdorffMax = gmax;
    rResult.mHausdorffRms = gcnt > 0 ? std::sqrt(gsq / static_cast<double>(gcnt))
                                     : std::numeric_limits<double>::quiet_NaN();
}

// The solid as STEP: occt_brep's writer, under fit_cad's product name.
void fc_write_step(const TopoDS_Shape& rShape, const std::string& rPath) {
    detail::occt_write_step(rShape, rPath, "meshio++ fit_cad", kFcPrefix);
}

// Refuse the options no build can honour.
void fc_check_options(const FitCadOptions& rOptions) {
    if (std::isnan(rOptions.mTolerance) || std::isinf(rOptions.mTolerance))
        throw std::invalid_argument(std::string(kFcPrefix) + "tolerance must be finite");
    if (std::isnan(rOptions.mMeshDeflection) || std::isinf(rOptions.mMeshDeflection))
        throw std::invalid_argument(std::string(kFcPrefix) + "mesh_deflection must be finite");
    if ((rOptions.mTypes & ~kFitAllTypes) != 0)
        throw std::invalid_argument(std::string(kFcPrefix) +
                                    "types may name only plane, sphere, cylinder, cone and torus");
    if (rOptions.mMaxDemotionRounds < 0)
        throw std::invalid_argument(std::string(kFcPrefix) + "max_demotion_rounds must be >= 0");
    if (rOptions.mFreeformDegree < 3 || rOptions.mFreeformDegree > 8)
        throw std::invalid_argument(std::string(kFcPrefix) + "freeform_degree must be 3 to 8");
    if (rOptions.mFreeformMaxControl < 4 || rOptions.mFreeformMaxControl > 1024)
        throw std::invalid_argument(std::string(kFcPrefix) +
                                    "freeform_max_control must be 4 to 1024");
}

}  // namespace

FcTriangulation fc_triangulate(const std::vector<TopoDS_Face>& rFaces) {
    FcTriangulation out;
    detail::OcctNodeIds id;
    for (std::size_t fi = 0; fi < rFaces.size(); ++fi) {
        const TopoDS_Face& face = rFaces[fi];
        TopLoc_Location loc;
        const FcHandle<Poly_Triangulation> tri = BRep_Tool::Triangulation(face, loc);
        if (tri.IsNull()) {
            out.mComplete = false;
            continue;
        }
        const std::vector<std::int64_t> local =
            detail::occt_weld_nodes(*tri, loc.Transformation(), id, out.mXyz);
        const bool reversed = face.Orientation() == TopAbs_REVERSED;
        detail::occt_welded_triangles(
            *tri, reversed, local,
            [&](std::int64_t ia, std::int64_t ib, std::int64_t ic, int, int, int) {
                out.mTri.insert(out.mTri.end(), {ia, ib, ic});
                out.mFace.push_back(static_cast<std::int64_t>(fi));
            });
    }
    return out;
}

Mesh fc_triangle_mesh(const std::vector<double>& rXyz, const std::vector<std::int64_t>& rTri) {
    Mesh m;
    const std::size_t np = rXyz.size() / 3, nt = rTri.size() / 3;
    NDArray pts = NDArray::Uninit(DType::Float64, {np, 3});
    std::copy(rXyz.begin(), rXyz.end(), pts.As<double>());
    NDArray conn = NDArray::Uninit(DType::Int64, {nt, 3});
    std::copy(rTri.begin(), rTri.end(), conn.As<std::int64_t>());
    m.AssignPoints(std::move(pts));
    m.AddCellBlock("triangle", std::move(conn));
    return m;
}

std::vector<double> fc_unsigned_distances(const Mesh& rTo, const std::vector<double>& rXyz) {
    const detail::TriangleSoup soup = detail::build_triangle_soup(rTo, "");
    SurfaceDistanceOptions opt;
    opt.mSign = SdfSign::Unsigned;
    opt.mWatertightCheck = SdfWatertightCheck::Off;
    const detail::DistanceQuery q = detail::build_distance_query(soup, opt);
    std::vector<detail::Vec3> pts(rXyz.size() / 3);
    for (std::size_t i = 0; i < pts.size(); ++i)
        pts[i] = {rXyz[i * 3], rXyz[i * 3 + 1], rXyz[i * 3 + 2]};
    const std::vector<detail::DistanceHit> hits = detail::query_distances(q, pts, opt);
    std::vector<double> d(hits.size());
    for (std::size_t i = 0; i < hits.size(); ++i)
        d[i] = std::fabs(hits[i].mSignedDistance);
    return d;
}

// Whether every shell of @p rShape is closed: no edge borders one face only
// (a seam, used twice by its face, counts as closed).
bool fc_closed(const TopoDS_Shape& rShape) {
    if (rShape.IsNull())
        return false;
    bool any = false;
    for (TopExp_Explorer sh(rShape, TopAbs_SHELL); sh.More(); sh.Next()) {
        any = true;
        TopTools_IndexedDataMapOfShapeListOfShape faces_of;
        TopExp::MapShapesAndAncestors(sh.Current(), TopAbs_EDGE, TopAbs_FACE, faces_of);
        for (int i = 1; i <= faces_of.Extent(); ++i) {
            const TopoDS_Edge& e = TopoDS::Edge(faces_of.FindKey(i));
            if (BRep_Tool::Degenerated(e))
                continue;
            const TopTools_ListOfShape& fl = faces_of.FindFromIndex(i);
            if (fl.Extent() >= 2)
                continue;
            if (fl.Extent() == 1 && BRep_Tool::IsClosed(e, TopoDS::Face(fl.First())))
                continue;
            return false;
        }
    }
    return any;
}

FcKnots fc_occt_knots(const std::vector<double>& rFull) {
    std::vector<double> kv;
    std::vector<int> mv;
    for (double k : rFull) {
        if (!kv.empty() && k == kv.back()) {
            ++mv.back();
        } else {
            kv.push_back(k);
            mv.push_back(1);
        }
    }
    FcKnots out(static_cast<int>(kv.size()));
    for (std::size_t i = 0; i < kv.size(); ++i) {
        out.mKnots.SetValue(static_cast<int>(i) + 1, kv[i]);
        out.mMults.SetValue(static_cast<int>(i) + 1, mv[i]);
    }
    return out;
}

// A detail::BsplineSurface as OpenCASCADE's, its full clamped knot vectors as
// distinct knots and multiplicities.
FcHandle<Geom_Surface> fc_occt_bspline(const detail::BsplineSurface& rS) {
    TColgp_Array2OfPnt poles(1, static_cast<int>(rS.mNu), 1, static_cast<int>(rS.mNv));
    for (std::size_t j = 0; j < rS.mNv; ++j)
        for (std::size_t i = 0; i < rS.mNu; ++i) {
            const double* p = &rS.mPoles[3 * (i + rS.mNu * j)];
            poles.SetValue(static_cast<int>(i) + 1, static_cast<int>(j) + 1,
                           gp_Pnt(p[0], p[1], p[2]));
        }
    const FcKnots u = fc_occt_knots(rS.mKnotsU);
    const FcKnots v = fc_occt_knots(rS.mKnotsV);
    return new Geom_BSplineSurface(poles, u.mKnots, v.mKnots, u.mMults, v.mMults, rS.mDegreeU,
                                   rS.mDegreeV);
}

// A detail::BsplineCurve as OpenCASCADE's, likewise.
FcHandle<Geom_Curve> fc_occt_bspline_curve(const detail::BsplineCurve& rC) {
    const int n = static_cast<int>(rC.mPoles.size());
    TColgp_Array1OfPnt poles(1, n);
    for (int i = 0; i < n; ++i) {
        const detail::PatchVec& q = rC.mPoles[static_cast<std::size_t>(i)];
        poles.SetValue(i + 1, gp_Pnt(q[0], q[1], q[2]));
    }
    const FcKnots k = fc_occt_knots(rC.mKnots);
    return new Geom_BSplineCurve(poles, k.mKnots, k.mMults, rC.mDegree);
}

// `rInfo[R]`, grown to hold it (split pieces append rows).
FcRowInfo& fc_row(std::vector<FcRowInfo>& rInfo, std::size_t R) {
    if (R >= rInfo.size())
        rInfo.resize(R + 1);
    return rInfo[R];
}

// The skin read in: its facets, labels, fit table, edges and measures.
FcRun::FcRun(const Mesh& rWork, const FitCadOptions& rOptions)
    : mpWork(&rWork), mrOptions(rOptions), mrFacets(mSkin.mFacets) {
    mSkin.mFacets = detail::closed_facets(rWork, kFcPrefix);
    mNumFacets = mrFacets.NumFacets();
    if (mNumFacets == 0)
        throw std::invalid_argument(std::string(kFcPrefix) + "no surface facets");
    if (mrFacets.mNumSkipped > 0)
        log::warn("fit_cad: {} cell(s) that are not surface facets (lines, vertices) are ignored",
                  mrFacets.mNumSkipped);
    ReadFitTable();
    LabelFacets();
    LinkFacets();
    MeasureSkin();
    SetTolerance();
}

// The fit table, and the first label a split patch may take.
void FcRun::ReadFitTable() {
    for (const char* name :
         {"fit:patch_id", "fit:patch_type", "fit:patch_params", "fit:patch_tolerance"})
        if (!mpWork->HasFieldData(name))
            throw std::invalid_argument(std::string(kFcPrefix) + "no field data named '" + name +
                                        "' (run fit_primitives first)");
    const NDArray& ids = mpWork->FieldData("fit:patch_id");
    const NDArray& types = mpWork->FieldData("fit:patch_type");
    const NDArray& params = mpWork->FieldData("fit:patch_params");
    const NDArray& tols = mpWork->FieldData("fit:patch_tolerance");
    // `mNumRows` grows when patches are split; `mNumInputPatches` stays.
    mNumRows = ids.Size();
    mNumInputPatches = mNumRows;
    if (types.Size() != mNumRows || tols.Size() != mNumRows ||
        params.Size() != mNumRows * kFcParams)
        throw std::invalid_argument(std::string(kFcPrefix) +
                                    "the fit:patch_* arrays disagree on the number of patches");
    // After `refine_patches`, its verdict stands: a patch it found no
    // primitive for within the tolerance (a freeform or facets proxy) is
    // unexplained here too, even when `fit_primitives`, by its own measure,
    // accepts one (a torus's inner side for a saddle, say).
    const std::unordered_map<std::int64_t, std::int64_t> refine_proxy =
        detail::native_refine_proxy(*mpWork);
    mSkin.mPatches.resize(mNumRows);
    for (std::size_t r = 0; r < mNumRows; ++r) {
        FcPatch& p = mSkin.mPatches[r];
        p.mLabel = detail::read_int(ids, r);
        p.mType = static_cast<std::int32_t>(detail::read_int(types, r));
        const auto verdict = refine_proxy.find(p.mLabel);
        if (verdict != refine_proxy.end() &&
            (verdict->second == static_cast<std::int64_t>(RefineProxy::Facets) ||
             verdict->second == static_cast<std::int64_t>(RefineProxy::Freeform)))
            p.mType = 0;
        bool finite = true;
        for (std::size_t k = 0; k < kFcParams; ++k) {
            p.mParams[k] = detail::read_double(params, r * kFcParams + k);
            finite = finite && std::isfinite(p.mParams[k]);
        }
        p.mTolerance = detail::read_double(tols, r);
        p.mAccepted = p.mType >= 1 && p.mType <= 5 && finite &&
                      (mrOptions.mTypes & (1u << static_cast<unsigned>(p.mType))) != 0;
        mRowOf.emplace(p.mLabel, static_cast<std::int64_t>(r));
        mNextLabel = std::max(mNextLabel, p.mLabel + 1);
    }
}

// Each facet's patch row.
void FcRun::LabelFacets() {
    const std::vector<std::int64_t> bases = detail::block_bases(*mpWork);
    std::vector<std::int64_t> label(static_cast<std::size_t>(detail::total_cells(bases)), -1);
    for (std::size_t b = 0; b < mpWork->NumCellBlocks(); ++b) {
        const NDArray& a = mpWork->CellData("segment:patch", b);
        const std::size_t nc = mpWork->Cells(b).NumCells();
        if (a.Size() != nc)
            throw std::invalid_argument(std::string(kFcPrefix) +
                                        "cell data 'segment:patch' must hold one label per cell");
        for (std::size_t c = 0; c < nc; ++c)
            label[static_cast<std::size_t>(bases[b]) + c] = detail::read_int(a, c);
    }
    mSkin.mRow.assign(mNumFacets, -1);
    for (std::size_t f = 0; f < mNumFacets; ++f) {
        auto it = mRowOf.find(label[static_cast<std::size_t>(mrFacets.mCell[f])]);
        if (it != mRowOf.end())
            mSkin.mRow[f] = it->second;
    }
}

// Edges and pieces.
void FcRun::LinkFacets() {
    std::vector<std::size_t> parent(mNumFacets);
    std::iota(parent.begin(), parent.end(), std::size_t{0});
    auto find = [&](std::size_t X) {
        while (parent[X] != X) {
            parent[X] = parent[parent[X]];
            X = parent[X];
        }
        return X;
    };
    mSkin.mEdgeFacets.reserve(mrFacets.mNodes.size());
    for (std::size_t f = 0; f < mNumFacets; ++f) {
        const std::int64_t b = mrFacets.mStart[f], s = mrFacets.mStart[f + 1] - b;
        for (std::int64_t k = 0; k < s; ++k) {
            const std::int64_t u = mrFacets.mNodes[static_cast<std::size_t>(b + k)];
            const std::int64_t v = mrFacets.mNodes[static_cast<std::size_t>(b + (k + 1) % s)];
            auto ins = mSkin.mEdgeFacets.emplace(std::make_pair(std::min(u, v), std::max(u, v)),
                                                 std::array<std::int64_t, 2>{-1, -1});
            ins.first->second[u < v ? 0 : 1] = static_cast<std::int64_t>(f);
            const std::int64_t other = ins.first->second[u < v ? 1 : 0];
            if (other >= 0) {
                const std::size_t ra = find(f), rb = find(static_cast<std::size_t>(other));
                if (ra != rb)
                    parent[std::max(ra, rb)] = std::min(ra, rb);
            }
        }
    }
    mSkin.mPiece.assign(mNumFacets, 0);
    std::vector<std::size_t> roots;
    for (std::size_t f = 0; f < mNumFacets; ++f) {
        const std::size_t r = find(f);
        if (r == f)
            roots.push_back(f);
        mSkin.mPiece[f] = static_cast<std::size_t>(std::lower_bound(roots.begin(), roots.end(), r) -
                                                   roots.begin());
    }
    mSkin.mNumPieces = roots.size();
}

// Scale, skin volume and the skin as triangles.
void FcRun::MeasureSkin() {
    double lo[3] = {std::numeric_limits<double>::infinity(),
                    std::numeric_limits<double>::infinity(),
                    std::numeric_limits<double>::infinity()};
    double hi[3] = {-lo[0], -lo[1], -lo[2]};
    mPieceVolume.assign(mSkin.mNumPieces, 0.0);
    for (std::size_t f = 0; f < mNumFacets; ++f) {
        const std::int64_t b = mrFacets.mStart[f], s = mrFacets.mStart[f + 1] - b;
        for (std::int64_t k = 0; k < s; ++k) {
            const std::size_t v =
                static_cast<std::size_t>(mrFacets.mNodes[static_cast<std::size_t>(b + k)]);
            for (int j = 0; j < 3; ++j) {
                lo[j] = std::min(lo[j], mrFacets.mXyz[v * 3 + static_cast<std::size_t>(j)]);
                hi[j] = std::max(hi[j], mrFacets.mXyz[v * 3 + static_cast<std::size_t>(j)]);
            }
        }
        const std::int64_t a0 = mrFacets.mNodes[static_cast<std::size_t>(b)];
        const gp_Pnt p0 = fc_point(mrFacets.mXyz, a0);
        for (std::int64_t k = 1; k + 1 < s; ++k) {
            const std::int64_t a1 = mrFacets.mNodes[static_cast<std::size_t>(b + k)];
            const std::int64_t a2 = mrFacets.mNodes[static_cast<std::size_t>(b + k + 1)];
            mSkinTri.insert(mSkinTri.end(), {a0, a1, a2});
            const gp_Pnt p1 = fc_point(mrFacets.mXyz, a1), p2 = fc_point(mrFacets.mXyz, a2);
            mPieceVolume[mSkin.mPiece[f]] +=
                gp_Vec(p0.XYZ()).Dot(gp_Vec(p1.XYZ()).Crossed(gp_Vec(p2.XYZ()))) / 6.0;
        }
    }
    mSkin.mScale = std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) +
                             (hi[2] - lo[2]) * (hi[2] - lo[2]));
    mSkinMesh = fc_triangle_mesh(mrFacets.mXyz, mSkinTri);
}

// The distance tolerance and the deflection of the re-mesh.
void FcRun::SetTolerance() {
    mTol = mrOptions.mTolerance;
    if (!(mTol > 0.0)) {
        double largest = 0.0;
        for (const FcPatch& p : mSkin.mPatches)
            if (p.mAccepted && std::isfinite(p.mTolerance))
                largest = std::max(largest, p.mTolerance);
        mTol = largest > 0.0 ? 3.0 * largest : 1e-3 * mSkin.mScale;
    }
    if (!(mTol > 0.0))
        throw std::invalid_argument(std::string(kFcPrefix) +
                                    "the skin has no extent to take a tolerance from");
    mDeflection = mrOptions.mMeshDeflection > 0.0 ? mrOptions.mMeshDeflection : 0.25 * mTol;
    mResult.mTolerance = mTol;
}

// Face @p FaceIndex, built from @p Group, into the counts by type.
void FcRun::CountFace(std::size_t FaceIndex, std::int64_t Group, std::uint8_t Feature) {
    const std::int64_t mi = static_cast<std::int64_t>(mNumRows);
    switch (mFaceType[FaceIndex]) {
        case 1:
            ++mResult.mCounts.mNumPlane;
            break;
        case 2:
            ++mResult.mCounts.mNumSphere;
            break;
        case 3:
            ++mResult.mCounts.mNumCylinder;
            break;
        case 4:
            ++mResult.mCounts.mNumCone;
            break;
        case 5:
            ++mResult.mCounts.mNumTorus;
            break;
        case kFitCadBsplineType:
            ++mResult.mNumBspline;
            if (Group >= 0 && Group < mi && mNetworkRow[static_cast<std::size_t>(Group)])
                ++mResult.mNumNetworkPatches;
            else if (Feature & kFcAdaptive)
                ++mResult.mNumFreeformAdaptive;
            if (Feature & kFcGeneral) {
                const std::size_t gr = static_cast<std::size_t>(Group);
                ++mResult.mNumFreeformGeneral;
                mResult.mNumFreeformRefinements +=
                    gr < mGeneralRefinements.size() ? mGeneralRefinements[gr] : 0;
                mResult.mAvgFreeformPoles +=
                    static_cast<double>(gr < mGeneralPoles.size() ? mGeneralPoles[gr] : 0);
            }
            break;
        case kFitCadFilletType:
            ++mResult.mNumFillet;
            mResult.mNumVariableFillet += (Feature & kFcVariable) ? 1 : 0;
            mResult.mNumBlend += (Feature & kFcBlend) ? 1 : 0;
            mResult.mNumConicBlend += (Feature & kFcConic) ? 1 : 0;
            break;
        case kFitCadExtrusionType:
            ++mResult.mNumExtrusion;
            break;
        case kFitCadRevolutionType:
            ++mResult.mNumRevolution;
            break;
        case kFitCadHelicalType:
            ++mResult.mNumHelical;
            if (Group >= 0 && static_cast<std::size_t>(Group) < mKinematicRow.size() &&
                mKinematicRow[static_cast<std::size_t>(Group)])
                ++mResult.mNumKinematicHelical;
            mResult.mNumRoundedThread += (Feature & kFcRounded) ? 1 : 0;
            mResult.mNumTaperedThread += (Feature & kFcTapered) ? 1 : 0;
            mResult.mNumVariablePitchThread += (Feature & kFcVariablePitch) ? 1 : 0;
            break;
        case kFitCadVertexBlendType:
            ++mResult.mNumVertexBlend;
            break;
        case kFitCadChamferType:
            ++mResult.mNumChamfer;
            break;
        default:
            ++mResult.mCounts.mNumFacetedFaces;
            break;
    }
}

// The solid's own numbers and its faces by type.
void FcRun::ReportSolid() {
    mResult.mValid = mBuild.mValid;
    mResult.mCounts.mNumPatches = static_cast<std::int64_t>(mNumInputPatches);
    mResult.mNumExactEdges = mBuild.mNumExact;
    mResult.mNumApproxEdges = mBuild.mNumApprox;
    mResult.mNumSnappedJunctions = mBuild.mNumSnapped;
    mResult.mNumExtendedEdges = mBuild.mNumExtended;
    mResult.mClosed = fc_closed(mBuild.mShape);
    for (std::size_t r = 0; r < mNumRows; ++r)
        if (mSkin.mPatches[r].mAccepted && !mFacetsOf[r].empty() && !mAnalytic[r])
            ++mResult.mCounts.mNumDemoted;
    for (TopExp_Explorer ex(mBuild.mShape, TopAbs_SOLID); ex.More(); ex.Next())
        ++mResult.mNumSolids;
    GProp_GProps props;
    BRepGProp::VolumeProperties(mBuild.mShape, props);
    mResult.mVolume = props.Mass();
    for (double v : mPieceVolume)
        mResult.mSkinVolume += std::fabs(v);
    mResult.mVolumeRatio = mResult.mSkinVolume > 0.0 ? mResult.mVolume / mResult.mSkinVolume
                                                     : std::numeric_limits<double>::quiet_NaN();
    mResult.mCounts.mNumFaces = static_cast<std::int64_t>(mBuild.mFaces.size());
    mFaceType.assign(mBuild.mFaces.size(), 0);
    mFacePatch.assign(mBuild.mFaces.size(), -1);
    const std::int64_t mi = static_cast<std::int64_t>(mNumRows);
    for (std::size_t i = 0; i < mBuild.mFaces.size(); ++i) {
        const std::int64_t g = mBuild.mFaceGroup[i];
        if (g >= 0 && g < mi) {
            const FcPatch& p = mSkin.mPatches[static_cast<std::size_t>(g)];
            mFaceType[i] = p.mType;
            mFacePatch[i] = p.mLabel;
        } else if (g >= mi) {
            const std::int64_t r = mSkin.mRow[static_cast<std::size_t>(g - mi)];
            mFacePatch[i] = r >= 0 ? mSkin.mPatches[static_cast<std::size_t>(r)].mLabel : -1;
        }
        const std::uint8_t feat =
            g >= 0 && g < mi ? mFeature[static_cast<std::size_t>(g)] : std::uint8_t(0);
        CountFace(i, g, feat);
    }
    if (mResult.mNumFreeformGeneral > 0)
        mResult.mAvgFreeformPoles /= static_cast<double>(mResult.mNumFreeformGeneral);
}

// The re-meshed solid.
void FcRun::ReportMesh() {
    mResult.mMesh = fc_triangle_mesh(mTri.mXyz, mTri.mTri);
    const std::size_t nt = mTri.mFace.size();
    NDArray cface = NDArray::Uninit(DType::Int64, {nt});
    NDArray ctype = NDArray::Uninit(DType::Int64, {nt});
    NDArray cpatch = NDArray::Uninit(DType::Int64, {nt});
    for (std::size_t t = 0; t < nt; ++t) {
        const std::size_t i = static_cast<std::size_t>(mTri.mFace[t]);
        cface.As<std::int64_t>()[t] = static_cast<std::int64_t>(i);
        ctype.As<std::int64_t>()[t] = mFaceType[i];
        cpatch.As<std::int64_t>()[t] = mFacePatch[i];
    }
    std::vector<NDArray> blocks;
    blocks.push_back(std::move(cface));
    mResult.mMesh.AddCellData(kFitCadFaceName, std::move(blocks));
    blocks.clear();
    blocks.push_back(std::move(ctype));
    mResult.mMesh.AddCellData(kFitCadTypeName, std::move(blocks));
    blocks.clear();
    blocks.push_back(std::move(cpatch));
    mResult.mMesh.AddCellData(kFitCadPatchName, std::move(blocks));
    if (nt > 0)
        mResult.mMaxDeviation = hausdorff_distance(mSkinMesh, mResult.mMesh).mDistance;
    else
        mResult.mMaxDeviation = std::numeric_limits<double>::infinity();
    if (mrOptions.mFaceDeviation && nt > 0)
        fc_face_deviation(mrFacets.mXyz, mSkinTri, mTri, mBuild.mFaces.size(), mResult);
}

// A record per patch tried as a surface.
void FcRun::ReportFaces() {
    const std::int64_t mi = static_cast<std::int64_t>(mNumRows);
    std::vector<std::int64_t> first_face(mNumRows, -1);
    for (std::size_t i = mBuild.mFaces.size(); i-- > 0;) {
        const std::int64_t g = mBuild.mFaceGroup[i];
        if (g >= 0 && g < mi)
            first_face[static_cast<std::size_t>(g)] = static_cast<std::int64_t>(i);
    }
    double sum_sq = 0.0;
    std::size_t num_freeform = 0;
    for (std::size_t r = 0; r < mNumRows; ++r) {
        const FcRowInfo& info = fc_row(mRowInfo, r);
        if (mFacetsOf[r].empty() || (mSurfaces[r].IsNull() && !info.mTried))
            continue;
        FitCadFaceRecord rec;
        rec.mPatch = mSkin.mPatches[r].mLabel;
        mResult.mNumEscalations += info.mEscalations;
        rec.mParamMethod = info.mParam;
        rec.mNumControl = info.mNumControl;
        rec.mIterations = info.mIterations;
        rec.mRefinements = info.mRefinements;
        rec.mEscalationSteps = info.mEscalations;
        rec.mMaxDist = info.mMaxDist;
        rec.mRmsDist = info.mRmsDist;
        rec.mReverseMaxDist = info.mReverseMaxDist;
        rec.mMaxG1AngleDeg = info.mMaxG1AngleDeg;
        if (mAnalytic[r] && first_face[r] >= 0) {
            rec.mFace = first_face[r];
            rec.mKind = mSkin.mPatches[r].mType;
            if (rec.mKind == kFitCadBsplineType && std::isfinite(info.mMaxDist)) {
                mResult.mMaxFreeformDistance =
                    std::max(mResult.mMaxFreeformDistance, info.mMaxDist);
                sum_sq += std::isfinite(info.mRmsDist) ? info.mRmsDist * info.mRmsDist : 0.0;
                ++num_freeform;
            }
        } else {
            rec.mDemotionReason = static_cast<FitCadDemotionReason>(
                info.mReason ? info.mReason
                             : static_cast<std::uint8_t>(FitCadDemotionReason::Other));
        }
        mResult.mFaces.push_back(rec);
    }
    if (num_freeform > 0)
        mResult.mRmsFreeformDistance = std::sqrt(sum_sq / static_cast<double>(num_freeform));
}

// The freeform-mode report (v17.12.0): the facet area share of the
// re-mesh, and a record per patch tried as a surface.
void FcRun::ReportFreeform() {
    mResult.mBrepChecked = true;
    if (mResult.mNumNetworkPatches > 0) {
        mResult.mNumNetworkEdges = mNumNetworkEdges;
        mResult.mNumExtraordinaryVertices = mNumNetworkEv;
        mResult.mMaxG1AngleDeg = mNetworkG1;
        mResult.mMaxG1AngleAwayDeg = mNetworkG1Away;
        mResult.mMaxG1AngleAtEvDeg = mNetworkG1Ev;
        mResult.mNumCoupledRegions = mNetworkCoupled;
    }
    mResult.mFreeformMode = mrOptions.mFreeformMode;
    const std::size_t nt = mTri.mFace.size();
    std::vector<std::int64_t> tri_type(nt);
    for (std::size_t t = 0; t < nt; ++t)
        tri_type[t] = mFaceType[static_cast<std::size_t>(mTri.mFace[t])];
    mResult.mFacetAreaFraction = detail::native_facet_area_fraction(mTri.mXyz, mTri.mTri, tri_type);
    ReportFaces();
    if (mrOptions.mFreeformMode != FitCadFreeformMode::Legacy)
        mResult.mMesh.AddFieldData(kFitCadFaceTableName, detail::native_face_table(mResult.mFaces));
}

// The report, the solid as NURBS and as STEP.
FitCadResult FcRun::Finish(const std::string& rStepPath, const FcnRefined& rRefined,
                           TopoDS_Shape* pShape) {
    ReportSolid();
    ReportMesh();
    ReportFreeform();
    if (!mResult.mValid)
        log::warn("fit_cad: the solid does not pass OpenCASCADE's B-rep check");
    if (mResult.mCounts.mNumDemoted > 0)
        log::info("fit_cad: {} fitted patch(es) demoted to facets", mResult.mCounts.mNumDemoted);
    // The solid as NURBS, its faces in the order fit_cad:face numbers them.
    try {
        mResult.mBrep = detail::occt_nurbs(mBuild.mShape).mInfo;
    } catch (const Standard_Failure& rErr) {
        log::warn("fit_cad: the solid could not be converted to NURBS: {}",
                  rErr.GetMessageString());
    }
    if (!rStepPath.empty())
        fc_write_step(mBuild.mShape, rStepPath);
    if (pShape)
        *pShape = mBuild.mShape;
    detail::native_report_refined(rRefined, *mpWork, mResult);
    return std::move(mResult);
}

namespace {

// One build; the solid also goes to @p pShape when given.
FitCadResult fc_occt_fit_cad_once(const Mesh& rMesh, const std::string& rStepPath,
                                  const FitCadOptions& rOptions, TopoDS_Shape* pShape) {
    const FcProjectorScope projectors;
    fc_check_options(rOptions);

    detail::LibraryLock lock;
    FcQuietMessenger quiet;

    // The annotated skin: segment and fit first when the labels are missing.
    Mesh owned;
    detail::FcnRefined refined;
    const Mesh& work = *detail::native_prepare(rMesh, owned, rOptions, refined);

    FcRun run(work, rOptions);
    run.FitAnalytic();
    run.FitKinematicEarly();
    run.FitFeatures();
    run.FitKinematicLate();
    run.FitFreeform();
    run.FitBlends();
    run.FitVertexBlends();
    run.SetAllowances();
    run.ExtendSurfaces();
    run.BuildAndDemote();
    return run.Finish(rStepPath, refined, pShape);
}

// The OpenCASCADE backend. With `mRefineSegmentation`, the solid is built from
// the refined patches and from the patches as given, and the refined one is
// kept unless the other is better -- valid where it is not, then fewer facet
// faces, fewer demotions, fewer faces: the refinement knows primitives only,
// and may cut into strips a blend or a corner the feature fits explain whole.
FitCadResult fc_occt_fit_cad(const Mesh& rMesh, const std::string& rStepPath,
                             const FitCadOptions& rOptions) {
    if (!rOptions.mRefineSegmentation)
        return fc_occt_fit_cad_once(rMesh, rStepPath, rOptions, nullptr);
    TopoDS_Shape refined_shape, plain_shape;
    FitCadResult refined = fc_occt_fit_cad_once(rMesh, "", rOptions, &refined_shape);
    FitCadOptions plain_options = rOptions;
    plain_options.mRefineSegmentation = false;
    FitCadResult plain = fc_occt_fit_cad_once(rMesh, "", plain_options, &plain_shape);
    const auto rank = [](const FitCadResult& rR) {
        return std::make_tuple(rR.mValid ? 0 : 1, rR.mCounts.mNumFacetedFaces,
                               rR.mCounts.mNumDemoted, rR.mCounts.mNumFaces);
    };
    const bool keep = rank(refined) <= rank(plain);
    log::info(
        "fit_cad: the refined patches build {} face(s), {} faceted; the patches as given "
        "{}, {} faceted: {} kept",
        refined.mCounts.mNumFaces, refined.mCounts.mNumFacetedFaces, plain.mCounts.mNumFaces,
        plain.mCounts.mNumFacetedFaces, keep ? "the refinement" : "the patches as given");
    if (!keep) {
        // The refinement's report stays, its per-patch data does not: it
        // describes patches the solid was not built from.
        plain.mRefined = refined.mRefined;
        plain.mRefineIterations = refined.mRefineIterations;
        plain.mNumRefineSplits = refined.mNumRefineSplits;
        plain.mNumRefineMerges = refined.mNumRefineMerges;
        plain.mInitialExplainedAreaFraction = refined.mInitialExplainedAreaFraction;
        plain.mExplainedAreaFraction = refined.mExplainedAreaFraction;
    }
    FitCadResult& out = keep ? refined : plain;
    out.mRefinementKept = keep;
    if (!rStepPath.empty()) {
        detail::LibraryLock lock;
        FcQuietMessenger quiet;
        fc_write_step(keep ? refined_shape : plain_shape, rStepPath);
    }
    return std::move(out);
}

}  // namespace

}  // namespace meshioplusplus::detail::fco_detail

namespace meshioplusplus::detail {

FitCadResult occt_fit_cad(const Mesh& rMesh, const std::string& rStepPath,
                          const FitCadOptions& rOptions) {
    return fco_detail::fc_occt_fit_cad(rMesh, rStepPath, rOptions);
}

CadStepCheck occt_check_step(const std::string& rPath) {
    CadStepCheck out;
    detail::LibraryLock lock;
    fco_detail::FcQuietMessenger quiet;
    try {
        const TopoDS_Shape shape = occt_read_cad_file(rPath, false, "step");
        if (shape.IsNull())
            return out;
        out.mRead = true;
        out.mValid = BRepCheck_Analyzer(shape).IsValid();
        out.mClosed = fco_detail::fc_closed(shape);
        GProp_GProps props;
        BRepGProp::VolumeProperties(shape, props);
        out.mVolume = props.Mass();
        for (TopExp_Explorer ex(shape, TopAbs_SOLID); ex.More(); ex.Next())
            ++out.mNumSolids;
        for (TopExp_Explorer ex(shape, TopAbs_FACE); ex.More(); ex.Next())
            ++out.mNumFaces;
    } catch (const Standard_Failure& rErr) {
        log::debug("fit_cad: reading '{}' back failed: {}", rPath, rErr.GetMessageString());
        out.mValid = false;
    } catch (const std::exception& rErr) {
        log::debug("fit_cad: reading '{}' back failed: {}", rPath, rErr.what());
        out.mValid = false;
    }
    return out;
}

}  // namespace meshioplusplus::detail

#endif  // MESHIOPLUSPLUS_HAS_OCCT
