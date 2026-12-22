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
 * @file providers/occt/fit_cad_occt_internal.hpp
 * @brief What the units of the OpenCASCADE `fit_cad` backend share.
 *
 * Provider-private (not installed). The backend is one run object, `FcRun`,
 * whose stages live in four units:
 *
 *  - `fit_cad_occt.cpp`: the skin and fit table read in, the stage order, the
 *    report and the STEP file;
 *  - `fit_cad_occt_primitives.cpp`: analytic, kinematic, fillet, thread,
 *    chamfer and blend surfaces;
 *  - `fit_cad_occt_freeform.cpp`: B-spline faces, their tiles, the patch
 *    networks and the re-segmentation rung;
 *  - `fit_cad_occt_topology.cpp`: edges, wires, faces, sewing, the checks and
 *    the demotion loop.
 */

#ifdef MESHIOPLUSPLUS_HAS_OCCT

// System includes
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/operations/fit_cad.hpp"

// Project includes (private, not installed)
#include "detail/bspline_curve.hpp"
#include "detail/closed_facets.hpp"
#include "detail/feature_fit.hpp"
#include "detail/fit_cad_native.hpp"
#include "detail/patch_flatten.hpp"
#include "detail/step_brep.hpp"

// External includes (OpenCASCADE)
#include <Geom_Curve.hxx>
#include <Geom_Surface.hxx>
#include <Standard_Handle.hxx>
#include <TColStd_Array1OfInteger.hxx>
#include <TColStd_Array1OfReal.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <gp_Pnt.hxx>
#include <gp_Vec.hxx>

namespace meshioplusplus::detail::fco_detail {

inline constexpr const char* kFcPrefix = "fit_cad: ";
inline constexpr std::size_t kFcParams = 10;
inline constexpr double kFcPi = 3.14159265358979323846;
// Freeform tiles: a patch no single B-spline follows is halved up to this many
// times (at most 2^depth tiles), and a tile with fewer triangles stays facets.
inline constexpr int kFcTileMaxDepth = 9;
inline constexpr std::size_t kFcTileMinTriangles = 24;

template <class T>
using FcHandle = opencascade::handle<T>;

// What a fillet or thread face is, beyond its type, for the report.
inline constexpr std::uint8_t kFcVariable = 1, kFcBlend = 2, kFcRounded = 4, kFcConic = 8,
                              kFcTapered = 16, kFcVariablePitch = 32, kFcGeneral = 64,
                              kFcAdaptive = 128;

// A point of the skin.
inline gp_Pnt fc_point(const std::vector<double>& rXyz, std::int64_t V) {
    const std::size_t i = static_cast<std::size_t>(V) * 3;
    return gp_Pnt(rXyz[i], rXyz[i + 1], rXyz[i + 2]);
}

// A full clamped knot vector as OpenCASCADE's distinct knots and their
// multiplicities (1-based arrays).
struct FcKnots {
    explicit FcKnots(int N) : mKnots(1, N), mMults(1, N) {}
    TColStd_Array1OfReal mKnots;
    TColStd_Array1OfInteger mMults;
};

FcKnots fc_occt_knots(const std::vector<double>& rFull);

// A detail::BsplineSurface as OpenCASCADE's.
FcHandle<Geom_Surface> fc_occt_bspline(const detail::BsplineSurface& rS);

// A detail::BsplineCurve as OpenCASCADE's.
FcHandle<Geom_Curve> fc_occt_bspline_curve(const detail::BsplineCurve& rC);

inline std::uint64_t fc_edge_key(std::int64_t U, std::int64_t V) {
    const std::uint64_t lo = static_cast<std::uint64_t>(std::min(U, V));
    const std::uint64_t hi = static_cast<std::uint64_t>(std::max(U, V));
    return (hi << 32) ^ lo ^ (hi >> 32);
}

struct FcEdgeKeyHash {
    std::size_t operator()(const std::pair<std::int64_t, std::int64_t>& rKey) const {
        return static_cast<std::size_t>(fc_edge_key(rKey.first, rKey.second) *
                                        0x9E3779B97F4A7C15ull);
    }
};

// One fitted patch row of the `fit:patch_*` table.
struct FcPatch {
    std::int64_t mLabel = -1;
    std::int32_t mType = 0;
    std::array<double, kFcParams> mParams{};
    double mTolerance = 0.0;
    bool mAccepted = false;  // a type in the mask with finite parameters
};

// The skin, its facets and patch labels: everything a build round reads.
struct FcSkin {
    detail::ClosedFacets mFacets;
    std::vector<std::int64_t> mRow;  // per facet: its patch row, or -1
    std::vector<FcPatch> mPatches;
    std::vector<std::size_t> mPiece;  // per facet: its edge-connected piece
    std::size_t mNumPieces = 0;
    double mScale = 1.0;  // bounding-box diagonal
    // Per undirected edge, the facets on either side: the one walking it lo->hi first.
    std::unordered_map<std::pair<std::int64_t, std::int64_t>, std::array<std::int64_t, 2>,
                       FcEdgeKeyHash>
        mEdgeFacets;
};

// What `fit_cad` learned about one patch row on its way, for its
// `FitCadFaceRecord` (v17.12.0).
struct FcRowInfo {
    std::uint8_t mReason = 0;  // a FitCadDemotionReason, 0 while not demoted
    bool mTried = false;       // tried as a freeform surface
    FitCadParamMethod mParam = FitCadParamMethod::None;
    std::int64_t mNumControl = 0;
    std::int64_t mIterations = 0;
    std::int64_t mRefinements = 0;
    std::int64_t mEscalations = 0;
    double mMaxDist = std::numeric_limits<double>::quiet_NaN();
    double mRmsDist = std::numeric_limits<double>::quiet_NaN();
    double mReverseMaxDist = std::numeric_limits<double>::quiet_NaN();
    double mMaxG1AngleDeg = std::numeric_limits<double>::quiet_NaN();
    // Outside the legacy mode: the distance the face may lie from its patch
    // (the tolerance, or the patch's noise floor when larger); 0 otherwise.
    double mAllowance = 0.0;
};

// `rInfo[R]`, grown to hold it (split pieces append rows).
FcRowInfo& fc_row(std::vector<FcRowInfo>& rInfo, std::size_t R);

// What one build round produced.
struct FcBuild {
    TopoDS_Shape mShape;
    std::vector<std::int64_t> mFaceGroup;  // per final face (explorer order): its group
    std::vector<TopoDS_Face> mFaces;       // final faces, explorer order
    std::vector<std::uint8_t> mBadRow;     // per patch row: demote it
    // Facets of coplanar groups whose faces failed: one face each next time.
    std::vector<std::size_t> mUnmerge;
    std::int64_t mNumExact = 0;
    std::int64_t mNumApprox = 0;
    std::int64_t mNumSnapped = 0;   // vertices the least-squares junction solve placed
    std::int64_t mNumExtended = 0;  // exact edges found on extended surfaces
    bool mValid = false;
};

// The triangles of every face of a meshed shape, welded where faces share
// points exactly.
struct FcTriangulation {
    std::vector<double> mXyz;
    std::vector<std::int64_t> mTri;   // three per triangle
    std::vector<std::int64_t> mFace;  // per triangle: the face index
    bool mComplete = true;            // every face carried a triangulation
};

FcTriangulation fc_triangulate(const std::vector<TopoDS_Face>& rFaces);

Mesh fc_triangle_mesh(const std::vector<double>& rXyz, const std::vector<std::int64_t>& rTri);

// The distance from every point of @p rXyz to the triangles of @p rTo.
std::vector<double> fc_unsigned_distances(const Mesh& rTo, const std::vector<double>& rXyz);

// Whether every shell of @p rShape is closed.
bool fc_closed(const TopoDS_Shape& rShape);

// The nearest point of @p rS to @p rP, and its parameters; false when the
// projection fails.
bool fc_project(const FcHandle<Geom_Surface>& rS, const gp_Pnt& rP, gp_Pnt& rOut,
                double* pU = nullptr, double* pV = nullptr);

// Move @p rP onto every surface at once; the largest distance left to any.
double fc_onto_all(const std::vector<FcHandle<Geom_Surface>>& rSurfaces, gp_Pnt& rP, double Scale,
                   double Close = 0.0);

// The surface's own unit normal at the projection of @p rP, or a zero vector.
gp_Vec fc_normal_at(const FcHandle<Geom_Surface>& rS, const gp_Pnt& rP);

// The closest point of a surface and its unit normal there, for the
// OpenCASCADE-free fits of `detail/feature_fit`.
detail::ClosestPoint fc_closest(const FcHandle<Geom_Surface>& rS);
detail::NormalAt fc_normal(const FcHandle<Geom_Surface>& rS);

// Whether @p rS lies within half the tolerance of a patch's vertices and
// within the tolerance of its facet centres.
bool fc_surface_fits(const FcHandle<Geom_Surface>& rS, const std::vector<gp_Pnt>& rPts,
                     const std::vector<std::array<std::size_t, 3>>& rTris, double Tol,
                     bool LooseBoundary = false, bool Cached = false);

// Empty the projector cache behind fc_project.
void fc_clear_projectors();

// Forget every cached projector now and when the scope ends.
struct FcProjectorScope {
    FcProjectorScope() { fc_clear_projectors(); }
    ~FcProjectorScope() { fc_clear_projectors(); }
    FcProjectorScope(const FcProjectorScope&) = delete;
    FcProjectorScope& operator=(const FcProjectorScope&) = delete;
};

// A patch as local triangles, with the rows across its boundary.
struct FcPatchGeometry {
    double mPerimeter = 0.0;
    std::vector<std::pair<double, std::int64_t>> mByLength;  // (-shared length, row)
    std::vector<gp_Pnt> mPts;
    std::vector<std::array<std::size_t, 3>> mTris;
    std::vector<detail::PatchVec> mFlat;
};

// A patch as the freeform fits read it: local triangles, the facet each came
// from, and the points twice.
struct FcFreeformPatch {
    std::vector<detail::PatchVec> mFlat;
    std::vector<gp_Pnt> mPts;
    std::vector<std::array<std::size_t, 3>> mTris;
    std::vector<std::size_t> mTriFacet;
};

/// One build of the solid: the skin, the surface each patch row has so far,
/// and the stages that fit, build, check and report. A row is an entry of
/// `mSkin.mPatches`; splitting a patch appends rows, so every per-row vector
/// may lag behind until its stage resizes it.
class FcRun {
public:
    FcRun(const Mesh& rWork, const FitCadOptions& rOptions);
    FcRun(const FcRun&) = delete;
    FcRun& operator=(const FcRun&) = delete;

    void FitAnalytic();
    void FitKinematicEarly();
    void FitFeatures();
    void FitKinematicLate();
    void FitFreeform();
    void FitBlends();
    void FitVertexBlends();
    void SetAllowances();
    void ExtendSurfaces();
    void BuildAndDemote();
    /// The report; writes the STEP file when @p rStepPath is not empty.
    FitCadResult Finish(const std::string& rStepPath, const detail::FcnRefined& rRefined,
                        TopoDS_Shape* pShape);

private:
    // Reading the skin (fit_cad_occt.cpp).
    void ReadFitTable();
    void LabelFacets();
    void LinkFacets();
    void MeasureSkin();
    void SetTolerance();
    // The report (fit_cad_occt.cpp).
    void ReportSolid();
    void CountFace(std::size_t FaceIndex, std::int64_t Group, std::uint8_t Feature);
    void ReportMesh();
    void ReportFreeform();
    void ReportFaces();
    // Patch queries (fit_cad_occt_primitives.cpp).
    bool ParamsFinite(std::size_t R) const;
    bool Unexplained(std::size_t R) const;
    void PatchMesh(std::size_t R, std::vector<gp_Pnt>& rPts,
                   std::vector<std::array<std::size_t, 3>>& rTris,
                   std::vector<detail::PatchVec>& rFlat) const;
    std::vector<std::int64_t> PatchGlobals(std::size_t R) const;
    std::int64_t RowAcross(std::size_t R, std::int64_t Ga, std::int64_t Gb, std::int64_t* pMine,
                           std::int64_t* pTheirs) const;
    FcHandle<Geom_Surface> Orient(std::size_t R, FcHandle<Geom_Surface> S) const;
    bool IsPrimitive(std::size_t R) const;
    std::vector<std::pair<double, std::int64_t>> Neighbours(std::size_t R,
                                                            double& rPerimeter) const;
    void Accept(std::size_t R, const FcHandle<Geom_Surface>& rS, std::int64_t Type,
                std::uint8_t Feature);
    std::size_t AppendRow(std::vector<std::size_t> Facets, double Tolerance);
    // Feature faces (fit_cad_occt_primitives.cpp).
    bool BlendLike(std::size_t R) const;
    void KinematicPass(bool Late);
    bool TryFillet(std::size_t R, const FcPatchGeometry& rP);
    void TryThread(std::size_t R, const FcPatchGeometry& rP);
    void TrySectionBlend(std::size_t R, const FcPatchGeometry& rP);
    // Freeform faces (fit_cad_occt_freeform.cpp).
    std::vector<std::size_t> RunNetwork(const std::vector<std::size_t>& rRows, bool AsFacets);
    std::vector<std::size_t> FreeformRows(bool Tried) const;
    bool RefitRow(std::size_t R, std::int64_t Escalations);
    bool BisectFacets(const std::vector<std::size_t>& rFacets,
                      std::vector<std::vector<std::size_t>>& rPieces,
                      std::vector<std::size_t>& rKept) const;
    void HalveAndRefit(std::size_t R);
    void RefitOrHalve(std::size_t R);
    bool ResegmentAndRefit(std::size_t R);
    bool FitFreeformRow(std::size_t R);
    std::size_t AppendPiece(std::vector<std::size_t> Facets, double Tolerance,
                            std::uint8_t TileDepth, std::int64_t GeneralDepth);
    void AcceptFreeform(std::size_t R, const FcHandle<Geom_Surface>& rS);
    FcHandle<Geom_Surface> GeneralSurface(std::size_t R, const FcFreeformPatch& rP,
                                          FcRowInfo& rInfo);
    bool SplitGeneral(std::size_t R, const FcFreeformPatch& rP, std::int64_t Escalations);
    void SplitIntoTiles(std::size_t R, const FcFreeformPatch& rP);
    // Building and demoting (fit_cad_occt_topology.cpp).
    void BuildOnce();
    void CheckFacesAgainstSkin();
    void CheckSkinAgainstFaces();
    std::vector<std::uint8_t> RowsToDrop(bool Widen) const;
    bool Escalate(const std::vector<std::size_t>& rRows);

    const Mesh* mpWork;
    const FitCadOptions& mrOptions;
    FcSkin mSkin;
    ClosedFacets& mrFacets;  // mSkin's
    std::size_t mNumFacets = 0;
    // The rows known to the stage running: it grows when patches are split.
    std::size_t mNumRows = 0;
    std::size_t mNumInputPatches = 0;
    std::unordered_map<std::int64_t, std::int64_t> mRowOf;  // by patch label
    std::vector<std::int64_t> mSkinTri;                     // three points per triangle
    std::vector<double> mPieceVolume;
    Mesh mSkinMesh;
    double mTol = 0.0;
    double mDeflection = 0.0;

    // Per row.
    std::vector<std::vector<std::size_t>> mFacetsOf;
    std::vector<FcHandle<Geom_Surface>> mSurfaces;
    std::vector<std::uint8_t> mAnalytic;  // has a surface it is built with
    std::vector<FcRowInfo> mRowInfo;      // what it went through (v17.12.0)
    std::vector<std::uint8_t> mFeature;   // kFc* flags
    std::vector<std::uint8_t> mKinematicRow;
    std::vector<std::uint8_t> mIsPiece, mTileDepth;
    // The general freeform stage's halvings so far, and what it built.
    std::vector<std::int64_t> mGeneralDepth, mGeneralRefinements, mGeneralPoles;
    std::vector<std::uint8_t> mNetworkRow, mNetworkTried;
    std::vector<std::uint8_t> mEarlyCut;  // early re-segmentation cuts in its line
    std::vector<std::uint8_t> mResegDepth;
    std::vector<double> mAllowance;  // how far its face may lie from the skin
    std::vector<FcHandle<Geom_Surface>> mExtended;
    std::int64_t mNextLabel = 0;

    // The patch networks (v17.12.0).
    std::vector<detail::StepEdgeCurve> mNetworkCurves;
    std::int64_t mNumNetworkEdges = 0, mNumNetworkEv = 0, mNetworkCoupled = 0;
    double mNetworkG1 = 0.0, mNetworkG1Away = 0.0, mNetworkG1Ev = 0.0;

    // The build.
    int mEscalationRounds = 0;
    FcBuild mBuild;
    FcTriangulation mTri;
    std::vector<std::uint8_t> mNoMerge;  // per facet: a face of its own
    std::vector<std::int64_t> mFaceType, mFacePatch;
    FitCadResult mResult;
};

}  // namespace meshioplusplus::detail::fco_detail

#endif  // MESHIOPLUSPLUS_HAS_OCCT
