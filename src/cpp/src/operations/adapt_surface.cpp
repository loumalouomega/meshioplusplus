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

//  References:      Botsch and Kobbelt, "A Remeshing Approach to
//                   Multiresolution Modeling", SGP 2004 (the split, collapse,
//                   flip, relax cycle and its 4/5 and 4/3 thresholds); Dunyach,
//                   Vanderhaeghe, Barthe and Botsch, "Adaptive Remeshing for
//                   Real-Time Mesh Deformation", Eurographics Short Papers 2013
//                   (sizes from the curvature and a chord error, the sized
//                   relaxation); Hu, Yan, Bao, Alliez and Benes, "Error-Bounded
//                   and Feature Preserving Surface Remeshing with Minimal Angle
//                   Improvement", IEEE TVCG 23(12), 2017 (a last phase on the
//                   triangles below a least angle); Cohen-Steiner and Morvan,
//                   "Restricted Delaunay Triangulations and Normal Cycle", SoCG
//                   2003 (the curvature of a triangle surface). Written from the
//                   papers.

// System includes
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <numbers>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/operations/adapt_surface.hpp"
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/cell_index.hpp"
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/detail/spatial_hash.hpp"
#include "meshioplusplus/detail/subset.hpp"
#include "meshioplusplus/detail/surface_distance.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/parallel.hpp"
#include "meshioplusplus/progress.hpp"

// Project includes (private, not installed)
#include "../detail/bounding_box_utils.hpp"
#include "../detail/cell_classes.hpp"
#include "../detail/edge_queue.hpp"
#include "../detail/geometry_utils.hpp"
#include "../detail/jacobi_eigen.hpp"
#include "../detail/size_field_utils.hpp"
#include "../detail/surface_classify.hpp"
#include "../detail/surface_edit.hpp"
#include "../detail/surface_envelope.hpp"
#include "../detail/tet_remesh.hpp"
#include "../detail/tri_tri.hpp"

namespace meshioplusplus {

namespace {

using detail::EdgeQueue;
using detail::EdgeQueueItem;
using detail::FaceCorners;
using detail::GeometryUtils;
using detail::kEdgeLong;
using detail::kEdgeShort;
using detail::SizeFieldUtils;
using detail::TetRidgeChain;
using detail::TetVertexKind;
using detail::Vec3;

constexpr const char* kAdsPrefix = "meshio++: adapt_surface: ";
constexpr double kAdsPi = std::numbers::pi;

/// Sizes allow this fraction of `hausd` between a triangle and the surface, so
/// that the longest edge a cycle leaves (4/3 of the size, 16/9 of the error)
/// still passes the envelope's 0.9.
constexpr double kAdsChord = 0.5;
/// An edit of the cycle may lower its faces' least angle down to this, in degrees.
constexpr double kAdsAngleFloor = 20.0;
/// Folds in a connected run shorter than this many hausd are no features.
constexpr double kAdsLeastFeature = 25.0;
/// The last phase counts an edit as an improvement from this many degrees.
constexpr double kAdsGain = 0.05;

using AdsClock = std::chrono::steady_clock;
using AdsTriangle = std::array<std::int64_t, 3>;

/// Why a candidate edit was refused (the first guard that refused it).
enum class AdsReject : std::uint8_t {
    None = 0,
    NotEdge,
    Link,
    Inversion,
    Quality,
    Length,
    Class,
    Hausdorff,
    Normal,
    Intersection,
};

/// A face an edit would make, with the normal of the face it comes from.
struct AdsNewFace {
    FaceCorners mCorners{};
    std::int32_t mPatch = -1;
    Vec3 mOldNormal{0.0, 0.0, 0.0};
};

/// The measures the report takes before and after.
struct AdsMeasures {
    double mMinAngle = 0.0;
    double mMaxAngle = 0.0;
    double mMeanMinAngle = 0.0;
    double mArea = 0.0;
};

/// What an input edge carries besides its faces.
/// An entry of a side region: the region, the input cell, and the end of the
/// edge where the cell's ring enters it.
struct AdsSideTag {
    std::int32_t mRegion;
    std::int64_t mCell;
    std::int64_t mFrom;
};

/// What an input edge carries.
struct AdsEdgeTags {
    std::vector<std::int64_t> mLines;  ///< the line cells on it (global)
    std::vector<AdsSideTag> mSides;    ///< the side regions' entries on it
};

/// Input points and weights (summing to 1) an output point's data comes from.
using AdsSources = std::vector<std::pair<std::int64_t, double>>;

double ads_min_angle(const FaceCorners& rF) {
    const auto a = GeometryUtils::TriangleAnglesDeg(rF[0], rF[1], rF[2]);
    return std::min({a[0], a[1], a[2]});
}

detail::BoundingBox3 ads_box(const FaceCorners& rF) {
    detail::BoundingBox3 box{rF[0], rF[0]};
    detail::BoundingBoxUtils::Expand(box, rF[1]);
    detail::BoundingBoxUtils::Expand(box, rF[2]);
    return box;
}

/// Whether two faces meet anywhere but at the corners they share.
bool ads_meet(const FaceCorners& rA, const FaceCorners& rB) {
    for (std::size_t d = 0; d < 3; ++d)
        if (std::max({rA[0][d], rA[1][d], rA[2][d]}) < std::min({rB[0][d], rB[1][d], rB[2][d]}) ||
            std::max({rB[0][d], rB[1][d], rB[2][d]}) < std::min({rA[0][d], rA[1][d], rA[2][d]}))
            return false;
    return detail::tri_tri_intersect_unshared(rA[0].data(), rA[1].data(), rA[2].data(),
                                              rB[0].data(), rB[1].data(), rB[2].data());
}

/// Sorted, without repeats.
template <class T>
void ads_unique(std::vector<T>& rV) {
    std::sort(rV.begin(), rV.end());
    rV.erase(std::unique(rV.begin(), rV.end()), rV.end());
}

NDArray ads_int64(const std::vector<std::int64_t>& rV, std::size_t Width) {
    NDArray a = Width == 1 ? NDArray::Uninit(DType::Int64, {rV.size()})
                           : NDArray::Uninit(DType::Int64, {rV.size() / Width, Width});
    if (!rV.empty())
        std::copy(rV.begin(), rV.end(), a.As<std::int64_t>());
    return a;
}

class AdsRemesher {
public:
    AdsRemesher(const Mesh& rMesh, const AdaptSurfaceOptions& rOptions, AdaptSurfaceResult& rResult)
        : mrMesh(rMesh), mrOptions(rOptions), mrResult(rResult) {}

    void Run();

private:
    const Mesh& mrMesh;
    const AdaptSurfaceOptions& mrOptions;
    AdaptSurfaceResult& mrResult;

    // --- the surface being edited ---------------------------------------------
    std::vector<double> mXyz;
    std::vector<double> mSize;        ///< target edge length
    std::vector<std::uint8_t> mKind;  ///< TetVertexKind; Interior marks a dead vertex
    std::vector<std::int32_t> mFeature;
    std::vector<double> mChainParam;
    std::vector<std::uint8_t> mFrozen;
    std::vector<std::uint8_t> mMoved;     ///< not (or no longer) an input point's position
    std::vector<std::uint32_t> mVersion;  ///< bumped by every edit of the star
    std::vector<std::vector<std::int64_t>> mFacesOf;  ///< ascending alive faces
    std::vector<AdsTriangle> mTris;
    std::vector<std::uint8_t> mAlive;
    std::vector<std::int32_t> mPatch;
    std::int64_t mNumAlive = 0;
    std::unordered_map<std::uint64_t, std::int32_t> mRidge;  ///< edge -> chain
    std::vector<TetRidgeChain> mChains;

    // --- the input ------------------------------------------------------------
    detail::CellClasses mClasses;
    std::vector<std::int64_t> mBases;
    std::size_t mNumInput = 0;
    std::vector<std::int64_t> mInputCell;   ///< per input triangle
    std::vector<std::int32_t> mPatchClass;  ///< per patch, its cell class
    std::vector<std::uint8_t>
        mSharpCorner;  ///< per input point: a face angle sector below min_angle
    std::map<std::uint64_t, AdsEdgeTags> mEdgeTags;
    detail::SurfaceEnvelope mReference;
    std::unique_ptr<detail::SpatialGrid> mFaceGrid;  ///< with `avoid_intersections` only
    double mDiagonal = 1.0;
    double mHausd = 0.0;
    double mCosNormal = 0.0;
    std::map<std::string, double> mTimes;

    // --- scratch --------------------------------------------------------------
    struct Buffers {
        std::vector<std::int64_t> mFaces, mRingA, mRingB, mCommon, mOpposite;
        std::vector<AdsNewFace> mNew;
        std::vector<FaceCorners> mCorners, mOld;
        std::vector<std::int32_t> mPatches;
    };
    /// The calling thread's: edits are judged in parallel.
    static Buffers& Scratch() {
        thread_local Buffers buffers;
        return buffers;
    }
    std::vector<std::int64_t> mTouched;  ///< per vertex, the last collapse that changed its faces
    std::int64_t mNumCollapses = 0;

    // --- queries --------------------------------------------------------------
    std::size_t NumVertices() const { return mKind.size(); }
    TetVertexKind Kind(std::int64_t V) const {
        return static_cast<TetVertexKind>(mKind[static_cast<std::size_t>(V)]);
    }
    Vec3 Point(std::int64_t V) const {
        const std::size_t i = static_cast<std::size_t>(V) * 3;
        return {mXyz[i], mXyz[i + 1], mXyz[i + 2]};
    }
    void SetPoint(std::int64_t V, const Vec3& rP) {
        const std::size_t i = static_cast<std::size_t>(V) * 3;
        for (std::size_t d = 0; d < 3; ++d)
            mXyz[i + d] = rP[d];
        mMoved[static_cast<std::size_t>(V)] = 1;
        ++mVersion[static_cast<std::size_t>(V)];
    }
    const AdsTriangle& Tri(std::int64_t F) const { return mTris[static_cast<std::size_t>(F)]; }
    FaceCorners Corners(std::int64_t F) const {
        const AdsTriangle& t = Tri(F);
        return {Point(t[0]), Point(t[1]), Point(t[2])};
    }
    double EdgeLength(std::int64_t A, std::int64_t B) const {
        return SizeFieldUtils::EdgeLength(Point(A), Point(B), mSize[static_cast<std::size_t>(A)],
                                          mSize[static_cast<std::size_t>(B)]);
    }
    std::int32_t RidgeChain(std::int64_t A, std::int64_t B) const {
        const auto it = mRidge.find(detail::edge_key64(A, B));
        return it == mRidge.end() ? -1 : it->second;
    }
    double ChainParam(std::int64_t V, std::int32_t Chain, double Near) const {
        const std::size_t v = static_cast<std::size_t>(V);
        if (Kind(V) == TetVertexKind::Ridge && mFeature[v] == Chain)
            return mChainParam[v];
        return mChains[static_cast<std::size_t>(Chain)].EndParam(V, Near);
    }
    /// The arc lengths of both ends of a ridge edge.
    std::array<double, 2> EdgeParams(std::int64_t A, std::int64_t B, std::int32_t Chain) const;
    /// The alive faces on the edge (a, b), ascending.
    void EdgeFaces(std::int64_t A, std::int64_t B, std::vector<std::int64_t>& rOut) const;
    /// The sorted neighbours of @p V.
    void Ring(std::int64_t V, std::vector<std::int64_t>& rOut) const;
    std::vector<std::array<std::int64_t, 2>> Edges() const;
    double StarMinAngle(std::int64_t V) const;
    AdsMeasures Measure() const;

    // --- edits of the store -----------------------------------------------------
    std::int64_t AddFace(const AdsTriangle& rT, std::int32_t Patch);
    void KillFace(std::int64_t F);
    /// Put the alive face @p F in the grid of `avoid_intersections` where it lies
    /// now. What it left behind stays: the grid gives candidates only.
    void PlaceFace(std::int64_t F);

    // --- setup ------------------------------------------------------------------
    void Setup();
    void ReadEdgeTags(const std::vector<std::vector<std::int64_t>>& rRingOf,
                      std::vector<std::uint8_t>& rCorner, std::vector<std::uint64_t>& rRidges);
    void ForceTopologyFeatures(const std::vector<AdsTriangle>& rTris,
                               std::vector<std::uint8_t>& rCorner,
                               std::vector<std::uint64_t>& rRidges) const;
    void FindSharpCorners();
    std::vector<double> Curvature() const;
    void BuildSizes();
    void Grade();

    // --- guards and passes --------------------------------------------------------
    /// Whether the faces @p rNew may replace the faces @p rOld (ascending).
    AdsReject Check(const std::vector<std::int64_t>& rOld, const std::vector<AdsNewFace>& rNew,
                    double Floor) const;
    /// Whether the faces of `Buffers::mNew` meet each other, or an alive face that
    /// none of the faces @p rOld they replace meets.
    bool Crosses(const std::vector<std::int64_t>& rOld, const std::vector<AdsNewFace>& rNew) const;
    /// The faces of @p V with it at @p rP, without those of @p Onto when it is >= 0.
    void MovedFaces(std::int64_t V, std::int64_t Onto, const Vec3& rP,
                    std::vector<AdsNewFace>& rOut) const;
    double LeastAngle(const std::vector<AdsNewFace>& rFaces) const;
    AdsReject TryCollapse(std::int64_t A, std::int64_t B, double LongLimit, bool Improve) const;
    /// What a collapse pass does with one short edge.
    struct Collapse {
        EdgeQueueItem mItem;
        std::int64_t mRemoved = 0, mKept = 0;
        AdsReject mWhy = AdsReject::None;  ///< of the end tried first
        bool mApply = false;
    };
    Collapse JudgeCollapse(const EdgeQueueItem& rItem) const;
    void CommitCollapse(std::int64_t A, std::int64_t B);
    bool SplitEdge(std::int64_t A, std::int64_t B);
    /// Flip the edge when that raises the least angle of its two faces by @p Gain.
    bool TryFlip(std::int64_t A, std::int64_t B, double Gain,
                 std::vector<std::array<std::int64_t, 2>>* pOuter);
    /// Move @p V when its star's least angle stays at or above @p Floor.
    bool TryMove(std::int64_t V, const Vec3& rTarget, double Param, double Floor);
    /// The point @p rP (or arc length @p Param of a ridge vertex) back on @p V's feature.
    bool OnFeature(std::int64_t V, const Vec3& rP, double Param, Vec3& rOut) const;
    Vec3 VertexNormal(std::int64_t V) const;
    void PushEdge(EdgeQueue& rQueue, std::int64_t A, std::int64_t B, double Key) const;

    std::int64_t SplitPass();
    std::int64_t CollapsePass();
    std::int64_t FlipPass();
    std::int64_t SmoothPass();
    bool SmoothVertex(std::int64_t V, double Keep);
    std::int64_t ImprovePass();
    bool ImproveVertex(std::int64_t V);
    bool ImproveFace(std::int64_t F);
    bool Cycle();

    // --- output ---------------------------------------------------------------
    void Emit();
    AdsSources SourcesOf(std::int64_t V) const;
    void EmitPointData(const std::vector<std::int64_t>& rOrder,
                       const std::vector<AdsSources>& rSources);

    void CountReject(AdsReject Why);
    void Warn(const std::string& rMessage) {
        log::warn("{}{}", kAdsPrefix, rMessage);
        mrResult.mWarnings.push_back(rMessage);
    }
    void Time(const char* pStage, AdsClock::time_point Since) {
        mTimes[pStage] += std::chrono::duration<double>(AdsClock::now() - Since).count();
    }
};

// --- queries -------------------------------------------------------------------

std::array<double, 2> AdsRemesher::EdgeParams(std::int64_t A, std::int64_t B,
                                              std::int32_t Chain) const {
    const double sa = ChainParam(A, Chain, ChainParam(B, Chain, 0.0));
    return {sa, ChainParam(B, Chain, sa)};
}

void AdsRemesher::EdgeFaces(std::int64_t A, std::int64_t B, std::vector<std::int64_t>& rOut) const {
    const auto& fa = mFacesOf[static_cast<std::size_t>(A)];
    const auto& fb = mFacesOf[static_cast<std::size_t>(B)];
    rOut.clear();
    std::set_intersection(fa.begin(), fa.end(), fb.begin(), fb.end(), std::back_inserter(rOut));
}

void AdsRemesher::Ring(std::int64_t V, std::vector<std::int64_t>& rOut) const {
    rOut.clear();
    for (const std::int64_t f : mFacesOf[static_cast<std::size_t>(V)])
        for (const std::int64_t x : Tri(f))
            if (x != V)
                rOut.push_back(x);
    ads_unique(rOut);
}

std::vector<std::array<std::int64_t, 2>> AdsRemesher::Edges() const {
    std::vector<std::array<std::int64_t, 2>> out;
    out.reserve(static_cast<std::size_t>(mNumAlive) * 3);
    for (std::size_t f = 0; f < mTris.size(); ++f)
        for (std::size_t k = 0; mAlive[f] && k < 3; ++k) {
            const std::int64_t a = mTris[f][k], b = mTris[f][(k + 1) % 3];
            out.push_back({std::min(a, b), std::max(a, b)});
        }
    ads_unique(out);
    return out;
}

double AdsRemesher::StarMinAngle(std::int64_t V) const {
    double m = std::numeric_limits<double>::infinity();
    for (const std::int64_t f : mFacesOf[static_cast<std::size_t>(V)])
        m = std::min(m, ads_min_angle(Corners(f)));
    return m;
}

AdsMeasures AdsRemesher::Measure() const {
    AdsMeasures m;
    m.mMinAngle = 180.0;
    for (std::size_t f = 0; f < mTris.size(); ++f) {
        if (!mAlive[f])
            continue;
        const FaceCorners c = Corners(static_cast<std::int64_t>(f));
        const auto a = GeometryUtils::TriangleAnglesDeg(c[0], c[1], c[2]);
        const double lo = std::min({a[0], a[1], a[2]});
        m.mMinAngle = std::min(m.mMinAngle, lo);
        m.mMaxAngle = std::max({m.mMaxAngle, a[0], a[1], a[2]});
        m.mMeanMinAngle += lo;
        m.mArea += 0.5 * GeometryUtils::TriangleTwiceArea(c[0], c[1], c[2]);
    }
    m.mMeanMinAngle /= static_cast<double>(std::max<std::int64_t>(mNumAlive, 1));
    return m;
}

void AdsRemesher::CountReject(AdsReject Why) {
    switch (Why) {
        case AdsReject::Link:
            ++mrResult.mNumRejectedByLink;
            break;
        case AdsReject::Inversion:
            ++mrResult.mNumRejectedByInversion;
            break;
        case AdsReject::Quality:
            ++mrResult.mNumRejectedByQuality;
            break;
        case AdsReject::Length:
            ++mrResult.mNumRejectedByLength;
            break;
        case AdsReject::Class:
            ++mrResult.mNumRejectedByClass;
            break;
        case AdsReject::Hausdorff:
            ++mrResult.mNumRejectedByHausdorff;
            break;
        case AdsReject::Normal:
            ++mrResult.mNumRejectedByNormal;
            break;
        case AdsReject::Intersection:
            ++mrResult.mNumRejectedByIntersection;
            break;
        case AdsReject::None:
        case AdsReject::NotEdge:
            break;
    }
}

std::int64_t AdsRemesher::AddFace(const AdsTriangle& rT, std::int32_t Patch) {
    const std::int64_t f = static_cast<std::int64_t>(mTris.size());
    mTris.push_back(rT);
    mAlive.push_back(1);
    mPatch.push_back(Patch);
    for (const std::int64_t v : rT)
        mFacesOf[static_cast<std::size_t>(v)].push_back(f);
    ++mNumAlive;
    if (mFaceGrid)
        PlaceFace(f);
    return f;
}

void AdsRemesher::PlaceFace(std::int64_t F) {
    const detail::BoundingBox3 box = ads_box(Corners(F));
    mFaceGrid->InsertBox(mFaceGrid->KeyOf(box.mMin.data()), mFaceGrid->KeyOf(box.mMax.data()), F);
}

void AdsRemesher::KillFace(std::int64_t F) {
    mAlive[static_cast<std::size_t>(F)] = 0;
    --mNumAlive;
    for (const std::int64_t v : Tri(F)) {
        auto& list = mFacesOf[static_cast<std::size_t>(v)];
        list.erase(std::lower_bound(list.begin(), list.end(), F));
    }
}

// --- setup ---------------------------------------------------------------------

// The edges line cells and side regions name are ridges; a point where such edges
// end, meet or change what they carry is a corner, and so is a vertex cell.
void AdsRemesher::ReadEdgeTags(const std::vector<std::vector<std::int64_t>>& rRingOf,
                               std::vector<std::uint8_t>& rCorner,
                               std::vector<std::uint64_t>& rRidges) {
    std::map<std::uint64_t, AdsEdgeTags> tags;
    for (std::size_t b = 0; b < mrMesh.NumCellBlocks(); ++b) {
        const auto cb = mrMesh.Cells(b);
        const CellType ct = cell_type_from_name(cb.Type());
        if (ct != CellType::Line && ct != CellType::Vertex)
            continue;
        const std::size_t width = ct == CellType::Line ? 2 : 1;
        for (std::size_t c = 0; c < cb.NumCells(); ++c) {
            std::int64_t v[2] = {0, 0};
            for (std::size_t k = 0; k < width; ++k) {
                v[k] = detail::read_int(cb.Conn(), c * width + k);
                if (v[k] < 0 || static_cast<std::size_t>(v[k]) >= mNumInput)
                    throw std::invalid_argument(std::string(kAdsPrefix) + "a cell names point " +
                                                std::to_string(v[k]) + " but the mesh has " +
                                                std::to_string(mNumInput) + " points");
            }
            if (ct == CellType::Vertex)
                rCorner[static_cast<std::size_t>(v[0])] = 1;
            else if (v[0] != v[1])
                tags[detail::edge_key64(v[0], v[1])].mLines.push_back(mBases[b] +
                                                                      static_cast<std::int64_t>(c));
        }
    }
    for (std::size_t r = 0; r < mrMesh.NumRegions(); ++r) {
        const Region& reg = mrMesh.Region(r);
        if (reg.mKind != RegionKind::Side)
            continue;
        const std::int64_t* e = reg.Entries();
        for (std::size_t i = 0; i < reg.NumEntries(); ++i) {
            const std::int64_t cell = e[2 * i], side = e[2 * i + 1];
            if (cell < 0 || cell >= mBases.back())
                continue;
            const auto& ring = rRingOf[static_cast<std::size_t>(cell)];
            if (side < 0 || static_cast<std::size_t>(side) >= ring.size())
                continue;
            const std::int64_t a = ring[static_cast<std::size_t>(side)];
            const std::int64_t b = ring[(static_cast<std::size_t>(side) + 1) % ring.size()];
            if (a != b)
                tags[detail::edge_key64(a, b)].mSides.push_back(
                    {static_cast<std::int32_t>(r), cell, a});
        }
    }
    // what each edge carries, compared at the points between two of them
    using Signature = std::pair<std::vector<std::int32_t>, std::vector<std::int32_t>>;
    std::map<std::int64_t, std::vector<Signature>> at;
    for (auto& [key, tag] : tags) {
        rRidges.push_back(key);
        Signature s;
        for (const std::int64_t c : tag.mLines)
            s.first.push_back(mClasses.mClassOfCell[static_cast<std::size_t>(c)]);
        for (const AdsSideTag& side : tag.mSides)
            s.second.push_back(side.mRegion);
        std::sort(s.first.begin(), s.first.end());
        std::sort(s.second.begin(), s.second.end());
        at[static_cast<std::int64_t>(key >> 32)].push_back(s);
        at[static_cast<std::int64_t>(key & 0xFFFFFFFFull)].push_back(s);
    }
    for (const auto& [v, list] : at)
        if (list.size() != 2 || list[0] != list[1])
            rCorner[static_cast<std::size_t>(v)] = 1;
    mEdgeTags = std::move(tags);
}

// A vertex whose faces form more than one fan is a corner; an edge whose two faces
// wind against each other is a ridge, so nothing is flipped across it.
void AdsRemesher::ForceTopologyFeatures(const std::vector<AdsTriangle>& rTris,
                                        std::vector<std::uint8_t>& rCorner,
                                        std::vector<std::uint64_t>& rRidges) const {
    std::map<std::array<std::int64_t, 2>, int> directed;
    std::vector<std::vector<std::int64_t>> faces(mNumInput);
    for (std::size_t f = 0; f < rTris.size(); ++f)
        for (std::size_t k = 0; k < 3; ++k) {
            const std::int64_t a = rTris[f][k], b = rTris[f][(k + 1) % 3];
            if (++directed[{a, b}] == 2)
                rRidges.push_back(detail::edge_key64(a, b));
            faces[static_cast<std::size_t>(a)].push_back(static_cast<std::int64_t>(f));
        }
    for (std::size_t v = 0; v < mNumInput; ++v) {
        const auto& list = faces[v];
        if (list.size() < 2)
            continue;
        // walk the fan of the first face through shared spokes
        std::vector<std::uint8_t> seen(list.size(), 0);
        std::vector<std::size_t> stack{0};
        seen[0] = 1;
        std::size_t count = 1;
        while (!stack.empty()) {
            const AdsTriangle& t = rTris[static_cast<std::size_t>(list[stack.back()])];
            stack.pop_back();
            for (std::size_t j = 0; j < list.size(); ++j) {
                if (seen[j])
                    continue;
                bool shares = false;
                for (const std::int64_t x : rTris[static_cast<std::size_t>(list[j])])
                    shares = shares || (x != static_cast<std::int64_t>(v) &&
                                        (x == t[0] || x == t[1] || x == t[2]));
                if (shares) {
                    seen[j] = 1;
                    ++count;
                    stack.push_back(j);
                }
            }
        }
        if (count != list.size())
            rCorner[v] = 1;
    }
}

void AdsRemesher::Setup() {
    if (!(mrOptions.mHgrad >= 1.0))
        throw std::invalid_argument(std::string(kAdsPrefix) + "hgrad must be >= 1");
    if (mrOptions.mMaxIterations < 0)
        throw std::invalid_argument(std::string(kAdsPrefix) + "max_iterations must be >= 0");
    if (!(mrOptions.mMinAngle >= 0.0) || mrOptions.mMinAngle > 60.0)
        throw std::invalid_argument(std::string(kAdsPrefix) + "min_angle must be in [0, 60]");
    if (!(mrOptions.mMaxNormalDeviation > 0.0) || mrOptions.mMaxNormalDeviation > 180.0)
        throw std::invalid_argument(std::string(kAdsPrefix) +
                                    "max_normal_deviation must be in (0, 180]");
    mNumInput = mrMesh.NumPoints();
    if (!mrOptions.mFrozen.empty() && mrOptions.mFrozen.size() != mNumInput)
        throw std::invalid_argument(std::string(kAdsPrefix) +
                                    "frozen must have one entry per point");
    if (static_cast<std::uint64_t>(mNumInput) >= (std::uint64_t{1} << 31))
        throw std::invalid_argument(std::string(kAdsPrefix) + "too many points");
    for (const auto cb : mrMesh.CellRange()) {
        const std::string& type = cb.Type();
        const bool polygon = !cb.IsPolyhedron() && type.starts_with("polygon");
        const CellType ct = cell_type_from_name(type);
        if (cb.IsPolyhedron() || (!polygon && cell_type_dimension(ct) == 3))
            throw std::invalid_argument(std::string(kAdsPrefix) + "needs a surface, not '" + type +
                                        "' cells; run extract_surface first (or adapt_volume)");
        if (!polygon && cell_type_dimension(ct) == 1 && ct != CellType::Line)
            throw std::invalid_argument(std::string(kAdsPrefix) + "cannot work on '" + type +
                                        "' cells; run convert_cells(mode=\"linearize\") first");
    }
    const detail::SurfaceEdit edit(mrMesh, "adapt_surface", detail::SurfaceFaces::Triangles);
    if (edit.NumFaces() == 0)
        throw std::invalid_argument(std::string(kAdsPrefix) + "the mesh has no 2-D cells");
    mBases = detail::block_bases(mrMesh);
    mClasses = detail::read_cell_classes(mrMesh, mrOptions.mMaterialArrays, kAdsPrefix);

    // the input rings (for the side regions) and triangles
    std::vector<std::vector<std::int64_t>> ring_of(static_cast<std::size_t>(mBases.back()));
    {
        const detail::SurfaceEdit stored(mrMesh, "adapt_surface", detail::SurfaceFaces::AsStored);
        for (std::size_t f = 0; f < stored.NumFaces(); ++f) {
            const auto face = static_cast<std::int64_t>(f);
            ring_of[static_cast<std::size_t>(stored.CellOf(face))].assign(
                stored.Ring(face), stored.Ring(face) + stored.FaceSize(face));
        }
    }
    detail::SurfaceClassifyInput in;
    in.mPoints = edit.Points();
    std::int64_t collapsed = 0;
    for (std::size_t f = 0; f < edit.NumFaces(); ++f) {
        const std::int64_t* r = edit.Ring(static_cast<std::int64_t>(f));
        if (r[0] == r[1] || r[1] == r[2] || r[2] == r[0]) {
            ++collapsed;
            continue;
        }
        const std::int64_t cell = edit.CellOf(static_cast<std::int64_t>(f));
        in.mFaces.push_back({r[0], r[1], r[2]});
        in.mLabel.push_back(mClasses.mClassOfCell[static_cast<std::size_t>(cell)]);
        mInputCell.push_back(cell);
    }
    if (collapsed > 0)
        Warn("left out " + std::to_string(collapsed) + " triangles that name a point twice");
    if (in.mFaces.empty())
        throw std::invalid_argument(std::string(kAdsPrefix) + "every 2-D cell is degenerate");

    std::vector<std::uint8_t> corner(mNumInput, 0);
    ReadEdgeTags(ring_of, corner, in.mForcedRidges);
    ForceTopologyFeatures(in.mFaces, corner, in.mForcedRidges);
    // a point region's isolated point stays where it is
    for (std::size_t r = 0; r < mrMesh.NumRegions(); ++r) {
        const Region& reg = mrMesh.Region(r);
        if (reg.mKind != RegionKind::Point)
            continue;
        std::vector<std::uint8_t> member(mNumInput, 0), joined(mNumInput, 0);
        const std::int64_t* e = reg.Entries();
        for (std::size_t i = 0; i < reg.NumEntries(); ++i)
            if (e[i] >= 0 && static_cast<std::size_t>(e[i]) < mNumInput)
                member[static_cast<std::size_t>(e[i])] = 1;
        for (const AdsTriangle& t : in.mFaces)
            for (std::size_t k = 0; k < 3; ++k) {
                const std::size_t a = static_cast<std::size_t>(t[k]);
                const std::size_t b = static_cast<std::size_t>(t[(k + 1) % 3]);
                if (member[a] && member[b])
                    joined[a] = joined[b] = 1;
            }
        for (std::size_t v = 0; v < mNumInput; ++v)
            if (member[v] && !joined[v])
                corner[v] = 1;
    }
    ads_unique(in.mForcedRidges);
    in.mForcedCorners = corner;
    // scale
    Vec3 lo = in.mPoints[static_cast<std::size_t>(in.mFaces.front()[0])], hi = lo;
    for (const auto& t : in.mFaces)
        for (const std::int64_t v : t)
            for (std::size_t d = 0; d < 3; ++d) {
                lo[d] = std::min(lo[d], in.mPoints[static_cast<std::size_t>(v)][d]);
                hi[d] = std::max(hi[d], in.mPoints[static_cast<std::size_t>(v)][d]);
            }
    mDiagonal = detail::vec3_norm(detail::vec3_sub(hi, lo));
    if (!(mDiagonal > 0.0))
        throw std::invalid_argument(std::string(kAdsPrefix) + "the surface has no extent");
    if (mrOptions.mHausd > 0.0)
        mHausd = mrOptions.mHausdRelative ? mrOptions.mHausd * mDiagonal : mrOptions.mHausd;
    else
        mHausd = 1e-3 * mDiagonal;
    in.mFeatureAngleDeg = mrOptions.mFeatureAngle;
    in.mCornerAngleDeg = mrOptions.mCornerAngle;
    in.mPreserveFeatures = mrOptions.mPreserveFeatures;
    // Nothing thinner than hausd says where a fold is, and folds in a run of a few
    // triangles are a scan's noise: the distance to the input holds without them.
    in.mThinHeight = mHausd;
    in.mLeastFeature = kAdsLeastFeature * std::min(mHausd, 1e-3 * mDiagonal);
    detail::SurfaceClassification c = detail::classify_surface(in);
    mrResult.mNumPatches = c.mNumPatches;
    mrResult.mNumChains = static_cast<std::int64_t>(c.mChains.size());

    // the store
    mXyz.reserve(mNumInput * 3);
    for (const Vec3& p : in.mPoints)
        mXyz.insert(mXyz.end(), p.begin(), p.end());
    mKind = std::move(c.mKind);
    mFeature = std::move(c.mFeature);
    mChainParam = std::move(c.mChainParam);
    mRidge = std::move(c.mRidgeEdges);
    mChains = std::move(c.mChains);
    mFrozen.assign(mNumInput, 0);
    for (std::size_t v = 0; v < mrOptions.mFrozen.size(); ++v)
        mFrozen[v] = mrOptions.mFrozen[v] != 0;
    mMoved.assign(mNumInput, 0);
    mVersion.assign(mNumInput, 0);
    mFacesOf.assign(mNumInput, {});
    mPatchClass.assign(static_cast<std::size_t>(c.mNumPatches), 0);
    for (std::size_t f = 0; f < in.mFaces.size(); ++f) {
        AddFace(in.mFaces[f], c.mPatch[f]);
        mPatchClass[static_cast<std::size_t>(c.mPatch[f])] = in.mLabel[f];
    }
    for (std::size_t v = 0; v < mNumInput; ++v) {
        mrResult.mNumCorners += Kind(static_cast<std::int64_t>(v)) == TetVertexKind::Corner;
        mrResult.mNumRidgeVertices += Kind(static_cast<std::int64_t>(v)) == TetVertexKind::Ridge;
        mrResult.mNumPointsBefore += Kind(static_cast<std::int64_t>(v)) != TetVertexKind::Interior;
    }
    mrResult.mNumTrianglesBefore = mNumAlive;
    if (mrOptions.mPreserveBoundary) {
        std::vector<std::int64_t> faces;
        for (const auto& e : Edges()) {
            EdgeFaces(e[0], e[1], faces);
            if (faces.size() == 1)
                mFrozen[static_cast<std::size_t>(e[0])] = mFrozen[static_cast<std::size_t>(e[1])] =
                    1;
        }
    }

    mCosNormal = std::cos(mrOptions.mMaxNormalDeviation * kAdsPi / 180.0);
    FindSharpCorners();
    BuildSizes();
    mReference.Build(std::move(in.mPoints), std::move(in.mFaces), std::move(c.mPatch), mHausd,
                     mDiagonal, 0.5 * mrResult.mHmax);
}

// Per point, whether some patch meets it in less than `min_angle`: no triangle of
// that patch there can do better.
void AdsRemesher::FindSharpCorners() {
    mSharpCorner.assign(mNumInput, 0);
    for (std::size_t v = 0; v < mNumInput; ++v) {
        if (Kind(static_cast<std::int64_t>(v)) != TetVertexKind::Corner &&
            Kind(static_cast<std::int64_t>(v)) != TetVertexKind::Ridge)
            continue;
        // the angle between consecutive ridges round the vertex, per patch
        std::map<std::int32_t, double> sector;
        std::map<std::int32_t, int> ridges;
        for (const std::int64_t f : mFacesOf[v]) {
            const AdsTriangle& t = Tri(f);
            std::size_t k = 0;
            while (t[k] != static_cast<std::int64_t>(v))
                ++k;
            const FaceCorners c = Corners(f);
            const std::int32_t patch = mPatch[static_cast<std::size_t>(f)];
            sector[patch] += GeometryUtils::TriangleAnglesDeg(c[0], c[1], c[2])[k];
            ridges[patch] +=
                (RidgeChain(t[k], t[(k + 1) % 3]) >= 0) + (RidgeChain(t[k], t[(k + 2) % 3]) >= 0);
        }
        for (const auto& [patch, angle] : sector)
            if (angle / std::max(1, ridges[patch] / 2) < mrOptions.mMinAngle)
                mSharpCorner[v] = 1;
    }
}

// The largest curvature at each vertex: the eigenvalues of the normal cycle's
// tensor, the sum over the edges of a patch of (turn) x (half length) e e^T over
// the vertex's share of the area, and the turn of the ridge through the vertex.
std::vector<double> AdsRemesher::Curvature() const {
    const std::size_t n = NumVertices();
    std::vector<double> curvature(n, 0.0), area(n, 0.0);
    std::vector<std::map<std::int32_t, std::pair<std::array<double, 9>, double>>> tensor(n);
    std::vector<std::int64_t> faces;
    for (const auto& e : Edges()) {
        EdgeFaces(e[0], e[1], faces);
        const std::int32_t patch = mPatch[static_cast<std::size_t>(faces.front())];
        const Vec3 d = detail::vec3_sub(Point(e[1]), Point(e[0]));
        const double l = detail::vec3_norm(d);
        double turn = 0.0;
        if (RidgeChain(e[0], e[1]) < 0 && faces.size() == 2) {
            const FaceCorners a = Corners(faces[0]), b = Corners(faces[1]);
            const Vec3 na = GeometryUtils::TriangleNormal(a[0], a[1], a[2]);
            const Vec3 nb = GeometryUtils::TriangleNormal(b[0], b[1], b[2]);
            turn =
                std::atan2(detail::vec3_norm(detail::vec3_cross(na, nb)), detail::vec3_dot(na, nb));
            // the fold's sign tells a wave from an arch
            std::size_t k = 0;
            while (Tri(faces[1])[k] == e[0] || Tri(faces[1])[k] == e[1])
                ++k;
            if (detail::vec3_dot(na, detail::vec3_sub(b[k], a[0])) > 0.0)
                turn = -turn;
        }
        if (!(turn != 0.0) || !(l > 0.0))
            continue;
        for (const std::int64_t v : e) {
            auto& t = tensor[static_cast<std::size_t>(v)][patch].first;
            for (std::size_t i = 0; i < 3; ++i)
                for (std::size_t j = 0; j < 3; ++j)
                    t[i * 3 + j] += 0.5 * turn * d[i] * d[j] / l;
        }
    }
    for (std::size_t f = 0; f < mTris.size(); ++f) {
        const FaceCorners c = Corners(static_cast<std::int64_t>(f));
        const double share = GeometryUtils::TriangleTwiceArea(c[0], c[1], c[2]) / 6.0;
        for (const std::int64_t v : mTris[f]) {
            area[static_cast<std::size_t>(v)] += share;
            const auto it = tensor[static_cast<std::size_t>(v)].find(mPatch[f]);
            if (it != tensor[static_cast<std::size_t>(v)].end())
                it->second.second += share;
        }
    }
    for (std::size_t v = 0; v < n; ++v)
        for (const auto& [patch, ta] : tensor[v]) {
            if (!(ta.second > 0.0))
                continue;
            std::array<double, 9> a = ta.first, vec{};
            std::array<double, 3> w{};
            detail::jacobi_eigen_sym(a.data(), 3, w.data(), vec.data(), 1e-24);
            for (const double x : w)
                curvature[v] = std::max(curvature[v], std::abs(x) / ta.second);
        }
    // average over the ring inside a patch, twice: one flat or noisy star says little
    std::vector<std::int64_t> ring;
    for (int pass = 0; pass < 2; ++pass) {
        const std::vector<double> old = curvature;
        for (std::size_t v = 0; v < n; ++v) {
            if (Kind(static_cast<std::int64_t>(v)) != TetVertexKind::Surface)
                continue;
            double sum = area[v] * old[v], weight = area[v];
            Ring(static_cast<std::int64_t>(v), ring);
            for (const std::int64_t x : ring)
                if (Kind(x) == TetVertexKind::Surface) {
                    sum += area[static_cast<std::size_t>(x)] * old[static_cast<std::size_t>(x)];
                    weight += area[static_cast<std::size_t>(x)];
                }
            curvature[v] = weight > 0.0 ? sum / weight : 0.0;
        }
    }
    for (const TetRidgeChain& chain : mChains)
        for (std::size_t i = 1; i + 1 < chain.mPoints.size(); ++i) {
            const Vec3 a = detail::vec3_sub(chain.mPoints[i], chain.mPoints[i - 1]);
            const Vec3 b = detail::vec3_sub(chain.mPoints[i + 1], chain.mPoints[i]);
            const double l = 0.5 * (chain.mArc[i + 1] - chain.mArc[i - 1]);
            if (l > 0.0) {
                const double turn =
                    std::atan2(detail::vec3_norm(detail::vec3_cross(a, b)), detail::vec3_dot(a, b));
                double& k = curvature[static_cast<std::size_t>(chain.mVertices[i])];
                k = std::max(k, turn / l);
            }
        }
    return curvature;
}

void AdsRemesher::Grade() {
    SizeFieldUtils::Grade(mXyz, Edges(), mrOptions.mHgrad, mSize);
}

void AdsRemesher::BuildSizes() {
    const std::size_t n = NumVertices();
    const double hmax = mrOptions.mHmax > 0.0 ? mrOptions.mHmax : mDiagonal / 8.0;
    const double hmin = mrOptions.mHmin > 0.0 ? mrOptions.mHmin : std::min(mHausd, hmax);
    if (hmin > hmax)
        throw std::invalid_argument(std::string(kAdsPrefix) + "hmin must not exceed hmax");
    mSize.assign(n, hmax);
    if (mrOptions.mSizing == AdaptSurfaceSizing::Input) {
        std::vector<double> sum(n, 0.0);
        std::vector<std::int64_t> count(n, 0);
        for (const auto& e : Edges()) {
            const double l = detail::vec3_norm(detail::vec3_sub(Point(e[0]), Point(e[1])));
            for (const std::int64_t v : e) {
                sum[static_cast<std::size_t>(v)] += l;
                ++count[static_cast<std::size_t>(v)];
            }
        }
        for (std::size_t v = 0; v < n; ++v)
            if (count[v] > 0)
                mSize[v] = std::min(hmax, sum[v] / static_cast<double>(count[v]));
    } else {
        // an equilateral triangle of edge h on a sphere of radius R lies
        // R - sqrt(R^2 - h^2 / 3) inside it
        const double error = kAdsChord * mHausd;
        const std::vector<double> curvature = Curvature();
        for (std::size_t v = 0; v < n; ++v)
            if (curvature[v] > 0.0) {
                const double h2 = 6.0 * error / curvature[v] - 3.0 * error * error;
                mSize[v] = std::min(hmax, h2 > 0.0 ? std::sqrt(h2) : 0.0);
            }
        // no longer than the way to the next corner
        std::vector<std::pair<Vec3, std::int64_t>> corners;
        for (std::size_t v = 0; v < n; ++v)
            if (Kind(static_cast<std::int64_t>(v)) == TetVertexKind::Corner)
                corners.emplace_back(Point(static_cast<std::int64_t>(v)), v);
        std::sort(corners.begin(), corners.end());
        for (std::size_t i = 0; i < corners.size(); ++i) {
            const Vec3& p = corners[i].first;
            double h = mSize[static_cast<std::size_t>(corners[i].second)];
            for (std::size_t j = i + 1; j < corners.size() && corners[j].first[0] - p[0] < h; ++j)
                h = std::min(h, detail::vec3_norm(detail::vec3_sub(corners[j].first, p)));
            for (std::size_t j = i; j > 0 && p[0] - corners[j - 1].first[0] < h; --j)
                h = std::min(h, detail::vec3_norm(detail::vec3_sub(corners[j - 1].first, p)));
            mSize[static_cast<std::size_t>(corners[i].second)] = h;
        }
        // nor than the ridge it is on
        for (const TetRidgeChain& chain : mChains)
            for (const std::int64_t v : chain.mVertices)
                mSize[static_cast<std::size_t>(v)] =
                    std::min(mSize[static_cast<std::size_t>(v)], chain.Length());
    }
    if (!mrOptions.mSizeArray.empty()) {
        if (!mrMesh.HasPointData(mrOptions.mSizeArray))
            throw std::invalid_argument(std::string(kAdsPrefix) + "size_array '" +
                                        mrOptions.mSizeArray + "' is not a point_data array");
        const NDArray& a = mrMesh.PointData(mrOptions.mSizeArray);
        if (a.Size() != mNumInput)
            throw std::invalid_argument(std::string(kAdsPrefix) + "size_array '" +
                                        mrOptions.mSizeArray + "' must be one value per point");
        for (std::size_t v = 0; v < n; ++v)
            if (const double h = detail::read_double(a, v); h > 0.0)
                mSize[v] = std::min(mSize[v], h);
    }
    for (double& h : mSize)
        h = std::max(h, hmin);
    Grade();
    mrResult.mHmin = hmin;
    mrResult.mHmax = hmax;
    mrResult.mHausd = mHausd;
}

// --- guards ----------------------------------------------------------------------

double AdsRemesher::LeastAngle(const std::vector<AdsNewFace>& rFaces) const {
    double m = std::numeric_limits<double>::infinity();
    for (const AdsNewFace& f : rFaces)
        m = std::min(m, ads_min_angle(f.mCorners));
    return m;
}

AdsReject AdsRemesher::Check(const std::vector<std::int64_t>& rOld,
                             const std::vector<AdsNewFace>& rNew, double Floor) const {
    if (LeastAngle(rNew) < Floor)
        return AdsReject::Quality;
    Scratch().mCorners.clear();
    Scratch().mPatches.clear();
    std::int64_t near = -1;
    for (const AdsNewFace& f : rNew) {
        const Vec3 n = GeometryUtils::TriangleNormal(f.mCorners[0], f.mCorners[1], f.mCorners[2]);
        const double l = detail::vec3_norm(n);
        if (!(l > 0.0))
            return AdsReject::Inversion;
        // the input's normal under the face: never against it, and near it unless the
        // face turned little from the one it replaces
        detail::SurfaceProjection hit;
        const Vec3 centre = detail::vec3_scale(
            detail::vec3_add(detail::vec3_add(f.mCorners[0], f.mCorners[1]), f.mCorners[2]),
            1.0 / 3.0);
        double cos_input = 1.0;
        if (mReference.Project(centre, f.mPatch, hit, near) && detail::vec3_norm(hit.mNormal) > 0.0)
            cos_input = detail::vec3_dot(n, hit.mNormal) / (l * detail::vec3_norm(hit.mNormal));
        near = hit.mTriangle;
        const double l0 = detail::vec3_norm(f.mOldNormal);
        const double cos_old = l0 > 0.0 ? detail::vec3_dot(n, f.mOldNormal) / (l * l0) : 1.0;
        if (!(cos_input > 0.0) || (cos_old < mCosNormal && cos_input < mCosNormal))
            return AdsReject::Normal;
        Scratch().mCorners.push_back(f.mCorners);
        Scratch().mPatches.push_back(f.mPatch);
    }
    if (!mReference.Contains(Scratch().mCorners, Scratch().mPatches))
        return AdsReject::Hausdorff;
    // the other way: what the old faces covered stays covered by the new ones and
    // the unchanged ones around them
    std::vector<std::int64_t> around;
    Scratch().mOld.clear();
    for (const std::int64_t f : rOld) {
        Scratch().mOld.push_back(Corners(f));
        for (const std::int64_t v : Tri(f))
            around.insert(around.end(), mFacesOf[static_cast<std::size_t>(v)].begin(),
                          mFacesOf[static_cast<std::size_t>(v)].end());
    }
    ads_unique(around);
    for (const std::int64_t f : around)
        if (!std::binary_search(rOld.begin(), rOld.end(), f))
            Scratch().mCorners.push_back(Corners(f));
    if (!mReference.Covers(Scratch().mOld, Scratch().mCorners))
        return AdsReject::Hausdorff;
    if (mFaceGrid && Crosses(rOld, rNew))
        return AdsReject::Intersection;
    return AdsReject::None;
}

bool AdsRemesher::Crosses(const std::vector<std::int64_t>& rOld,
                          const std::vector<AdsNewFace>& rNew) const {
    for (std::size_t i = 0; i < rNew.size(); ++i)
        for (std::size_t j = i + 1; j < rNew.size(); ++j)
            if (ads_meet(rNew[i].mCorners, rNew[j].mCorners))
                return true;
    std::vector<std::int64_t> near;
    for (const AdsNewFace& f : rNew) {
        const detail::BoundingBox3 box = ads_box(f.mCorners);
        near.clear();
        mFaceGrid->ForEachInBox(mFaceGrid->KeyOf(box.mMin.data()),
                                mFaceGrid->KeyOf(box.mMax.data()),
                                [&](const std::vector<std::int64_t>& rIds) {
                                    near.insert(near.end(), rIds.begin(), rIds.end());
                                });
        ads_unique(near);
        for (const std::int64_t g : near) {
            if (!mAlive[static_cast<std::size_t>(g)] ||
                std::binary_search(rOld.begin(), rOld.end(), g))
                continue;
            const FaceCorners c = Corners(g);
            if (!ads_meet(f.mCorners, c))
                continue;
            if (std::none_of(rOld.begin(), rOld.end(),
                             [&](std::int64_t O) { return ads_meet(Corners(O), c); }))
                return true;
        }
    }
    return false;
}

void AdsRemesher::MovedFaces(std::int64_t V, std::int64_t Onto, const Vec3& rP,
                             std::vector<AdsNewFace>& rOut) const {
    rOut.clear();
    for (const std::int64_t f : mFacesOf[static_cast<std::size_t>(V)]) {
        const AdsTriangle& t = Tri(f);
        if (t[0] == Onto || t[1] == Onto || t[2] == Onto)
            continue;
        AdsNewFace face;
        face.mCorners = Corners(f);
        face.mOldNormal =
            GeometryUtils::TriangleNormal(face.mCorners[0], face.mCorners[1], face.mCorners[2]);
        for (std::size_t k = 0; k < 3; ++k)
            if (t[k] == V)
                face.mCorners[k] = rP;
        face.mPatch = mPatch[static_cast<std::size_t>(f)];
        rOut.push_back(face);
    }
}

void AdsRemesher::PushEdge(EdgeQueue& rQueue, std::int64_t A, std::int64_t B, double Key) const {
    const std::int64_t a = std::min(A, B), b = std::max(A, B);
    rQueue.push(
        {Key, a, b, mVersion[static_cast<std::size_t>(a)], mVersion[static_cast<std::size_t>(b)]});
}

// --- split -------------------------------------------------------------------------

// Split the edge at its metric midpoint, put back on its ridge or patch when the
// guards allow, else on the edge itself, which changes nothing.
bool AdsRemesher::SplitEdge(std::int64_t A, std::int64_t B) {
    EdgeFaces(A, B, Scratch().mFaces);
    const std::vector<std::int64_t> faces = Scratch().mFaces;
    if (faces.empty())
        return false;
    if (mrOptions.mPreserveBoundary && faces.size() == 1) {
        CountReject(AdsReject::Class);
        return false;
    }
    const std::size_t a = static_cast<std::size_t>(A), b = static_cast<std::size_t>(B);
    const double t = SizeFieldUtils::MidpointParameter(mSize[a], mSize[b]);
    const Vec3 pa = Point(A), pb = Point(B);
    const Vec3 mid = detail::vec3_add(pa, detail::vec3_scale(detail::vec3_sub(pb, pa), t));
    if (mid == pa || mid == pb)
        return false;
    const std::int32_t chain = RidgeChain(A, B);
    Vec3 target = mid;
    double param = 0.0;
    if (chain >= 0) {
        const auto s = EdgeParams(A, B, chain);
        param = s[0] + (s[1] - s[0]) * t;
        target = mChains[static_cast<std::size_t>(chain)].Eval(param);
    } else {
        mReference.Project(mid, mPatch[static_cast<std::size_t>(faces.front())], target);
    }
    const auto children = [&](const Vec3& rP) {
        Scratch().mNew.clear();
        for (const std::int64_t f : faces)
            for (const std::int64_t replaced : {B, A}) {
                AdsNewFace face;
                face.mCorners = Corners(f);
                face.mOldNormal = GeometryUtils::TriangleNormal(face.mCorners[0], face.mCorners[1],
                                                                face.mCorners[2]);
                for (std::size_t k = 0; k < 3; ++k)
                    if (Tri(f)[k] == replaced)
                        face.mCorners[k] = rP;
                face.mPatch = mPatch[static_cast<std::size_t>(f)];
                Scratch().mNew.push_back(face);
            }
    };
    children(mid);
    const double floor = 0.5 * LeastAngle(Scratch().mNew);
    if (target != mid) {
        children(target);
        if (Check(faces, Scratch().mNew, floor) != AdsReject::None)
            target = mid;
    }
    const std::int64_t m = static_cast<std::int64_t>(NumVertices());
    mXyz.insert(mXyz.end(), target.begin(), target.end());
    mSize.push_back(SizeFieldUtils::Interpolate(mSize[a], mSize[b], t));
    mKind.push_back(
        static_cast<std::uint8_t>(chain >= 0 ? TetVertexKind::Ridge : TetVertexKind::Surface));
    mFeature.push_back(chain >= 0 ? chain : mPatch[static_cast<std::size_t>(faces.front())]);
    mChainParam.push_back(param);
    mFrozen.push_back(0);
    mMoved.push_back(1);
    mVersion.push_back(0);
    mFacesOf.emplace_back();
    for (const std::int64_t f : faces) {
        AdsTriangle lo = Tri(f), hi = lo;
        for (std::size_t k = 0; k < 3; ++k) {
            if (lo[k] == B)
                lo[k] = m;
            if (hi[k] == A)
                hi[k] = m;
        }
        const std::int32_t patch = mPatch[static_cast<std::size_t>(f)];
        KillFace(f);
        AddFace(lo, patch);
        AddFace(hi, patch);
    }
    if (chain >= 0) {
        mRidge.erase(detail::edge_key64(A, B));
        mRidge[detail::edge_key64(A, m)] = chain;
        mRidge[detail::edge_key64(m, B)] = chain;
    }
    ++mVersion[a];
    ++mVersion[b];
    return true;
}

std::int64_t AdsRemesher::SplitPass() {
    EdgeQueue queue;  // keyed by the negative length: longest first
    for (const auto& e : Edges())
        if (const double l = EdgeLength(e[0], e[1]); l > kEdgeLong)
            PushEdge(queue, e[0], e[1], -l);
    std::int64_t applied = 0;
    std::vector<std::int64_t> ring;
    // a bound on the work of one pass, against a size field far below the mesh
    const std::int64_t budget = 4 * mNumAlive + 1024;
    while (!queue.empty() && applied < budget) {
        const EdgeQueueItem e = queue.top();
        queue.pop();
        // an end that was split off another edge keeps this one: only its faces moved
        if (Kind(e.mA) == TetVertexKind::Interior || Kind(e.mB) == TetVertexKind::Interior)
            continue;
        if (!SplitEdge(e.mA, e.mB))
            continue;
        ++applied;
        const std::int64_t m = static_cast<std::int64_t>(NumVertices()) - 1;
        Ring(m, ring);
        for (const std::int64_t x : ring)
            if (const double l = EdgeLength(m, x); l > kEdgeLong)
                PushEdge(queue, m, x, -l);
    }
    return applied;
}

// --- collapse ------------------------------------------------------------------------

AdsReject AdsRemesher::TryCollapse(std::int64_t A, std::int64_t B, double LongLimit,
                                   bool Improve) const {
    const std::size_t a = static_cast<std::size_t>(A);
    const TetVertexKind ka = Kind(A);
    if (mFrozen[a] || ka == TetVertexKind::Corner)
        return AdsReject::Class;
    EdgeFaces(A, B, Scratch().mFaces);
    if (Scratch().mFaces.empty())
        return AdsReject::NotEdge;
    // a surface vertex moves along an edge of its patch, a ridge vertex along its chain
    const std::int32_t chain = RidgeChain(A, B);
    if (ka == TetVertexKind::Surface ? chain >= 0 : chain != mFeature[a])
        return AdsReject::Class;
    // the vertices joined to both ends are the far corners of the faces on the edge
    Ring(A, Scratch().mRingA);
    Ring(B, Scratch().mRingB);
    Scratch().mCommon.clear();
    std::set_intersection(Scratch().mRingA.begin(), Scratch().mRingA.end(),
                          Scratch().mRingB.begin(), Scratch().mRingB.end(),
                          std::back_inserter(Scratch().mCommon));
    std::vector<std::int64_t>& opposite = Scratch().mOpposite;
    opposite.clear();
    for (const std::int64_t f : Scratch().mFaces)
        for (const std::int64_t x : Tri(f))
            if (x != A && x != B)
                opposite.push_back(x);
    ads_unique(opposite);
    if (Scratch().mCommon != opposite)
        return AdsReject::Link;
    if (Scratch().mFaces.size() == mFacesOf[a].size())
        return AdsReject::Link;  // nothing of the star would be left
    // no face twice, and no ridge edge twice
    for (const std::int64_t f : mFacesOf[a]) {
        std::array<std::int64_t, 2> o{};
        std::size_t k = 0;
        for (const std::int64_t x : Tri(f))
            if (x != A)
                o[k++] = x;
        if (o[0] == B || o[1] == B)
            continue;
        EdgeFaces(o[0], o[1], Scratch().mCommon);
        for (const std::int64_t g : Scratch().mCommon)
            if (Tri(g)[0] == B || Tri(g)[1] == B || Tri(g)[2] == B)
                return AdsReject::Link;
    }
    if (ka == TetVertexKind::Ridge)
        for (const std::int64_t x : Scratch().mRingA)
            if (x != B && RidgeChain(A, x) >= 0 && RidgeChain(B, x) >= 0)
                return AdsReject::Link;
    const Vec3 pb = Point(B);
    MovedFaces(A, B, pb, Scratch().mNew);
    const double before = StarMinAngle(A);
    if (Improve) {
        if (LeastAngle(Scratch().mNew) < before + kAdsGain)
            return AdsReject::Quality;
    }
    for (const std::int64_t x : Scratch().mRingA)
        if (x != B && !std::binary_search(opposite.begin(), opposite.end(), x) &&
            EdgeLength(B, x) > LongLimit)
            return AdsReject::Length;
    return Check(mFacesOf[a], Scratch().mNew,
                 Improve ? before + kAdsGain : std::min(before, kAdsAngleFloor));
}

void AdsRemesher::CommitCollapse(std::int64_t A, std::int64_t B) {
    std::vector<std::int64_t> ring;
    Ring(A, ring);
    ++mNumCollapses;
    mTouched.resize(NumVertices(), 0);
    mTouched[static_cast<std::size_t>(A)] = mNumCollapses;
    for (const std::int64_t x : ring)
        mTouched[static_cast<std::size_t>(x)] = mNumCollapses;
    const std::vector<std::int64_t> old = mFacesOf[static_cast<std::size_t>(A)];
    for (const std::int64_t f : old) {
        AdsTriangle t = Tri(f);
        const std::int32_t patch = mPatch[static_cast<std::size_t>(f)];
        KillFace(f);
        if (t[0] == B || t[1] == B || t[2] == B)
            continue;
        for (std::int64_t& v : t)
            if (v == A)
                v = B;
        AddFace(t, patch);
    }
    for (const std::int64_t x : ring) {
        const std::int32_t chain = RidgeChain(A, x);
        if (chain < 0)
            continue;
        mRidge.erase(detail::edge_key64(A, x));
        if (x != B)
            mRidge[detail::edge_key64(B, x)] = chain;
    }
    mKind[static_cast<std::size_t>(A)] = static_cast<std::uint8_t>(TetVertexKind::Interior);
    ++mVersion[static_cast<std::size_t>(A)];
    ++mVersion[static_cast<std::size_t>(B)];
}

AdsRemesher::Collapse AdsRemesher::JudgeCollapse(const EdgeQueueItem& rItem) const {
    // remove the less constrained end first (the lower kind survives), then the other
    Collapse c{rItem, rItem.mB, rItem.mA};
    if (mKind[static_cast<std::size_t>(rItem.mA)] > mKind[static_cast<std::size_t>(rItem.mB)])
        std::swap(c.mRemoved, c.mKept);
    c.mWhy = TryCollapse(c.mRemoved, c.mKept, kEdgeLong, false);
    c.mApply = c.mWhy == AdsReject::None;
    if (!c.mApply && c.mWhy != AdsReject::NotEdge) {
        std::swap(c.mRemoved, c.mKept);
        c.mApply = TryCollapse(c.mRemoved, c.mKept, kEdgeLong, false) == AdsReject::None;
    }
    return c;
}

// The shortest edge first. The next edges of the queue are judged together, in
// parallel, and then applied one by one in the queue's order: a judgement holds
// unless a collapse since has changed a face at either end or at one of their
// neighbours, which is all it looked at, and is made again where one has. So the
// result is that of judging each edge when its turn comes. With
// `avoid_intersections` a judgement looks at every face near by, so there each
// waits for its turn.
std::int64_t AdsRemesher::CollapsePass() {
    EdgeQueue queue;
    for (const auto& e : Edges())
        if (const double l = EdgeLength(e[0], e[1]); l < kEdgeShort)
            PushEdge(queue, e[0], e[1], l);
    const auto stale = [&](const EdgeQueueItem& rE) {
        return mVersion[static_cast<std::size_t>(rE.mA)] != rE.mVersionA ||
               mVersion[static_cast<std::size_t>(rE.mB)] != rE.mVersionB;
    };
    mTouched.resize(NumVertices(), 0);
    std::int64_t judged_at = 0;
    const auto holds = [&](const Collapse& rC) {
        for (const std::int64_t v : {rC.mItem.mA, rC.mItem.mB}) {
            if (mTouched[static_cast<std::size_t>(v)] > judged_at)
                return false;
            for (const std::int64_t f : mFacesOf[static_cast<std::size_t>(v)])
                for (const std::int64_t x : Tri(f))
                    if (mTouched[static_cast<std::size_t>(x)] > judged_at)
                        return false;
        }
        return true;
    };
    const std::size_t batch_size = mFaceGrid ? 1 : 512;
    std::vector<Collapse> batch;
    std::size_t next = 0;
    std::int64_t applied = 0;
    std::vector<std::int64_t> ring;
    for (;;) {
        if (next == batch.size()) {
            next = 0;
            batch.clear();
            for (; !queue.empty() && batch.size() < batch_size; queue.pop())
                if (!stale(queue.top()))
                    batch.push_back({queue.top()});
            if (batch.empty())
                break;
            judged_at = mNumCollapses;
            parallel_for(
                batch.size(), [&](std::size_t i) { batch[i] = JudgeCollapse(batch[i].mItem); }, 8);
        }
        Collapse c;
        if (!queue.empty() && batch[next].mItem > queue.top()) {
            // an edge a collapse of this batch made short
            c.mItem = queue.top();
            queue.pop();
            if (stale(c.mItem))
                continue;
            c = JudgeCollapse(c.mItem);
        } else {
            c = batch[next++];
            if (stale(c.mItem))
                continue;
            if (!holds(c))
                c = JudgeCollapse(c.mItem);
        }
        if (!c.mApply) {
            CountReject(c.mWhy);
            continue;
        }
        CommitCollapse(c.mRemoved, c.mKept);
        ++applied;
        Ring(c.mKept, ring);
        for (const std::int64_t x : ring)
            if (const double l = EdgeLength(c.mKept, x); l < kEdgeShort)
                PushEdge(queue, c.mKept, x, l);
    }
    return applied;
}

// --- flip ----------------------------------------------------------------------------

bool AdsRemesher::TryFlip(std::int64_t A, std::int64_t B, double Gain,
                          std::vector<std::array<std::int64_t, 2>>* pOuter) {
    if (RidgeChain(A, B) >= 0)
        return false;
    EdgeFaces(A, B, Scratch().mFaces);
    if (Scratch().mFaces.size() != 2)
        return false;
    const std::vector<std::int64_t> faces = Scratch().mFaces;
    // f0 = (p, q, c) wound, f1 = (q, p, d): the pair becomes (p, d, c), (d, q, c)
    const AdsTriangle &t0 = Tri(faces[0]), &t1 = Tri(faces[1]);
    std::size_t k0 = 0, k1 = 0;
    while (t0[k0] == A || t0[k0] == B)
        ++k0;
    while (t1[k1] == A || t1[k1] == B)
        ++k1;
    const std::int64_t c = t0[k0], p = t0[(k0 + 1) % 3], q = t0[(k0 + 2) % 3], d = t1[k1];
    if (c == d || t1[(k1 + 1) % 3] != q)
        return false;
    EdgeFaces(c, d, Scratch().mCommon);
    if (!Scratch().mCommon.empty())
        return false;
    const FaceCorners o0 = Corners(faces[0]), o1 = Corners(faces[1]);
    const double before = std::min(ads_min_angle(o0), ads_min_angle(o1));
    const Vec3 pc = Point(c), pd = Point(d), pp = Point(p), pq = Point(q);
    const Vec3 n0 = GeometryUtils::TriangleNormal(o0[0], o0[1], o0[2]);
    const Vec3 n1 = GeometryUtils::TriangleNormal(o1[0], o1[1], o1[2]);
    const std::int32_t patch = mPatch[static_cast<std::size_t>(faces[0])];
    // each new face lies half on each old one: compare it with both together
    const Vec3 n = detail::vec3_add(n0, n1);
    Scratch().mNew.clear();
    Scratch().mNew.push_back({{pp, pd, pc}, patch, n});
    Scratch().mNew.push_back({{pd, pq, pc}, patch, n});
    if (LeastAngle(Scratch().mNew) < before + Gain)
        return false;
    if (const AdsReject why = Check(faces, Scratch().mNew, before + Gain); why != AdsReject::None) {
        CountReject(why);
        return false;
    }
    KillFace(faces[0]);
    KillFace(faces[1]);
    AddFace({p, d, c}, patch);
    AddFace({d, q, c}, patch);
    for (const std::int64_t v : {p, q, c, d})
        ++mVersion[static_cast<std::size_t>(v)];
    if (pOuter)
        for (const auto& e : {std::array<std::int64_t, 2>{p, d}, {d, q}, {q, c}, {c, p}})
            pOuter->push_back({std::min(e[0], e[1]), std::max(e[0], e[1])});
    return true;
}

std::int64_t AdsRemesher::FlipPass() {
    std::int64_t applied = 0;
    std::vector<std::array<std::int64_t, 2>> work = Edges();
    for (int sweep = 0; sweep < 8 && !work.empty(); ++sweep) {
        std::vector<std::array<std::int64_t, 2>> next;
        for (const auto& e : work)
            applied += TryFlip(e[0], e[1], kAdsGain, &next);
        ads_unique(next);
        work = std::move(next);
    }
    return applied;
}

// --- relax ------------------------------------------------------------------------------

Vec3 AdsRemesher::VertexNormal(std::int64_t V) const {
    Vec3 n{0.0, 0.0, 0.0};
    for (const std::int64_t f : mFacesOf[static_cast<std::size_t>(V)]) {
        const FaceCorners c = Corners(f);
        n = detail::vec3_add(n, GeometryUtils::TriangleNormal(c[0], c[1], c[2]));
    }
    return detail::vec3_normalize(n);
}

bool AdsRemesher::OnFeature(std::int64_t V, const Vec3& rP, double Param, Vec3& rOut) const {
    const std::int32_t feature = mFeature[static_cast<std::size_t>(V)];
    if (Kind(V) == TetVertexKind::Ridge) {
        rOut = mChains[static_cast<std::size_t>(feature)].Eval(Param);
        return true;
    }
    return mReference.Project(rP, feature, rOut);
}

bool AdsRemesher::TryMove(std::int64_t V, const Vec3& rTarget, double Param, double Floor) {
    MovedFaces(V, -1, rTarget, Scratch().mNew);
    const std::vector<std::int64_t> old = mFacesOf[static_cast<std::size_t>(V)];
    if (Check(old, Scratch().mNew, Floor) != AdsReject::None)
        return false;
    SetPoint(V, rTarget);
    if (mFaceGrid)
        for (const std::int64_t f : old)
            PlaceFace(f);
    if (Kind(V) == TetVertexKind::Ridge)
        mChainParam[static_cast<std::size_t>(V)] = Param;
    return true;
}

// Surface vertices go towards the centroid of their star, each face weighted by its
// area over the squared size (Dunyach et al.), in the tangent plane and back onto
// their patch; ridge vertices towards the middle of their chain neighbours.
bool AdsRemesher::SmoothVertex(std::int64_t V, double Keep) {
    const auto v = static_cast<std::size_t>(V);
    const TetVertexKind kind = Kind(V);
    const Vec3 p0 = Point(V);
    Vec3 goal = p0, target = p0;
    double param = mChainParam[v];
    if (kind == TetVertexKind::Surface) {
        Vec3 sum{0.0, 0.0, 0.0};
        double weight = 0.0;
        for (const std::int64_t f : mFacesOf[v]) {
            const FaceCorners c = Corners(f);
            double h = 0.0;
            for (const std::int64_t x : Tri(f))
                h += mSize[static_cast<std::size_t>(x)] / 3.0;
            const double w = GeometryUtils::TriangleTwiceArea(c[0], c[1], c[2]) / (h * h);
            sum = detail::vec3_add(
                sum,
                detail::vec3_scale(detail::vec3_add(detail::vec3_add(c[0], c[1]), c[2]), w / 3.0));
            weight += w;
        }
        if (!(weight > 0.0))
            return false;
        const Vec3 n = VertexNormal(V);
        Vec3 d = detail::vec3_sub(detail::vec3_scale(sum, 1.0 / weight), p0);
        d = detail::vec3_sub(d, detail::vec3_scale(n, detail::vec3_dot(d, n)));
        goal = detail::vec3_add(p0, d);
    } else {
        const std::int32_t chain = mFeature[v];
        std::vector<std::int64_t> ring;
        Ring(V, ring);
        double s = 0.0;
        int count = 0;
        for (const std::int64_t x : ring)
            if (RidgeChain(V, x) == chain) {
                s += ChainParam(x, chain, param);
                ++count;
            }
        if (count != 2)
            return false;
        param = 0.5 * (param + 0.5 * s);
    }
    if (!OnFeature(V, goal, param, target) || target == p0)
        return false;
    return TryMove(V, target, param, std::min(StarMinAngle(V), Keep));
}

// One vertex after the other, in ascending order, each seeing the moves before it.
// A move looks no further than the neighbours of the neighbours, so the vertices
// go in rounds, each after the lower ones it can see: the positions are those of
// the plain loop. With `avoid_intersections` it looks at every face near by.
std::int64_t AdsRemesher::SmoothPass() {
    const double keep = std::max(kAdsAngleFloor, mrOptions.mMinAngle);
    const std::size_t nv = NumVertices();
    const auto moves = [&](std::size_t I) {
        const TetVertexKind kind = Kind(static_cast<std::int64_t>(I));
        return !mFrozen[I] && (kind == TetVertexKind::Surface || kind == TetVertexKind::Ridge);
    };
    std::vector<std::int32_t> round(nv, 0);  // 0: does not move
    std::int32_t rounds = 0;
    for (std::size_t v = 0; v < nv; ++v) {
        if (!moves(v))
            continue;
        std::int32_t after = mFaceGrid ? rounds : 0;
        for (const std::int64_t f : mFacesOf[v])
            for (const std::int64_t x : Tri(f))
                if (static_cast<std::size_t>(x) != v)
                    for (const std::int64_t g : mFacesOf[static_cast<std::size_t>(x)])
                        for (const std::int64_t u : Tri(g))
                            if (static_cast<std::size_t>(u) < v)
                                after = std::max(after, round[static_cast<std::size_t>(u)]);
        round[v] = after + 1;
        rounds = std::max(rounds, round[v]);
    }
    std::vector<std::size_t> start(static_cast<std::size_t>(rounds) + 2, 0);
    for (const std::int32_t r : round)
        ++start[static_cast<std::size_t>(r) + 1];
    std::partial_sum(start.begin(), start.end(), start.begin());
    std::vector<std::size_t> order(nv), fill(start.begin(), start.end() - 1);
    for (std::size_t v = 0; v < nv; ++v)
        order[fill[static_cast<std::size_t>(round[v])]++] = v;
    std::vector<std::uint8_t> moved(nv, 0);
    for (std::size_t r = 1; r + 1 < start.size(); ++r)
        parallel_for(
            start[r + 1] - start[r],
            [&](std::size_t i) {
                const std::size_t v = order[start[r] + i];
                moved[v] = SmoothVertex(static_cast<std::int64_t>(v), keep) ? 1 : 0;
            },
            8);
    return std::count(moved.begin(), moved.end(), std::uint8_t{1});
}

// --- the triangles below the least angle ---------------------------------------------------

// Pattern search for the position of V that maximises its star's least angle.
bool AdsRemesher::ImproveVertex(std::int64_t V) {
    const std::size_t v = static_cast<std::size_t>(V);
    const TetVertexKind kind = Kind(V);
    if (mFrozen[v] || (kind != TetVertexKind::Surface && kind != TetVertexKind::Ridge))
        return false;
    std::vector<std::int64_t> ring;
    Ring(V, ring);
    double reach = 0.0;
    for (const std::int64_t x : ring)
        reach += detail::vec3_norm(detail::vec3_sub(Point(x), Point(V)));
    reach /= static_cast<double>(ring.size());
    const Vec3 n = VertexNormal(V);
    std::size_t axis = 0;
    for (std::size_t d = 1; d < 3; ++d)
        if (std::abs(n[d]) < std::abs(n[axis]))
            axis = d;
    Vec3 e{0.0, 0.0, 0.0};
    e[axis] = 1.0;
    const Vec3 u = detail::vec3_normalize(detail::vec3_cross(n, e));
    const Vec3 w = detail::vec3_cross(n, u);
    bool any = false;
    for (const double step : {0.25, 0.125, 0.0625, 0.03125}) {
        for (int moves = 0; moves < 4; ++moves) {
            const Vec3 p0 = Point(V);
            const double s0 = mChainParam[v];
            const double before = StarMinAngle(V);
            double best = before + kAdsGain, best_param = s0;
            Vec3 best_point = p0;
            const int directions = kind == TetVertexKind::Ridge ? 2 : 8;
            for (int k = 0; k < directions; ++k) {
                Vec3 q = p0;
                double param = s0;
                if (kind == TetVertexKind::Ridge) {
                    param = s0 + (k == 0 ? step : -step) * reach;
                    const double length = mChains[static_cast<std::size_t>(mFeature[v])].Length();
                    if (!(param > 0.0) || !(param < length))
                        continue;
                } else {
                    const double angle = 0.25 * kAdsPi * k;
                    q = detail::vec3_add(
                        p0,
                        detail::vec3_add(detail::vec3_scale(u, step * reach * std::cos(angle)),
                                         detail::vec3_scale(w, step * reach * std::sin(angle))));
                }
                Vec3 target;
                if (!OnFeature(V, q, param, target))
                    continue;
                MovedFaces(V, -1, target, Scratch().mNew);
                if (const double angle = LeastAngle(Scratch().mNew); angle > best) {
                    best = angle;
                    best_point = target;
                    best_param = param;
                }
            }
            if (!(best > before + kAdsGain) ||
                !TryMove(V, best_point, best_param, before + kAdsGain))
                break;
            any = true;
        }
    }
    return any;
}

bool AdsRemesher::ImproveFace(std::int64_t F) {
    const AdsTriangle t = Tri(F);
    // its edges, shortest first
    std::array<std::pair<double, std::size_t>, 3> edges;
    for (std::size_t k = 0; k < 3; ++k)
        edges[k] = {detail::vec3_norm(detail::vec3_sub(Point(t[k]), Point(t[(k + 1) % 3]))), k};
    std::sort(edges.begin(), edges.end());
    for (std::size_t i = 3; i-- > 0;)
        if (TryFlip(t[edges[i].second], t[(edges[i].second + 1) % 3], kAdsGain, nullptr)) {
            ++mrResult.mNumSwapped;
            return true;
        }
    for (std::size_t i = 0; i < 2; ++i) {
        const std::int64_t a = t[edges[i].second], b = t[(edges[i].second + 1) % 3];
        for (const auto& [from, onto] : {std::pair{a, b}, std::pair{b, a}})
            if (TryCollapse(from, onto, 1.5 * kEdgeLong, true) == AdsReject::None) {
                CommitCollapse(from, onto);
                ++mrResult.mNumCollapsed;
                return true;
            }
    }
    bool any = false;
    for (const std::int64_t v : t)
        if (ImproveVertex(v)) {
            ++mrResult.mNumSmoothed;
            any = true;
        }
    return any;
}

std::int64_t AdsRemesher::ImprovePass() {
    std::vector<std::pair<double, std::int64_t>> bad;
    for (std::size_t f = 0; f < mTris.size(); ++f)
        if (mAlive[f])
            if (const double a = ads_min_angle(Corners(static_cast<std::int64_t>(f)));
                a < mrOptions.mMinAngle)
                bad.emplace_back(a, static_cast<std::int64_t>(f));
    std::sort(bad.begin(), bad.end());
    std::int64_t applied = 0;
    for (const auto& [angle, f] : bad)
        if (mAlive[static_cast<std::size_t>(f)] && ads_min_angle(Corners(f)) < mrOptions.mMinAngle)
            applied += ImproveFace(f);
    return applied;
}

// --- output ----------------------------------------------------------------------------------

AdsSources AdsRemesher::SourcesOf(std::int64_t V) const {
    const std::size_t v = static_cast<std::size_t>(V);
    if (!mMoved[v])
        return {{V, 1.0}};
    const std::int32_t feature = mFeature[v];
    if (Kind(V) == TetVertexKind::Ridge) {
        const TetRidgeChain& c = mChains[static_cast<std::size_t>(feature)];
        const auto it = std::upper_bound(c.mArc.begin(), c.mArc.end(), mChainParam[v]);
        const std::size_t i = std::clamp<std::size_t>(static_cast<std::size_t>(it - c.mArc.begin()),
                                                      1, c.mArc.size() - 1);
        const double length = c.mArc[i] - c.mArc[i - 1];
        const double s =
            length > 0.0 ? std::clamp((mChainParam[v] - c.mArc[i - 1]) / length, 0.0, 1.0) : 0.0;
        return {{c.mVertices[i - 1], 1.0 - s}, {c.mVertices[i], s}};
    }
    detail::SurfaceProjection hit;
    if (!mReference.Project(Point(V), feature, hit))
        return {};
    const AdsTriangle& t = mReference.Triangles()[static_cast<std::size_t>(hit.mTriangle)];
    const auto at = [&](std::size_t K) -> const Vec3& {
        return mReference.Points()[static_cast<std::size_t>(t[K])];
    };
    const auto w = GeometryUtils::TriangleWeights(hit.mPoint, at(0), at(1), at(2));
    return {{t[0], w[0]}, {t[1], w[1]}, {t[2], w[2]}};
}

// Floating-point rows are blended; other rows are those of the heaviest source.
void AdsRemesher::EmitPointData(const std::vector<std::int64_t>& rOrder,
                                const std::vector<AdsSources>& rSources) {
    std::vector<std::int64_t> heaviest(rOrder.size(), 0);
    for (std::size_t i = 0; i < rOrder.size(); ++i) {
        double w = -1.0;
        for (const auto& [p, weight] : rSources[i])
            if (weight > w) {
                w = weight;
                heaviest[i] = p;
            }
    }
    for (const std::string& name : mrMesh.PointDataNames()) {
        const NDArray& a = mrMesh.PointData(name);
        if (detail::rows(a) != mNumInput) {
            Warn("dropped point_data '" + name + "', which is not one row per point");
            continue;
        }
        NDArray o = detail::subset_gather_rows(a, heaviest);
        if (detail::is_float_dtype(a.Dtype())) {
            const std::size_t nc = a.Size() / mNumInput;
            for (std::size_t i = 0; i < rOrder.size(); ++i) {
                if (rSources[i].size() < 2)
                    continue;
                for (std::size_t k = 0; k < nc; ++k) {
                    double x = 0.0;
                    for (const auto& [p, weight] : rSources[i])
                        if (weight > 0.0)
                            x += weight *
                                 detail::read_double(a, static_cast<std::size_t>(p) * nc + k);
                    detail::write_double(o, i * nc + k, x);
                }
            }
        }
        mrResult.mMesh.AddPointData(name, std::move(o));
    }
}

void AdsRemesher::Emit() {
    Mesh& out = mrResult.mMesh;
    const std::size_t nb = mrMesh.NumCellBlocks();

    // Which input cell lies under each face; its patch has one block and class.
    std::vector<std::vector<std::array<std::int64_t, 2>>> rows(nb);  // (input row, face or edge)
    std::vector<std::vector<std::int64_t>> conn(nb);
    std::vector<std::int64_t> face_cell(mTris.size(), -1);
    for (std::size_t f = 0; f < mTris.size(); ++f) {
        if (!mAlive[f])
            continue;
        const FaceCorners c = Corners(static_cast<std::int64_t>(f));
        const Vec3 centre =
            detail::vec3_scale(detail::vec3_add(detail::vec3_add(c[0], c[1]), c[2]), 1.0 / 3.0);
        detail::SurfaceProjection hit;
        mReference.Project(centre, mPatch[f], hit);
        const std::int64_t cell = mInputCell[static_cast<std::size_t>(hit.mTriangle)];
        const std::size_t b = mClasses
                                  .mClasses[static_cast<std::size_t>(
                                      mPatchClass[static_cast<std::size_t>(mPatch[f])])]
                                  .mBlock;
        rows[b].push_back({cell - mBases[b], static_cast<std::int64_t>(f)});
        conn[b].insert(conn[b].end(), mTris[f].begin(), mTris[f].end());
        face_cell[f] = static_cast<std::int64_t>(rows[b].size()) - 1;
    }

    // Line and side tags: by the input edge under the middle of each ridge edge.
    struct SideRow {
        std::int32_t mRegion;
        std::int64_t mFace;
        std::int64_t mFacet;
    };
    struct LineRow {
        std::int64_t mRow;  // of the input block
        double mArc;        // orders the pieces of one line cell along it
        std::int64_t mA, mB;
        bool operator<(const LineRow& rO) const {
            return mRow != rO.mRow ? mRow < rO.mRow : mArc < rO.mArc;
        }
    };
    std::vector<SideRow> sides;
    std::vector<std::int32_t> patch_of_cell(static_cast<std::size_t>(mBases.back()), -1);
    for (std::size_t f = 0; f < mInputCell.size(); ++f)
        patch_of_cell[static_cast<std::size_t>(mInputCell[f])] = mReference.Patch(f);
    std::vector<std::vector<LineRow>> lines(nb);
    if (!mEdgeTags.empty())
        for (const auto& e : Edges()) {
            const std::int32_t chain = RidgeChain(e[0], e[1]);
            if (chain < 0)
                continue;
            const TetRidgeChain& c = mChains[static_cast<std::size_t>(chain)];
            const auto s = EdgeParams(e[0], e[1], chain);
            const double mid = 0.5 * (s[0] + s[1]);
            const std::size_t i = std::clamp<std::size_t>(
                static_cast<std::size_t>(std::upper_bound(c.mArc.begin(), c.mArc.end(), mid) -
                                         c.mArc.begin()),
                1, c.mArc.size() - 1);
            const auto it = mEdgeTags.find(detail::edge_key64(c.mVertices[i - 1], c.mVertices[i]));
            if (it == mEdgeTags.end())
                continue;
            const std::int64_t first = s[0] <= s[1] ? e[0] : e[1];
            const std::int64_t last = s[0] <= s[1] ? e[1] : e[0];
            for (const std::int64_t cell : it->second.mLines) {
                const auto [b, row] = detail::global_to_block_row(mBases, cell);
                const bool along =
                    detail::read_int(mrMesh.Cells(b).Conn(), static_cast<std::size_t>(row) * 2) ==
                    c.mVertices[i - 1];
                lines[b].push_back(
                    {row, along ? mid : -mid, along ? first : last, along ? last : first});
            }
            std::vector<std::int64_t> faces;
            EdgeFaces(e[0], e[1], faces);
            // Each entry goes to the face on its cell's side of the edge: of its
            // patch, or at least its class, and running along the edge its way.
            std::map<std::int32_t, std::vector<std::int64_t>> taken;
            for (const AdsSideTag& side : it->second.mSides) {
                std::int64_t best = -1, best_facet = 0;
                int best_score = -1;
                const std::int32_t cls =
                    mClasses.mClassOfCell[static_cast<std::size_t>(side.mCell)];
                const std::int64_t from = side.mFrom == c.mVertices[i - 1] ? first : last;
                for (const std::int64_t f : faces) {
                    const auto& used = taken[side.mRegion];
                    if (std::find(used.begin(), used.end(), f) != used.end())
                        continue;
                    const std::int32_t patch = mPatch[static_cast<std::size_t>(f)];
                    const bool same = mPatchClass[static_cast<std::size_t>(patch)] == cls;
                    if (!same && faces.size() > 1)
                        continue;
                    const AdsTriangle& t = Tri(f);
                    std::size_t k = 0;
                    while (detail::edge_key64(t[k], t[(k + 1) % 3]) !=
                           detail::edge_key64(e[0], e[1]))
                        ++k;
                    const int score =
                        2 * (patch == patch_of_cell[static_cast<std::size_t>(side.mCell)]) +
                        (t[k] == from);
                    if (score > best_score) {
                        best_score = score;
                        best = f;
                        best_facet = static_cast<std::int64_t>(k);
                    }
                }
                if (best < 0)
                    continue;
                taken[side.mRegion].push_back(best);
                sides.push_back({side.mRegion, best, best_facet});
            }
        }
    std::int64_t missing = 0;
    std::vector<std::uint64_t> chain_edges;
    if (!mEdgeTags.empty())
        for (const TetRidgeChain& c : mChains)
            for (std::size_t i = 1; i < c.mVertices.size(); ++i)
                chain_edges.push_back(detail::edge_key64(c.mVertices[i - 1], c.mVertices[i]));
    std::sort(chain_edges.begin(), chain_edges.end());
    for (std::size_t b = 0; b < nb; ++b) {
        const auto cb = mrMesh.Cells(b);
        const CellType ct = cell_type_from_name(cb.Type());
        if (ct == CellType::Line) {
            std::sort(lines[b].begin(), lines[b].end());
            for (const LineRow& l : lines[b]) {
                rows[b].push_back({l.mRow, -1});
                conn[b].push_back(l.mA);
                conn[b].push_back(l.mB);
            }
            // a coarsened chain leaves some of its line cells without an edge of their
            // own: only a cell on no ridge was dropped
            for (std::size_t r = 0; r < cb.NumCells(); ++r)
                missing +=
                    !std::binary_search(chain_edges.begin(), chain_edges.end(),
                                        detail::edge_key64(detail::read_int(cb.Conn(), r * 2),
                                                           detail::read_int(cb.Conn(), r * 2 + 1)));
        } else if (ct == CellType::Vertex) {
            for (std::size_t r = 0; r < cb.NumCells(); ++r) {
                const std::int64_t v = detail::read_int(cb.Conn(), r);
                if (Kind(v) == TetVertexKind::Interior) {
                    ++missing;
                    continue;
                }
                rows[b].push_back({static_cast<std::int64_t>(r), -1});
                conn[b].push_back(v);
            }
        }
    }
    if (missing > 0)
        Warn("dropped " + std::to_string(missing) +
             " line or vertex cells that are not on the surface's edges or points");

    // Points: the used ones, in store order (survivors of the input, then new).
    const std::size_t nv = NumVertices();
    std::vector<std::int64_t> remap(nv, -1), order;
    for (std::size_t v = 0; v < nv; ++v)
        if (!mFacesOf[v].empty()) {
            remap[v] = static_cast<std::int64_t>(order.size());
            order.push_back(static_cast<std::int64_t>(v));
        }
    {
        const NDArray& points = mrMesh.Points();
        const std::size_t dim = mrMesh.PointDim();
        NDArray pts = NDArray::Uninit(points.Dtype(), {order.size(), dim});
        for (std::size_t i = 0; i < order.size(); ++i)
            for (std::size_t d = 0; d < dim; ++d)
                detail::write_double(pts, i * dim + d,
                                     mXyz[static_cast<std::size_t>(order[i]) * 3 + d]);
        out.AssignPoints(std::move(pts));
    }
    std::vector<std::int64_t> base(nb + 1, 0);
    for (std::size_t b = 0; b < nb; ++b) {
        const CellType ct = cell_type_from_name(mrMesh.Cells(b).Type());
        const CellType to =
            ct == CellType::Line || ct == CellType::Vertex ? ct : CellType::Triangle;
        const std::size_t width = to == CellType::Triangle ? 3 : (to == CellType::Line ? 2 : 1);
        base[b + 1] = base[b] + static_cast<std::int64_t>(rows[b].size());
        for (std::int64_t& v : conn[b])
            v = remap[static_cast<std::size_t>(v)];
        NDArray c = NDArray::Uninit(DType::Int64, {rows[b].size(), width});
        std::copy(conn[b].begin(), conn[b].end(), c.As<std::int64_t>());
        out.AddCellBlock(cell_type_name(to), std::move(c));
    }

    std::vector<AdsSources> sources(order.size());
    for (std::size_t i = 0; i < order.size(); ++i)
        sources[i] = SourcesOf(order[i]);
    EmitPointData(order, sources);
    for (const std::string& name : mrMesh.CellDataNames()) {
        std::vector<NDArray> blocks;
        for (std::size_t b = 0; b < nb && mrMesh.CellDataNumBlocks(name) == nb; ++b) {
            std::vector<std::int64_t> from;
            from.reserve(rows[b].size());
            for (const auto& r : rows[b])
                from.push_back(r[0]);
            blocks.push_back(detail::subset_gather_rows(mrMesh.CellData(name, b), from));
        }
        if (blocks.size() == nb)
            out.AddCellData(name, std::move(blocks));
        else
            Warn("dropped cell_data '" + name + "', which does not have one entry per block");
    }
    for (const std::string& name : mrMesh.FieldDataNames())
        out.AddFieldData(name, detail::data_owned_copy(mrMesh.FieldData(name)));

    // Regions.
    for (std::size_t r = 0; r < mrMesh.NumRegions(); ++r) {
        const Region& reg = mrMesh.Region(r);
        std::vector<std::int64_t> entries;
        if (reg.mKind == RegionKind::Cell) {
            for (std::size_t b = 0; b < nb; ++b)
                for (std::size_t i = 0; i < rows[b].size(); ++i) {
                    const std::int32_t cls =
                        mClasses.mClassOfCell[static_cast<std::size_t>(mBases[b] + rows[b][i][0])];
                    const auto& in = mClasses.mClasses[static_cast<std::size_t>(cls)].mRegions;
                    if (std::binary_search(in.begin(), in.end(), static_cast<std::int32_t>(r)))
                        entries.push_back(base[b] + static_cast<std::int64_t>(i));
                }
        } else if (reg.mKind == RegionKind::Point) {
            std::vector<std::uint8_t> member(mNumInput, 0);
            const std::int64_t* e = reg.Entries();
            for (std::size_t i = 0; i < reg.NumEntries(); ++i)
                if (e[i] >= 0 && static_cast<std::size_t>(e[i]) < mNumInput)
                    member[static_cast<std::size_t>(e[i])] = 1;
            for (std::size_t i = 0; i < order.size(); ++i) {
                bool all = !sources[i].empty();
                for (const auto& [p, weight] : sources[i])
                    all = all && (weight <= 0.0 || member[static_cast<std::size_t>(p)]);
                if (all)
                    entries.push_back(static_cast<std::int64_t>(i));
            }
        } else {
            std::vector<std::array<std::int64_t, 2>> pairs;
            for (const SideRow& s : sides)
                if (s.mRegion == static_cast<std::int32_t>(r)) {
                    const std::size_t f = static_cast<std::size_t>(s.mFace);
                    const std::size_t b = mClasses
                                              .mClasses[static_cast<std::size_t>(
                                                  mPatchClass[static_cast<std::size_t>(mPatch[f])])]
                                              .mBlock;
                    pairs.push_back({base[b] + face_cell[f], s.mFacet});
                }
            ads_unique(pairs);
            for (const auto& p : pairs)
                entries.insert(entries.end(), p.begin(), p.end());
        }
        out.AddRegion(Region(reg.mName, reg.mKind, reg.mDim, reg.mTag,
                             ads_int64(entries, reg.mKind == RegionKind::Side ? 2 : 1)));
    }
    for (std::size_t i = 0; i < mrMesh.NumPropertySets(); ++i)
        out.AddPropertySet(mrMesh.GetPropertySet(i));
    mrResult.mNumPointsAfter = static_cast<std::int64_t>(order.size());
    mrResult.mNumTrianglesAfter = mNumAlive;
}

// --- driver ------------------------------------------------------------------------------------

/// One split / collapse / flip / relax cycle; false once it changed less than 1%.
bool AdsRemesher::Cycle() {
    std::int64_t changed = 0;
    const auto pass = [&](bool Enabled, const char* pStage, std::int64_t& rCount,
                          std::int64_t (AdsRemesher::*pPass)()) {
        if (!Enabled)
            return std::int64_t{0};
        const auto t0 = AdsClock::now();
        const std::int64_t n = (this->*pPass)();
        rCount += n;
        Time(pStage, t0);
        return n;
    };
    changed += pass(mrOptions.mEnableSplit, "split", mrResult.mNumSplit, &AdsRemesher::SplitPass);
    changed += pass(mrOptions.mEnableCollapse, "collapse", mrResult.mNumCollapsed,
                    &AdsRemesher::CollapsePass);
    changed += pass(mrOptions.mEnableSwap, "swap", mrResult.mNumSwapped, &AdsRemesher::FlipPass);
    pass(mrOptions.mEnableSmooth, "smooth", mrResult.mNumSmoothed, &AdsRemesher::SmoothPass);
    ++mrResult.mIterations;
    return static_cast<double>(changed) >= 0.01 * static_cast<double>(mNumAlive);
}

void AdsRemesher::Run() {
    auto t0 = AdsClock::now();
    Setup();
    const AdsMeasures before = Measure();
    mrResult.mMinAngleBefore = before.mMinAngle;
    mrResult.mMaxAngleBefore = before.mMaxAngle;
    mrResult.mMeanMinAngleBefore = before.mMeanMinAngle;
    mrResult.mAreaBefore = before.mArea;
    Time("setup", t0);
    progress_checkpoint(0.05, "adapt_surface:setup");

    if (mrOptions.mAvoidIntersections) {
        // cells of the mean target size, bounded so a large face spans few of them
        double sum = 0.0;
        for (const double h : mSize)
            sum += h;
        mFaceGrid = std::make_unique<detail::SpatialGrid>(
            std::max(sum / static_cast<double>(mSize.size()), mDiagonal / 64.0));
        for (std::size_t f = 0; f < mTris.size(); ++f)
            if (mAlive[f])
                PlaceFace(static_cast<std::int64_t>(f));
    }

    const int max_it = std::max(1, mrOptions.mMaxIterations);
    for (int it = 0; it < mrOptions.mMaxIterations; ++it) {
        progress_checkpoint(0.05 + 0.65 * (static_cast<double>(it) / static_cast<double>(max_it)),
                            "adapt_surface:iteration");
        if (!Cycle())
            break;
    }
    if (mrOptions.mMinAngle > 0.0) {
        t0 = AdsClock::now();
        for (int round = 0; round < 12; ++round) {
            progress_checkpoint(0.70 + 0.25 * (static_cast<double>(round) / 12.0),
                                "adapt_surface:improve");
            if (ImprovePass() == 0)
                break;
        }
        Time("improve", t0);
    }

    t0 = AdsClock::now();
    const AdsMeasures after = Measure();
    mrResult.mMinAngleAfter = after.mMinAngle;
    mrResult.mMaxAngleAfter = after.mMaxAngle;
    mrResult.mMeanMinAngleAfter = after.mMeanMinAngle;
    mrResult.mAreaAfter = after.mArea;
    std::vector<AdsTriangle> alive;
    for (std::size_t f = 0; f < mTris.size(); ++f) {
        if (!mAlive[f])
            continue;
        alive.push_back(mTris[f]);
        if (ads_min_angle(Corners(static_cast<std::int64_t>(f))) >= mrOptions.mMinAngle)
            continue;
        ++mrResult.mNumBelowMinAngle;
        bool sharp = false;
        for (const std::int64_t v : mTris[f])
            sharp = sharp || (static_cast<std::size_t>(v) < mNumInput &&
                              mSharpCorner[static_cast<std::size_t>(v)]);
        mrResult.mNumBelowAtSharpCorners += sharp;
    }
    mrResult.mMaxDeviation = mReference.Deviation(mXyz, alive);
    if (mrResult.mNumBelowMinAngle > mrResult.mNumBelowAtSharpCorners)
        Warn(std::to_string(mrResult.mNumBelowMinAngle - mrResult.mNumBelowAtSharpCorners) +
             " triangles away from sharper corners of the input are below min_angle");
    if (mrResult.mMaxDeviation > mHausd)
        Warn("the output is " + std::to_string(mrResult.mMaxDeviation / mHausd) +
             " times hausd from the input");
    Emit();
    Time("output", t0);
    for (const char* stage : {"setup", "split", "collapse", "swap", "smooth", "improve", "output"})
        mrResult.mTimings.emplace_back(stage, mTimes.count(stage) ? mTimes[stage] : 0.0);
}

}  // namespace

AdaptSurfaceSizing adapt_surface_sizing_from_name(const std::string& rName) {
    if (rName == "geometry")
        return AdaptSurfaceSizing::Geometry;
    if (rName == "input")
        return AdaptSurfaceSizing::Input;
    throw std::invalid_argument(std::string(kAdsPrefix) + "unknown sizing '" + rName +
                                "' (geometry or input)");
}

AdaptSurfaceResult adapt_surface(const Mesh& rMesh, const AdaptSurfaceOptions& rOptions) {
    AdaptSurfaceResult result;
    AdsRemesher(rMesh, rOptions, result).Run();
    return result;
}

}  // namespace meshioplusplus
