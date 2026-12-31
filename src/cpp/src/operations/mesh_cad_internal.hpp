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

#pragma once

/**
 * @file operations/mesh_cad_internal.hpp
 * @brief Internal types and helpers shared across the mesh_cad implementation units.
 *
 * Operation-private (not installed).
 */

// for the contract and doc/mesh_cad.md for the algorithm. Anonymous-namespace
// helpers are prefixed `mcad_` (the amalgamation concatenates every
// translation unit into one).

// System includes
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <numbers>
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
#include "../detail/arena_allocator.hpp"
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

namespace meshioplusplus::detail::mcad_detail {

constexpr const char* kMcadPrefix = "meshio++: mesh_cad_surface: ";
constexpr double kMcadPi = std::numbers::pi;
constexpr double kMcadQuadFloor = 0.3;
extern std::atomic<std::uint64_t> g_mcad_face_order_seed;
using Vec2 = detail::EdgeVec2;
using Vec3 = detail::EdgeVec3;
using McadUnionFind = detail::UnionFind<std::size_t>;

[[noreturn]] void mcad_fail(const std::string& rWhat);
std::string mcad_why(const std::exception& rE);
std::vector<std::size_t> mcad_face_order(std::size_t N);
double mcad_segment_distance(const Vec3& rP, const Vec3& rA, const Vec3& rB);
BrepCurve mcad_line(double U0, double V0, double U1, double V1);
std::vector<std::size_t> mcad_chain(const BrepLoop& rLoop);

class McadGrid {
public:
    explicit McadGrid(double Cell) : mCell(Cell), mPoints(mArena), mSegments(mArena) {}
    using Key = std::array<std::int64_t, 3>;
    Key KeyOf(const Vec3& rP) const {
        return {static_cast<std::int64_t>(std::floor(rP[0] / mCell)),
                static_cast<std::int64_t>(std::floor(rP[1] / mCell)),
                static_cast<std::int64_t>(std::floor(rP[2] / mCell))};
    }
    void AddPoint(const Vec3& rP) { Link(mPoints, KeyOf(rP), mPointAt, rP); }
    void AddSegment(const Vec3& rA, const Vec3& rB) {
        const Vec3 m{0.5 * (rA[0] + rB[0]), 0.5 * (rA[1] + rB[1]), 0.5 * (rA[2] + rB[2])};
        Link(mSegments, KeyOf(m), mSegmentAt, {rA, rB});
        mLongest = std::max(mLongest, detail::vec3_norm(detail::vec3_sub(rA, rB)));
    }
    void Reserve(std::size_t NumPoints, std::size_t NumSegments) {
        mPointAt.reserve(NumPoints);
        mSegmentAt.reserve(NumSegments);
    }
    /// Whether a point lies within `Rp` of a point or `Rs` of a segment.
    bool Near(const Vec3& rP, double Rp, double Rs) const {
        const Key k = KeyOf(rP);
        const auto reach = [&](double R) {
            return static_cast<std::int64_t>(std::ceil(R / mCell));
        };
        const std::int64_t rp = reach(Rp);
        for (std::int64_t i = -rp; i <= rp; ++i)
            for (std::int64_t j = -rp; j <= rp; ++j)
                for (std::int64_t l = -rp; l <= rp; ++l) {
                    const auto it = mPoints.find({k[0] + i, k[1] + j, k[2] + l});
                    if (it == mPoints.end())
                        continue;
                    for (std::int64_t q = it->second; q >= 0;) {
                        const auto& r_q = mPointAt[static_cast<std::size_t>(q)];
                        if (detail::vec3_norm(detail::vec3_sub(r_q.mItem, rP)) < Rp)
                            return true;
                        q = r_q.mNext;
                    }
                }
        // A segment within Rs has its midpoint within Rs + half its length.
        const std::int64_t rs = reach(Rs + 0.5 * mLongest);
        for (std::int64_t i = -rs; i <= rs; ++i)
            for (std::int64_t j = -rs; j <= rs; ++j)
                for (std::int64_t l = -rs; l <= rs; ++l) {
                    const auto it = mSegments.find({k[0] + i, k[1] + j, k[2] + l});
                    if (it == mSegments.end())
                        continue;
                    for (std::int64_t q = it->second; q >= 0;) {
                        const auto& r_s = mSegmentAt[static_cast<std::size_t>(q)];
                        if (mcad_segment_distance(rP, r_s.mItem[0], r_s.mItem[1]) < Rs)
                            return true;
                        q = r_s.mNext;
                    }
                }
        return false;
    }

private:
    struct KeyHash {
        std::size_t operator()(const Key& rK) const {
            std::uint64_t h = 1469598103934665603ull;
            for (const std::int64_t v : rK) {
                h ^= static_cast<std::uint64_t>(v);
                h *= 1099511628211ull;
            }
            return static_cast<std::size_t>(h);
        }
    };
    // A cell's items are a list through one array, the latest first (`Near`
    // asks only whether one is near, so their order does not matter).
    template <class T>
    struct Linked {
        T mItem;
        std::int64_t mNext;
    };
    using Heads = detail::ArenaUnorderedMap<Key, std::int64_t, KeyHash>;
    template <class T>
    static void Link(Heads& rHeads, const Key& rK, std::vector<Linked<T>>& rAt, const T& rItem) {
        const auto [it, fresh] = rHeads.emplace(rK, -1);
        rAt.push_back({rItem, it->second});
        it->second = static_cast<std::int64_t>(rAt.size()) - 1;
    }

    double mCell;
    double mLongest = 0.0;
    detail::ScopedArena mArena;
    Heads mPoints, mSegments;
    std::vector<Linked<Vec3>> mPointAt;
    std::vector<Linked<std::array<Vec3, 2>>> mSegmentAt;
};

struct McadUse {
    std::size_t mFace = 0;
    std::int64_t mTrimIndex = -1;
    const BrepCurve* pCurve = nullptr;
    bool mForward = true;
    std::size_t mLoopSize = 1;  ///< trims in its loop
    bool mEmbedded = false;     ///< a curve inside the face, not on a loop
    std::int64_t mEdge = -1;
    bool mSame = true;  ///< runs the way its edge's master does
    /// A closed use rotated onto its master's corner: the arc length along
    /// its trace where it now starts and ends; -1 for none.
    double mStartLength = -1.0;
    std::vector<double> mParams;     ///< along this use, ends included
    std::vector<std::int64_t> mIds;  ///< mesh points along this use, ends included
    MeshCadFaceStatus mFail = MeshCadFaceStatus::Ok;
    std::string mWhy;
};

struct McadEdge {
    std::int64_t mBrepEdge = -1;
    std::vector<std::size_t> mUses;  ///< ascending
    /// The use sampled, whose points the others share: the first, unless a
    /// closed edge's uses start apart and a later one cannot be rotated.
    std::size_t mMaster = 0;
    detail::EdgeSamples mSamples;
    std::int64_t mFirstInterior = 0;
    MeshCadFaceStatus mFail = MeshCadFaceStatus::Ok;
    std::string mWhy;
};

struct McadLopAsk {
    std::size_t mEdge = 0;
    std::size_t mPiece = 0;
    std::size_t mEnd = 0;
    double mDistance = 0.0;
};

struct McadFace {
    bool mUsable = false;
    std::unique_ptr<detail::BrepSurfaceEval> pSurface;
    std::vector<BrepCurve> mSynthetic;
    std::vector<std::vector<std::size_t>> mLoops;  ///< use indices per loop
    std::vector<std::size_t> mEmbedded;            ///< use indices of its embedded edges
    /// Embedded edges left out, with why, warned in face order.
    std::vector<std::pair<std::size_t, std::string>> mSkipped;
    std::size_t mSkippedBefore = std::string::npos;  ///< mSkipped's size before meshing
    MeshCadFaceRecord mRecord;
    std::vector<Vec3> mInterior;
    std::vector<std::array<std::int64_t, 3>> mTriangles;  ///< < 0: -(1 + interior index)
    /// Boundary pieces refinement asks to split: (edge, master piece, the
    /// end at a sharp corner: 0 none, 1 the piece's start, 2 its end).
    std::vector<std::array<std::size_t, 3>> mAsks;
    /// Corner lopping's asks (6.2.3), and the corners the last meshing
    /// lopped, by position, with what is reported of each.
    std::vector<McadLopAsk> mLopAsks;
    std::vector<std::pair<Vec3, MeshCadLoppedCorner>> mLopped;
    std::array<std::int64_t, kMeshCadAngleBins> mHistogram{};
    /// Triangles under min_angle that refinement leaves where the face's
    /// metric departs too far from its plane's, warned in face order.
    std::int64_t mNumStretched = 0;
    /// Refinement spent the face's share of max_points; the face is then
    /// meshed unrefined (`mUnrefined`) and warned.
    bool mRefineBudgetReached = false;
    bool mUnrefined = false;
    /// Points refinement inserted in the face over every round so far: each
    /// round meshes the face again, so the bound is on their sum.
    std::int64_t mRefinedSoFar = 0;
    /// The face asked for boundary splits, so it is meshed again and its
    /// smoothing was left for that meshing; and `mRefinedSoFar` before it,
    /// so the same meshing can be made again, smoothed.
    bool mSmoothingDeferred = false;
    std::int64_t mRefinedBefore = 0;
    /// Curved elements (order 2 and 3, roadmap 6.6), per triangle of
    /// `mTriangles`: each edge k (corner k to corner k + 1) runs along a
    /// boundary piece (its nodes the edge's, made at assembly) or holds
    /// nodes of the face's own (`mHighOrder`, from corner k); the centre
    /// (order 3); and the face's normal there, the sign of the element's
    /// Jacobian.
    struct CurvedEdge {
        std::int64_t mEdge = -1;                     ///< boundary: the McadEdge
        std::int64_t mPiece = -1;                    ///< its master piece
        bool mReversed = false;                      ///< runs against the master
        std::array<std::int64_t, 2> mNodes{-1, -1};  ///< interior: into mHighOrder
    };
    std::vector<std::array<CurvedEdge, 3>> mCurvedEdges;
    std::vector<std::int64_t> mCurvedCentre;
    std::vector<Vec3> mCurvedNormal;
    std::vector<Vec3> mHighOrder;
    /// The parameters each of `mHighOrder` was lifted from (untangling,
    /// 6.6.3, moves them there).
    std::vector<Vec2> mHighOrderUv;
    /// Per curved element: its corners' parameters (a pole corner's taken
    /// toward the other two), for the centres all-quad splitting lifts.
    std::vector<std::array<Vec2, 3>> mCurvedCornerUv;
    /// Pole rings (6.4.2) were placed in the face's latest meshing.
    bool mPoleRingsPlaced = false;
    /// In some meshing its unrefined triangulation folded on the surface
    /// (6.4.3): it asks for boundary splits even when no angle or size is
    /// sought, so the rounds run.
    bool mNeedsRounds = false;
    /// Every triangle of its latest meshing collapsed (6.5.7).
    bool mCollapsed = false;
    /// In its latest curved meshing (6.6.3) a triangle had two sides along
    /// one edge: their corner is a straight angle on the curve, where the
    /// element's Jacobian vanishes, which no node can move.
    bool mStraightCorner = false;
    /// By boundary point: a corner virtual edges suppress (6.5.2), left out
    /// of the face's loops; null when there are none.
    const std::vector<char>* pSuppressed = nullptr;
    /// Mesh it with a small interior grid whatever its size: set after a
    /// meshing collapsed, kept for every later one.
    bool mForceInterior = false;
    /// Its latest meshing left a fold (6.4.3), and how many meshings in a
    /// row did.
    bool mFolded = false;
    int mFoldStreak = 0;
    /// Mesh it in its mean metric whatever the options: set after a
    /// meshing in the varying metric folded (6.4.1), kept for every later
    /// one.
    bool mMeanMetric = false;
    /// The first meshing of a sized run (6.3): each point of the face with
    /// the surface's normal and largest principal curvature there.
    std::vector<detail::MeshCadSizeSample> mSizeSamples;
    /// The discrete reparametrisation (6.4.4): measured on the face's first
    /// meshing, then kept; a face that takes it and later cannot (a
    /// flattening that folds once its boundary is split) is declined for
    /// every later meshing.
    enum class Route : std::uint8_t { Unmeasured, Below, Taken, Declined };
    Route mRoute = Route::Unmeasured;
    double mRouteCond = 0.0;
    double mRouteCondDisc = 0.0;
    std::int32_t mRouteMethod = 0;
    std::string mRouteWhy;
    /// Per loop and use: walked against the use (a merged sliver's, 6.5.2);
    /// empty for every use forward.
    std::vector<std::vector<char>> mLoopReversed;
    /// Virtual faces (6.5.2): on a host, the slivers meshed with it in the
    /// order they joined, and the group's merged loops (the host's with each
    /// shared run replaced by the joining sliver's other uses); on a sliver,
    /// its host (-1 for none).
    std::vector<std::size_t> mMergedSlivers;
    std::int64_t mMergedInto = -1;
    std::vector<std::vector<std::size_t>> mMergedLoops;
    std::vector<std::vector<char>> mMergedReversed;
    /// Per sliver joined: the edges it shares with the group, left out of
    /// the mesh.
    std::vector<std::vector<std::size_t>> mSharedEdges;
    /// Why a merge found was undone (on the host it was found with).
    std::string mMergeWhy;
    /// A merged meshing's triangles: 0 the host's, 1 the sliver's (by the
    /// coarse triangle holding each centroid).
    std::vector<std::int32_t> mTriOwner;
};

struct McadQuality {
    double mMinAngleDeg = 0.0;
    std::int64_t mSmoothIterations = 0;
    MeshCadSmoothing mSmoothMethod = MeshCadSmoothing::Laplacian;
    std::vector<char> mPole;     ///< by mesh point: a pole's corner
    std::int64_t mNumFaces = 1;  ///< faces meshed, sharing max_points
    /// A face that asks for boundary splits is not smoothed: the next round
    /// meshes it again (or, when the rounds stop, `mDeferSmoothing` off).
    bool mDeferSmoothing = false;
    /// The size field of a sized run (6.3); null: `target_size` everywhere.
    const detail::MeshCadSizeField* pSize = nullptr;
    /// The metric source (6.10.2); null for none. Refinement judges in it,
    /// and with `mNoSizeRefine` not at all.
    const detail::MeshCadMetricField* pMetric = nullptr;
    /// Record each face's size samples (the first meshing of a sized run).
    bool mCollectSizes = false;
    /// Do not refine for `pSize` (a face meshed unrefined after spending its
    /// points); the lattice still follows it.
    bool mNoSizeRefine = false;
    /// Corner lopping (6.2.3) in place of concentric shells, and the balls'
    /// radii carried between meshings by corner position: the smallest any
    /// face's meshing or any split left.
    bool mLopCorners = false;
    const std::map<Vec3, double>* pLopRadius = nullptr;
    /// Untangling (6.6.3): a curved element with two sides on one edge sets
    /// the face's `mStraightCorner`.
    bool mUntangle = false;
};

struct McadEntry {
    std::int64_t mId = 0;
    Vec2 mUv{};
    std::size_t mUse = 0;
    std::size_t mK = 0;
    /// Walked against its use (a merged sliver's loop, 6.5.2): the piece to
    /// the next sample is `mK - 1`.
    bool mReversed = false;
};

struct McadPlane {
    std::vector<std::vector<McadEntry>> mLoops;
    std::size_t mTotal = 0;
    std::vector<std::array<Vec3, 2>> mJac;  ///< (S_u, S_v) on a 9 x 9 grid of the box
    std::vector<Vec3> mJacAt;               ///< S at each of them
    double mL11 = 1.0;
    double mL12 = 0.0;
    double mL22 = 1.0;
    std::vector<Vec2> mXs;  ///< the loops' samples in x, loop after loop
    double mXlo[2] = {0.0, 0.0};
    double mXhi[2] = {0.0, 0.0};
    bool mInRange = true;  ///< every mapped sample within the exact predicates' range
    /// Meshed in a flattening of its coarse mesh (6.4.4): `ToUv` gives the
    /// flattening's coordinates, which the disc carries to the parameters.
    const detail::McadDisc* pDisc = nullptr;

    Vec2 ToX(const Vec2& rUv) const { return {mL11 * rUv[0] + mL12 * rUv[1], mL22 * rUv[1]}; }
    Vec2 ToUv(const Vec2& rX) const {
        const double v = rX[1] / mL22;
        return {(rX[0] - mL12 * v) / mL11, v};
    }
};

struct McadCrossings {
    std::vector<std::array<std::size_t, 2>> mAsks;  ///< (edge, master piece) to halve
    std::vector<std::size_t> mDrop;                 ///< embedded uses that cannot be separated
    bool mStuck = false;  ///< its loops meet where the curves themselves meet
};

std::array<double, 3> mcad_angles(const Vec3& rA, const Vec3& rB, const Vec3& rC);
double mcad_min_angle(const Vec3& rA, const Vec3& rB, const Vec3& rC);
double mcad_ratio(const Vec3& rA, const Vec3& rB, const Vec3& rC);
double mcad_piece_turning(const detail::TrimTrace& rTrace, double T0, double T1);
std::int64_t mcad_straighten(int Order, const std::vector<std::array<std::int64_t, 10>>& rElems,
                             const std::vector<Vec3>& rNormal, double* pX,
                             std::int64_t& rStillInvalid, std::vector<char>* pStraight = nullptr);
std::int64_t mcad_straighten_mixed(int Order,
                                   const std::vector<detail::CurvedUntangleElement>& rEls,
                                   double* pX, std::int64_t& rStillInvalid,
                                   std::vector<char>* pStraight = nullptr);
void mcad_untangle_edges(int Order, const std::vector<std::array<std::int64_t, 10>>& rElems,
                         const std::vector<Vec3>& rNormal, double* pX,
                         std::vector<McadFace>& rFaces, const std::vector<std::int64_t>& rHighBase,
                         const std::vector<McadEdge>& rEdges,
                         const std::vector<std::optional<detail::TrimTrace>>& rTraces,
                         std::size_t NpLinear, const std::vector<std::size_t>& rPieceEdge,
                         const std::vector<std::array<double, 3>>& rPieceFrac);
void mcad_check_options(const MeshCadSurfaceOptions& rO);
bool mcad_stretched(const Vec3& rSu, const Vec3& rSv, const McadPlane& rPl);
McadPlane mcad_face_plane(const McadFace& rF, const std::vector<McadUse>& rUses,
                          const std::vector<std::optional<detail::TrimTrace>>& rTraces);
bool mcad_disc_plane(McadPlane& rPl, const detail::McadDisc& rDisc);
detail::McadCoarseMesh mcad_glue(const detail::McadCoarseMesh& rHost,
                                 const detail::McadCoarseMesh& rSliver,
                                 const std::set<std::int64_t>& rShared, std::string& rWhy);
McadCrossings mcad_face_crossings(const McadFace& rF, const std::vector<McadUse>& rUses,
                                  const std::vector<std::optional<detail::TrimTrace>>& rTraces,
                                  const std::vector<McadEdge>& rEdges, double Tol);

// mesh_cad_face.cpp
void mcad_mesh_face(McadFace& rF, const BrepFace& rBrepFace, const std::vector<McadUse>& rUses,
                    const std::vector<std::optional<detail::TrimTrace>>& rTraces,
                    const std::vector<Vec3>& rBoundary, const MeshCadSurfaceOptions& rO,
                    const McadQuality& rQ, detail::McadCoarseMesh* pSnapshot = nullptr,
                    const detail::McadDisc* pDisc = nullptr);

// mesh_cad_assemble.cpp
/// A curved element made straight-sided: where, and its longest side.
struct McadFold {
    std::size_t mFace = 0;
    Vec3 mX{0.0, 0.0, 0.0};
    double mSize = 0.0;
};

struct McadAssembleInput {
    const BrepInfo& rBrep;
    const MeshCadSurfaceOptions& rOptions;
    const MeshCadSurfaceExtras& rExtras;
    MeshCadSurfaceExtrasReport* pExtrasReport;
    const detail::MeshCadMetricField* pMetric;
    int mQuadOrder;
    MeshCadSurfaceResult& rResult;
    std::vector<McadFace>& rFaces;
    const std::vector<McadUse>& rUses;
    const std::vector<std::optional<detail::TrimTrace>>& rTraces;
    const std::vector<McadEdge>& rEdges;
    const std::vector<Vec3>& rBoundary;
    const std::vector<char>& rSuppressed;
    const std::vector<MeshCadMergedFace>& rMergedFound;
    std::int64_t mBoundaryRefinement;
    double mTol;
    const detail::MeshCadSizeField* pSize;
    std::vector<detail::MeshCadSizeSample>* pSamples;
    std::vector<std::vector<std::int64_t>>* pChains;
    const std::vector<double>& rEdgeTol;
    std::map<std::pair<std::size_t, std::string>, std::pair<double, double>>& rTolAccepted;
    const std::vector<double>& rProjectionAccepted;
    std::vector<McadFold>* pFolds;
};

MeshCadSurfaceResult mcad_assemble_and_curve(McadAssembleInput& rIn);

/// Meshing with the folded elements noted, and some faces meshed smaller.
struct McadFoldRun {
    std::vector<McadFold> mFolds;                     ///< out: the elements straightened
    std::vector<char> mFiner;                         ///< the faces meshed by `pSize`
    const detail::MeshCadSizeField* pSize = nullptr;  ///< and the edges about them; null for none
};

/// One meshing of a B-rep's faces. `Run` goes through the phases in the order they are declared;
/// the methods after them are what several phases share.
class McadSurfaceRun {
public:
    McadSurfaceRun(const BrepInfo& rBrep, const MeshCadSurfaceOptions& rOptions,
                   const MeshCadSurfaceExtras& rExtras)
        : mrBrep(rBrep), mrOptions(rOptions), mExtras(rExtras), mTargetSize(rOptions.mTargetSize) {}

    MeshCadSurfaceResult Run();

    const detail::MeshCadSizeField* mpSize = nullptr;
    const detail::MeshCadSizeField* mpFiner = nullptr;  ///< the smaller field of `mpFolds`
    const detail::MeshCadMetricField* mpMetric = nullptr;
    std::vector<detail::MeshCadSizeSample>* mpSamples = nullptr;
    std::vector<std::vector<std::int64_t>>* mpChains = nullptr;
    MeshCadSurfaceExtrasReport* mpExtrasReport = nullptr;
    McadFoldRun* mpFolds = nullptr;
    bool mVirtualEdges = false;
    int mQuadOrder = 1;

private:
    // mesh_cad_edges.cpp
    void SetTolerance();
    void ReadFaces();
    void ReadEdges();
    void ReadModelTolerance();
    void PairTrims();
    void DeclaredTolerances();
    void RotateClosedEdges();
    void JoinCorners();
    void SampleEdges();
    void SuppressCorners();
    void SeparateLoops();
    // mesh_cad_refine.cpp
    void SetQuality();
    void MergeSlivers();
    void RefineBoundary();

    void Warn(const std::string& rMessage);
    /// The trace of a use that has one (`Live`, or of a usable face).
    const detail::TrimTrace& Trace(std::size_t U) const {
        return *mTraces[U];  // NOLINT(bugprone-unchecked-optional-access): see above
    }
    bool Live(std::size_t U) const {
        return mFaces[mUses[U].mFace].mUsable && mTraces[U].has_value();
    }
    void Accepted(std::int64_t E, double Gap, const char* pWhere, double Declared);
    bool Closed3d(std::size_t U) const;
    Vec3 EndPoint(std::size_t U, int End) const;
    void Carry(std::size_t E);
    void AssignIds();
    void Separate(std::vector<char> check);
    void ResetFace(std::size_t F);
    void MeshFaces(bool Defer, bool Again, const std::vector<char>* pOnly = nullptr);

    const BrepInfo& mrBrep;
    const MeshCadSurfaceOptions& mrOptions;
    const MeshCadSurfaceExtras mExtras;
    const double mTargetSize;
    MeshCadSurfaceResult mResult;
    double mTol = 0.0;
    double mGapFail = 0.0;
    double mModelTol = 0.0;
    double mMaxGap = 0.0;

    std::vector<McadFace> mFaces;
    std::vector<McadUse> mUses;
    std::vector<std::optional<detail::TrimTrace>> mTraces;  // one per use
    std::unordered_map<std::int64_t, std::size_t> mFaceById;
    std::unordered_map<std::string, std::size_t> mFaceByName;
    std::map<std::pair<std::size_t, std::int64_t>, std::size_t> mUseByTrim;
    std::vector<McadEdge> mEdges;
    // (edge, gap): trims paired only under the model's tolerance.
    std::vector<std::pair<std::size_t, double>> mPairingAccepted;
    std::vector<double> mEdgeTol;    // per edge
    std::vector<double> mCornerTol;  // per edge
    // (edge, where): the largest gap a declared tolerance accepted there,
    // and the tolerance that accepted it.
    std::map<std::pair<std::size_t, std::string>, std::pair<double, double>> mTolAccepted;
    std::vector<double> mProjectionAccepted;                 // per edge
    std::vector<std::pair<std::size_t, double>> mVertexTol;  // (slot, tolerance)
    std::vector<std::int64_t> mCornerId;                     // per slot
    std::vector<Vec3> mBoundary;                             // corners, then the edges' interiors
    std::size_t mNumCorners = 0;
    std::vector<double> mEdgeGap;   // per edge
    std::vector<char> mSuppressed;  // per corner, with `mVirtualEdges`
    McadQuality mQuality;
    std::map<Vec3, double> mLopRadius;
    std::vector<MeshCadMergedFace> mMergedFound;
    std::int64_t mBoundaryRefinement = 0;
};

}  // namespace meshioplusplus::detail::mcad_detail
