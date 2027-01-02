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
 * @file detail/tet_plc.hpp
 * @brief `TetPlc`: tetrahedra inside a triangle surface whose triangles they
 * keep, by constrained Delaunay tetrahedralization.
 *
 * The method is that of L. Diazzi, D. Panozzo, A. Vaxman and M. Attene,
 * "Constrained Delaunay Tetrahedrization: A Robust and Practical Approach"
 * (ACM TOG 42(6), 2023), written from the paper, with the choices named here:
 *
 *  1. **Points.** The Delaunay tetrahedra of the surface's points (`Dt3d`).
 *     Among cospherical points those are preferred that give the surface's own
 *     diagonals: a flat part of the surface cut into triangles any way at all
 *     mostly comes out as it is.
 *  2. **Edges.** An edge of the surface that is not an edge of the mesh is
 *     flipped into place (P.-L. George, F. Hecht and E. Saltel, "Automatic mesh
 *     generator with specified boundary", Comput. Methods Appl. Mech. Engrg.
 *     92, 1991): the edges in its way are taken out, those in their way first,
 *     with at most a point inside the volume. One that cannot be gets a point:
 *     where the cells that both its halves cross can be taken out and filled
 *     from that point, or else just behind something it crosses, so that one
 *     half is there and the rest crosses less. Without flips (3) the point is
 *     at the power of two nearest its middle as seen from the input point the
 *     edge starts at, so that edges meeting at a small angle are cut at equal
 *     distances (J. Ruppert's concentric shells). A point is held as
 *     `a + t (b - a)`, whose coordinates are short floating-point expansions,
 *     so every predicate on it is exact.
 *  3. **Triangles.** The edges through a missing piece of a triangle are
 *     flipped away; failing that, the cells it passes through are taken out
 *     and each half of the hole is filled from one point that sees all of it,
 *     or by gift wrapping: on each face goes the visible vertex with the empty
 *     sphere. With every edge strongly Delaunay such a filling exists (J. R.
 *     Shewchuk), but flips do not keep the edges so. A triangle that this does
 *     not give gets points where edges of the mesh cross it, `a + u (b - a) +
 *     v (c - a)`, also exact. One still out of reach gets a point on its
 *     longest edge and all starts again; after `kMaxAttempts` starts, without
 *     flips.
 *  4. **Regions.** The triangles are walls; the components between them are
 *     numbered, and the one outside dropped.
 *  5. **Added points off the surface** (P.-L. George, H. Borouchaki and
 *     E. Saltel, "Ultimate robustness in meshing an arbitrary polyhedron",
 *     Int. J. Numer. Meth. Engng 58, 2003). A split point on an edge between
 *     two triangles, or inside one, sees all of its star in each region, and so
 *     does every point close enough to it on the inner side of its triangles:
 *     there it goes, one copy per region, or onto a neighbour where that fits,
 *     and the triangles are whole again. The points that leave the best cells go first.
 *     Those that end up too close to another are then collapsed onto it.
 *
 * Other ties between cospherical points are broken as in `Dt3d`, by the points'
 * coordinates, so no decision depends on an address or a counter.
 *
 * A **core-private** header: nothing installed names it.
 */

// System includes
#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <map>
#include <set>
#include <unordered_map>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/detail/geometry.hpp"

// Project includes (private, not installed)
#include "expansion.hpp"
#include "predicates.hpp"

namespace meshioplusplus::detail {

class TetPlc {
public:
    using Vertex = std::int32_t;
    using Cell = std::int32_t;
    /// A cell's vertices, `orient3d(v0, v1, v2, v3) > 0`.
    using Tet = std::array<Vertex, 4>;
    using Tri = std::array<Vertex, 3>;

    static constexpr Vertex kInfinite = -1;
    static constexpr std::int32_t kNone = -1;

    /// What a run did.
    struct Counts {
        std::int64_t mMissingEdges = 0;      ///< surface edges the Delaunay mesh lacked
        std::int64_t mEdgePoints = 0;        ///< points put on the surface
        std::int64_t mTrianglePoints = 0;    ///< of them, inside its triangles
        std::int64_t mMissingTriangles = 0;  ///< triangles it lacked
        std::int64_t mLargestHole = 0;       ///< the most cells taken out for one
        std::int64_t mPointsMovedIn = 0;     ///< points inside in the place of those
        std::int64_t mPointsLeft = 0;        ///< of them, those that stay on it
        std::int64_t mPointsAside = 0;       ///< points inside moved off a triangle or edge
        std::int64_t mInteriorPoints = 0;
        std::int64_t mRestarts = 0;     ///< builds started again with more of them
        std::int64_t mLevelPoints = 0;  ///< of those on the surface, put at common levels first
    };

    /**
     * @brief Steps 1 to 4 for the triangles @p rTriangles over @p rPoints.
     * @throws std::runtime_error naming two triangles that cross, a point on
     * a triangle it is not a corner of, or a step that could not finish.
     * @param rStuck what `Stuck` said of an earlier try: those edges get a
     * point beforehand, which leads elsewhere.
     */
    void Build(const std::vector<Vec3>& rPoints,
               const std::vector<std::array<std::int64_t, 3>>& rTriangles,
               const std::vector<std::int32_t>& rStuck = {});
    /// The same by splitting edges alone, never by flips: many more points, but
    /// nothing is out of reach.
    void BuildBySplitting(const std::vector<Vec3>& rPoints,
                          const std::vector<std::array<std::int64_t, 3>>& rTriangles) {
        Build(rPoints, rTriangles, false, {});
    }

    /// The number of components between the walls; component 0 is the outside.
    std::int32_t NumComponents() const { return mNumComponents; }
    /// The components on the two sides of a triangle: first the one its normal
    /// points into.
    std::array<std::int32_t, 2> Sides(std::size_t Triangle) const { return mSides[Triangle]; }
    /// The input triangle that stands for this one, itself unless an earlier one
    /// coincides with it, and whether that one faces the other way.
    std::pair<std::int64_t, bool> StandsFor(std::size_t Triangle) const {
        const auto& [t, flipped] = mTriangleOf[Triangle];
        return {mTriangleInput[static_cast<std::size_t>(t)], flipped};
    }

    /**
     * @brief Insert points inside the components, keeping every wall, before
     * `Finish`. Left out are those outside, and those closer to a vertex or a
     * wall than their entry of @p rClearance.
     */
    void InsertInterior(const std::vector<Vec3>& rPoints, const std::vector<double>& rClearance);
    /// The first of the input points that coincide with this one: its index in
    /// the result.
    std::int64_t Canonical(std::size_t Input) const {
        return mInputOf[static_cast<std::size_t>(mVertexOf[Input])];
    }

    /**
     * @brief Drop the outside, do step 5 and collapse the points inside that
     * lie too close to another. Points that cannot move in stay,
     * their triangles split (`Counts::mPointsLeft`).
     * @throws std::runtime_error when the rounded points leave a tetrahedron
     * that is not positive.
     */
    void Finish(bool MovePoints = true);

    const Counts& GetCounts() const { return mCounts; }
    /// Whether the edges cut one another as fast as points recovered them, so that
    /// the longest were halved: another try costs as much and leads no further.
    bool Stalled() const { return mStalled; }
    /// The edges of the surface whose points `Finish` could not move in.
    const std::vector<std::int32_t>& Stuck() const { return mStuck; }

    /// The result: the input's points, then the added ones; the tetrahedra,
    /// positively oriented in the usual sense, with their components; and the
    /// surface's triangles as they are, each with the input triangle it is
    /// (part of).
    struct Result {
        std::vector<Vec3> mPoints;
        std::vector<std::array<std::int64_t, 4>> mTets;
        std::vector<std::int32_t> mComponent;
        std::vector<std::array<std::int64_t, 3>> mTriangles;
        std::vector<std::int64_t> mParent;
    };
    Result Take() const;

private:
    static constexpr Vertex kFree = -2;

    // A point on the segment between two input points, at `mT` of the way.
    struct EdgePoint {
        Vertex mA = 0, mB = 0;
        double mT = 0.0;
        std::array<Expansion, 3> mX;
        PairPoint mPair{};
        std::int32_t mTriangle = kNone;  // of a point within one instead: which
    };
    struct Segment {
        Vertex mA = 0, mB = 0;
        std::vector<std::pair<double, Vertex>> mChain;   // its points in order, ends included
        std::array<std::int64_t, 2> mTriangles{-1, -1};  // two of its triangles, for messages
    };

    // --- points and predicates
    std::vector<Vec3> mPoints;
    double mOrientBound = 0.0;  // more than rounding can change `Orient`'s determinant by
    void Bound(const Vec3& rP);
    std::vector<std::int32_t> mEdgePointOf;  // into mEdgePoints, or -1
    std::vector<EdgePoint> mEdgePoints;
    std::vector<std::int32_t> mSerialOf;  // of a point at one place: never given again
    std::int32_t mNumSerials = 0;
    // Exact signs, which the same four points are asked for again and again: in
    // the slot of their hash, the last four of it by ascending serials.
    struct Known {
        std::array<std::int32_t, 4> mKey{};
        std::int32_t mSign = 0;
    };
    mutable std::vector<Known> mKnown;  // NOSONAR(cpp:S8379): not written while `mShared`
    bool mShared = false;               // several threads ask: none may write there
    std::vector<std::int64_t> mInputOf;
    std::vector<std::int64_t> mRank;  // of an input point; -1 for another
    std::vector<Vertex> mVertexOf;
    // The flat parts of the surface each point is on, ascending: triangles in
    // one plane, joined edge to edge. The input's points, then those on edges.
    std::vector<std::vector<std::int32_t>> mFlatsOf;
    std::vector<std::int32_t> mFlat;  // of a triangle
    void FindFlats();
    double mMagnitude = 0.0;

    Vertex AddVertex(const Vec3& rP, std::int64_t Input);
    Vertex AddEdgePoint(Vertex A, Vertex B, double T);
    void Place(Vertex V, const Vec3& rAt);
    /// A point put inside on the way, neither the input's nor held exactly.
    bool Free(Vertex V) const {
        return V != kInfinite && Exact(V) && mInputOf[static_cast<std::size_t>(V)] < 0;
    }
    /// Move a free point a little along `rWay`, its tetrahedra left positive.
    bool StepAside(Vertex P, const Vec3& rWay);
    bool Exact(Vertex V) const { return mEdgePointOf[static_cast<std::size_t>(V)] < 0; }
    const double* At(Vertex V) const { return mPoints[static_cast<std::size_t>(V)].data(); }
    std::array<Expansion, 3> Coordinates(Vertex V) const;
    int Orient(Vertex A, Vertex B, Vertex C, Vertex D) const;
    int ExactOrient(Tet V) const;
    PairPoint Pair(Vertex A) const;
    bool ThreeInLine(const Tet& rV) const;
    /// Whether all four lie on one flat part of the surface, as far as known.
    bool OnePlane(Vertex A, Vertex B, Vertex C, Vertex D) const;
    int InSphereSign(Vertex A, Vertex B, Vertex C, Vertex D, Vertex E) const;
    bool Less(Vertex A, Vertex B) const;
    /// Whether `E` is in the sphere of the positive `A B C D`, ties perturbed.
    bool InSphere(const Tet& rV, Vertex E) const;

    // --- cells
    std::vector<Tet> mCells;
    std::vector<std::int32_t> mLinks;  // 4 per cell: 4 * neighbour + its facet, or kNone
    std::vector<std::int32_t> mWall;   // 4 per cell: the triangle on the facet, or kNone
    std::vector<std::int32_t> mComponentOf;
    std::vector<Cell> mFreeSlots;
    // Scratch of `Replace` and `InsertVertex`, which one at a time runs.
    std::vector<std::pair<Tri, std::int32_t>> mFacets;
    std::vector<std::uint32_t> mFacetAt;
    std::vector<std::uint8_t> mFacetMet;
    struct Insertion {
        std::vector<Cell> mCore, mRefused, mHole;
        std::vector<Tet> mMade;
    };
    Insertion mInsert;
    std::vector<std::int64_t> mTouched;  // of a point: mNumReplaced when a cell of it was made
    std::vector<Cell> mVertexCell;
    std::vector<std::uint32_t> mStamp;
    std::uint32_t mRound = 0;
    std::int64_t mNumReplaced = 0;
    // Scratch of the walk round a point, which one thread at a time does.
    mutable std::vector<std::uint32_t> mStarStamp;        // NOSONAR(cpp:S8379): see above
    mutable std::uint32_t mStarRound = 0;                 // NOSONAR(cpp:S8379): see above
    mutable std::array<std::vector<Cell>, 2> mStarGrown;  // NOSONAR(cpp:S8379): see above
    Cell mLast = 0;

    static std::size_t Slot(Cell C, int K) {
        return 4 * static_cast<std::size_t>(C) + static_cast<std::size_t>(K);
    }
    const Tet& V(Cell C) const { return mCells[static_cast<std::size_t>(C)]; }
    bool Alive(Cell C) const { return V(C)[0] != kFree; }
    int GhostSlot(Cell C) const;
    int SlotOf(Cell C, Vertex A) const;
    Tri Facet(Cell C, int K) const;
    static Tri Key(Tri T);
    static std::uint64_t EdgeKey(Vertex A, Vertex B);
    void Kill(Cell C);

    using Walls = std::map<Tri, std::int32_t>;
    /// Put the cells @p rNew where @p rOld were: every facet of a new one is
    /// that of another new one, of a neighbour of the hole, or in @p pWalls.
    void Replace(const std::vector<Cell>& rOld, const std::vector<Tet>& rNew,
                 std::int32_t Component, const Walls* pWalls = nullptr);

    void Swap(const std::vector<Cell>& rOld, const std::vector<Tet>& rNew);

    std::vector<Cell> Star(Vertex A) const;
    /// The first cell of `Star(A)`, in its order, for which @p rFound holds, or
    /// `kNone`; the star grows no further than that. @p rFound may not take a star.
    template <class Found>
    Cell FirstInStar(Vertex A, const Found& rFound) const {
        ++mStarRound;
        mStarStamp.resize(mCells.size(), 0);
        std::vector<Cell>& r_cells = mStarGrown[0];
        r_cells.assign(1, mVertexCell[static_cast<std::size_t>(A)]);
        mStarStamp[static_cast<std::size_t>(r_cells[0])] = mStarRound;
        for (std::size_t i = 0; i < r_cells.size(); ++i) {
            const Cell c = r_cells[i];
            if (rFound(c))
                return c;
            for (int k = 0; k < 4; ++k) {
                const std::int32_t across = mLinks[Slot(c, k)];
                if (V(c)[static_cast<std::size_t>(k)] == A || across == kNone ||
                    mStarStamp[static_cast<std::size_t>(across / 4)] == mStarRound)
                    continue;
                mStarStamp[static_cast<std::size_t>(across / 4)] = mStarRound;
                r_cells.push_back(across / 4);
            }
        }
        return kNone;
    }
    bool HasEdge(Vertex A, Vertex B) const;
    /// The cell and slot of the facet with these corners, or kNone.
    std::int32_t FindFacet(const Tri& rT) const;
    /// The cells around the edge of `C` between two of its vertices.
    void AroundEdge(Cell C, Vertex A, Vertex B, std::vector<Cell>& rOut) const;

    Cell Locate(Vertex P) const;
    bool Conflicts(Cell C, Vertex P) const;
    /// Whether `B` lies on the segment from `A` to `C`, strictly between them.
    bool Between(Vertex A, Vertex B, Vertex C) const;
    /// Replace the cells in conflict with `P`, from `Seed` and not through a
    /// wall, by the join of their facets with it. False, changing nothing,
    /// when `P` lies on a wall.
    bool InsertVertex(Vertex P, Cell Seed, double Clearance = 0.0);

    // --- the surface
    std::vector<Tri> mTriangles;                             // as vertices; coincident ones once
    std::vector<std::int64_t> mTriangleInput;                // one input triangle of each
    std::vector<std::pair<std::int32_t, bool>> mTriangleOf;  // of an input one: which, flipped
    std::vector<std::array<std::int32_t, 3>> mTriangleSegments;  // from corner k to k + 1
    std::vector<Segment> mSegments;
    std::unordered_map<std::uint64_t, std::int32_t> mSegmentOf;  // of a subsegment
    std::vector<std::pair<Vertex, Vertex>> mLost;                // subsegments a change took out

    bool mFlips = true;
    bool mSpare = true;  // a split leaves other edges of the surface in place
    static constexpr std::int32_t kSpareSplits = 4;
    static constexpr std::size_t kMaxSplits = 12;
    static constexpr unsigned kKnownBits = 16;
    static constexpr std::size_t kBlock = 8192;  // of cells that threads look at ahead
    static constexpr std::size_t kMaxChain = 400;
    std::vector<std::int32_t> mSplits;  // the splits of each segment since one led somewhere
    std::set<std::int32_t> mLostEdges;  // segments that splitting does not recover
    // Where a segment is split beforehand, as parts of its length.
    using Levels = std::vector<std::pair<std::int32_t, std::vector<double>>>;
    void Build(const std::vector<Vec3>& rPoints,
               const std::vector<std::array<std::int64_t, 3>>& rTriangles, bool Flips,
               const std::vector<std::int32_t>& rExtra, const Levels& rLevels = {},
               bool MayRestart = false);
    std::vector<std::int32_t> mStuck;
    std::vector<std::int32_t> mOutOfReach;  // triangles whose hole could not be filled
    static constexpr std::int64_t kMaxAttempts = 8;
    // Recovering edges has stalled when this many pieces are missing still and no
    // fewer than so many rounds before; then a piece that crosses more facets than
    // the third is halved.
    static constexpr std::size_t kStallMissing = 200;
    static constexpr std::size_t kStallRounds = 4;
    static constexpr std::size_t kStallCrossings = 200;
    bool mStalled = false;
    // But once less than a tenth fewer are missing than those rounds before, it all
    // starts again, with points at common levels on the long edges that are in one
    // another's way (`PlanLevels`), if there are any.
    static constexpr double kLevelCos = 0.98;     // of edges side by side, at least
    static constexpr double kLevelShorter = 0.5;  // the other edge's part of the length, at least
    static constexpr double kLevelsPerEdge = 8.0;
    static constexpr std::size_t kMaxSplitsLeveled = 48;  // few are missing, near an end
    bool mMayRestart = false, mLeveled = false;
    Levels mPlanned;
    void PlanLevels(std::size_t From);
    static constexpr std::size_t kMaxTrianglePoints = 1000;
    void ReadTriangles(const std::vector<std::array<std::int64_t, 3>>& rTriangles);
    void RecoverEdges();
    static constexpr int kMaxDepth = 2;
    bool FlipTo(Vertex A, Vertex B, int Depth);
    bool RemoveEdge(Cell C, Vertex P, Vertex Q, Vertex A, Vertex B, int Depth);
    enum class Refilled { Yes, NotYet, Never };  // not yet: once other edges are gone
    Refilled Refill(Cell First, Vertex P, Vertex Q, Vertex A, Vertex B, std::vector<Cell>& rRing,
                    std::vector<Vertex>& rLoop, std::vector<Tet>& rMade) const;
    bool FlipBetween(Vertex A, Vertex B, int Depth, bool Points);
    bool SwapDiagonal(Cell C, Vertex P, Vertex Q, Vertex A);
    void Forget(std::size_t Keep);
    void ForgetEdgePoint();
    bool FlipIn(Vertex A, Vertex B, int Depth, bool Points);
    bool FlipIn(const Tri& rT);
    bool RingOf(Vertex P, Vertex Q, Vertex From, std::vector<Cell>& rRing,
                std::vector<Vertex>& rLoop, int& rSwing) const;
    bool FillRing(const std::vector<Vertex>& rArc, Vertex P, Vertex Q, int Turn,
                  std::vector<Tet>& rMade) const;
    void SplitSubsegment(Vertex A, Vertex B, bool Through, double At = 0.0);
    double CrossingAt(Vertex P, Vertex Q, const Tri& rT) const;
    std::vector<double> Crossings(Vertex A, Vertex B);
    bool CutThrough(Vertex P, Vertex A, Vertex B, std::vector<Cell> Hole);
    Vertex AddFacetPoint(std::int32_t T, double U, double V);
    bool RecoverByPoints(std::int32_t T);
    void AddWall(std::int32_t At, std::int32_t T);
    std::vector<Vertex> Outline(std::int32_t T) const;
    std::vector<Tri> SplitTriangle(const std::vector<Vertex>& rOutline) const;
    std::vector<Tri> Delaunay(const std::vector<Vertex>& rOutline) const;
    std::vector<Tri> Pieces(std::int32_t T) const;
    void RecoverTriangle(std::int32_t T);
    std::vector<Tri> RecoverOnce(std::int32_t T);
    bool FillFromPoint(const std::vector<Tri>& rPieces, const std::vector<Tri>& rShell,
                       const std::vector<Vertex>& rVertices, bool Up, std::vector<Cell>& rHole,
                       std::vector<Tet>& rMade, Walls& rWalls);
    void CheckWalls() const;
    enum class Recovered { Yes, No, Again };  // Again: a point has stepped aside
    Recovered RecoverPieces(std::int32_t T, const std::vector<Tri>& rPieces);
    bool GiftWrap(const std::vector<Tri>& rShell, const std::vector<Vertex>& rVertices,
                  std::vector<Tet>& rOut) const;
    bool Fits(const Tet& rTet, const std::vector<Tri>& rShell,
              const std::vector<Vertex>& rVertices) const;
    const Vec3& Corner(Vertex A) const { return mPoints[static_cast<std::size_t>(A)]; }
    std::array<const Vec3*, 4> Corners(Cell C) const {
        const Tet& t = V(C);
        return {&Corner(t[0]), &Corner(t[1]), &Corner(t[2]), &Corner(t[3])};
    }
    bool Pierces(Vertex P, Vertex Q, const Tri& rT) const;
    bool Cross(Vertex P, Vertex Q, Vertex X, Vertex Y, const Tet& rTet) const;
    void Classify();

    std::int32_t mNumComponents = 0;
    std::vector<std::array<std::int32_t, 2>> mSides;

    std::vector<std::vector<Cell>> mEdgePointCells;  // of each edge point, from Finish on
    bool MoveIn(Vertex S, double Least, double& rBest);
    double Angle(const Tet& rT) const;
    double Worst(const std::vector<Tet>& rCells) const;
    /// `Worst(rCells) > Deg`, mostly without an arc cosine.
    bool AllOver(const std::vector<Tet>& rCells, double Deg) const;
    double Worst(const std::vector<Cell>& rCells) const;
    bool FlipAway(Cell C, double Below);
    /// What that replaces, and by what; false when it has no way.
    bool WayAway(Cell C, double Below, std::vector<Cell>& rOld, std::vector<Tet>& rMade) const;
    /// That for each cell with a corner touched after @p Since.
    void FlipAllAway(double Below, std::int64_t Since);
    bool Collapse(Vertex P, double Below);
    double PlaceInside(Vertex P, const Vec3& rFrom, const std::vector<Tri>& rFaces,
                       const Vec3& rInward);
    static bool ClipEars(std::vector<Vertex> Polygon, std::vector<Tri>& rOut,
                         const std::function<int(Vertex, Vertex, Vertex)>& rSwing);

    Counts mCounts;
};

}  // namespace meshioplusplus::detail
