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
 * @file detail/dt3d.hpp
 * @brief The Delaunay tetrahedra of a set of points, the substrate of
 * `delaunay_3d` and of the native tetrahedral mesher.
 *
 *  - **Insertion.** Incremental Bowyer-Watson (A. Bowyer, "Computing Dirichlet
 *    tessellations"; D. F. Watson, "Computing the n-dimensional Delaunay
 *    tessellation with application to Voronoi polytopes", both The Computer
 *    Journal 24(2), 1981): the cells whose open circumsphere holds the point
 *    are removed and the hole joined to it. The outside of the hull is covered
 *    by *ghost* cells, which join a hull facet to a vertex at infinity
 *    (`kInfinite`), so a point outside needs no case of its own.
 *  - **Order.** `Build` inserts in a biased randomised order (N. Amenta, S.
 *    Choi and G. Rote, "Incremental constructions con BRIO", SoCG 2003): each
 *    point is in the last round with probability 1/2, in the one before with
 *    1/4, and so on, drawn from a hash of its index, and a round is taken along
 *    a Hilbert curve. A point is located by a walk from the last cell made, one
 *    exact `orient3d` per facet crossed.
 *  - **Storage.** Flat arrays, a neighbour being one integer that encodes the
 *    cell and the facet through which it is met (C. Marot, J. Pellerin and
 *    J.-F. Remacle, "One machine, one minute, three billion tetrahedra", Int.
 *    J. Numer. Meth. Engng 117, 2019), so crossing a facet needs no search.
 *  - **Cospherical points.** Where the exact `insphere` is zero, the symbolic
 *    perturbation of O. Devillers and M. Teillaud ("Perturbations for Delaunay
 *    and weighted Delaunay 3D triangulations", Comput. Geom. 44(3), 2011)
 *    decides: each point's lifted height is raised by an infinitesimal of its
 *    own, the largest for the lexicographically greatest point. The
 *    triangulation is then unique, it has no flat cell, and it does not depend
 *    on the order of insertion, so neither on the hash nor on the input's
 *    order.
 *
 * Every decision is an exact predicate of `detail/predicates.hpp`; no
 * coordinate is compared with a tolerance. The predicates are exact for
 * coordinates `cdt2d_in_range` accepts (`insphere` takes fifth powers, which
 * stay within binary64 there); a caller refuses the others by name. A point
 * counts as a duplicate only when it coincides exactly. Everything is
 * sequential.
 *
 * A **core-private** header: nothing installed names it.
 */

// System includes
#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

// Project includes
#include "meshioplusplus/detail/geometry.hpp"

namespace meshioplusplus {
namespace detail {

/// An order to insert points in: the rounds of BRIO, the last holding about
/// half of the points, each along a Hilbert curve; ties by index.
std::vector<std::int64_t> dt3d_order(const std::vector<Vec3>& rPoints);

class Dt3d {
public:
    using Vertex = std::int32_t;
    using Cell = std::int32_t;
    /// A cell's vertices, `orient3d(v0, v1, v2, v3) > 0`.
    using Tet = std::array<Vertex, 4>;

    /// The vertex at infinity of a ghost cell.
    static constexpr Vertex kInfinite = -1;
    static constexpr std::int32_t kNone = -1;

    /// The most points a triangulation takes: a cell and a facet share 32
    /// bits, and a set of points has at most about seven cells per point
    /// unless it was made to have more (then `Insert` throws
    /// `std::length_error`).
    static constexpr std::int64_t kMaxPoints = 70000000;

    /**
     * @brief Triangulate @p rPoints. False, leaving nothing, when they do not
     * span a volume (fewer than four, or all in one plane, exactly).
     *
     * Vertex ids are the kernel's own, in insertion order: `VertexOf` maps an
     * input point to its vertex. Of coincident points the first stays; the
     * others map to its vertex and are counted by `NumDuplicates`.
     *
     * @param rRanks one distinct number per point, the order that decides
     * between cospherical points in place of the coordinates': of four on a
     * circle, the greatest has the diagonal pass it by. Empty for the
     * coordinates' order.
     */
    bool Build(const std::vector<Vec3>& rPoints, const std::vector<std::int64_t>& rRanks = {});

    /**
     * @brief Insert one more point after `Build`: its vertex id, or the id of
     * the vertex it coincides with exactly.
     */
    Vertex Insert(const Vec3& rPoint);

    std::int64_t NumDuplicates() const { return mNumDuplicates; }
    std::int64_t NumVertices() const { return static_cast<std::int64_t>(mPoints.size()); }
    const Vec3& Point(Vertex V) const { return mPoints[static_cast<std::size_t>(V)]; }

    /// The vertex of an input point of `Build`.
    Vertex VertexOf(std::size_t Input) const { return mVertexOf[Input]; }
    /// The input point (of `Build`) a vertex came from, the first of any
    /// coincident ones; -1 for a point `Insert` added.
    std::int64_t InputOf(Vertex V) const { return mInputOf[static_cast<std::size_t>(V)]; }

    /// Cell slots, free ones included: test `Alive` first.
    Cell NumSlots() const { return static_cast<Cell>(mCells.size()); }
    bool Alive(Cell C) const { return mCells[static_cast<std::size_t>(C)][0] != kFree; }
    /// Whether a live cell is a ghost (has the vertex at infinity).
    bool Ghost(Cell C) const { return GhostSlot(C) >= 0; }
    /// Whether a live cell is a tetrahedron that `Remove` has not taken out.
    bool Kept(Cell C) const {
        return Alive(C) && !Ghost(C) &&
               (mRemoved.empty() || mRemoved[static_cast<std::size_t>(C)] == 0);
    }
    const Tet& Vertices(Cell C) const { return mCells[static_cast<std::size_t>(C)]; }
    /// The cell across the facet opposite vertex slot @p Facet.
    Cell Neighbour(Cell C, int Facet) const { return static_cast<Cell>(Link(C, Facet) >> 2); }

    /// The same with the facet through which that cell meets this one: `4 * cell + facet`.
    std::uint32_t Across(Cell C, int Facet) const { return Link(C, Facet); }

    /// The kept tetrahedra as input points (`InputOf`), positively oriented in
    /// the usual sense (the last vertex on the side the first three turn
    /// counter-clockwise about), each written from its least index, sorted: an
    /// order the points alone determine.
    std::vector<std::array<std::int64_t, 4>> CanonicalTets() const;

    /// Take the tetrahedra whose slot is non-zero in @p rMask out of the result
    /// (`Kept`, `CanonicalTets`). They stay in the structure, so insertion and
    /// location go on working; a cell made later is kept.
    void Remove(const std::vector<std::uint8_t>& rMask);

    /// The cells, ghosts included, whose open circumsphere holds @p rPoint
    /// (the hole its insertion would open), ascending; empty when it coincides
    /// with a vertex.
    std::vector<Cell> Cavity(const Vec3& rPoint);

    /// The cells around a vertex, ghosts included, ascending.
    std::vector<Cell> Star(Vertex V) const;

    /// A finite cell's circumcentre, and its squared circumradius. Rounded: a
    /// construction, not a decision.
    Vec3 Circumcentre(Cell C, double* pRadius2 = nullptr) const;

    /// The finite or ghost cell that holds @p rPoint; its vertex in
    /// @p rVertex when it coincides with one, else `kNone`.
    Cell Locate(const Vec3& rPoint, Vertex& rVertex);

private:
    static constexpr Vertex kFree = -2;

    std::vector<Vec3> mPoints;
    std::vector<std::int64_t> mInputOf;
    std::vector<Vertex> mVertexOf;
    std::vector<Cell> mVertexCell;  // some live cell of each vertex
    std::vector<Tet> mCells;
    std::vector<std::uint32_t> mLinks;  // 4 per cell: 4 * neighbour + its facet
    std::vector<Cell> mFreeSlots;
    std::vector<std::uint8_t> mRemoved;
    Cell mLast = 0;
    std::int64_t mNumDuplicates = 0;

    // Scratch of one insertion, kept between calls.
    std::vector<std::uint32_t> mStamp;  // per cell: 2 * round, +1 when in the hole
    std::uint32_t mRound = 0;
    std::vector<Cell> mHole;
    struct Rim {
        Cell mCell;
        int mFacet;
        Cell mNew;
    };
    std::vector<Rim> mRim;
    std::vector<Cell> mRimOf;  // 4 per cell of the hole: the new cell on a facet

    std::uint32_t Link(Cell C, int Facet) const {
        return mLinks[4 * static_cast<std::size_t>(C) + static_cast<std::size_t>(Facet)];
    }
    void Join(Cell A, int FacetA, Cell B, int FacetB);
    int GhostSlot(Cell C) const {
        const Tet& v = mCells[static_cast<std::size_t>(C)];
        for (int k = 0; k < 4; ++k)
            if (v[static_cast<std::size_t>(k)] == kInfinite)
                return k;
        return -1;
    }
    bool Conflicts(Cell C, const Vec3& rP) const;
    std::vector<std::int64_t> mRank;  // of each vertex; empty: the coordinates decide
    std::int64_t mNewRank = 0;        // of the point being inserted
    bool ConflictsFinite(Cell C, const Vec3& rP) const;
    Cell NewCell(const Tet& rVertices);
    bool Start(const std::vector<Vec3>& rPoints, const std::vector<std::int64_t>& rOrder,
               std::array<std::int64_t, 4>& rFirst);
    Vertex AddVertex(const Vec3& rPoint, std::int64_t Input);
    void OpenHole(Cell Seed, const Vec3& rPoint);
    void FillHole(Vertex V);
};

}  // namespace detail
}  // namespace meshioplusplus
