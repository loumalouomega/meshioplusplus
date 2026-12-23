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
#pragma once

/**
 * @file detail/surface_edit.hpp
 * @brief `SurfaceEdit`: the 2-D cells of a mesh as faces that can be renumbered,
 * cut, dropped and added to, and the mesh that comes out, with its data, its
 * regions and the maps from the input.
 *
 * A **core-private** header (the `crease_edges.hpp` precedent): no installed
 * header names it, and it adds nothing to the API or the ABI.
 *
 * The operations that repair a surface decide *what* to change; this class owns
 * what happens to everything else, so each has the same rules:
 *
 *  - Points are only ever added at the end or merged into another; the output
 *    keeps the surviving ones in order. A point no edit touched keeps its
 *    coordinates and data to the last bit.
 *  - A new or moved point states the points it comes from and their weights.
 *    Floating-point data is blended by those weights; other data is that of the
 *    heaviest source (the first of equals). A copy of one point also joins that
 *    point's Point regions.
 *  - Every face knows the input cell it is or was cut from, and takes that cell's
 *    data row. Faces from no cell go to one triangle block at the end, their
 *    floating-point data a fill value, their other data that of the cell named as
 *    `Donor`, and `repair:created` set.
 *  - Cells of other dimensions pass through, their points renumbered.
 *  - Regions follow the maps (`region_remap.hpp`, `FirstChild`).
 *
 * Serial where order matters, so the output is the same on every backend.
 */

#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/operations/repair_step.hpp"

#include "surface_rings.hpp"

namespace meshioplusplus::detail {

/// Int64 `0 .. N-1`: the point or cell map of an operation that dropped nothing.
NDArray identity_map(std::size_t N);

/// How the 2-D cells become faces.
enum class SurfaceFaces : std::uint8_t {
    AsStored,   ///< each cell its ring
    Triangles,  ///< quads and polygons cut into the fan `convert_cells` cuts them into
};

/// What `SurfaceEdit::Emit` adds.
struct SurfaceEmitOptions {
    double mFillValue = std::numeric_limits<double>::quiet_NaN();
    bool mRecordParentIds = false;
    /// New faces take their floating-point data from their donor as well, and join the
    /// Cell regions it is in.
    bool mDonorData = false;
    /// The Cell region the new faces join; empty for none.
    std::string mRegionForNewCells;
    /// Drop the points that only dropped faces used.
    bool mDropOrphans = false;
};

class SurfaceEdit {
public:
    /**
     * @brief Take the 2-D cells of @p rMesh, which must outlive this object.
     * @param pOp the operation's name, for the messages.
     * @throws std::invalid_argument for a higher-order 2-D cell (naming
     *         `convert_cells`), a cell naming a point the mesh does not have, or a
     *         coordinate that is not finite.
     */
    SurfaceEdit(const Mesh& rMesh, const char* pOp, SurfaceFaces Faces);

    std::size_t NumInputPoints() const { return mNumIn; }
    std::size_t NumPoints() const { return mXyz.size(); }
    const std::vector<Vec3>& Points() const { return mXyz; }
    const Vec3& Point(std::int64_t P) const { return mXyz[static_cast<std::size_t>(P)]; }
    std::size_t NumFaces() const { return mCell.size(); }
    bool IsAlive(std::int64_t F) const { return mAlive[static_cast<std::size_t>(F)] != 0; }
    std::size_t FaceSize(std::int64_t F) const { return mSize[static_cast<std::size_t>(F)]; }
    std::int64_t* Ring(std::int64_t F) {
        return mNodes.data() + mBegin[static_cast<std::size_t>(F)];
    }
    const std::int64_t* Ring(std::int64_t F) const {
        return mNodes.data() + mBegin[static_cast<std::size_t>(F)];
    }
    /// The global input cell of a face, -1 for a new one.
    std::int64_t CellOf(std::int64_t F) const { return mCell[static_cast<std::size_t>(F)]; }
    /// The input cell a new face takes its integer data from; the face's own cell
    /// otherwise.
    std::int64_t DonorOf(std::int64_t F) const {
        return CellOf(F) >= 0 ? CellOf(F) : mDonor[static_cast<std::size_t>(F)];
    }
    /// The corner of the bounding box of every point, and its diagonal.
    double Diagonal() const { return mDiagonal; }

    /// The faces still alive, `mCell` the *face index* of each (not a cell id).
    SurfaceRings Rings() const;

    using Sources = std::vector<std::pair<std::int64_t, double>>;
    /// Add a point at @p rXyz blended from @p rSources (weights summing to 1).
    std::int64_t AddPoint(const Vec3& rXyz, const Sources& rSources);
    /// Add a copy of point @p P.
    std::int64_t CopyPoint(std::int64_t P) { return AddPoint(Point(P), {{P, 1.0}}); }
    /// Move point @p P, its data blended from @p rSources (itself included).
    void MovePoint(std::int64_t P, const Vec3& rXyz, const Sources& rSources);
    /// Record that point @p P is gone and @p Into stands for it. The caller has
    /// renumbered the faces.
    void MergePoint(std::int64_t P, std::int64_t Into);
    /// The point standing for @p P.
    std::int64_t Survivor(std::int64_t P) const;

    /// Add a triangle: a piece of input cell @p Cell, or new (-1) with @p Donor.
    std::int64_t AddTriangle(std::int64_t A, std::int64_t B, std::int64_t C, std::int64_t Cell,
                             std::int64_t Donor = -1);
    void Drop(std::int64_t F) { mAlive[static_cast<std::size_t>(F)] = 0; }
    /// Take back a `Drop`.
    void Restore(std::int64_t F) { mAlive[static_cast<std::size_t>(F)] = 1; }
    /// Replace a face's ring, e.g. by one with a point more.
    void SetRing(std::int64_t F, const std::vector<std::int64_t>& rRing);

    /// Fill the mesh and the maps of @p rResult.
    void Emit(const SurfaceEmitOptions& rOptions, RepairStepResult& rResult) const;
    /// Make @p rResult an unchanged copy of the input, with identity maps.
    void EmitUnchanged(RepairStepResult& rResult) const;

    /// The note on cells that pass through untouched, for `mSkipped`; nothing when
    /// the mesh has 2-D cells only.
    std::vector<RepairSkipped> PassedThrough() const;

private:
    struct Blend {
        std::int64_t mPoint;
        std::size_t mFirst, mCount;  // into mBlendSource / mBlendWeight
    };
    NDArray EmitPointData(const NDArray& rArray, const std::vector<std::int64_t>& rKept) const;
    std::vector<std::uint8_t> Orphans() const;
    void LogBlend(std::int64_t P, const Sources& rSources);

    const Mesh* mpMesh;
    std::string mOp;
    std::size_t mNumIn;
    std::size_t mDim;
    double mDiagonal = 0.0;
    std::vector<Vec3> mXyz;
    std::vector<std::uint8_t> mMoved;   // per point: its coordinates are not the input's
    std::vector<std::int64_t> mInto;    // per point: itself, or the point it merged into
    std::vector<std::int64_t> mCopyOf;  // per point added: its one source, or -1
    std::vector<Blend> mBlends;         // in the order they happened
    std::vector<std::int64_t> mBlendSource;
    std::vector<double> mBlendWeight;
    std::vector<std::size_t> mBegin, mSize;  // per face, into mNodes
    std::vector<std::int64_t> mNodes;
    std::vector<std::int64_t> mCell, mDonor;
    std::vector<std::uint8_t> mAlive;
    std::vector<std::int64_t> mBlockBase;       // per input block + 1: its first global cell
    std::vector<std::uint8_t> mBlockIsSurface;  // per input block
};

}  // namespace meshioplusplus::detail
