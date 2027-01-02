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

// System includes
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/detail/face_mesh.hpp"
#include "meshioplusplus/detail/cell_faces.hpp"
#include "meshioplusplus/detail/cell_index.hpp"
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/parallel.hpp"

// Project includes (private, not installed)
#include "face_skin.hpp"
#include "fem_kernels.hpp"
#include "slot_runs.hpp"
#include "typed_view.hpp"

namespace meshioplusplus::detail {

namespace {

/// Per-block bookkeeping for the two parallel passes: where this block's cells
/// land in the compact numbering, and where its faces land in the slot space.
struct FmBlockDesc {
    std::size_t mBlock = 0;      ///< index into the mesh's cell blocks
    std::size_t mFirstCell = 0;  ///< first compact cell id
    std::size_t mNumCells = 0;
};

/// Does this block bound a volume? Mirrors `cell_rings`' own acceptance rule --
/// deliberately, so a block can never be counted here and then declined there.
bool fm_block_has_volume(const Mesh::CellView& rBlock) {
    if (rBlock.IsPolyhedron())
        return true;
    if (rBlock.IsRagged())
        return false;  // 1-level (polygon): a surface cell, no enclosed volume
    return skin_supported(cell_type_from_name(rBlock.Type()));
}

}  // namespace

GlobalFaces build_global_faces(const Mesh& rMesh) {
    return build_global_faces(rMesh, {});
}

namespace {

// Phases 0 to 2 of build_global_faces, shared with build_selection_skin:
// the compact cell space and every cell's outward-wound face rings, one slot
// per (compact cell, local face), ascending.
struct FmSlots {
    std::vector<std::size_t> mNonCellBlocks;
    std::vector<std::int64_t> mCellToGlobal;
    std::vector<std::int64_t> mCellFaceStart;  ///< `n_cells + 1` slot offsets
    std::vector<std::int64_t> mSlotSize;       ///< per slot: its ring's size
    std::vector<std::int64_t> mSlotStart;      ///< `n_slots + 1` offsets into mSlotNodes
    std::vector<std::int64_t> mSlotNodes;
    std::int64_t mNumFlipped = 0;
    std::int64_t mNumUnorientable = 0;

    std::size_t NumCells() const { return mCellToGlobal.size(); }
    std::size_t NumSlots() const { return mSlotSize.size(); }
};

FmSlots fm_build_slots(const Mesh& rMesh, const std::vector<std::size_t>& rBlocks) {
    FmSlots out;

    // Empty means "every block"; that is what the one-argument form passes, so
    // there is exactly one implementation rather than two that could drift.
    std::vector<std::uint8_t> wanted;
    if (!rBlocks.empty()) {
        wanted.assign(rMesh.NumCellBlocks(), 0);
        for (std::size_t b : rBlocks)
            if (b < wanted.size())
                wanted[b] = true;
    }

    const NDArray& points = rMesh.Points();
    const std::size_t dim = rMesh.PointDim();
    const std::size_t npts = rMesh.NumPoints();
    const std::vector<std::int64_t> bases = block_bases(rMesh);

    // ---- Phase 0: the compact cell space --------------------------------
    // Serial and cheap: one pass over the blocks, no per-cell work.
    std::vector<FmBlockDesc> descs;
    std::size_t n_cells = 0;
    for (std::size_t k = 0; k < rMesh.NumCellBlocks(); ++k) {
        const auto cb = rMesh.Cells(k);
        if ((!wanted.empty() && !wanted[k]) || !fm_block_has_volume(cb)) {
            out.mNonCellBlocks.push_back(k);
            continue;
        }
        FmBlockDesc d;
        d.mBlock = k;
        d.mFirstCell = n_cells;
        d.mNumCells = cb.NumCells();
        n_cells += d.mNumCells;
        descs.push_back(d);
    }

    out.mCellToGlobal.resize(n_cells);
    for (const FmBlockDesc& d : descs) {
        const std::int64_t base = bases[d.mBlock];
        for (std::size_t i = 0; i < d.mNumCells; ++i)
            out.mCellToGlobal[d.mFirstCell + i] = base + static_cast<std::int64_t>(i);
    }

    // ---- Phase 1: face and ring-node counts per cell --------------------
    // Tabulated 3D blocks have a fixed face count and corner-ring length per
    // cell, so they fill counts directly without per-cell `cell_rings`.
    // Polyhedron blocks still count via `cell_rings` so phase 2 writes straight
    // into pre-sized buffers.
    std::vector<std::int64_t> n_cell_faces(n_cells, 0);
    std::vector<std::int64_t> n_cell_nodes(n_cells, 0);
    for (const FmBlockDesc& d : descs) {
        const auto cb = rMesh.Cells(d.mBlock);
        if (!cb.IsPolyhedron() && !cb.IsRagged()) {
            const CellType ct = cell_type_from_name(cb.Type());
            const std::vector<CellFaceDef>& faces = cell_faces(ct);
            const int corners = cell_corner_count(ct);
            if (faces.empty() || corners <= 0)
                continue;
            const auto nf = static_cast<std::int64_t>(faces.size());
            std::int64_t nn = 0;
            for (const CellFaceDef& f : faces)
                nn += static_cast<std::int64_t>(f.mNumCorners);
            std::fill(
                n_cell_faces.begin() + static_cast<std::ptrdiff_t>(d.mFirstCell),
                n_cell_faces.begin() + static_cast<std::ptrdiff_t>(d.mFirstCell + d.mNumCells), nf);
            std::fill(
                n_cell_nodes.begin() + static_cast<std::ptrdiff_t>(d.mFirstCell),
                n_cell_nodes.begin() + static_cast<std::ptrdiff_t>(d.mFirstCell + d.mNumCells), nn);
            continue;
        }
        parallel_for(d.mNumCells, [&](std::size_t i) {
            static thread_local CellRings rings;
            static thread_local std::vector<Vec3> coords;
            if (!cell_rings(cb, i, points, dim, rings, coords))
                return;
            std::int64_t nodes = 0;
            for (std::size_t f = 0; f < rings.NumFaces(); ++f)
                nodes += static_cast<std::int64_t>(rings.FaceSize(f));
            n_cell_faces[d.mFirstCell + i] = static_cast<std::int64_t>(rings.NumFaces());
            n_cell_nodes[d.mFirstCell + i] = nodes;
        });
    }

    out.mCellFaceStart.resize(n_cells + 1);
    out.mCellFaceStart[n_cells] = parallel_exclusive_scan(
        n_cell_faces.data(), n_cells, out.mCellFaceStart.data(), std::int64_t{0});
    const std::size_t n_slots = static_cast<std::size_t>(out.mCellFaceStart[n_cells]);
    std::vector<std::int64_t> cell_node_start(n_cells + 1);
    cell_node_start[n_cells] = parallel_exclusive_scan(n_cell_nodes.data(), n_cells,
                                                       cell_node_start.data(), std::int64_t{0});
    std::vector<std::int64_t>().swap(n_cell_faces);
    std::vector<std::int64_t>().swap(n_cell_nodes);

    // ---- Phase 2: build every cell's outward-wound rings ----------------
    // A cell's rings are contiguous and in local-face order, so each slot's
    // start is its cell's node start plus the sizes of the slots before it.
    out.mSlotSize.assign(n_slots, 0);
    out.mSlotStart.resize(n_slots + 1);
    out.mSlotStart[n_slots] = cell_node_start[n_cells];
    out.mSlotNodes.resize(static_cast<std::size_t>(cell_node_start[n_cells]));
    std::vector<std::uint8_t> cell_flipped(n_cells, 0);
    std::vector<std::uint8_t> cell_unorientable(n_cells, 0);

    const DoubleView pts_v(points);
    const double* pxyz = pts_v.Data();
    const auto read_pt = [&](std::int64_t Id) -> Vec3 {
        if (Id < 0 || static_cast<std::size_t>(Id) >= npts)
            return {0.0, 0.0, 0.0};
        const double* p = pxyz + static_cast<std::size_t>(Id) * dim;
        return {dim > 0 ? p[0] : 0.0, dim > 1 ? p[1] : 0.0, dim > 2 ? p[2] : 0.0};
    };

    for (const FmBlockDesc& d : descs) {
        const auto cb = rMesh.Cells(d.mBlock);
        if (!cb.IsPolyhedron() && !cb.IsRagged()) {
            const CellType ct = cell_type_from_name(cb.Type());
            const std::vector<CellFaceDef>& faces = cell_faces(ct);
            const int corners = cell_corner_count(ct);
            if (faces.empty() || corners <= 0)
                continue;
            const Int64View conn_v(cb.Conn());
            const std::int64_t* pconn = conn_v.Data();
            const std::size_t npc = cb.NodesPerCell();
            const std::size_t nf = faces.size();
            const bool is_tet = (corners == 4 && nf == 4);

            // Reference face rings for non-tet tabulated cells (used only to
            // check the cell's signed volume sign; `cell_faces(ct)` is already
            // consistently wound outward on the reference element).
            CellRings ref_rings;
            if (!is_tet) {
                ref_rings.mNodes.resize(static_cast<std::size_t>(corners));
                for (int k = 0; k < corners; ++k)
                    ref_rings.mNodes[static_cast<std::size_t>(k)] = k;
                ref_rings.mFaceStart.push_back(0);
                for (const CellFaceDef& f : faces) {
                    for (int k = 0; k < f.mNumCorners; ++k)
                        ref_rings.mFaceNodes.push_back(f.mNodes[static_cast<std::size_t>(k)]);
                    ref_rings.mFaceStart.push_back(
                        static_cast<std::uint32_t>(ref_rings.mFaceNodes.size()));
                }
            }

            parallel_for(d.mNumCells, [&](std::size_t i) {
                const std::size_t cell = d.mFirstCell + i;
                const std::int64_t* row = pconn + i * npc;
                bool flipped = false;
                if (is_tet) {
                    const Vec3 p0 = read_pt(row[0]);
                    const Vec3 p1 = read_pt(row[1]);
                    const Vec3 p2 = read_pt(row[2]);
                    const Vec3 p3 = read_pt(row[3]);
                    flipped = tet_volume6(p0, p1, p2, p3) < 0.0;
                } else {
                    static thread_local std::vector<Vec3> coords;
                    coords.resize(static_cast<std::size_t>(corners));
                    for (int k = 0; k < corners; ++k)
                        coords[static_cast<std::size_t>(k)] = read_pt(row[k]);
                    flipped = poly_measure(ref_rings, coords.data()).mVolume < 0.0;
                }
                if (flipped)
                    cell_flipped[cell] = 1;

                const std::size_t base = static_cast<std::size_t>(out.mCellFaceStart[cell]);
                std::int64_t at = cell_node_start[cell];
                for (std::size_t f = 0; f < nf; ++f) {
                    const CellFaceDef& fd = faces[f];
                    const std::size_t n = static_cast<std::size_t>(fd.mNumCorners);
                    out.mSlotSize[base + f] = static_cast<std::int64_t>(n);
                    out.mSlotStart[base + f] = at;
                    std::int64_t* dst = out.mSlotNodes.data() + at;
                    if (!flipped) {
                        for (std::size_t k = 0; k < n; ++k)
                            dst[k] = row[fd.mNodes[k]];
                    } else {
                        for (std::size_t k = 0; k < n; ++k)
                            dst[k] = row[fd.mNodes[n - 1 - k]];
                    }
                    at += static_cast<std::int64_t>(n);
                }
            });
            continue;
        }
        parallel_for(d.mNumCells, [&](std::size_t i) {
            static thread_local CellRings rings;
            static thread_local std::vector<Vec3> coords;
            const std::size_t cell = d.mFirstCell + i;
            if (!cell_rings(cb, i, points, dim, rings, coords))
                return;
            // Repair unconditionally: a polyhedron's stored winding is
            // unconstrained, so orient its faces outward before emitting.
            const RingOrientation ro = orient_rings(rings, coords.data());
            if (ro == RingOrientation::Repaired)
                cell_flipped[cell] = 1;
            else if (ro == RingOrientation::Unorientable)
                cell_unorientable[cell] = 1;

            const std::size_t base = static_cast<std::size_t>(out.mCellFaceStart[cell]);
            std::int64_t at = cell_node_start[cell];
            for (std::size_t f = 0; f < rings.NumFaces(); ++f) {
                const std::uint32_t* ring = rings.Face(f);
                const std::size_t n = rings.FaceSize(f);
                out.mSlotSize[base + f] = static_cast<std::int64_t>(n);
                out.mSlotStart[base + f] = at;
                std::int64_t* dst = out.mSlotNodes.data() + at;
                for (std::size_t k = 0; k < n; ++k)
                    dst[k] = rings.mNodes[ring[k]];
                at += static_cast<std::int64_t>(n);
            }
        });
    }

    for (std::size_t c = 0; c < n_cells; ++c) {
        out.mNumFlipped += cell_flipped[c];
        out.mNumUnorientable += cell_unorientable[c];
    }
    return out;
}

// Phase 3's grouping: the slots holding one corner set, as runs, and each
// slot's compact cell.
SlotRuns fm_group_slots(const Mesh& rMesh, const FmSlots& rSlots,
                        std::vector<std::int64_t>& rCellOfSlot) {
    const std::size_t n_cells = rSlots.NumCells();
    const std::size_t n_slots = rSlots.NumSlots();
    rCellOfSlot.resize(n_slots);
    parallel_for(n_cells, [&](std::size_t c) {
        for (auto s = rSlots.mCellFaceStart[c]; s < rSlots.mCellFaceStart[c + 1]; ++s)
            rCellOfSlot[static_cast<std::size_t>(s)] = static_cast<std::int64_t>(c);
    });
    // The keys straight from the slot buffer, flattened by group_facets: no
    // FacetKey per slot (roadmap 5.4.3).
    return group_facets(
        n_slots, rMesh.NumPoints(),
        [&](std::size_t s) { return static_cast<std::size_t>(rSlots.mSlotSize[s]); },
        [&](std::size_t s, std::int64_t* pOut) {
            const std::int64_t* p = rSlots.mSlotNodes.data() + rSlots.mSlotStart[s];
            std::copy(p, p + rSlots.mSlotSize[s], pOut);
        });
}

/**
 * The faces of a mesh whose volume cells are all of tabulated types, read from
 * the connectivity itself: a slot is a (cell, local face) number and its corners
 * are looked up when they are wanted, so grouping the faces holds four bytes per
 * slot and one offset per point, where `FmSlots` and its keys hold about ninety
 * per slot. Same slots, same order, same grouping.
 */
class FmTable {
public:
    /// One block of volume cells.
    struct Block {
        std::size_t mFirstCell;
        std::size_t mNumCells;
        std::size_t mFirstSlot;
        std::size_t mNodesPerCell;
        std::size_t mGlobalBase;  // the block's first cell in the mesh's numbering
        int mCorners;
        const std::vector<CellFaceDef>* mpFaces;
        std::unique_ptr<Int64View> mpConn;  // it stays where it is
        CellRings mReference;               // the reference element's face rings
    };

    /// Whether the table covers the wanted blocks: every volume block tabulated,
    /// every corner a point of the mesh, and ids that fit 32 bits.
    bool Build(const Mesh& rMesh, const std::vector<std::size_t>& rBlocks) {
        std::vector<std::uint8_t> wanted(rMesh.NumCellBlocks(), rBlocks.empty() ? 1 : 0);
        for (std::size_t b : rBlocks)
            if (b < wanted.size())
                wanted[b] = 1;
        const std::vector<std::int64_t> bases = block_bases(rMesh);
        mNumPoints = rMesh.NumPoints();
        for (std::size_t k = 0; k < rMesh.NumCellBlocks(); ++k) {
            const auto cb = rMesh.Cells(k);
            if (!wanted[k] || !fm_block_has_volume(cb)) {
                mNonCellBlocks.push_back(k);
                continue;
            }
            if (cb.IsPolyhedron() || cb.IsRagged())
                return false;
            const CellType ct = cell_type_from_name(cb.Type());
            const std::vector<CellFaceDef>& faces = cell_faces(ct);
            const int corners = cell_corner_count(ct);
            if (faces.empty() || corners <= 0)
                return false;
            Block b{mNumCells,
                    cb.NumCells(),
                    mNumSlots,
                    cb.NodesPerCell(),
                    static_cast<std::size_t>(bases[k]),
                    corners,
                    &faces,
                    std::make_unique<Int64View>(cb.Conn()),
                    {}};
            b.mReference.mNodes.resize(static_cast<std::size_t>(corners));
            for (int c = 0; c < corners; ++c)
                b.mReference.mNodes[static_cast<std::size_t>(c)] = c;
            b.mReference.mFaceStart.push_back(0);
            for (const CellFaceDef& f : faces) {
                b.mReference.mFaceNodes.insert(b.mReference.mFaceNodes.end(), f.mNodes.begin(),
                                               f.mNodes.begin() + f.mNumCorners);
                b.mReference.mFaceStart.push_back(
                    static_cast<std::uint32_t>(b.mReference.mFaceNodes.size()));
            }
            mNumCells += b.mNumCells;
            mNumSlots += b.mNumCells * faces.size();
            mBlocks.push_back(std::move(b));
        }
        if (mNumSlots >= 0xFFFFFFFFull || mNumPoints >= 0xFFFFFFFFull)
            return false;
        for (const Block& r_b : mBlocks) {
            const std::int64_t* p_conn = r_b.mpConn->Data();
            const std::uint8_t valid = parallel_reduce(
                r_b.mNumCells, 4096, std::uint8_t{1},
                [&](std::size_t Begin, std::size_t End) {
                    std::uint8_t ok = 1;
                    for (std::size_t c = Begin; c < End; ++c)
                        for (int k = 0; k < r_b.mCorners; ++k) {
                            const std::int64_t id =
                                p_conn[c * r_b.mNodesPerCell + static_cast<std::size_t>(k)];
                            ok &= static_cast<std::uint64_t>(id) < mNumPoints ? 1 : 0;
                        }
                    return ok;
                },
                [](std::uint8_t A, std::uint8_t B) { return static_cast<std::uint8_t>(A & B); });
            if (valid == 0)
                return false;
        }
        return true;
    }  // NOSONAR(cpp:S3584): the blocks own the views made above

    std::vector<std::size_t>& NonCellBlocks() { return mNonCellBlocks; }
    const std::vector<Block>& Blocks() const { return mBlocks; }
    std::size_t NumCells() const { return mNumCells; }
    std::size_t NumSlots() const { return mNumSlots; }

    /// A slot's block, compact cell and face.
    struct Place {
        const Block* mpBlock;
        std::size_t mRow;  // the cell within its block
        const CellFaceDef* mpFace;
        std::size_t Cell() const { return mpBlock->mFirstCell + mRow; }
        std::size_t Global() const { return mpBlock->mGlobalBase + mRow; }
        const std::int64_t* Nodes() const {
            return mpBlock->mpConn->Data() + mRow * mpBlock->mNodesPerCell;
        }
    };
    Place At(std::size_t Slot) const {
        std::size_t b = 0;
        if (mBlocks.size() > 1)
            b = static_cast<std::size_t>(std::upper_bound(mBlocks.begin(), mBlocks.end(), Slot,
                                                          [](std::size_t S, const Block& rB) {
                                                              return S < rB.mFirstSlot;
                                                          }) -
                                         mBlocks.begin()) -
                1;
        const Block& r_b = mBlocks[b];
        const std::size_t in = Slot - r_b.mFirstSlot, nf = r_b.mpFaces->size();
        return {&r_b, in / nf, r_b.mpFaces->data() + in % nf};
    }

    /// Whether the cell's face table winds inward: its signed volume is negative.
    bool Flipped(const DoubleView& rPoints, std::size_t Dim, const Block& rBlock,
                 std::size_t Row) const {
        const std::int64_t* p_row = rBlock.mpConn->Data() + Row * rBlock.mNodesPerCell;
        const auto at = [&](std::int64_t Id) -> Vec3 {
            const double* p = rPoints.Data() + static_cast<std::size_t>(Id) * Dim;
            return {Dim > 0 ? p[0] : 0.0, Dim > 1 ? p[1] : 0.0, Dim > 2 ? p[2] : 0.0};
        };
        if (rBlock.mCorners == 4 && rBlock.mpFaces->size() == 4)
            return tet_volume6(at(p_row[0]), at(p_row[1]), at(p_row[2]), at(p_row[3])) < 0.0;
        static thread_local std::vector<Vec3> coords;
        coords.resize(static_cast<std::size_t>(rBlock.mCorners));
        for (std::size_t k = 0; k < coords.size(); ++k)
            coords[k] = at(p_row[k]);
        return poly_measure(rBlock.mReference, coords.data()).mVolume < 0.0;
    }

    /// The face's corners wound out of its cell.
    static void Ring(const Place& rAt, bool Flipped, std::int64_t* pOut) {
        const std::int64_t* p_row = rAt.Nodes();
        const CellFaceDef& r_f = *rAt.mpFace;
        const std::size_t n = r_f.mNumCorners;
        for (std::size_t k = 0; k < n; ++k)
            pOut[k] = p_row[r_f.mNodes[Flipped ? n - 1 - k : k]];
    }

    /// Calls `rVisit(slots, count)` for every distinct face: the slots that hold
    /// it, ascending. In parallel, the faces in no particular order.
    template <class TVisit>
    void ForEachFace(TVisit&& rVisit) const {
        std::vector<std::uint32_t> order;
        std::vector<std::uint64_t> start;
        slot_runs_impl::counting_sort(
            mNumSlots, mNumPoints,
            [&](std::size_t s) {
                const Place p = At(s);
                const std::int64_t* p_row = p.Nodes();
                std::int64_t lowest = p_row[p.mpFace->mNodes[0]];
                for (std::size_t k = 1; k < p.mpFace->mNumCorners; ++k)
                    lowest = std::min(lowest, p_row[p.mpFace->mNodes[k]]);
                return static_cast<std::size_t>(lowest);
            },
            order, start);
        parallel_for(
            mNumPoints,
            [&](std::size_t b) {
                // The other corners of each face, sorted and packed: a triangle's
                // missing fourth is 0, a present one its id plus one.
                struct Entry {
                    std::uint64_t mA;
                    std::uint32_t mB;
                    std::uint32_t mSlot;
                };
                static thread_local std::vector<Entry> entries;
                static thread_local std::vector<std::uint32_t> slots;
                const std::size_t n = static_cast<std::size_t>(start[b + 1] - start[b]);
                if (n == 0)
                    return;
                entries.resize(n);
                slots.resize(n);
                for (std::size_t i = 0; i < n; ++i) {
                    const std::uint32_t slot = order[start[b] + i];
                    const Place p = At(slot);
                    const std::int64_t* p_row = p.Nodes();
                    const std::size_t k = p.mpFace->mNumCorners;
                    std::array<std::int64_t, 4> ids{0, 0, 0, -1};
                    for (std::size_t j = 0; j < k; ++j)
                        ids[j] = p_row[p.mpFace->mNodes[j]];
                    std::sort(ids.begin(), ids.begin() + static_cast<std::ptrdiff_t>(k));
                    entries[i] = {static_cast<std::uint64_t>(ids[1]) << 32 |
                                      static_cast<std::uint64_t>(ids[2]),
                                  static_cast<std::uint32_t>(ids[3] + 1), slot};
                }
                std::sort(entries.begin(), entries.end(), [](const Entry& rX, const Entry& rY) {
                    if (rX.mA != rY.mA)
                        return rX.mA < rY.mA;
                    if (rX.mB != rY.mB)
                        return rX.mB < rY.mB;
                    return rX.mSlot < rY.mSlot;
                });
                for (std::size_t i = 0; i < n; ++i)
                    slots[i] = entries[i].mSlot;
                for (std::size_t i = 0, j = 0; i < n; i = j) {
                    for (j = i + 1;
                         j < n && entries[j].mA == entries[i].mA && entries[j].mB == entries[i].mB;)
                        ++j;
                    rVisit(slots.data() + i, j - i);
                }
            },
            256);
    }

private:
    std::vector<Block> mBlocks;
    std::vector<std::size_t> mNonCellBlocks;
    std::size_t mNumCells = 0;
    std::size_t mNumSlots = 0;
    std::size_t mNumPoints = 0;
};

// Slots handled as one block by the passes that count and then place.
constexpr std::size_t kFmSlotBlock = std::size_t{1} << 14;

// Number the slots `rIs(s)` holds for, ascending: each block's first number,
// and the total last.
template <class TIs>
std::vector<std::size_t> fm_block_offsets(std::size_t NumSlots, TIs&& rIs) {
    const std::size_t blocks = (NumSlots + kFmSlotBlock - 1) / kFmSlotBlock;
    std::vector<std::size_t> at(blocks + 1, 0);
    parallel_for(
        blocks,
        [&](std::size_t b) {
            for (std::size_t s = b * kFmSlotBlock, e = std::min(NumSlots, s + kFmSlotBlock); s < e;
                 ++s)
                at[b] += rIs(s) ? 1u : 0u;
        },
        1);
    std::size_t sum = 0;
    for (std::size_t& r_at : at) {
        const std::size_t n = r_at;
        r_at = sum;
        sum += n;
    }
    return at;
}

// build_global_faces over tabulated cells: the numbering of the general path
// below, held in the result's own arrays.
void fm_global_faces(const Mesh& rMesh, FmTable& rTable, GlobalFaces& rOut) {
    const std::size_t n_cells = rTable.NumCells(), n_slots = rTable.NumSlots();
    const std::size_t dim = rMesh.PointDim();
    rOut.mNonCellBlocks = std::move(rTable.NonCellBlocks());
    const DoubleView points(rMesh.Points());
    std::vector<std::uint8_t> flipped(n_cells);

    // Per slot until its face has a number: 0 for a face's first slot, else
    // `~(2 * first + (1 from the third slot on))`.
    std::vector<std::int64_t>& r_faces = rOut.mCellFaces;
    r_faces.resize(n_slots);
    rTable.ForEachFace([&](const std::uint32_t* pSlots, std::size_t Count) {
        r_faces[pSlots[0]] = 0;
        for (std::size_t i = 1; i < Count; ++i)
            r_faces[pSlots[i]] =
                ~(2 * static_cast<std::int64_t>(pSlots[0]) + static_cast<std::int64_t>(i > 1));
    });

    rOut.mCellToGlobal.resize(n_cells);
    rOut.mCellFaceStart.resize(n_cells + 1);
    rOut.mCellFaceStart[n_cells] = static_cast<std::int64_t>(n_slots);
    for (const FmTable::Block& r_b : rTable.Blocks()) {
        const std::size_t nf = r_b.mpFaces->size();
        parallel_for(r_b.mNumCells, [&](std::size_t i) {
            rOut.mCellToGlobal[r_b.mFirstCell + i] = static_cast<std::int64_t>(r_b.mGlobalBase + i);
            rOut.mCellFaceStart[r_b.mFirstCell + i] =
                static_cast<std::int64_t>(r_b.mFirstSlot + i * nf);
            flipped[r_b.mFirstCell + i] = rTable.Flipped(points, dim, r_b, i) ? 1 : 0;
        });
    }
    for (const std::uint8_t f : flipped)
        rOut.mNumFlipped += f;

    const std::vector<std::size_t> at =
        fm_block_offsets(n_slots, [&](std::size_t s) { return r_faces[s] == 0; });
    const std::size_t n_faces = at.back();
    rOut.mOwner.resize(n_faces);
    rOut.mNeighbour.assign(n_faces, -1);
    rOut.mFaceStart.resize(n_faces + 1);
    const auto each_block = [&](auto&& rFn) {
        parallel_for(
            at.size() - 1,
            [&](std::size_t b) {
                rFn(b, b * kFmSlotBlock, std::min(n_slots, (b + 1) * kFmSlotBlock));
            },
            1);
    };
    each_block([&](std::size_t b, std::size_t Begin, std::size_t End) {
        std::size_t id = at[b];
        for (std::size_t s = Begin; s < End; ++s)
            if (r_faces[s] == 0) {
                const FmTable::Place p = rTable.At(s);
                rOut.mOwner[id] = static_cast<std::int64_t>(p.Cell());
                rOut.mFaceStart[id] = p.mpFace->mNumCorners;
                r_faces[s] = static_cast<std::int64_t>(++id);
            }
    });
    rOut.mFaceStart[n_faces] = parallel_exclusive_scan(rOut.mFaceStart.data(), n_faces,
                                                       rOut.mFaceStart.data(), std::int64_t{0});
    rOut.mFaceNodes.resize(static_cast<std::size_t>(rOut.mFaceStart[n_faces]));
    std::vector<std::int64_t> extra(at.size() - 1);
    each_block([&](std::size_t b, std::size_t Begin, std::size_t End) {
        for (std::size_t s = Begin; s < End; ++s) {
            if (r_faces[s] > 0) {
                const FmTable::Place p = rTable.At(s);
                FmTable::Ring(p, flipped[p.Cell()] != 0,
                              rOut.mFaceNodes.data() +
                                  rOut.mFaceStart[static_cast<std::size_t>(r_faces[s] - 1)]);
                continue;
            }
            const std::int64_t code = ~r_faces[s];
            const std::int64_t id = r_faces[static_cast<std::size_t>(code >> 1)];
            if ((code & 1) != 0)
                ++extra[b];
            else
                rOut.mNeighbour[static_cast<std::size_t>(id - 1)] =
                    static_cast<std::int64_t>(rTable.At(s).Cell());
            r_faces[s] = -id;
        }
    });
    for (const std::int64_t e : extra)
        rOut.mNumNonManifold += e;
}

// build_selection_skin over tabulated cells.
void fm_selection_skin(const Mesh& rMesh, const FmTable& rTable,
                       const std::vector<std::uint8_t>& rSelected, SelectionSkin& rOut) {
    const std::size_t n_slots = rTable.NumSlots();
    const std::size_t dim = rMesh.PointDim();
    rOut.mNumCells = rTable.NumCells();
    if (rOut.mNumCells == 0)
        return;
    // Per slot: 1 for the first slot of a skin face, 2 when the face is wound
    // out of its second cell.
    std::vector<std::uint8_t> on_skin(n_slots, 0);
    rTable.ForEachFace([&](const std::uint32_t* pSlots, std::size_t Count) {
        const bool own = rSelected[rTable.At(pSlots[0]).Global()] != 0;
        const bool nb = Count > 1 && rSelected[rTable.At(pSlots[1]).Global()] != 0;
        if (own != nb)
            on_skin[pSlots[0]] = own ? 1 : 2;
    });
    const std::vector<std::size_t> at =
        fm_block_offsets(n_slots, [&](std::size_t s) { return on_skin[s] != 0; });
    const std::size_t n_faces = at.back();
    std::vector<std::uint32_t> slot_of(n_faces);
    rOut.mFaceStart.resize(n_faces + 1);
    rOut.mReversed.resize(n_faces);
    parallel_for(
        at.size() - 1,
        [&](std::size_t b) {
            std::size_t f = at[b];
            for (std::size_t s = b * kFmSlotBlock, e = std::min(n_slots, s + kFmSlotBlock); s < e;
                 ++s)
                if (on_skin[s] != 0) {
                    slot_of[f] = static_cast<std::uint32_t>(s);
                    rOut.mReversed[f] = on_skin[s] == 2 ? 1 : 0;
                    rOut.mFaceStart[f++] = rTable.At(s).mpFace->mNumCorners;
                }
        },
        1);
    rOut.mFaceStart[n_faces] = parallel_exclusive_scan(rOut.mFaceStart.data(), n_faces,
                                                       rOut.mFaceStart.data(), std::int64_t{0});
    rOut.mFaceNodes.resize(static_cast<std::size_t>(rOut.mFaceStart[n_faces]));
    const DoubleView points(rMesh.Points());
    parallel_for(n_faces, [&](std::size_t f) {
        const FmTable::Place p = rTable.At(slot_of[f]);
        FmTable::Ring(p, rTable.Flipped(points, dim, *p.mpBlock, p.mRow),
                      rOut.mFaceNodes.data() + rOut.mFaceStart[f]);
    });
}

}  // namespace

GlobalFaces build_global_faces(const Mesh& rMesh, const std::vector<std::size_t>& rBlocks) {
    GlobalFaces out;
    if (FmTable table; table.Build(rMesh, rBlocks)) {
        fm_global_faces(rMesh, table, out);
        return out;
    }
    FmSlots slots = fm_build_slots(rMesh, rBlocks);
    out.mNonCellBlocks = std::move(slots.mNonCellBlocks);
    out.mNumFlipped = slots.mNumFlipped;
    out.mNumUnorientable = slots.mNumUnorientable;
    const std::size_t n_slots = slots.NumSlots();
    const std::vector<std::int64_t>& slot_size = slots.mSlotSize;
    const std::vector<std::int64_t>& slot_start = slots.mSlotStart;
    const std::vector<std::int64_t>& slot_nodes = slots.mSlotNodes;

    // ---- Phase 3: first-seen dedup ---------------------------------------
    // Slot order is ascending (compact cell, local face), and face ids are
    // handed out in the order a serial sweep over the slots first meets each
    // corner set -- so they, and therefore `owner < neighbour`, which the
    // OpenFOAM writer validates rather than assumes, do not depend on thread
    // count or hash order. The sort-based table (slot_runs.hpp) recovers that
    // sweep from a parallel sort: a face's owner is the cell of its first slot,
    // its neighbour the cell of its second, and every further slot is one more
    // non-manifold use.
    std::vector<std::int64_t> cell_of_slot;
    const SlotRuns runs = fm_group_slots(rMesh, slots, cell_of_slot);
    const FirstSeen seen = number_first_seen(runs, n_slots);
    const std::size_t n_faces = seen.NumIds();

    out.mOwner.resize(n_faces);
    out.mNeighbour.resize(n_faces);
    out.mFaceStart.resize(n_faces + 1);
    std::vector<std::int64_t> face_size(n_faces);
    parallel_for(n_faces, [&](std::size_t fid) {
        const std::size_t r = static_cast<std::size_t>(seen.mRunOfId[fid]);
        const std::uint64_t head = runs.Head(r);
        out.mOwner[fid] = cell_of_slot[head];
        out.mNeighbour[fid] = runs.Size(r) > 1 ? cell_of_slot[runs.Begin(r)[1]] : -1;
        face_size[fid] = slot_size[head];
    });
    out.mFaceStart[n_faces] =
        parallel_exclusive_scan(face_size.data(), n_faces, out.mFaceStart.data(), std::int64_t{0});
    out.mFaceNodes.resize(static_cast<std::size_t>(out.mFaceStart[n_faces]));
    parallel_for(n_faces, [&](std::size_t fid) {
        const std::uint64_t head = runs.Head(static_cast<std::size_t>(seen.mRunOfId[fid]));
        std::copy_n(slot_nodes.data() + slot_start[head], face_size[fid],
                    out.mFaceNodes.data() + out.mFaceStart[fid]);
    });

    out.mCellFaces.resize(n_slots);
    parallel_for(n_slots, [&](std::size_t s) {
        const std::int64_t fid = seen.mIdOfSlot[s];
        // Positive: stored as this cell wound it (its first use); negative:
        // reversed from stored.
        const bool first =
            runs.Head(static_cast<std::size_t>(seen.mRunOfId[static_cast<std::size_t>(fid)])) == s;
        out.mCellFaces[s] = first ? fid + 1 : -(fid + 1);
    });
    out.mNumNonManifold = parallel_reduce(
        runs.NumRuns(), 4096, std::int64_t{0},
        [&](std::size_t b, std::size_t e) {
            std::int64_t extra = 0;
            for (std::size_t r = b; r < e; ++r)
                extra += runs.Size(r) > 2 ? static_cast<std::int64_t>(runs.Size(r) - 2) : 0;
            return extra;
        },
        [](std::int64_t acc, std::int64_t part) { return acc + part; });

    out.mCellToGlobal = std::move(slots.mCellToGlobal);
    out.mCellFaceStart = std::move(slots.mCellFaceStart);
    return out;
}

SelectionSkin build_selection_skin(const Mesh& rMesh, const std::vector<std::uint8_t>& rSelected) {
    SelectionSkin out;
    if (FmTable table; table.Build(rMesh, {})) {
        fm_selection_skin(rMesh, table, rSelected, out);
        return out;
    }
    const FmSlots slots = fm_build_slots(rMesh, {});
    out.mNumCells = slots.NumCells();
    if (out.mNumCells == 0)
        return out;
    std::vector<std::int64_t> cell_of_slot;
    const SlotRuns runs = fm_group_slots(rMesh, slots, cell_of_slot);
    const auto in = [&](std::uint64_t Slot) {
        const std::int64_t global =
            slots.mCellToGlobal[static_cast<std::size_t>(cell_of_slot[Slot])];
        return rSelected[static_cast<std::size_t>(global)] != 0;
    };
    // A face is on the skin when exactly one of its first two cells (its
    // owner and neighbour in `build_global_faces`) is selected; a further,
    // non-manifold use does not count, as it does not there. Keep the head
    // slot, marked when the face is wound out of the neighbour (reversed).
    const std::size_t nruns = runs.NumRuns();
    std::vector<std::uint64_t> pick(nruns);
    parallel_for(nruns, [&](std::size_t r) {
        const std::uint64_t head = runs.Head(r);
        const bool own = in(head);
        const bool nb = runs.Size(r) > 1 && in(runs.Begin(r)[1]);
        // Slot ids fit in 63 bits; bit 0 carries the reversal, so sorting the
        // packed values sorts by head slot.
        pick[r] = own == nb ? ~std::uint64_t{0} : (head << 1) | (own ? 0u : 1u);
    });
    // Face ids ascend with their head slot, so this is face-id order.
    pick.erase(std::remove(pick.begin(), pick.end(), ~std::uint64_t{0}), pick.end());
    parallel_sort(pick.begin(), pick.end());
    out.mFaceStart.resize(pick.size() + 1);
    out.mFaceStart[0] = 0;
    for (std::size_t f = 0; f < pick.size(); ++f)
        out.mFaceStart[f + 1] = out.mFaceStart[f] + slots.mSlotSize[pick[f] >> 1];
    out.mFaceNodes.resize(static_cast<std::size_t>(out.mFaceStart[pick.size()]));
    out.mReversed.resize(pick.size());
    parallel_for(pick.size(), [&](std::size_t f) {
        const std::uint64_t head = pick[f] >> 1;
        out.mReversed[f] = static_cast<std::uint8_t>(pick[f] & 1u);
        std::copy_n(slots.mSlotNodes.data() + slots.mSlotStart[head], slots.mSlotSize[head],
                    out.mFaceNodes.data() + out.mFaceStart[f]);
    });
    return out;
}

FaceLookup::FaceLookup(const GlobalFaces& rFaces) {
    mSorted.resize(rFaces.NumFaces());
    parallel_for(rFaces.NumFaces(), [&](std::size_t f) {
        mSorted[f] = {FacetKey(rFaces.Face(f), rFaces.FaceSize(f)), static_cast<std::int64_t>(f)};
    });
    // Face corner sets are distinct, and the id breaks any tie a malformed
    // list could hold: a total order, so the table is the same on every build.
    const FacetKeyLess less;
    parallel_sort(mSorted.begin(), mSorted.end(), [&](const auto& rA, const auto& rB) {
        if (less(rA.first, rB.first))
            return true;
        if (less(rB.first, rA.first))
            return false;
        return rA.second < rB.second;
    });
}

std::int64_t FaceLookup::Find(const std::int64_t* pIds, std::size_t N) const {
    const FacetKey key(pIds, N);
    const FacetKeyLess less;
    const auto it = std::lower_bound(mSorted.begin(), mSorted.end(), key,
                                     [&](const std::pair<FacetKey, std::int64_t>& rE,
                                         const FacetKey& rK) { return less(rE.first, rK); });
    return it == mSorted.end() || !(it->first == key) ? -1 : it->second;
}

}  // namespace meshioplusplus::detail
