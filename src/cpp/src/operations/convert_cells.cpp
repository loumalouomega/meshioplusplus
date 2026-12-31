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
// Element-representation conversion: linearize (drop higher-order nodes),
// simplexify (decompose into same-dimension simplices via fixed templates), and
// elevate (promote linear cells to serendipity quadratic, adding one node per
// unique edge). Built entirely through the uniform mesh API so it compiles under
// every mesh backend. See operations/convert_cells.hpp for the contract.
//
// Determinism: the decomposition templates are fixed, and the elevate mid-edge
// numbering is the first-seen order of a parallel-filled record buffer,
// recovered by the sort-based table in detail/slot_runs.hpp -- never from a
// concurrent hash insert. Output is therefore byte-identical across backends
// and thread counts.

// System includes
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <map>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/operations/convert_cells.hpp"
#include "meshioplusplus/detail/region_remap.hpp"
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/cell_subdivision.hpp"
#include "meshioplusplus/detail/node_order.hpp"
#include "meshioplusplus/detail/polyhedron.hpp"
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/parallel.hpp"

// Project includes (private, not installed)
#include "../detail/always_inline.hpp"
#include "../detail/data_plumbing.hpp"
#include "../detail/reference_element.hpp"
#include "../detail/simplexify.hpp"
#include "../detail/typed_view.hpp"

// Project includes (private, not installed)
#include "../detail/slot_runs.hpp"
#include "../detail/ndarray_utils.hpp"

namespace meshioplusplus {

namespace {

// --- tables ------------------------------------------------------------------

// The linear base of a cell type (identity for types that are already linear or
// have no linear counterpart). Corner nodes always come first in meshio/VTK
// orderings, so linearizing is "keep the leading cell_type_num_nodes(base)
// columns" -- no permutation is ever needed.
CellType ccells_linear_base(CellType type) {
    switch (type) {
        case CellType::Line3:
        case CellType::Line4:
            return CellType::Line;
        case CellType::Triangle6:
        case CellType::Triangle7:
        case CellType::Triangle10:
            return CellType::Triangle;
        case CellType::Quad8:
        case CellType::Quad9:
        case CellType::Quad16:
            return CellType::Quad;
        case CellType::Tetra10:
        case CellType::Tetra20:
            return CellType::Tetra;
        case CellType::Hexahedron20:
        case CellType::Hexahedron24:
        case CellType::Hexahedron27:
        case CellType::Hexahedron64:
            return CellType::Hexahedron;
        case CellType::Wedge15:
        case CellType::Wedge18:
            return CellType::Wedge;
        case CellType::Pyramid13:
        case CellType::Pyramid14:
            return CellType::Pyramid;
        default:
            return type;
    }
}

// One decomposition template: `mNumChildren` simplices of `mChildType`, each
// listing `mNodesPerChild` local node indices into the parent's connectivity.
struct CcellsSimplexTemplate {
    CellType mChildType;
    std::uint8_t mNodesPerChild;
    std::uint8_t mNumChildren;
    std::vector<std::uint8_t> mNodes;  // mNumChildren * mNodesPerChild entries
};

// The decomposition templates, all with consistently positive orientation for a
// well-oriented parent (pinned by tests/cpp/test_convert_cells.cpp).
//
// Conventions come from detail/cell_faces.hpp: tetra base (0,1,2) normal points
// toward apex 3; hexahedron base (0,1,2,3) normal points toward the top
// (4,5,6,7); wedge base (0,1,2) normal points toward the top (3,4,5); pyramid
// base (0,1,2,3) normal points toward apex 4.
//
// The hexahedron template is the canonical Freudenthal fan around the main
// diagonal 0-6: every one of the six tetra contains the edge (0,6), and the
// remaining two nodes walk the six faces not touching that diagonal. It is
// conforming across a shared face only if neighbouring hexahedra agree on the
// diagonal, which is why the diagonal is fixed at 0-6 rather than chosen per
// cell -- a deterministic, documented choice.
const std::unordered_map<CellType, CcellsSimplexTemplate>& ccells_simplex_table() {
    static const std::unordered_map<CellType, CcellsSimplexTemplate> table = [] {
        std::unordered_map<CellType, CcellsSimplexTemplate> t;
        t[CellType::Quad] = {CellType::Triangle, 3, 2, {0, 1, 2, 0, 2, 3}};
        t[CellType::Pyramid] = {CellType::Tetra, 4, 2, {0, 1, 2, 4, 0, 2, 3, 4}};
        t[CellType::Wedge] = {CellType::Tetra, 4, 3, {0, 1, 2, 3, 1, 2, 3, 4, 2, 3, 4, 5}};
        t[CellType::Hexahedron] = {CellType::Tetra, 4, 6, {0, 1, 2, 6, 0, 2, 3, 6, 0, 3, 7, 6,
                                                           0, 7, 4, 6, 0, 4, 5, 6, 0, 5, 1, 6}};
        return t;
    }();
    return table;
}

const CcellsSimplexTemplate* ccells_simplex_template(CellType type) {
    const auto& table = ccells_simplex_table();
    auto it = table.find(type);
    return it == table.end() ? nullptr : &it->second;
}

// A cell type that is already a simplex of its own dimension needs no work.
bool ccells_is_simplex(CellType type) {
    return type == CellType::Line || type == CellType::Triangle || type == CellType::Tetra ||
           type == CellType::Vertex;
}

// The serendipity-quadratic promotion of a linear type: the target type, its
// corner count, and its edges **in the order the target's mid-node slots
// expect** (target node `mNumCorners + k` is the midpoint of edge `k`).
struct CcellsElevateSpec {
    CellType mTarget;
    std::uint8_t mNumCorners;
    std::vector<std::array<std::uint8_t, 2>> mEdges;
};

// Edge orderings come from detail/cell_subdivision.hpp, which is the single
// owner of "the edges of type T, in the order T's quadratic mid-node slots
// expect" -- shared with operations/refine.cpp, which needs the identical order
// for the same reason. (It in turn delegates the 2D rows to
// detail/cell_edges.hpp.) Keeping one table is what stops the two operations
// from drifting: a mismatched order still yields a valid, positively-oriented
// mesh, just one whose quadratic mid-nodes are permuted.
const std::unordered_map<CellType, CcellsElevateSpec>& ccells_elevate_table() {
    static const std::unordered_map<CellType, CcellsElevateSpec> table = [] {
        auto edges_of = [](CellType source) { return detail::cell_refine_edges(source); };
        std::unordered_map<CellType, CcellsElevateSpec> t;
        t[CellType::Line] = {CellType::Line3, 2, edges_of(CellType::Line)};
        t[CellType::Triangle] = {CellType::Triangle6, 3, edges_of(CellType::Triangle)};
        t[CellType::Quad] = {CellType::Quad8, 4, edges_of(CellType::Quad)};
        t[CellType::Tetra] = {CellType::Tetra10, 4, edges_of(CellType::Tetra)};
        t[CellType::Hexahedron] = {CellType::Hexahedron20, 8, edges_of(CellType::Hexahedron)};
        t[CellType::Wedge] = {CellType::Wedge15, 6, edges_of(CellType::Wedge)};
        t[CellType::Pyramid] = {CellType::Pyramid13, 5, edges_of(CellType::Pyramid)};
        return t;
    }();
    return table;
}

const CcellsElevateSpec* ccells_elevate_spec(CellType type) {
    const auto& table = ccells_elevate_table();
    auto it = table.find(type);
    return it == table.end() ? nullptr : &it->second;
}

// The full-Lagrange targets this version deliberately does not produce: they
// need face-centre and body-centre nodes, not just mid-edge ones.
bool ccells_is_full_lagrange(CellType type) {
    return type == CellType::Quad9 || type == CellType::Hexahedron27 || type == CellType::Wedge18 ||
           type == CellType::Pyramid14;
}

// --- output block staging ----------------------------------------------------

// One staged output cell block, in whichever of the three storage shapes the
// uniform API accepts. Emitted by ccells_emit_block, optionally through a point
// remap. A ragged block is held in the CSR form AddPolygonBlock and
// AddPolyhedronBlock take: row `r`'s nodes are
// `mFlat[mRowOffsets[r] .. mRowOffsets[r + 1])`, and, for a polyhedron block,
// cell `c`'s faces are rows `mFaceOffsets[c] .. mFaceOffsets[c + 1])`.
struct CcellsOutBlock {
    std::string mType;
    std::size_t mNodesPerCell = 0;  // rectangular blocks only
    std::vector<std::int64_t> mConn;
    std::vector<std::int64_t> mFlat;
    std::vector<std::int64_t> mRowOffsets;
    std::vector<std::int64_t> mFaceOffsets;
    bool mIsRagged = false;
    bool mIsPolyhedron = false;
    // A rectangular block already in its final (n, mNodesPerCell) Int64 array,
    // written in place by simplexify instead of staged in mConn and copied:
    // at 10M polyhedra the staged copy alone was 4 GB (roadmap §6.1).
    NDArray mReady;
    bool mHasReady = false;
};

// Stage an input block unchanged (used for every pass-through case).
CcellsOutBlock ccells_stage_passthrough(const Mesh::CellView& rBlock) {
    CcellsOutBlock out;
    out.mType = std::string(rBlock.Type());
    if (rBlock.IsPolyhedron()) {
        out.mIsRagged = true;
        out.mIsPolyhedron = true;
        const std::size_t nc = rBlock.NumCells();
        std::size_t num_faces = 0, num_nodes = 0;
        for (std::size_t c = 0; c < nc; ++c) {
            const std::size_t nf = rBlock.NumFaces(c);
            num_faces += nf;
            for (std::size_t f = 0; f < nf; ++f)
                num_nodes += rBlock.Face(c, f).second;
        }
        out.mFlat.reserve(num_nodes);
        out.mRowOffsets.reserve(num_faces + 1);
        out.mFaceOffsets.reserve(nc + 1);
        out.mRowOffsets.push_back(0);
        out.mFaceOffsets.push_back(0);
        for (std::size_t c = 0; c < nc; ++c) {
            for (std::size_t f = 0; f < rBlock.NumFaces(c); ++f) {
                const auto face = rBlock.Face(c, f);
                out.mFlat.insert(out.mFlat.end(), face.first, face.first + face.second);
                out.mRowOffsets.push_back(static_cast<std::int64_t>(out.mFlat.size()));
            }
            out.mFaceOffsets.push_back(static_cast<std::int64_t>(out.mRowOffsets.size() - 1));
        }
    } else if (rBlock.IsRagged()) {
        out.mIsRagged = true;
        const std::size_t nc = rBlock.NumCells();
        std::size_t num_nodes = 0;
        for (std::size_t c = 0; c < nc; ++c)
            num_nodes += rBlock.RowSize(c);
        out.mFlat.reserve(num_nodes);
        out.mRowOffsets.reserve(nc + 1);
        out.mRowOffsets.push_back(0);
        for (std::size_t c = 0; c < nc; ++c) {
            const std::int64_t* row = rBlock.Row(c);
            out.mFlat.insert(out.mFlat.end(), row, row + rBlock.RowSize(c));
            out.mRowOffsets.push_back(static_cast<std::int64_t>(out.mFlat.size()));
        }
    } else {
        const NDArray& conn = rBlock.Conn();
        const detail::Int64View conn_v(conn);
        const std::size_t npc = rBlock.NodesPerCell();
        out.mNodesPerCell = npc;
        out.mConn.resize(rBlock.NumCells() * npc);
        parallel_for_bw(rBlock.NumCells(), [&](std::size_t c) {
            for (std::size_t k = 0; k < npc; ++k)
                out.mConn[c * npc + k] = conn_v[c * npc + k];
        });
    }
    return out;
}

// Add a staged block to `rOut`, translating node ids through `pRemap` when given.
void ccells_emit_block(Mesh& rOut, CcellsOutBlock& rBlock,
                       const std::vector<std::int64_t>* pRemap) {
    auto map = [pRemap](std::int64_t id) {
        return pRemap ? (*pRemap)[static_cast<std::size_t>(id)] : id;
    };
    if (rBlock.mIsRagged) {
        if (pRemap)
            for (std::int64_t& id : rBlock.mFlat)
                id = map(id);
        if (rBlock.mIsPolyhedron)
            rOut.AddPolyhedronBlock(rBlock.mType, std::move(rBlock.mFlat),
                                    std::move(rBlock.mRowOffsets), std::move(rBlock.mFaceOffsets));
        else
            rOut.AddPolygonBlock(rBlock.mType, std::move(rBlock.mFlat),
                                 std::move(rBlock.mRowOffsets));
    } else if (rBlock.mHasReady) {
        if (pRemap) {
            std::int64_t* ids = rBlock.mReady.As<std::int64_t>();
            parallel_for_bw(rBlock.mReady.Size(), [&](std::size_t i) { ids[i] = map(ids[i]); });
        }
        rOut.AddCellBlock(rBlock.mType, std::move(rBlock.mReady));
    } else {
        const std::size_t npc = rBlock.mNodesPerCell;
        const std::size_t ncells = npc == 0 ? 0 : rBlock.mConn.size() / npc;
        NDArray conn = NDArray::Uninit(DType::Int64, {ncells, npc});
        std::int64_t* dst = conn.As<std::int64_t>();
        parallel_for_bw(rBlock.mConn.size(), [&](std::size_t i) { dst[i] = map(rBlock.mConn[i]); });
        rOut.AddCellBlock(rBlock.mType, std::move(conn));
    }
}

// Visit every node id of a staged block (for the "which points survive" scan).
template <class TFunc>
void ccells_visit_block_nodes(const CcellsOutBlock& rBlock, TFunc&& rFunc) {
    if (rBlock.mIsRagged) {
        for (std::int64_t id : rBlock.mFlat)
            rFunc(id);
    } else {
        if (rBlock.mHasReady) {
            const std::int64_t* ids = rBlock.mReady.As<std::int64_t>();
            for (std::size_t i = 0; i < rBlock.mReady.Size(); ++i)
                rFunc(ids[i]);
        }
        for (std::int64_t id : rBlock.mConn)
            rFunc(id);
    }
}

// --- shared data plumbing ----------------------------------------------------

// Per-block identity cell maps (Linearize/Elevate: one child per parent).
std::vector<NDArray> ccells_identity_cell_maps(const Mesh& rMesh) {
    std::vector<NDArray> maps;
    maps.reserve(rMesh.NumCellBlocks());
    for (const auto cb : rMesh.CellRange()) {
        NDArray m = NDArray::Uninit(DType::Int64, {cb.NumCells()});
        std::int64_t* dst = m.As<std::int64_t>();
        for (std::size_t c = 0; c < cb.NumCells(); ++c)
            dst[c] = static_cast<std::int64_t>(c);
        maps.push_back(std::move(m));
    }
    return maps;
}

NDArray ccells_identity_point_map(std::size_t NumPoints) {
    NDArray m = NDArray::Uninit(DType::Int64, {NumPoints});
    std::int64_t* dst = m.As<std::int64_t>();
    for (std::size_t i = 0; i < NumPoints; ++i)
        dst[i] = static_cast<std::int64_t>(i);
    return m;
}

// Copy cell_data verbatim (Linearize/Elevate keep the cell count and the 1:1
// block correspondence, so the arrays transfer untouched).
void ccells_copy_cell_data(const Mesh& rIn, Mesh& rOut) {
    for (const std::string& name : rIn.CellDataNames()) {
        std::vector<NDArray> blocks;
        blocks.reserve(rIn.CellDataNumBlocks(name));
        for (std::size_t b = 0; b < rIn.CellDataNumBlocks(name); ++b)
            blocks.push_back(detail::data_owned_copy(rIn.CellData(name, b)));
        rOut.AddCellData(name, std::move(blocks));
    }
}

void ccells_copy_point_data(const Mesh& rIn, Mesh& rOut) {
    for (const std::string& name : rIn.PointDataNames())
        rOut.AddPointData(name, detail::data_owned_copy(rIn.PointData(name)));
}

void ccells_copy_field_data(const Mesh& rIn, Mesh& rOut) {
    for (const std::string& name : rIn.FieldDataNames())
        rOut.AddFieldData(name, detail::data_owned_copy(rIn.FieldData(name)));
}

// --- mode: linearize ---------------------------------------------------------

/// The common end of linearize and elevate, whose output cells are their
/// input cells one for one: the cell and field data, the identity
/// `convert:parent_cell` when @p RecordParentIds, @p PointMap and the identity
/// cell maps. Forced inline so each caller compiles as it did with its own copy
/// (roadmap 3.4.11).
MIO_ALWAYS_INLINE ConvertCellsResult ccells_finish_identity(const Mesh& rMesh, Mesh&& rOut,
                                                            bool RecordParentIds,
                                                            std::size_t NumBlocks,
                                                            NDArray PointMap) {
    ccells_copy_cell_data(rMesh, rOut);
    ccells_copy_field_data(rMesh, rOut);

    if (RecordParentIds) {
        std::vector<NDArray> blocks;
        blocks.reserve(NumBlocks);
        for (const auto cb : rMesh.CellRange()) {
            NDArray a = NDArray::Uninit(DType::Int64, {cb.NumCells(), 1});
            std::int64_t* dst = a.As<std::int64_t>();
            for (std::size_t c = 0; c < cb.NumCells(); ++c)
                dst[c] = static_cast<std::int64_t>(c);
            blocks.push_back(std::move(a));
        }
        if (!blocks.empty())
            rOut.AddCellData("convert:parent_cell", std::move(blocks));
    }

    ConvertCellsResult res;
    res.mMesh = std::move(rOut);
    res.mPointMap = std::move(PointMap);
    res.mCellMaps = ccells_identity_cell_maps(rMesh);
    return res;
}

ConvertCellsResult ccells_linearize(const Mesh& rMesh, bool RecordParentIds) {
    const std::size_t nblocks = rMesh.NumCellBlocks();
    std::vector<CcellsOutBlock> staged;
    staged.reserve(nblocks);

    for (const auto cb : rMesh.CellRange()) {
        if (cb.IsRagged()) {
            // Polygon / polyhedron blocks are already linear.
            staged.push_back(ccells_stage_passthrough(cb));
            continue;
        }
        const CellType type = cell_type_from_name(std::string(cb.Type()));
        const CellType base = ccells_linear_base(type);
        if (base == type) {
            staged.push_back(ccells_stage_passthrough(cb));
            continue;
        }
        const std::size_t npc_in = cb.NodesPerCell();
        const std::size_t npc_out = static_cast<std::size_t>(cell_type_num_nodes(base));
        const NDArray& conn = cb.Conn();
        const detail::Int64View conn_v(conn);
        const std::size_t ncells = cb.NumCells();

        CcellsOutBlock out;
        out.mType = cell_type_name(base);
        out.mNodesPerCell = npc_out;
        out.mConn.resize(ncells * npc_out);
        std::vector<std::int64_t>& dst = out.mConn;
        parallel_for_bw(ncells, [&](std::size_t c) {
            for (std::size_t k = 0; k < npc_out; ++k)
                dst[c * npc_out + k] = conn_v[c * npc_in + k];
        });
        staged.push_back(std::move(out));
    }

    // Which points survive, in ascending original order.
    const std::size_t num_points = rMesh.NumPoints();
    std::vector<char> used(num_points, 0);
    for (const CcellsOutBlock& block : staged)
        ccells_visit_block_nodes(block,
                                 [&](std::int64_t id) { used[static_cast<std::size_t>(id)] = 1; });
    std::vector<std::int64_t> remap(num_points, -1);
    std::size_t num_used = 0;
    for (std::size_t i = 0; i < num_points; ++i)
        if (used[i])
            remap[i] = static_cast<std::int64_t>(num_used++);

    Mesh out;

    // Points: byte-row subset preserving the source dtype.
    detail::compact_points_by_mask(rMesh, used, num_used, out);

    for (CcellsOutBlock& block : staged)
        ccells_emit_block(out, block, &remap);

    // point_data: the same row subset; arrays that do not match the point table
    // are copied verbatim (they are not per-point data).
    detail::compact_point_data_by_mask(rMesh, used, num_used, true, out);

    return ccells_finish_identity(rMesh, std::move(out), RecordParentIds, nblocks,
                                  detail::NDArrayUtils::Int64Vector(remap));
}

// --- mode: simplexify --------------------------------------------------------

ConvertCellsResult ccells_simplexify(const Mesh& rMesh, bool RecordParentIds,
                                     bool ExactTets = false,
                                     detail::SimplexifyCounts* pCounts = nullptr) {
    // Higher-order input is linearized first (which also prunes the mid nodes
    // the decomposition would otherwise orphan); the decomposition then runs on
    // a purely linear mesh.
    bool needs_linearize = false;
    for (const auto cb : rMesh.CellRange()) {
        if (cb.IsRagged())
            continue;
        const CellType type = cell_type_from_name(std::string(cb.Type()));
        if (ccells_linear_base(type) != type)
            needs_linearize = true;
    }

    ConvertCellsResult prepared;
    if (needs_linearize)
        prepared = ccells_linearize(rMesh, /*RecordParentIds=*/false);
    const Mesh& mesh = needs_linearize ? prepared.mMesh : rMesh;

    // New points appended by the polyhedral fan, each recorded as the list of
    // existing nodes it averages -- coordinates and point_data both derive from
    // that one list, so they cannot drift apart.
    const std::size_t num_points = mesh.NumPoints();
    // Stored CSR: point i averages src_nodes[src_start[i] .. src_start[i + 1]).
    std::vector<std::int64_t> src_nodes;
    std::vector<std::size_t> src_start{0};

    const std::size_t nblocks = mesh.NumCellBlocks();
    std::vector<CcellsOutBlock> staged;
    staged.reserve(nblocks);
    std::vector<std::vector<std::int64_t>> first_child(nblocks);
    std::vector<std::vector<std::int64_t>> parent_of_child(nblocks);
    // Each child's parent row is read only to replicate cell_data and for
    // RecordParentIds; without either it is not built.
    const bool need_parents = RecordParentIds || mesh.NumCellData() != 0;

    std::size_t bi = 0;
    for (const auto cb : mesh.CellRange()) {
        const std::size_t ncells = cb.NumCells();
        std::vector<std::int64_t>& firsts = first_child[bi];
        std::vector<std::int64_t>& parents = parent_of_child[bi];
        firsts.resize(ncells);

        const CellType type = cell_type_from_name(std::string(cb.Type()));

        // Polyhedra fan into tetrahedra: one tet per (face, edge-of-that-face)
        // from the face's corner average to the cell's, adding 1 + numFaces
        // points per cell.
        //
        // NOT a single centroid point with a fan about each face's first node,
        // which is the obvious cheaper scheme and is wrong twice over: it is
        // diagonal-dependent for non-planar faces (so two cells sharing one
        // would disagree), and it produces inverted tets on any cell whose
        // faces are not star-shaped about whichever node happens to be listed
        // first. Using the SAME fan detail/polyhedron.hpp measures also buys a
        // hard oracle -- the simplexified mesh's total volume equals the
        // original's exactly, both being literally the same sum.
        if (cb.IsPolyhedron()) {
            CcellsOutBlock out;
            out.mType = cell_type_name(CellType::Tetra);
            out.mNodesPerCell = 4;
            // Count the raw faces first so the outputs reserve once: a face of m
            // nodes yields m tetrahedra, a cell 1 + numFaces new points, and its
            // sources are at most its distinct nodes (<= the sum of its face
            // sizes) plus the face rings again. A cell the loop skips for having
            // no usable faces only makes these upper bounds.
            std::size_t ring_nodes = 0, face_count = 0;
            for (std::size_t c = 0; c < ncells; ++c)
                for (std::size_t f = 0; f < cb.NumFaces(c); ++f) {
                    ring_nodes += cb.Face(c, f).second;
                    ++face_count;
                }
            // Exactly ring_nodes tets: cell_rings keeps every face's nodes and
            // skips only a cell with no faces, and orient_rings refuses a face
            // it cannot use. Written in place; trimmed below should it fall short.
            NDArray tets = NDArray::Uninit(DType::Int64, {ring_nodes, 4});
            std::int64_t* const tet = tets.As<std::int64_t>();
            std::size_t ntet = 0;
            if (need_parents)
                parents.reserve(ring_nodes);
            src_start.reserve(src_start.size() + ncells + face_count);
            src_nodes.reserve(src_nodes.size() + 2 * ring_nodes);
            detail::CellRings rings;
            std::vector<detail::Vec3> coords;
            for (std::size_t c = 0; c < ncells; ++c) {
                firsts[c] = static_cast<std::int64_t>(ntet);
                if (!detail::cell_rings(cb, c, mesh.Points(), mesh.PointDim(), rings, coords))
                    continue;  // no faces at all: contributes nothing
                if (detail::orient_rings(rings, coords.data()) ==
                    detail::RingOrientation::Unorientable)
                    throw std::invalid_argument(
                        "convert_cells: cannot simplexify cell " + std::to_string(c) +
                        " of polyhedron block '" + std::string(cb.Type()) +
                        "': its faces are not a closed orientable surface, so it bounds no "
                        "volume to decompose");
                // poly_to_tet: a polyhedron that already is a tetrahedron (four
                // triangles over four distinct nodes) becomes that one tet, with
                // no new points. Face 0 is now wound outward, so with the fourth
                // node d, (a, c, b, d) is positively oriented.
                if (ExactTets && rings.NumFaces() == 4 && rings.mNodes.size() == 4 &&
                    rings.FaceSize(0) == 3 && rings.FaceSize(1) == 3 && rings.FaceSize(2) == 3 &&
                    rings.FaceSize(3) == 3) {
                    const std::uint32_t* f0 = rings.Face(0);
                    std::uint32_t apex = 0;
                    while (apex == f0[0] || apex == f0[1] || apex == f0[2])
                        ++apex;
                    std::int64_t* t = tet + 4 * ntet++;
                    t[0] = rings.mNodes[f0[0]];
                    t[1] = rings.mNodes[f0[2]];
                    t[2] = rings.mNodes[f0[1]];
                    t[3] = rings.mNodes[apex];
                    if (need_parents)
                        parents.push_back(static_cast<std::int64_t>(c));
                    if (pCounts != nullptr)
                        ++pCounts->mNumExactTets;
                    continue;
                }
                if (pCounts != nullptr)
                    ++pCounts->mNumFannedCells;
                // One new point for the cell centroid, then one per face.
                const std::int64_t cell_pt =
                    static_cast<std::int64_t>(num_points + src_start.size() - 1);
                src_nodes.insert(src_nodes.end(), rings.mNodes.begin(), rings.mNodes.end());
                src_start.push_back(src_nodes.size());
                for (std::size_t f = 0; f < rings.NumFaces(); ++f) {
                    const std::uint32_t* ring = rings.Face(f);
                    const std::size_t m = rings.FaceSize(f);
                    const std::int64_t face_pt =
                        static_cast<std::int64_t>(num_points + src_start.size() - 1);
                    for (std::size_t k = 0; k < m; ++k)
                        src_nodes.push_back(rings.mNodes[ring[k]]);
                    src_start.push_back(src_nodes.size());
                    if (m > ring_nodes - ntet)
                        throw std::logic_error(
                            "convert_cells: a polyhedron yielded more tetrahedra than its faces "
                            "have nodes");
                    for (std::size_t k = 0; k < m; ++k) {
                        // (cell centroid, face centroid, a, b) is positively
                        // oriented for an outward-wound face -- the same
                        // determinant poly_measure accumulates.
                        std::int64_t* t = tet + 4 * ntet++;
                        t[0] = cell_pt;
                        t[1] = face_pt;
                        t[2] = rings.mNodes[ring[k]];
                        t[3] = rings.mNodes[ring[(k + 1) % m]];
                        if (need_parents)
                            parents.push_back(static_cast<std::int64_t>(c));
                    }
                }
            }
            if (ntet != ring_nodes) {
                NDArray exact = NDArray::Uninit(DType::Int64, {ntet, 4});
                if (ntet)
                    std::memcpy(exact.Data(), tets.Data(), ntet * 4 * sizeof(std::int64_t));
                tets = std::move(exact);
            }
            out.mReady = std::move(tets);
            out.mHasReady = true;
            staged.push_back(std::move(out));
            ++bi;
            continue;
        }

        // Polygons fan into (n-2) triangles around node 0. This covers both
        // storage shapes: a jagged block (rows of differing length) and a
        // rectangular block of uniform n-gons, which is how a polygon block
        // arrives whenever every cell happens to have the same node count.
        if (cb.IsRagged() || type == CellType::Polygon) {
            CcellsOutBlock out;
            out.mType = cell_type_name(CellType::Triangle);
            out.mNodesPerCell = 3;
            const bool ragged = cb.IsRagged();
            const NDArray* conn = ragged ? nullptr : &cb.Conn();
            const std::size_t npc = ragged ? 0 : cb.NodesPerCell();
            // An n-gon fans into exactly n - 2 triangles, so the output size is
            // known: reserve it rather than growing the connectivity cell by cell.
            std::size_t num_tris = 0;
            for (std::size_t c = 0; c < ncells; ++c) {
                const std::size_t n = ragged ? cb.RowSize(c) : npc;
                num_tris += n > 2 ? n - 2 : 0;
            }
            NDArray tris = NDArray::Uninit(DType::Int64, {num_tris, 3});
            std::int64_t* const tri = tris.As<std::int64_t>();
            std::size_t ntri = 0;
            if (need_parents)
                parents.reserve(parents.size() + num_tris);
            for (std::size_t c = 0; c < ncells; ++c) {
                firsts[c] = static_cast<std::int64_t>(ntri);
                const std::size_t n = ragged ? cb.RowSize(c) : npc;
                auto node = [&](std::size_t k) {
                    return ragged ? cb.Row(c)[k] : detail::read_int(*conn, c * npc + k);
                };
                for (std::size_t k = 1; k + 1 < n; ++k) {
                    std::int64_t* t = tri + 3 * ntri++;
                    t[0] = node(0);
                    t[1] = node(k);
                    t[2] = node(k + 1);
                    if (need_parents)
                        parents.push_back(static_cast<std::int64_t>(c));
                }
            }
            out.mReady = std::move(tris);
            out.mHasReady = true;
            staged.push_back(std::move(out));
            ++bi;
            continue;
        }

        const CcellsSimplexTemplate* tpl = ccells_simplex_template(type);
        if (tpl == nullptr) {
            if (!ccells_is_simplex(type))
                log::warn(
                    "convert_cells: cell block '{}' has no simplex template; passing it through "
                    "unchanged.",
                    cb.Type());
            staged.push_back(ccells_stage_passthrough(cb));
            for (std::size_t c = 0; c < ncells; ++c) {
                firsts[c] = static_cast<std::int64_t>(c);
                if (need_parents)
                    parents.push_back(static_cast<std::int64_t>(c));
            }
            ++bi;
            continue;
        }

        const std::size_t npc_in = cb.NodesPerCell();
        const std::size_t npc_out = tpl->mNodesPerChild;
        const std::size_t per_cell = tpl->mNumChildren;
        const NDArray& conn = cb.Conn();
        const detail::Int64View conn_v(conn);

        CcellsOutBlock out;
        out.mType = cell_type_name(tpl->mChildType);
        out.mNodesPerCell = npc_out;
        out.mReady = NDArray::Uninit(DType::Int64, {ncells * per_cell, npc_out});
        out.mHasReady = true;
        if (need_parents)
            parents.resize(ncells * per_cell);
        std::int64_t* const dst = out.mReady.As<std::int64_t>();
        const std::vector<std::uint8_t>& nodes = tpl->mNodes;
        parallel_for_bw(ncells, [&](std::size_t c) {
            const std::size_t base_in = c * npc_in;
            const std::size_t base_out = c * per_cell * npc_out;
            for (std::size_t child = 0; child < per_cell; ++child) {
                for (std::size_t k = 0; k < npc_out; ++k)
                    dst[base_out + child * npc_out + k] =
                        conn_v[base_in + nodes[child * npc_out + k]];
                if (need_parents)
                    parents[c * per_cell + child] = static_cast<std::int64_t>(c);
            }
        });
        for (std::size_t c = 0; c < ncells; ++c)
            firsts[c] = static_cast<std::int64_t>(c * per_cell);
        staged.push_back(std::move(out));
        ++bi;
    }

    const std::size_t num_new = src_start.size() - 1;
    Mesh out;
    if (num_new == 0) {
        out.AssignPoints(detail::data_owned_copy(mesh.Points()));
    } else {
        // Originals, then one appended row per new point: the arithmetic mean
        // of its source nodes. Order-independent, so neighbouring cells that
        // share a face agree on that face's centroid bit for bit.
        const NDArray& points = mesh.Points();
        const detail::DoubleView points_v(points);
        const std::size_t dim = detail::cols(points);
        out.AssignPoints(
            detail::append_rows(points, num_points, num_new, dim, [&](double* const new_xyz) {
                parallel_for_bw(num_new, [&](std::size_t i) {
                    const std::int64_t* src = src_nodes.data() + src_start[i];
                    const std::size_t count = src_start[i + 1] - src_start[i];
                    for (std::size_t d = 0; d < dim; ++d) {
                        double sum = 0.0;
                        for (std::size_t j = 0; j < count; ++j)
                            sum += points_v[static_cast<std::size_t>(src[j]) * dim + d];
                        new_xyz[i * dim + d] = sum / static_cast<double>(count);
                    }
                });
            }));
    }
    // The new points' point_data next, while their sources are still here;
    // then the sources go before the blocks are added (roadmap §6.1).
    std::vector<std::pair<std::string, NDArray>> new_point_data;
    if (num_new != 0) {
        for (const std::string& name : mesh.PointDataNames()) {
            const NDArray& a = mesh.PointData(name);
            const detail::DoubleView a_v(a);
            if (detail::rows(a) != num_points) {
                new_point_data.emplace_back(name, detail::data_owned_copy(a));
                continue;  // not per-point data; copy verbatim rather than mangle
            }
            const std::size_t ncomp = num_points == 0 ? 0 : a.Size() / num_points;
            new_point_data.emplace_back(
                name,
                detail::append_rows(a, num_points, num_new, ncomp, [&](double* const new_vals) {
                    parallel_for_bw(num_new, [&](std::size_t i) {
                        const std::int64_t* src = src_nodes.data() + src_start[i];
                        const std::size_t count = src_start[i + 1] - src_start[i];
                        for (std::size_t k = 0; k < ncomp; ++k) {
                            double sum = 0.0;
                            for (std::size_t j = 0; j < count; ++j)
                                sum += a_v[static_cast<std::size_t>(src[j]) * ncomp + k];
                            new_vals[i * ncomp + k] = sum / static_cast<double>(count);
                        }
                    });
                }));
        }
    }
    std::vector<std::int64_t>().swap(src_nodes);
    std::vector<std::size_t>().swap(src_start);
    for (CcellsOutBlock& block : staged) {
        ccells_emit_block(out, block, nullptr);
        block = CcellsOutBlock();  // release its staging as soon as it is added
    }
    if (num_new == 0)
        ccells_copy_point_data(mesh, out);
    for (auto& [name, array] : new_point_data)
        out.AddPointData(name, std::move(array));
    ccells_copy_field_data(mesh, out);

    // cell_data: replicate each parent's row to its children. An array whose
    // block count does not match the mesh is not per-cell data, so it is copied
    // verbatim rather than mangled.
    for (const std::string& name : mesh.CellDataNames())
        out.AddCellData(name, detail::replicate_parent_rows(mesh, name, nblocks, parent_of_child,
                                                            [&](std::size_t b, std::size_t) {
                                                                return parent_of_child[b].empty();
                                                            }));

    if (RecordParentIds) {
        std::vector<NDArray> blocks;
        blocks.reserve(nblocks);
        for (std::size_t b = 0; b < nblocks; ++b)
            blocks.push_back(detail::NDArrayUtils::Int64Vector(parent_of_child[b]));
        if (!blocks.empty())
            out.AddCellData("convert:parent_cell", std::move(blocks));
    }

    ConvertCellsResult res;
    res.mMesh = std::move(out);
    res.mPointMap = needs_linearize ? std::move(prepared.mPointMap)
                                    : ccells_identity_point_map(rMesh.NumPoints());
    res.mCellMaps.reserve(nblocks);
    for (std::size_t b = 0; b < nblocks; ++b)
        res.mCellMaps.push_back(detail::NDArrayUtils::Int64Vector(first_child[b]));
    return res;
}

// --- mode: elevate -----------------------------------------------------------

// A canonical (low, high) node pair identifying one edge.
using CcellsEdgeKey = std::pair<std::int64_t, std::int64_t>;

// Per-block bookkeeping for the elevate pass.
struct CcellsElevateBlock {
    const CcellsElevateSpec* mpSpec = nullptr;  // null => pass the block through
    std::size_t mFirstSlot = 0;                 // offset into the flat edge buffer
    std::size_t mNumEdges = 0;
};

ConvertCellsResult ccells_elevate(const Mesh& rMesh, bool RecordParentIds) {
    const std::size_t nblocks = rMesh.NumCellBlocks();
    std::vector<CcellsElevateBlock> descs(nblocks);

    std::size_t total_slots = 0;
    std::size_t bi = 0;
    for (const auto cb : rMesh.CellRange()) {
        CcellsElevateBlock& d = descs[bi];
        if (!cb.IsRagged()) {
            const CellType type = cell_type_from_name(std::string(cb.Type()));
            if (ccells_is_full_lagrange(type))
                throw std::invalid_argument(
                    "convert_cells: cannot elevate to the full-Lagrange type '" +
                    cell_type_name(type) +
                    "' (face/body-centre nodes are not supported in this version)");
            d.mpSpec = ccells_elevate_spec(type);
            if (d.mpSpec != nullptr) {
                d.mNumEdges = d.mpSpec->mEdges.size();
                d.mFirstSlot = total_slots;
                total_slots += cb.NumCells() * d.mNumEdges;
            }
        }
        ++bi;
    }

    // --- phase 1: fill the edge keys into disjoint slots (parallel-safe) ---
    std::vector<CcellsEdgeKey> keys(total_slots);
    bi = 0;
    for (const auto cb : rMesh.CellRange()) {
        const CcellsElevateBlock& d = descs[bi++];
        if (d.mpSpec == nullptr)
            continue;
        const NDArray& conn = cb.Conn();
        const detail::Int64View conn_v(conn);
        const std::size_t npc = cb.NodesPerCell();
        const std::size_t nedges = d.mNumEdges;
        const std::vector<std::array<std::uint8_t, 2>>& edges = d.mpSpec->mEdges;
        parallel_for(cb.NumCells() * nedges, [&](std::size_t j) {
            const std::size_t cell = j / nedges;
            const std::size_t slot = j % nedges;
            const std::int64_t a = conn_v[cell * npc + edges[slot][0]];
            const std::int64_t b = conn_v[cell * npc + edges[slot][1]];
            keys[d.mFirstSlot + j] = a < b ? CcellsEdgeKey{a, b} : CcellsEdgeKey{b, a};
        });
    }

    // --- phase 2: dedup in first-seen order -> deterministic numbering -------
    const std::size_t num_points = rMesh.NumPoints();
    // First-seen numbering over the slot buffer (detail/slot_runs.hpp): edge
    // ids in the order a serial sweep first meets them, from a parallel sort.
    std::vector<CcellsEdgeKey> new_edges;
    std::vector<std::int64_t> slot_id;
    {
        const detail::SlotRuns runs =
            detail::group_slots(keys, num_points + 1, [num_points](const CcellsEdgeKey& rK) {
                return rK.first >= 0 && static_cast<std::size_t>(rK.first) < num_points
                           ? static_cast<std::size_t>(rK.first)
                           : num_points;
            });
        detail::FirstSeen seen = detail::number_first_seen(runs, total_slots);
        new_edges.resize(seen.NumIds());
        parallel_for(seen.NumIds(),
                     [&](std::size_t id) { new_edges[id] = keys[runs.Head(seen.mRunOfId[id])]; });
        slot_id = std::move(seen.mIdOfSlot);
        const std::int64_t base = static_cast<std::int64_t>(num_points);
        parallel_for(slot_id.size(), [&](std::size_t i) { slot_id[i] += base; });
    }

    Mesh out;

    // --- phase 3: points = originals + one midpoint per unique edge ---
    const NDArray& points = rMesh.Points();
    const detail::DoubleView points_v(points);
    const std::size_t dim = detail::cols(points);
    out.AssignPoints(
        detail::append_rows(points, num_points, new_edges.size(), dim, [&](double* const mid_xyz) {
            parallel_for_bw(new_edges.size(), [&](std::size_t i) {
                const std::size_t a = static_cast<std::size_t>(new_edges[i].first);
                const std::size_t b = static_cast<std::size_t>(new_edges[i].second);
                for (std::size_t k = 0; k < dim; ++k)
                    mid_xyz[i * dim + k] = 0.5 * (points_v[a * dim + k] + points_v[b * dim + k]);
            });
        }));

    // --- phase 4: connectivity = corners + the mid node of each edge ---
    bi = 0;
    for (const auto cb : rMesh.CellRange()) {
        const CcellsElevateBlock& d = descs[bi++];
        if (d.mpSpec == nullptr) {
            CcellsOutBlock passthrough = ccells_stage_passthrough(cb);
            ccells_emit_block(out, passthrough, nullptr);
            continue;
        }
        const NDArray& conn = cb.Conn();
        const detail::Int64View conn_v(conn);
        const std::size_t npc_in = cb.NodesPerCell();
        const std::size_t ncorners = d.mpSpec->mNumCorners;
        const std::size_t nedges = d.mNumEdges;
        const std::size_t npc_out = ncorners + nedges;
        const std::size_t ncells = cb.NumCells();

        NDArray block = NDArray::Uninit(DType::Int64, {ncells, npc_out});
        std::int64_t* dst = block.As<std::int64_t>();
        parallel_for_bw(ncells, [&](std::size_t c) {
            for (std::size_t k = 0; k < ncorners; ++k)
                dst[c * npc_out + k] = conn_v[c * npc_in + k];
            for (std::size_t e = 0; e < nedges; ++e)
                dst[c * npc_out + ncorners + e] = slot_id[d.mFirstSlot + c * nedges + e];
        });
        out.AddCellBlock(cell_type_name(d.mpSpec->mTarget), std::move(block));
    }

    // --- phase 5: point_data = originals + the endpoint mean per new node ---
    for (const std::string& name : rMesh.PointDataNames()) {
        const NDArray& a = rMesh.PointData(name);
        const detail::DoubleView a_v(a);
        if (detail::rows(a) != num_points) {
            out.AddPointData(name, detail::data_owned_copy(a));
            continue;
        }
        const std::size_t ncomp = num_points == 0 ? 0 : a.Size() / num_points;
        out.AddPointData(
            name, detail::append_rows(
                      a, num_points, new_edges.size(), ncomp, [&](double* const mid_vals) {
                          parallel_for_bw(new_edges.size(), [&](std::size_t i) {
                              const std::size_t p = static_cast<std::size_t>(new_edges[i].first);
                              const std::size_t q = static_cast<std::size_t>(new_edges[i].second);
                              for (std::size_t k = 0; k < ncomp; ++k)
                                  mid_vals[i * ncomp + k] =
                                      0.5 * (a_v[p * ncomp + k] + a_v[q * ncomp + k]);
                          });
                      }));
    }

    return ccells_finish_identity(rMesh, std::move(out), RecordParentIds, nblocks,
                                  ccells_identity_point_map(num_points));
}

// --- arbitrary-order Lagrange elevation & reduction (roadmap 9.5) -----------

struct CcellsLagrangeMeta {
    lagrange::Shape mShape = lagrange::Shape::Line;
    int mOrder = 0;
    bool mIsVtkOrder = false;
    std::size_t mNumCorners = 0;
};

std::size_t ccells_shape_corners(lagrange::Shape s) {
    switch (s) {
        case lagrange::Shape::Line:
            return 2;
        case lagrange::Shape::Triangle:
            return 3;
        case lagrange::Shape::Quad:
            return 4;
        case lagrange::Shape::Tetra:
            return 4;
        case lagrange::Shape::Hexahedron:
            return 8;
        case lagrange::Shape::Wedge:
            return 6;
    }
    return 0;
}

bool ccells_parse_lagrange_meta(const std::string& rType, std::size_t NumNodes,
                                CcellsLagrangeMeta& rOut) {
    auto set = [&](lagrange::Shape s, int p, bool vtk) {
        rOut = {s, p, vtk, ccells_shape_corners(s)};
        return true;
    };
    if (rType == "line")
        return set(lagrange::Shape::Line, 1, false);
    if (rType == "triangle")
        return set(lagrange::Shape::Triangle, 1, false);
    if (rType == "quad")
        return set(lagrange::Shape::Quad, 1, false);
    if (rType == "tetra")
        return set(lagrange::Shape::Tetra, 1, false);
    if (rType == "hexahedron")
        return set(lagrange::Shape::Hexahedron, 1, false);
    if (rType == "wedge")
        return set(lagrange::Shape::Wedge, 1, false);

    if (rType == "line3")
        return set(lagrange::Shape::Line, 2, false);
    if (rType == "triangle6")
        return set(lagrange::Shape::Triangle, 2, false);
    if (rType == "quad9")
        return set(lagrange::Shape::Quad, 2, false);
    if (rType == "tetra10")
        return set(lagrange::Shape::Tetra, 2, false);
    if (rType == "hexahedron27")
        return set(lagrange::Shape::Hexahedron, 2, false);
    if (rType == "wedge18")
        return set(lagrange::Shape::Wedge, 2, false);

    lagrange::FixedLagrange fl;
    if (lagrange::fixed_lagrange(rType, fl))
        return set(fl.mShape, fl.mOrder, false);

    const std::pair<const char*, lagrange::Shape> vtk_types[] = {
        {"VTK_LAGRANGE_CURVE", lagrange::Shape::Line},
        {"VTK_LAGRANGE_TRIANGLE", lagrange::Shape::Triangle},
        {"VTK_LAGRANGE_QUADRILATERAL", lagrange::Shape::Quad},
        {"VTK_LAGRANGE_TETRAHEDRON", lagrange::Shape::Tetra},
        {"VTK_LAGRANGE_HEXAHEDRON", lagrange::Shape::Hexahedron},
        {"VTK_LAGRANGE_WEDGE", lagrange::Shape::Wedge},
    };
    for (const auto& [name, shape] : vtk_types) {
        if (rType == name) {
            for (int p = 1; p <= 20; ++p) {
                if (lagrange::num_nodes(shape, p) == NumNodes)
                    return set(shape, p, true);
            }
            return false;
        }
    }
    return false;
}

std::string ccells_target_lagrange_type(lagrange::Shape s, int q, bool& rUseVtkOrder) {
    const int max_fixed =
        (s == lagrange::Shape::Hexahedron || s == lagrange::Shape::Wedge) ? 9 : 10;
    if (q == 1) {
        rUseVtkOrder = false;
        switch (s) {
            case lagrange::Shape::Line:
                return "line";
            case lagrange::Shape::Triangle:
                return "triangle";
            case lagrange::Shape::Quad:
                return "quad";
            case lagrange::Shape::Tetra:
                return "tetra";
            case lagrange::Shape::Hexahedron:
                return "hexahedron";
            case lagrange::Shape::Wedge:
                return "wedge";
        }
    }
    if (q <= max_fixed) {
        rUseVtkOrder = false;
        const std::size_t nn = lagrange::num_nodes(s, q);
        switch (s) {
            case lagrange::Shape::Line:
                return "line" + std::to_string(nn);
            case lagrange::Shape::Triangle:
                return "triangle" + std::to_string(nn);
            case lagrange::Shape::Quad:
                return "quad" + std::to_string(nn);
            case lagrange::Shape::Tetra:
                return "tetra" + std::to_string(nn);
            case lagrange::Shape::Hexahedron:
                return "hexahedron" + std::to_string(nn);
            case lagrange::Shape::Wedge:
                return "wedge" + std::to_string(nn);
        }
    }
    rUseVtkOrder = true;
    switch (s) {
        case lagrange::Shape::Line:
            return "VTK_LAGRANGE_CURVE";
        case lagrange::Shape::Triangle:
            return "VTK_LAGRANGE_TRIANGLE";
        case lagrange::Shape::Quad:
            return "VTK_LAGRANGE_QUADRILATERAL";
        case lagrange::Shape::Tetra:
            return "VTK_LAGRANGE_TETRAHEDRON";
        case lagrange::Shape::Hexahedron:
            return "VTK_LAGRANGE_HEXAHEDRON";
        case lagrange::Shape::Wedge:
            return "VTK_LAGRANGE_WEDGE";
    }
    return "";
}

// The lattice node of each slot of `rType`. A named type of order 3 and up is in
// gmsh's order (doc/mesh_data_model.md); order 2 is in meshio++'s own, VTK's.
std::vector<std::array<int, 3>> ccells_lattice_ijk(const std::string& rType, lagrange::Shape s,
                                                   int p, bool vtk_order) {
    if (vtk_order)
        return lagrange::vtk_lattice(s, p);
    const auto gmsh = lagrange::gmsh_lattice(s, p);
    const detail::NodeOrder* order = p == 2 ? detail::node_order("gmsh", rType) : nullptr;
    if (order == nullptr)
        return gmsh;
    std::vector<std::array<int, 3>> out(gmsh.size());
    for (std::size_t i = 0; i < out.size(); ++i)
        out[i] = gmsh[static_cast<std::size_t>(order->mToMeshio[i])];
    return out;
}

std::vector<std::array<double, 3>> ccells_ijk_to_coords(const std::vector<std::array<int, 3>>& rIjk,
                                                        int p) {
    std::vector<std::array<double, 3>> out(rIjk.size());
    const double inv = 1.0 / static_cast<double>(p);
    for (std::size_t i = 0; i < rIjk.size(); ++i)
        out[i] = {static_cast<double>(rIjk[i][0]) * inv, static_cast<double>(rIjk[i][1]) * inv,
                  static_cast<double>(rIjk[i][2]) * inv};
    return out;
}

ConvertCellsResult ccells_change_order(const Mesh& rMesh, int TargetOrder, bool Elevate,
                                       bool RecordParentIds) {
    if (Elevate && TargetOrder < 2)
        throw std::invalid_argument("convert_cells: elevate target order must be >= 2");
    if (!Elevate && TargetOrder < 1)
        throw std::invalid_argument("convert_cells: reduce target order must be >= 1");

    const std::size_t n_pts_in = rMesh.NumPoints();
    const std::size_t pdim = rMesh.PointDim();
    const std::size_t nblocks = rMesh.NumCellBlocks();

    // Read input coordinates as float64.
    std::vector<double> in_pts(n_pts_in * pdim, 0.0);
    if (n_pts_in > 0) {
        const NDArray& pa = rMesh.Points();
        if (pa.Dtype() == DType::Float64) {
            std::memcpy(in_pts.data(), pa.As<double>(), n_pts_in * pdim * sizeof(double));
        } else {
            for (std::size_t i = 0; i < n_pts_in * pdim; ++i)
                in_pts[i] = detail::read_double(pa, i);
        }
    }

    // Prepare point_data buffers for interpolation.
    struct CcellsPData {
        std::string mName;
        DType mDtype = DType::Float64;
        bool mIsFloat = false;
        std::vector<std::size_t> mTail;
        std::size_t mWidth = 1;
        std::vector<double> mInFloat;
        std::vector<double> mOutFloat;
        std::size_t mRowBytes = 0;
        std::vector<std::byte> mOutRaw;
    };
    std::vector<CcellsPData> pdata;
    for (const std::string& name : rMesh.PointDataNames()) {
        const NDArray& arr = rMesh.PointData(name);
        if (arr.Ndim() == 0 || arr.Shape()[0] != n_pts_in)
            continue;
        CcellsPData pd;
        pd.mName = name;
        pd.mDtype = arr.Dtype();
        pd.mIsFloat = (arr.Dtype() == DType::Float64 || arr.Dtype() == DType::Float32);
        pd.mTail.assign(arr.Shape().begin() + 1, arr.Shape().end());
        for (std::size_t d : pd.mTail)
            pd.mWidth *= d;
        if (pd.mIsFloat) {
            pd.mInFloat.resize(n_pts_in * pd.mWidth);
            if (arr.Dtype() == DType::Float64) {
                std::memcpy(pd.mInFloat.data(), arr.As<double>(),
                            n_pts_in * pd.mWidth * sizeof(double));
            } else {
                const float* sp = arr.As<float>();
                for (std::size_t i = 0; i < n_pts_in * pd.mWidth; ++i)
                    pd.mInFloat[i] = static_cast<double>(sp[i]);
            }
        } else {
            pd.mRowBytes = pd.mWidth * dtype_size(arr.Dtype());
        }
        pdata.push_back(std::move(pd));
    }

    // Output point store. In Elevate mode, keep all input points [0..n_pts_in-1] in place.
    // In Reduce mode, build a compact output point table (mapping old corners + new nodes).
    std::vector<double> out_pts;
    std::vector<std::int64_t> point_map(n_pts_in, -1);
    if (Elevate) {
        out_pts = in_pts;
        for (std::size_t i = 0; i < n_pts_in; ++i)
            point_map[i] = static_cast<std::int64_t>(i);
        for (auto& pd : pdata) {
            if (pd.mIsFloat) {
                pd.mOutFloat = pd.mInFloat;
            } else if (n_pts_in * pd.mRowBytes > 0) {
                pd.mOutRaw.resize(n_pts_in * pd.mRowBytes);
                std::memcpy(pd.mOutRaw.data(), rMesh.PointData(pd.mName).Data(),
                            n_pts_in * pd.mRowBytes);
            }
        }
    }

    auto ensure_input_point = [&](std::int64_t old_id) -> std::int64_t {
        const std::size_t u = static_cast<std::size_t>(old_id);
        if (point_map[u] >= 0)
            return point_map[u];
        const std::int64_t nid = static_cast<std::int64_t>(out_pts.size() / pdim);
        point_map[u] = nid;
        out_pts.insert(out_pts.end(), in_pts.begin() + static_cast<std::ptrdiff_t>(u * pdim),
                       in_pts.begin() + static_cast<std::ptrdiff_t>((u + 1) * pdim));
        for (auto& pd : pdata) {
            if (pd.mIsFloat) {
                pd.mOutFloat.insert(
                    pd.mOutFloat.end(),
                    pd.mInFloat.begin() + static_cast<std::ptrdiff_t>(u * pd.mWidth),
                    pd.mInFloat.begin() + static_cast<std::ptrdiff_t>((u + 1) * pd.mWidth));
            } else if (pd.mRowBytes > 0) {
                const std::byte* src = rMesh.PointData(pd.mName).Data();
                pd.mOutRaw.insert(pd.mOutRaw.end(), src + u * pd.mRowBytes,
                                  src + (u + 1) * pd.mRowBytes);
            }
        }
        return nid;
    };

    // Canonical node key: sorted (global_corner_id, weight) pairs.
    using NodeKey = std::vector<std::pair<std::int64_t, std::int64_t>>;
    std::map<NodeKey, std::int64_t> dedup;

    std::vector<std::pair<std::string, NDArray>> out_blocks;
    out_blocks.reserve(nblocks);

    for (const auto cb : rMesh.CellRange()) {
        const std::size_t ncells = cb.NumCells();
        const std::string& btype = cb.Type();
        if (cb.IsRagged() || ncells == 0) {
            if (!Elevate && !cb.IsRagged()) {
                const std::size_t k = cb.NodesPerCell();
                const NDArray& sconn = cb.Conn();
                NDArray conn = NDArray::Uninit(DType::Int64, {ncells, k});
                auto* dst = conn.As<std::int64_t>();
                for (std::size_t c = 0; c < ncells; ++c) {
                    for (std::size_t j = 0; j < k; ++j)
                        dst[c * k + j] = ensure_input_point(detail::read_int(sconn, c * k + j));
                }
                out_blocks.emplace_back(btype, std::move(conn));
            } else {
                out_blocks.emplace_back(btype, detail::data_owned_copy(cb.Conn()));
            }
            continue;
        }

        const std::size_t src_nn = cb.NodesPerCell();
        const NDArray& sconn = cb.Conn();
        CcellsLagrangeMeta meta;
        const bool known = ccells_parse_lagrange_meta(btype, src_nn, meta);
        const bool should_convert = known && ((Elevate && meta.mOrder < TargetOrder) ||
                                              (!Elevate && meta.mOrder > TargetOrder));

        if (Elevate && !known && cell_type_dimension(cell_type_from_name(btype)) >= 2)
            log::warn(
                "convert_cells: '{}' cells have no Lagrange elevation and keep their nodes: the "
                "mesh does not conform where they meet elevated ones",
                btype);
        if (!should_convert) {
            NDArray conn = NDArray::Uninit(DType::Int64, {ncells, src_nn});
            auto* dst = conn.As<std::int64_t>();
            for (std::size_t c = 0; c < ncells; ++c) {
                for (std::size_t j = 0; j < src_nn; ++j)
                    dst[c * src_nn + j] =
                        ensure_input_point(detail::read_int(sconn, c * src_nn + j));
            }
            out_blocks.emplace_back(btype, std::move(conn));
            continue;
        }

        bool dst_vtk = false;
        const std::string dst_type = ccells_target_lagrange_type(meta.mShape, TargetOrder, dst_vtk);
        const auto src_ijk = ccells_lattice_ijk(btype, meta.mShape, meta.mOrder, meta.mIsVtkOrder);
        const auto dst_ijk = ccells_lattice_ijk(dst_type, meta.mShape, TargetOrder, dst_vtk);
        const auto src_coords = ccells_ijk_to_coords(src_ijk, meta.mOrder);
        const auto dst_coords = ccells_ijk_to_coords(dst_ijk, TargetOrder);
        const std::vector<double> interp =
            lagrange::interpolation_matrix(meta.mShape, meta.mOrder, src_coords, dst_coords);
        const std::size_t dst_nn = dst_ijk.size();

        // Precompute lattice weights for each target node.
        std::vector<std::vector<std::pair<int, std::int64_t>>> dst_weights(dst_nn);
        for (std::size_t t = 0; t < dst_nn; ++t)
            dst_weights[t] = lagrange::lattice_weights(meta.mShape, TargetOrder, dst_ijk[t]);

        NDArray conn = NDArray::Uninit(DType::Int64, {ncells, dst_nn});
        auto* dst_conn = conn.As<std::int64_t>();
        std::vector<std::int64_t> cell_nodes(src_nn);

        for (std::size_t c = 0; c < ncells; ++c) {
            for (std::size_t j = 0; j < src_nn; ++j)
                cell_nodes[j] = detail::read_int(sconn, c * src_nn + j);

            for (std::size_t t = 0; t < dst_nn; ++t) {
                const auto& w = dst_weights[t];
                if (w.size() == 1) {
                    // Exact corner node: reuse original corner vertex id.
                    const std::int64_t cid = cell_nodes[static_cast<std::size_t>(w[0].first)];
                    dst_conn[c * dst_nn + t] = ensure_input_point(cid);
                    continue;
                }
                NodeKey key;
                key.reserve(w.size());
                for (const auto& [lc, wt] : w)
                    key.emplace_back(cell_nodes[static_cast<std::size_t>(lc)], wt);
                std::sort(key.begin(), key.end());

                auto it = dedup.find(key);
                if (it != dedup.end()) {
                    dst_conn[c * dst_nn + t] = it->second;
                    continue;
                }

                // Create new interpolated node.
                const std::int64_t nid = static_cast<std::int64_t>(out_pts.size() / pdim);
                dedup.emplace(std::move(key), nid);
                dst_conn[c * dst_nn + t] = nid;

                const double* mrow = interp.data() + t * src_nn;
                for (std::size_t d = 0; d < pdim; ++d) {
                    double v = 0.0;
                    for (std::size_t s = 0; s < src_nn; ++s)
                        v += mrow[s] * in_pts[static_cast<std::size_t>(cell_nodes[s]) * pdim + d];
                    out_pts.push_back(v);
                }
                for (auto& pd : pdata) {
                    if (pd.mIsFloat) {
                        for (std::size_t d = 0; d < pd.mWidth; ++d) {
                            double v = 0.0;
                            for (std::size_t s = 0; s < src_nn; ++s)
                                v += mrow[s] * pd.mInFloat[static_cast<std::size_t>(cell_nodes[s]) *
                                                               pd.mWidth +
                                                           d];
                            pd.mOutFloat.push_back(v);
                        }
                    } else if (pd.mRowBytes > 0) {
                        const std::size_t c0 = static_cast<std::size_t>(cell_nodes[0]);
                        const std::byte* src = rMesh.PointData(pd.mName).Data();
                        pd.mOutRaw.insert(pd.mOutRaw.end(), src + c0 * pd.mRowBytes,
                                          src + (c0 + 1) * pd.mRowBytes);
                    }
                }
            }
        }
        out_blocks.emplace_back(dst_type, std::move(conn));
    }

    const std::size_t n_pts_out = out_pts.size() / pdim;
    Mesh out;
    NDArray pts_arr = NDArray::Uninit(DType::Float64, {n_pts_out, pdim});
    if (n_pts_out * pdim > 0)
        std::memcpy(pts_arr.As<double>(), out_pts.data(), n_pts_out * pdim * sizeof(double));
    out.AssignPoints(std::move(pts_arr));

    for (auto& [tname, conn] : out_blocks)
        out.AddCellBlock(tname, std::move(conn));

    for (const auto& pd : pdata) {
        std::vector<std::size_t> shape = {n_pts_out};
        shape.insert(shape.end(), pd.mTail.begin(), pd.mTail.end());
        NDArray arr = NDArray::Uninit(pd.mDtype, shape);
        if (pd.mIsFloat) {
            if (pd.mDtype == DType::Float64) {
                if (!pd.mOutFloat.empty())
                    std::memcpy(arr.As<double>(), pd.mOutFloat.data(),
                                pd.mOutFloat.size() * sizeof(double));
            } else {
                float* dp = arr.As<float>();
                for (std::size_t i = 0; i < pd.mOutFloat.size(); ++i)
                    dp[i] = static_cast<float>(pd.mOutFloat[i]);
            }
        } else if (!pd.mOutRaw.empty()) {
            std::memcpy(arr.Data(), pd.mOutRaw.data(), pd.mOutRaw.size());
        }
        out.AddPointData(pd.mName, std::move(arr));
    }

    NDArray pmap_arr = NDArray::Uninit(DType::Int64, {n_pts_in});
    if (n_pts_in > 0)
        std::memcpy(pmap_arr.As<std::int64_t>(), point_map.data(), n_pts_in * sizeof(std::int64_t));
    return ccells_finish_identity(rMesh, std::move(out), RecordParentIds, nblocks,
                                  std::move(pmap_arr));
}

}  // namespace

// --- public API --------------------------------------------------------------

ConvertCellsMode convert_cells_mode_from_name(const std::string& rName) {
    if (rName == "linearize")
        return ConvertCellsMode::Linearize;
    if (rName == "simplexify")
        return ConvertCellsMode::Simplexify;
    if (rName == "elevate")
        return ConvertCellsMode::Elevate;
    if (rName == "reduce")
        return ConvertCellsMode::Reduce;
    throw std::invalid_argument("convert_cells: unknown mode '" + rName +
                                "' (expected 'linearize', 'simplexify', 'elevate', or 'reduce')");
}

namespace {

// Carry the input's named regions onto the output. The cell map is FirstChild:
// a parent's children occupy a contiguous run, which is also correct for the
// 1:1 modes (their maps are the monotone identity). A side facet moves to the
// child facets lying within it, or -- linearize/elevate -- to the retyped
// cell's facet containing it. See detail/region_remap.hpp.
void ccells_carry_regions(const Mesh& rIn, ConvertCellsResult& rRes) {
    detail::RegionRemap rmap;
    rmap.pPointMap = &rRes.mPointMap;
    rmap.mCellMapKind = detail::CellMapKind::FirstChild;
    rmap.pCellMaps = &rRes.mCellMaps;
    rmap.mOpName = "convert_cells";
    detail::remap_regions(rIn, rRes.mMesh, rmap);
}

}  // namespace

namespace detail {

ConvertCellsResult simplexify_ex(const Mesh& rMesh, bool RecordParentIds, bool ExactTets,
                                 SimplexifyCounts* pCounts) {
    ConvertCellsResult res = ccells_simplexify(rMesh, RecordParentIds, ExactTets, pCounts);
    ccells_carry_regions(rMesh, res);
    return res;
}

}  // namespace detail

ConvertCellsResult convert_cells(const Mesh& rMesh, const ConvertCellsOptions& rOptions) {
    ConvertCellsResult res;
    switch (rOptions.mMode) {
        case ConvertCellsMode::Linearize:
            res = ccells_linearize(rMesh, rOptions.mRecordParentIds);
            break;
        case ConvertCellsMode::Simplexify:
            res = ccells_simplexify(rMesh, rOptions.mRecordParentIds);
            break;
        case ConvertCellsMode::Elevate:
            if (rOptions.mOrder == 2 && !rOptions.mFull)
                res = ccells_elevate(rMesh, rOptions.mRecordParentIds);
            else
                res = ccells_change_order(rMesh, rOptions.mOrder, true, rOptions.mRecordParentIds);
            break;
        case ConvertCellsMode::Reduce:
            if (rOptions.mOrder == 1)
                res = ccells_linearize(rMesh, rOptions.mRecordParentIds);
            else
                res = ccells_change_order(rMesh, rOptions.mOrder, false, rOptions.mRecordParentIds);
            break;
        default:
            throw std::invalid_argument("convert_cells: unhandled mode");
    }
    ccells_carry_regions(rMesh, res);
    return res;
}

}  // namespace meshioplusplus
