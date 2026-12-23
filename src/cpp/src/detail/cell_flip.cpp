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
// The orientation flip of each fixed-size cell type and the facet map it
// induces. See cell_flip.hpp for the contract.

// System includes
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "cell_flip.hpp"
#include "meshioplusplus/detail/cell_index.hpp"
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/region.hpp"
#include "meshioplusplus/detail/cell_edges.hpp"
#include "meshioplusplus/detail/cell_faces.hpp"

namespace meshioplusplus::detail {

namespace {

// A higher-order line lists its two ends, then its interior nodes from end 0
// to end 1: reversed, the ends swap and the interior runs backwards.
std::vector<int> cf_line(int N) {
    std::vector<int> p{1, 0};
    for (int i = N - 1; i >= 2; --i)
        p.push_back(i);
    return p;
}

std::vector<int> cf_concat(std::vector<int> Head, const std::vector<int>& rTail) {
    Head.insert(Head.end(), rTail.begin(), rTail.end());
    return Head;
}

// The corner positions of each facet of a cell type, sorted, in facet order.
std::vector<std::vector<int>> cf_facet_corners(CellType Type) {
    std::vector<std::vector<int>> out;
    if (cell_type_dimension(Type) == 3) {
        for (const CellFaceDef& r_f : cell_faces(Type))
            out.emplace_back(r_f.mNodes.begin(), r_f.mNodes.begin() + r_f.mNumCorners);
    } else if (cell_type_dimension(Type) == 2) {
        for (const CellEdgeDef& r_e : cell_edges(Type))
            out.emplace_back(r_e.mNodes.begin(), r_e.mNodes.begin() + r_e.mNumCorners);
    }
    for (auto& r_c : out)
        std::sort(r_c.begin(), r_c.end());
    return out;
}

// Facet j of the flipped cell has the corners P[c] of the original for each of
// its corner slots c; the original facet with that corner set maps to j.
std::vector<int> cf_facet_map(CellType Type, const std::vector<int>& rPerm) {
    const std::vector<std::vector<int>> corners = cf_facet_corners(Type);
    std::vector<int> map(corners.size(), -1);
    for (std::size_t j = 0; j < corners.size(); ++j) {
        std::vector<int> image;
        for (const int c : corners[j])
            image.push_back(rPerm[static_cast<std::size_t>(c)]);
        std::sort(image.begin(), image.end());
        for (std::size_t f = 0; f < corners.size(); ++f)
            if (corners[f] == image)
                map[f] = static_cast<int>(j);
    }
    for (const int m : map)
        if (m < 0)
            throw std::logic_error("meshio++: cell_flip: a facet has no image for " +
                                   cell_type_name(Type));
    return map;
}

struct CfEntry {
    std::vector<int> mPerm;
    std::vector<int> mFacets;
};

const std::map<CellType, CfEntry>& cf_table() {
    static const std::map<CellType, CfEntry> table = [] {
        using CT = CellType;
        const std::vector<int> tri6{0, 2, 1, 5, 4, 3};
        const std::vector<int> quad8{0, 3, 2, 1, 7, 6, 5, 4};
        const std::vector<int> pyr13{0, 3, 2, 1, 4, 8, 7, 6, 5, 9, 12, 11, 10};
        const std::vector<int> wedge15{0, 2, 1, 3, 5, 4, 8, 7, 6, 11, 10, 9, 12, 14, 13};
        const std::vector<int> hex20{0,  3,  2,  1,  4,  7,  6,  5,  11, 10,
                                     9,  8,  15, 14, 13, 12, 16, 19, 18, 17};
        std::map<CT, std::vector<int>> perms = {
            {CT::Vertex, {0}},
            {CT::Line, cf_line(2)},
            {CT::Line3, cf_line(3)},
            {CT::Line4, cf_line(4)},
            {CT::Line5, cf_line(5)},
            {CT::Line6, cf_line(6)},
            {CT::Line7, cf_line(7)},
            {CT::Line8, cf_line(8)},
            {CT::Line9, cf_line(9)},
            {CT::Line10, cf_line(10)},
            {CT::Line11, cf_line(11)},
            {CT::Triangle, {0, 2, 1}},
            {CT::Triangle6, tri6},
            {CT::Triangle7, cf_concat(tri6, {6})},
            {CT::Quad, {0, 3, 2, 1}},
            {CT::Quad8, quad8},
            {CT::Quad9, cf_concat(quad8, {8})},
            {CT::Tetra, {0, 2, 1, 3}},
            // Mid-edges 4=(0,1) 5=(1,2) 6=(2,0) 7=(0,3) 8=(1,3) 9=(2,3).
            {CT::Tetra10, {0, 2, 1, 3, 6, 5, 4, 7, 9, 8}},
            {CT::Pyramid, {0, 3, 2, 1, 4}},
            {CT::Pyramid13, pyr13},
            {CT::Pyramid14, cf_concat(pyr13, {13})},
            {CT::Wedge, {0, 2, 1, 3, 5, 4}},
            {CT::Wedge15, wedge15},
            // Face centres 15=(0,1,4,3) 16=(1,2,5,4) 17=(2,0,3,5).
            {CT::Wedge18, cf_concat(wedge15, {17, 16, 15})},
            {CT::Hexahedron, {0, 3, 2, 1, 4, 7, 6, 5}},
            {CT::Hexahedron20, hex20},
            // Face centres 20=x-min 21=x-max 22=y-min 23=y-max 24=bottom
            // 25=top; swapping nodes 1 and 3 swaps the x and y faces.
            {CT::Hexahedron27, cf_concat(hex20, {22, 23, 20, 21, 24, 25, 26})},
        };
        std::map<CT, CfEntry> out;
        for (auto& [type, perm] : perms) {
            CfEntry e;
            e.mFacets = cf_facet_map(type, perm);
            e.mPerm = std::move(perm);
            out.emplace(type, std::move(e));
        }
        return out;
    }();
    return table;
}

}  // namespace

const std::vector<int>* cell_flip_permutation(CellType Type) {
    const auto& r_table = cf_table();
    const auto it = r_table.find(Type);
    return it == r_table.end() ? nullptr : &it->second.mPerm;
}

const std::vector<int>* cell_flip_facet_map(CellType Type) {
    const auto& r_table = cf_table();
    const auto it = r_table.find(Type);
    return it == r_table.end() ? nullptr : &it->second.mFacets;
}

namespace {

// Append a block of rCells as it is.
void add_block_copy(Mesh& rOut, const Mesh::CellView& rCells) {
    const std::string& type = rCells.Type();
    if (rCells.IsPolyhedron()) {
        std::vector<std::int64_t> flat, rows{0}, faces{0};
        for (std::size_t c = 0; c < rCells.NumCells(); ++c) {
            for (std::size_t f = 0; f < rCells.NumFaces(c); ++f) {
                const auto face = rCells.Face(c, f);
                flat.insert(flat.end(), face.first, face.first + face.second);
                rows.push_back(static_cast<std::int64_t>(flat.size()));
            }
            faces.push_back(static_cast<std::int64_t>(rows.size() - 1));
        }
        rOut.AddPolyhedronBlock(type, std::move(flat), std::move(rows), std::move(faces));
    } else if (rCells.IsRagged()) {
        std::vector<std::int64_t> flat, rows{0};
        for (std::size_t c = 0; c < rCells.NumCells(); ++c) {
            flat.insert(flat.end(), rCells.Row(c), rCells.Row(c) + rCells.RowSize(c));
            rows.push_back(static_cast<std::int64_t>(flat.size()));
        }
        rOut.AddPolygonBlock(type, std::move(flat), std::move(rows));
    } else {
        rOut.AddCellBlock(type, data_owned_copy(rCells.Conn()));
    }
}

}  // namespace

Mesh flip_cells(const Mesh& rMesh, const std::vector<std::uint8_t>& rMask, const char* pOp) {
    std::vector<std::int64_t> bases{0};
    for (const auto cb : rMesh.CellRange())
        bases.push_back(bases.back() + static_cast<std::int64_t>(cb.NumCells()));
    const auto ncells = static_cast<std::size_t>(bases.back());
    // A block without a cell to turn is copied, whatever its type.
    std::vector<BlockFlip> flips;
    std::vector<std::uint8_t> touched;
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const auto first = rMask.begin() + static_cast<std::ptrdiff_t>(bases[b]);
        const auto last = rMask.begin() + static_cast<std::ptrdiff_t>(bases[b + 1]);
        touched.push_back(std::any_of(first, last, [](std::uint8_t M) { return M != 0; }) ? 1 : 0);
        flips.push_back(touched.back() ? block_flip(rMesh.Cells(b), pOp) : BlockFlip{});
    }
    Mesh out;
    out.AssignPoints(rMesh.Points());
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const auto cb = rMesh.Cells(b);
        const BlockFlip& r_flip = flips[b];
        const std::string& type = cb.Type();
        const std::size_t nc = cb.NumCells();
        const auto flipped = [&](std::size_t c) {
            return rMask[static_cast<std::size_t>(bases[b]) + c] != 0;
        };
        if (!touched[b]) {
            add_block_copy(out, cb);
        } else if (r_flip.mPolyhedron) {
            std::vector<std::int64_t> flat, rows{0}, faces{0};
            for (std::size_t c = 0; c < nc; ++c) {
                const bool flip = flipped(c);
                for (std::size_t f = 0; f < cb.NumFaces(c); ++f) {
                    const auto face = cb.Face(c, f);
                    for (std::size_t k = 0; k < face.second; ++k)
                        flat.push_back(face.first[flip && k > 0 ? face.second - k : k]);
                    rows.push_back(static_cast<std::int64_t>(flat.size()));
                }
                faces.push_back(static_cast<std::int64_t>(rows.size() - 1));
            }
            out.AddPolyhedronBlock(type, std::move(flat), std::move(rows), std::move(faces));
        } else if (r_flip.mRaggedPolygon) {
            std::vector<std::int64_t> flat, rows{0};
            for (std::size_t c = 0; c < nc; ++c) {
                const bool flip = flipped(c);
                const std::int64_t* row = cb.Row(c);
                const std::size_t k = cb.RowSize(c);
                for (std::size_t i = 0; i < k; ++i)
                    flat.push_back(row[flip && i > 0 ? k - i : i]);
                rows.push_back(static_cast<std::int64_t>(flat.size()));
            }
            out.AddPolygonBlock(type, std::move(flat), std::move(rows));
        } else {
            const std::vector<int>& perm = r_flip.Perm();
            const std::size_t npc = cb.NodesPerCell();
            const NDArray& conn = cb.Conn();
            NDArray c_out = NDArray::Uninit(DType::Int64, {nc, npc});
            std::int64_t* p_out = c_out.As<std::int64_t>();
            for (std::size_t c = 0; c < nc; ++c) {
                const bool flip = flipped(c);
                for (std::size_t k = 0; k < npc; ++k)
                    p_out[c * npc + k] =
                        read_int(conn, c * npc + (flip ? static_cast<std::size_t>(perm[k]) : k));
            }
            out.AddCellBlock(type, std::move(c_out));
        }
    }
    for (const std::string& r_name : rMesh.PointDataNames())
        out.AddPointData(r_name, rMesh.PointData(r_name));
    for (const std::string& r_name : rMesh.CellDataNames()) {
        std::vector<NDArray> blocks;
        for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b)
            blocks.push_back(rMesh.CellData(r_name, b));
        out.AddCellData(r_name, std::move(blocks));
    }
    for (const std::string& r_name : rMesh.FieldDataNames())
        out.AddFieldData(r_name, rMesh.FieldData(r_name));
    // Regions: a flipped cell's Side entries move to the facet the flip gives.
    for (std::size_t k = 0; k < rMesh.NumRegions(); ++k) {
        Region r = rMesh.Region(k);
        if (r.mKind == RegionKind::Side && r.mEntries.Size() > 0) {
            const std::size_t ne = r.mEntries.Size() / 2;
            NDArray e = NDArray::Uninit(DType::Int64, {ne, std::size_t{2}});
            std::int64_t* p_e = e.As<std::int64_t>();
            for (std::size_t i = 0; i < ne; ++i) {
                const std::int64_t g = read_int(r.mEntries, 2 * i);
                std::int64_t f = read_int(r.mEntries, 2 * i + 1);
                const auto [b, c] = global_to_block_row(bases, g);
                if (b < rMesh.NumCellBlocks() && g >= 0 && static_cast<std::size_t>(g) < ncells &&
                    rMask[static_cast<std::size_t>(g)]) {
                    const auto cb = rMesh.Cells(b);
                    const auto uc = static_cast<std::size_t>(c);
                    const std::int64_t nfac =
                        flips[b].mPolyhedron      ? static_cast<std::int64_t>(cb.NumFaces(uc))
                        : flips[b].mRaggedPolygon ? static_cast<std::int64_t>(cb.RowSize(uc))
                                                  : static_cast<std::int64_t>(cb.NodesPerCell());
                    const std::int64_t nf = block_flip_facet(flips[b], f, nfac);
                    if (nf >= 0)
                        f = nf;
                }
                p_e[2 * i] = g;
                p_e[2 * i + 1] = f;
            }
            r.mEntries = std::move(e);
        }
        out.AddRegion(std::move(r));
    }
    for (std::size_t i = 0; i < rMesh.NumPropertySets(); ++i)
        out.AddPropertySet(rMesh.GetPropertySet(i));
    return out;
}

}  // namespace meshioplusplus::detail
