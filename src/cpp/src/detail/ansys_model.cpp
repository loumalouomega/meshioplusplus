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
// The mesh of an Ansys MAPDL model, shared by the .cdb reader (formats/ansysinp.cpp)
// and the .rst reader (formats/ansys_rst.cpp). The element categories and the
// degenerate-shape rules follow the open readers pymapdl-reader and mapdl-archive
// (MIT). Python twin: _build in src/python/meshioplusplus/ansysInp/_ansysInp.py.

// System includes
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <map>
#include <span>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/detail/ansys_model.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/ndarray.hpp"
#include "meshioplusplus/region.hpp"

namespace meshioplusplus {
namespace detail {

namespace {

// How an element routine number's nodes become a cell (pymapdl-reader's
// ETYPE_MAP): a point, a line (quadratic when its third node is set), a shell or
// plane (triangle when K == L), a degenerate brick, a native tetrahedron, or a
// line whose extra nodes are orientation nodes.
}  // namespace

AnsysCategory ansys_category(int Routine) {
    static const std::unordered_map<int, AnsysCategory> kTable = [] {
        std::unordered_map<int, AnsysCategory> m;
        for (int n : {7, 21, 71, 175})
            m[n] = AnsysCategory::Point;
        for (int n :
             {1,   3,   4,   8,   10,  11,  12,  14,  16,  17,  18,  20,  23,  24,  31,  32,  33,
              34,  37,  38,  39,  40,  44,  59,  60,  61,  66,  68,  116, 126, 129, 151, 153, 156,
              161, 169, 171, 172, 176, 177, 178, 180, 189, 208, 209, 250, 251, 280, 288, 289, 290})
            m[n] = AnsysCategory::Line;
        for (int n :
             {2,   13,  22,  25,  28,  29,  35,  41,  42,  43,  51,  53,  54,  55,  57,  63,
              67,  75,  77,  78,  79,  81,  82,  83,  88,  91,  93,  99,  106, 115, 118, 121,
              130, 131, 132, 136, 143, 152, 154, 155, 157, 163, 170, 173, 174, 181, 182, 183,
              212, 213, 218, 219, 222, 223, 230, 233, 238, 252, 281, 282, 283, 292, 293})
            m[n] = AnsysCategory::Shell;
        for (int n : {5,   30,  45,  46,  62,  64,  65,  69,  70,  80,  89,  90,  95,  96,
                      97,  100, 101, 102, 103, 104, 105, 107, 108, 117, 120, 122, 164, 185,
                      186, 190, 192, 215, 220, 226, 231, 236, 239, 272, 273, 278, 279})
            m[n] = AnsysCategory::Brick;
        for (int n : {87, 92, 98, 119, 123, 140, 168, 187, 221, 227, 232, 237, 240, 285, 291})
            m[n] = AnsysCategory::Tet;
        for (int n : {188, 214, 216, 217})
            m[n] = AnsysCategory::LinearLine;
        return m;
    }();
    const auto it = kTable.find(Routine);
    return it == kTable.end() ? AnsysCategory::Skip : it->second;
}

// MESH200's shape comes from KEYOPT(1) (pymapdl-reader's MESH200_MAP).
AnsysCategory ansys_mesh200_category(int Keyopt1) {
    if (Keyopt1 >= 0 && Keyopt1 <= 3)
        return AnsysCategory::Line;
    if (Keyopt1 >= 4 && Keyopt1 <= 7)
        return AnsysCategory::Shell;
    if (Keyopt1 == 8 || Keyopt1 == 9)
        return AnsysCategory::Tet;
    if (Keyopt1 == 10 || Keyopt1 == 11)
        return AnsysCategory::Brick;
    return AnsysCategory::Skip;
}

// A cell resolved from one element row: the meshio++ type and, per node of that
// type, the element's slot (a slot past the row's end is a missing midside).
namespace {

struct AmodShape {
    const char* mType = nullptr;
    std::span<const int> mSlots;
};

// Slot maps of the degenerate forms, from the ANSYS brick numbering (corners
// I..P = 0..7; mid-edges Q R S T = 8..11 on IJ JK KL LI, U V W X = 12..15 on MN
// NO OP PM, Y Z A B = 16..19 on IM JN KO LP) into meshio++'s (VTK) orders.
AmodShape amod_resolve(AnsysCategory Category, const std::vector<std::int64_t>& rNodes) {
    static constexpr std::array<int, 1> kS0{0};
    static constexpr std::array<int, 2> kS01{0, 1};
    static constexpr std::array<int, 3> kS012{0, 1, 2};
    static constexpr std::array<int, 4> kS0123{0, 1, 2, 3};
    static constexpr std::array<int, 4> kS0124{0, 1, 2, 4};
    static constexpr std::array<int, 5> kS01234{0, 1, 2, 3, 4};
    static constexpr std::array<int, 6> kS012345{0, 1, 2, 3, 4, 5};
    static constexpr std::array<int, 6> kSTri6Degen{0, 1, 2, 4, 5, 7};
    static constexpr std::array<int, 6> kSWedge{0, 1, 2, 4, 5, 6};
    static constexpr std::array<int, 8> kS0to7{0, 1, 2, 3, 4, 5, 6, 7};
    static constexpr std::array<int, 10> kS0to9{0, 1, 2, 3, 4, 5, 6, 7, 8, 9};
    static constexpr std::array<int, 10> kSTet10Degen{0, 1, 2, 4, 8, 9, 11, 16, 17, 18};
    static constexpr std::array<int, 13> kSPyr13{0, 1, 2, 3, 4, 8, 9, 10, 11, 16, 17, 18, 19};
    static constexpr std::array<int, 15> kSWedge15{0,  1,  2,  4,  5,  6,  8, 9,
                                                   11, 12, 13, 15, 16, 17, 18};
    static constexpr std::array<int, 20> kSHex20{0,  1,  2,  3,  4,  5,  6,  7,  8,  9,
                                                 10, 11, 12, 13, 14, 15, 16, 17, 18, 19};

    const std::size_t n = rNodes.size();
    const auto at = [&](std::size_t k) { return k < n ? rNodes[k] : 0; };
    switch (Category) {
        case AnsysCategory::Point:
            if (n >= 1)
                return {"vertex", kS0};
            break;
        case AnsysCategory::Line:
            if (n >= 3 && at(2) > 0)
                return {"line3", kS012};
            if (n >= 2)
                return {"line", kS01};
            break;
        case AnsysCategory::LinearLine:
            if (n >= 2)
                return {"line", kS01};
            break;
        case AnsysCategory::Shell:
            if (n == 3)
                return {"triangle", kS012};
            if (n == 6)
                return {"triangle6", kS012345};
            if (n > 5) {  // 8-node (5 is a quad plus an orientation node); absent
                          // trailing midsides are missing ones
                if (at(2) == at(3))
                    return {"triangle6", kSTri6Degen};
                if (at(6) == at(7))  // e.g. a linear contact face with no midsides
                    return {"quad", kS0123};
                return {"quad8", kS0to7};
            }
            if (n >= 4) {
                if (at(2) == at(3))
                    return {"triangle", kS012};
                return {"quad", kS0123};
            }
            break;
        case AnsysCategory::Tet:
            if (n > 4)
                return {"tetra10", kS0to9};
            if (n >= 4)
                return {"tetra", kS0123};
            break;
        case AnsysCategory::Brick: {
            if (n < 8)
                break;
            const bool quad = n > 8;
            if (at(6) != at(7))  // hexahedron
                return quad ? AmodShape{"hexahedron20", kSHex20} : AmodShape{"hexahedron", kS0to7};
            if (at(5) != at(6))  // wedge: K == L, O == P
                return quad ? AmodShape{"wedge15", kSWedge15} : AmodShape{"wedge", kSWedge};
            if (at(2) != at(3))  // pyramid: M == N == O == P
                return quad ? AmodShape{"pyramid13", kSPyr13} : AmodShape{"pyramid", kS01234};
            // tetrahedron: K == L, M == N == O == P
            return quad ? AmodShape{"tetra10", kSTet10Degen} : AmodShape{"tetra", kS0124};
        }
        case AnsysCategory::Skip:
            break;
    }
    return {};
}

// Corner pairs of each mid-edge slot of a meshio++ type (for missing midside
// nodes, written as node 0), indexed by position in the type's node list.
std::span<const std::pair<int, int>> amod_midside_edges(std::string_view Type) {
    static constexpr std::array<std::pair<int, int>, 1> kLine3{{{0, 1}}};
    static constexpr std::array<std::pair<int, int>, 3> kTri6{{{0, 1}, {1, 2}, {2, 0}}};
    static constexpr std::array<std::pair<int, int>, 4> kQuad8{{{0, 1}, {1, 2}, {2, 3}, {3, 0}}};
    static constexpr std::array<std::pair<int, int>, 6> kTet10{
        {{0, 1}, {1, 2}, {2, 0}, {0, 3}, {1, 3}, {2, 3}}};
    static constexpr std::array<std::pair<int, int>, 8> kPyr13{
        {{0, 1}, {1, 2}, {2, 3}, {3, 0}, {0, 4}, {1, 4}, {2, 4}, {3, 4}}};
    static constexpr std::array<std::pair<int, int>, 9> kWedge15{
        {{0, 1}, {1, 2}, {2, 0}, {3, 4}, {4, 5}, {5, 3}, {0, 3}, {1, 4}, {2, 5}}};
    static constexpr std::array<std::pair<int, int>, 12> kHex20{{{0, 1},
                                                                 {1, 2},
                                                                 {2, 3},
                                                                 {3, 0},
                                                                 {4, 5},
                                                                 {5, 6},
                                                                 {6, 7},
                                                                 {7, 4},
                                                                 {0, 4},
                                                                 {1, 5},
                                                                 {2, 6},
                                                                 {3, 7}}};
    if (Type == "line3")
        return kLine3;
    if (Type == "triangle6")
        return kTri6;
    if (Type == "quad8")
        return kQuad8;
    if (Type == "tetra10")
        return kTet10;
    if (Type == "pyramid13")
        return kPyr13;
    if (Type == "wedge15")
        return kWedge15;
    if (Type == "hexahedron20")
        return kHex20;
    return {};
}

std::size_t amod_num_corners(std::string_view Type) {
    static const std::pair<std::string_view, std::size_t> kCorners[] = {
        {"vertex", 1}, {"line", 2},    {"triangle", 3}, {"quad", 4},
        {"tetra", 4},  {"pyramid", 5}, {"wedge", 6},    {"hexahedron", 8},
    };
    for (const auto& [prefix, c] : kCorners)
        if (Type.substr(0, prefix.size()) == prefix)
            return c;
    return 0;
}

}  // namespace

Mesh ansys_build_mesh(const AnsysModel& rModel, bool Lenient, std::string_view Label,
                      AnsysInfo& rInfo,
                      std::unordered_map<std::int64_t, std::int64_t>& rNodeIndex) {
    std::vector<AnsysCellLocation> cells;
    return ansys_build_mesh(rModel, Lenient, Label, rInfo, rNodeIndex, cells);
}

Mesh ansys_build_mesh(const AnsysModel& rModel, bool Lenient, std::string_view Label,
                      AnsysInfo& rInfo, std::unordered_map<std::int64_t, std::int64_t>& rNodeIndex,
                      std::vector<AnsysCellLocation>& rCells) {
    rCells.assign(rModel.mElements.size(), AnsysCellLocation{});
    std::vector<double> coords = rModel.mCoords;
    const std::string label(Label);
    std::unordered_map<std::int64_t, std::int64_t>& node_index = rNodeIndex;
    node_index.clear();
    for (std::size_t k = 0; k < rModel.mNodeIds.size(); ++k)
        node_index.emplace(rModel.mNodeIds[k], static_cast<std::int64_t>(k));
    // Missing midside nodes (node 0) become new points at their edge midpoints.
    std::map<std::pair<std::int64_t, std::int64_t>, std::int64_t> midsides;
    std::size_t n_missing = 0;

    struct Block {
        std::string mType;
        std::vector<std::int64_t> mConn;
        std::vector<std::int64_t> mRoutine, mSlot, mMat, mReal, mSecnum;
        std::size_t Rows() const { return mSlot.size(); }
    };
    std::vector<Block> blocks;
    std::map<std::string, std::size_t> block_of;
    bool has_cell_components = false;
    for (const AnsysComponent& c : rModel.mComponents) {
        if (!c.mNodes) {
            has_cell_components = true;
            break;
        }
    }
    struct ElLoc {
        std::int64_t mId;
        std::size_t mBlock;
        std::size_t mRow;
    };
    std::vector<ElLoc> element_loc;
    if (has_cell_components)
        element_loc.reserve(rModel.mElements.size());
    std::map<int, std::size_t> skipped;  // routine -> count
    std::vector<std::int64_t> row;

    for (std::size_t pos = 0; pos < rModel.mElements.size(); ++pos) {
        const AnsysElement& e = rModel.mElements[pos];
        const auto rt = rModel.mRoutine.find(e.mSlot);
        if (rt == rModel.mRoutine.end())
            throw ReadError(label + ": element " + std::to_string(e.mId) + " uses element type " +
                            std::to_string(e.mSlot) + ", which no ET or ETBLOCK defines");
        const int routine = rt->second;
        AnsysCategory category = ansys_category(routine);
        if (routine == 200) {
            const auto ko = rModel.mKeyopt.find(e.mSlot);
            int k1 = 0;
            if (ko != rModel.mKeyopt.end())
                if (const auto it = ko->second.find(1); it != ko->second.end())
                    k1 = it->second;
            category = ansys_mesh200_category(k1);
        }
        AmodShape shape = amod_resolve(category, e.mNodes);
        if (shape.mType) {
            // A corner node 0 (TARGE170's pilot and line shapes ...) has no cell.
            const std::size_t n_corners = amod_num_corners(shape.mType);
            for (std::size_t k = 0; k < n_corners && k < shape.mSlots.size(); ++k) {
                const auto slot = static_cast<std::size_t>(shape.mSlots[k]);
                if (slot >= e.mNodes.size() || e.mNodes[slot] == 0)
                    shape.mType = nullptr;
            }
        }
        if (!shape.mType) {
            if (!Lenient)
                throw ReadError(label + ": element " + std::to_string(e.mId) + " (element type " +
                                std::to_string(routine) + ", " + std::to_string(e.mNodes.size()) +
                                " nodes) has no meshio++ cell type; read with lenient to skip it");
            ++skipped[routine];
            continue;
        }
        const auto [it, fresh] = block_of.emplace(shape.mType, blocks.size());
        if (fresh)
            blocks.push_back(Block{shape.mType, {}, {}, {}, {}, {}, {}});
        Block& b = blocks[it->second];
        const std::size_t corners = amod_num_corners(shape.mType);
        const auto edges = amod_midside_edges(shape.mType);
        row.clear();
        for (int slot : shape.mSlots) {
            // A row cut short omits trailing midside nodes: they read as node 0.
            const auto k = static_cast<std::size_t>(slot);
            const std::int64_t id = k < e.mNodes.size() ? e.mNodes[k] : 0;
            if (id == 0 && row.size() >= corners) {
                row.push_back(-1);  // resolved below, once the corners are known
                continue;
            }
            const auto found = node_index.find(id);
            if (found == node_index.end())
                throw ReadError(label + ": element " + std::to_string(e.mId) +
                                " names undefined node " + std::to_string(id));
            row.push_back(found->second);
        }
        for (std::size_t k = corners; k < row.size(); ++k) {
            if (row[k] >= 0)
                continue;
            const auto [a, c] = edges[k - corners];
            std::int64_t p = row[static_cast<std::size_t>(a)], q = row[static_cast<std::size_t>(c)];
            const auto key = std::make_pair(std::min(p, q), std::max(p, q));
            auto [mit, added] = midsides.emplace(key, static_cast<std::int64_t>(coords.size() / 3));
            if (added) {
                for (std::size_t d = 0; d < 3; ++d)
                    coords.push_back(0.5 * (coords[static_cast<std::size_t>(p) * 3 + d] +
                                            coords[static_cast<std::size_t>(q) * 3 + d]));
                ++n_missing;
            }
            row[k] = mit->second;
        }
        if (has_cell_components)
            element_loc.push_back({e.mId, it->second, b.Rows()});
        rCells[pos] = AnsysCellLocation{static_cast<std::int64_t>(it->second),
                                        static_cast<std::int64_t>(b.Rows()),
                                        std::vector<int>(shape.mSlots.begin(), shape.mSlots.end())};
        b.mConn.insert(b.mConn.end(), row.begin(), row.end());
        b.mRoutine.push_back(routine);
        b.mSlot.push_back(e.mSlot);
        b.mMat.push_back(e.mMat);
        b.mReal.push_back(e.mReal);
        b.mSecnum.push_back(e.mSecnum);
    }
    if (has_cell_components) {
        std::stable_sort(element_loc.begin(), element_loc.end(),
                         [](const ElLoc& rA, const ElLoc& rB) { return rA.mId < rB.mId; });
    }
    for (const auto& [routine, count] : skipped)
        log::warn("{}: {} element(s) of type {} skipped (no meshio++ cell type)", Label, count,
                  routine);
    if (n_missing)
        log::warn("{}: {} missing midside node(s) placed at their edge midpoints", Label,
                  n_missing);

    Mesh mesh;
    NDArray points(DType::Float64, {coords.size() / 3, 3});
    std::copy(coords.begin(), coords.end(), points.As<double>());
    mesh.AssignPoints(std::move(points));
    const auto column = [](const std::vector<std::int64_t>& rValues) {
        NDArray a(DType::Int64, {rValues.size()});
        std::copy(rValues.begin(), rValues.end(), a.As<std::int64_t>());
        return a;
    };
    std::vector<NDArray> routine_data, slot_data, mat_data, real_data, secnum_data;
    std::vector<std::int64_t> bases;
    std::int64_t base = 0;
    for (const Block& b : blocks) {
        const std::size_t k = b.mConn.size() / std::max<std::size_t>(b.Rows(), 1);
        NDArray conn(DType::Int64, {b.Rows(), k});
        std::copy(b.mConn.begin(), b.mConn.end(), conn.As<std::int64_t>());
        mesh.AddCellBlock(b.mType, std::move(conn));
        routine_data.push_back(column(b.mRoutine));
        slot_data.push_back(column(b.mSlot));
        mat_data.push_back(column(b.mMat));
        real_data.push_back(column(b.mReal));
        secnum_data.push_back(column(b.mSecnum));
        bases.push_back(base);
        base += static_cast<std::int64_t>(b.Rows());
    }
    if (!blocks.empty()) {
        mesh.AddCellData("ansys:element", std::move(routine_data));
        mesh.AddCellData("ansys:type", std::move(slot_data));
        mesh.AddCellData("ansys:mat", std::move(mat_data));
        mesh.AddCellData("ansys:real", std::move(real_data));
        mesh.AddCellData("ansys:secnum", std::move(secnum_data));
    }

    // Components: point and cell regions, and the legacy side channel.
    for (const AnsysComponent& c : rModel.mComponents) {
        std::vector<std::int64_t> entries;
        if (c.mNodes) {
            for (std::int64_t id : c.mIds)
                if (const auto it = node_index.find(id); it != node_index.end())
                    entries.push_back(it->second);
            rInfo.mPointSets[c.mName] = entries;
        } else {
            std::vector<std::vector<std::int64_t>> per(blocks.size());
            for (std::int64_t id : c.mIds) {
                auto it = std::lower_bound(
                    element_loc.begin(), element_loc.end(), id,
                    [](const ElLoc& rE, std::int64_t Key) { return rE.mId < Key; });
                if (it != element_loc.end() && it->mId == id) {
                    // Keep the last entry if duplicate element id (matching unordered_map).
                    while (it + 1 != element_loc.end() && (it + 1)->mId == id)
                        ++it;
                    per[it->mBlock].push_back(static_cast<std::int64_t>(it->mRow));
                    entries.push_back(bases[it->mBlock] + static_cast<std::int64_t>(it->mRow));
                }
            }
            rInfo.mCellSets[c.mName] = per;
        }
        mesh.AddRegion(Region(c.mName, c.mNodes ? RegionKind::Point : RegionKind::Cell, -1, -1,
                              column(entries)));
    }
    return mesh;
}

std::vector<int> ansys_cell_layout(std::string_view Type, AnsysCategory Category) {
    using V = std::vector<int>;
    if (Category == AnsysCategory::Brick) {
        if (Type == "hexahedron")
            return V{0, 1, 2, 3, 4, 5, 6, 7};
        if (Type == "hexahedron20")
            return V{0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19};
        if (Type == "wedge")
            return V{0, 1, 2, 2, 3, 4, 5, 5};
        if (Type == "wedge15")  // K=L, O=P, S=K, W=O, B=A
            return V{0, 1, 2, 2, 3, 4, 5, 5, 6, 7, 2, 8, 9, 10, 5, 11, 12, 13, 14, 14};
        if (Type == "pyramid")
            return V{0, 1, 2, 3, 4, 4, 4, 4};
        if (Type == "pyramid13")  // M=N=O=P, U=V=W=X=M
            return V{0, 1, 2, 3, 4, 4, 4, 4, 5, 6, 7, 8, 4, 4, 4, 4, 9, 10, 11, 12};
        if (Type == "tetra")
            return V{0, 1, 2, 2, 3, 3, 3, 3};
        if (Type == "tetra10")  // K=L, M..P, S=K, U..X=M, B=A
            return V{0, 1, 2, 2, 3, 3, 3, 3, 4, 5, 2, 6, 3, 3, 3, 3, 7, 8, 9, 9};
    } else if (Category == AnsysCategory::Tet) {
        if (Type == "tetra")
            return V{0, 1, 2, 3};
        if (Type == "tetra10")
            return V{0, 1, 2, 3, 4, 5, 6, 7, 8, 9};
    } else if (Category == AnsysCategory::Shell) {
        if (Type == "quad")
            return V{0, 1, 2, 3};
        if (Type == "quad8")
            return V{0, 1, 2, 3, 4, 5, 6, 7};
        if (Type == "triangle")
            return V{0, 1, 2, 2};
        if (Type == "triangle6")  // K=L, the K-L midside = K
            return V{0, 1, 2, 2, 3, 4, 2, 5};
    } else if (Category == AnsysCategory::Line || Category == AnsysCategory::LinearLine) {
        if (Type == "line")
            return V{0, 1};
        if (Type == "line3" && Category == AnsysCategory::Line)
            return V{0, 1, 2};
    } else if (Category == AnsysCategory::Point) {
        if (Type == "vertex")
            return V{0};
    }
    return {};
}

int ansys_default_routine(std::string_view Type) {
    static const std::pair<std::string_view, int> kDefault[] = {
        {"vertex", 21},     {"line", 188},       {"line3", 189},        {"triangle", 181},
        {"triangle6", 281}, {"quad", 181},       {"quad8", 281},        {"tetra", 285},
        {"tetra10", 187},   {"pyramid", 185},    {"pyramid13", 186},    {"wedge", 185},
        {"wedge15", 186},   {"hexahedron", 185}, {"hexahedron20", 186},
    };
    for (const auto& [type, routine] : kDefault)
        if (Type == type)
            return routine;
    return -1;
}

std::size_t ansys_num_corners(std::string_view Type) {
    return amod_num_corners(Type);
}

AnsysElementTypes ansys_element_types(const Mesh& rMesh, std::string_view What) {
    AnsysElementTypes out;
    const std::size_t n_blocks = rMesh.NumCellBlocks();
    std::map<int, int> routine_slot;  // routine -> slot, for fresh slots
    out.mCellEtype.resize(n_blocks);
    bool dropped_etype = false;
    auto column = [&](const char* pName, std::size_t Block) -> const NDArray* {
        return rMesh.HasCellData(pName) ? &rMesh.CellData(pName, Block) : nullptr;
    };
    auto column_int = [](const NDArray* pColumn, std::size_t Row, std::int64_t Default) {
        if (!pColumn || pColumn->Size() <= Row)
            return Default;
        return read_int(*pColumn, Row);
    };
    for (std::size_t b = 0; b < n_blocks; ++b) {
        const auto cb = rMesh.Cells(b);
        const std::string type(cb.Type());
        const int fallback = ansys_default_routine(type);
        if (cb.IsRagged() || fallback < 0)
            throw WriteError(std::string(What) + ": cell type '" + type + "' has no element type");
        const NDArray* elements = column("ansys:element", b);
        const NDArray* types = column("ansys:type", b);
        for (std::size_t r = 0; r < cb.NumCells(); ++r) {
            int routine = static_cast<int>(column_int(elements, r, fallback));
            int slot = static_cast<int>(column_int(types, r, 0));
            if (ansys_cell_layout(type, ansys_category(routine)).empty() ||
                (slot > 0 && out.mSlotRoutine.count(slot) && out.mSlotRoutine[slot] != routine)) {
                dropped_etype = dropped_etype || routine != fallback;
                routine = fallback;
                slot = 0;
            }
            if (slot > 0)
                out.mSlotRoutine.emplace(slot, routine);
            out.mCellEtype[b].emplace_back(routine, slot);
        }
    }
    for (auto& per : out.mCellEtype)
        for (auto& [routine, slot] : per)
            if (slot == 0) {
                auto it = routine_slot.find(routine);
                if (it == routine_slot.end()) {
                    int fresh = 1;
                    while (out.mSlotRoutine.count(fresh))
                        ++fresh;
                    out.mSlotRoutine[fresh] = routine;
                    it = routine_slot.emplace(routine, fresh).first;
                }
                slot = it->second;
            }
    if (dropped_etype)
        log::warn(
            "{}: some ansys:element values do not fit their cells' shape; the default "
            "element type was written instead",
            What);
    return out;
}

}  // namespace detail
}  // namespace meshioplusplus
