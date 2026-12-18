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
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <set>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/detail/nastran_model.hpp"
#include "nastran_model_flat.hpp"
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/ndarray.hpp"
#include "meshioplusplus/region.hpp"
#include "math_utils.hpp"

namespace meshioplusplus {
namespace detail {

namespace {

// Nastran numbers the hex20/wedge15 mid-side nodes bottom, vertical, top;
// meshio++ (VTK) numbers them bottom, top, vertical (the bulk reader's tables).
constexpr int kNmHexa20[20] = {0,  1,  2,  3,  4,  5,  6,  7,  8,  9,
                               10, 11, 16, 17, 18, 19, 12, 13, 14, 15};
constexpr int kNmPenta15[15] = {0, 1, 2, 3, 4, 5, 6, 7, 8, 12, 13, 14, 9, 10, 11};

constexpr NastranCardSpec kNmCards[] = {
    {"CBAR", "line", 2, nullptr, 0, nullptr},
    {"CBEAM", "line", 2, nullptr, 0, nullptr},
    {"CBUSH", "line", 2, nullptr, 0, nullptr},
    // Springs and dampers between two points, or grounded (the second is 0).
    {"CDAMP1", "vertex", 1, "line", 2, nullptr},
    {"CDAMP2", "vertex", 1, "line", 2, nullptr},
    {"CELAS1", "vertex", 1, "line", 2, nullptr},
    {"CELAS2", "vertex", 1, "line", 2, nullptr},
    {"CGAP", "line", 2, nullptr, 0, nullptr},
    {"CHEXA", "hexahedron", 8, "hexahedron20", 20, kNmHexa20},
    // Point masses between two points, or grounded, and a 6x6 mass at one point.
    {"CMASS1", "vertex", 1, "line", 2, nullptr},
    {"CMASS2", "vertex", 1, "line", 2, nullptr},
    {"CONM1", "vertex", 1, nullptr, 0, nullptr},
    {"CONM2", "vertex", 1, nullptr, 0, nullptr},
    {"CONROD", "line", 2, nullptr, 0, nullptr},
    {"CPENTA", "wedge", 6, "wedge15", 15, kNmPenta15},
    {"CPYRAM", "pyramid", 5, "pyramid13", 13, nullptr},
    {"CQUAD", "quad", 4, "quad9", 9, nullptr},
    {"CQUAD4", "quad", 4, nullptr, 0, nullptr},
    {"CQUAD8", "quad", 4, "quad8", 8, nullptr},
    {"CQUADR", "quad", 4, nullptr, 0, nullptr},
    {"CROD", "line", 2, nullptr, 0, nullptr},
    {"CSHEAR", "quad", 4, nullptr, 0, nullptr},
    {"CTETRA", "tetra", 4, "tetra10", 10, nullptr},
    {"CTRIA3", "triangle", 3, nullptr, 0, nullptr},
    {"CTRIA6", "triangle", 3, "triangle6", 6, nullptr},
    {"CTRIAR", "triangle", 3, nullptr, 0, nullptr},
    {"CTUBE", "line", 2, nullptr, 0, nullptr},
    {"CVISC", "line", 2, nullptr, 0, nullptr},
    {"PLOTEL", "line", 2, nullptr, 0, nullptr},
};

NDArray nm_int_array(const std::vector<std::int64_t>& rV) {
    NDArray a(DType::Int64, {rV.size()});
    std::copy(rV.begin(), rV.end(), a.As<std::int64_t>());
    return a;
}

NDArray nm_double_array(const std::vector<double>& rV) {
    NDArray a(DType::Float64, {rV.size()});
    std::copy(rV.begin(), rV.end(), a.As<double>());
    return a;
}

// The GEOM2 type number of each card: the `nastran:card` cell data (`CARD_TYPE` in
// the Python twin). Zero for a card it does not name.
std::int64_t nm_card_type(const std::string& rCard) {
    static const std::pair<const char*, std::int64_t> kTypes[] = {
        {"CBAR", 24},    {"CBEAM", 54},  {"CBUSH", 26},  {"CDAMP1", 2},  {"CDAMP2", 3},
        {"CELAS1", 6},   {"CELAS2", 7},  {"CGAP", 19},   {"CHEXA", 73},  {"CMASS1", 10},
        {"CMASS2", 11},  {"CONM1", 14},  {"CONM2", 15},  {"CONROD", 16}, {"CPENTA", 41},
        {"CPYRAM", 172}, {"CQUAD", 91},  {"CQUAD4", 51}, {"CQUAD8", 47}, {"CQUADR", 80},
        {"CROD", 30},    {"CSHEAR", 31}, {"CTETRA", 55}, {"CTRIA3", 59}, {"CTRIA6", 48},
        {"CTRIAR", 92},  {"CTUBE", 37},  {"CVISC", 39},  {"PLOTEL", 52},
    };
    for (const auto& [name, number] : kTypes)
        if (rCard == name)
            return number;
    return 0;
}

constexpr std::size_t kNmBarWidth = 21;  // a CONM1's 21 mass terms; the rest use 12

struct NmBlock {
    std::string mCard;
    std::string mType;
    std::size_t mNodes;
    std::vector<std::int64_t> mConn;
    std::vector<std::int64_t> mEid;
    std::vector<std::int64_t> mPid;
    std::vector<std::int64_t> mComp;  // two per cell: the components at each end
    std::vector<double> mBar;         // kNmBarWidth per cell: a CBAR's fields, a CELAS2's K,
                                      // GE and S, a CDAMP2's B or a CMASS2's M (the card's
                                      // first columns), or a CONM1's mass matrix
};

}  // namespace

const NastranCardSpec* nastran_card_spec(std::string_view Card) {
    for (const NastranCardSpec& spec : kNmCards)
        if (Card == spec.mCard)
            return &spec;
    return nullptr;
}

NastranCells nastran_add_cells(Mesh& rMesh, const std::vector<NastranCardRows>& rCards,
                               const std::unordered_map<std::int64_t, std::size_t>& rGridIndex,
                               const std::unordered_set<std::int64_t>& rScalarPoints,
                               const std::map<std::int64_t, std::string>& rPtype,
                               const std::string& rWho) {
    return nastran_add_cells(rMesh, rCards, rGridIndex, rScalarPoints, rPtype, rWho, {}, {},
                             nullptr);
}

template <class Map>
const std::size_t* nm_find_grid(const Map& rM, std::int64_t Key) {
    if constexpr (std::is_same_v<Map, FlatIdMap<std::size_t>>) {
        return rM.Find(Key);
    } else {
        const auto it = rM.find(Key);
        return it == rM.end() ? nullptr : &it->second;
    }
}

template <class Map>
void nm_reserve_cells(Map& rM, std::size_t N) {
    if constexpr (std::is_same_v<Map, FlatIdMap<std::size_t>>)
        rM.Reserve(N);
    else
        rM.reserve(N);
}

template <class Map>
bool nm_insert_cell(Map& rM, std::int64_t Key, std::size_t Val) {
    if constexpr (std::is_same_v<Map, FlatIdMap<std::size_t>>) {
        rM.Push(Key, Val);
        return true;
    } else {
        return rM.emplace(Key, Val).second;
    }
}

template <class OutT, class GridMap>
OutT nastran_add_cells_impl(Mesh& rMesh, const std::vector<NastranCardRows>& rCards,
                            const GridMap& rGridIndex,
                            const std::unordered_set<std::int64_t>& rScalarPoints,
                            const std::map<std::int64_t, std::string>& rPtype,
                            const std::string& rWho,
                            const std::vector<std::vector<std::int64_t>>& rComps,
                            const std::vector<std::vector<double>>& rBar, NastranCellIds* pIds) {
    std::vector<NmBlock> blocks;
    std::size_t dropped = 0;
    std::vector<std::int64_t> conn;
    for (std::size_t ci = 0; ci < rCards.size(); ++ci) {
        const NastranCardRows& card = rCards[ci];
        const NastranCardSpec* spec = nastran_card_spec(card.mCard);
        if (spec == nullptr)
            continue;
        const std::size_t width = card.mWidth;
        const std::size_t n = card.mEid.size();
        const std::vector<std::int64_t>* comps =
            ci < rComps.size() && !rComps[ci].empty() ? &rComps[ci] : nullptr;
        const double* bar = ci < rBar.size() && !rBar[ci].empty() ? rBar[ci].data() : nullptr;
        NmBlock linear{card.mCard, spec->mLinear, spec->mLinearNodes, {}, {}, {}, {}, {}};
        NmBlock quadratic{card.mCard,
                          spec->mQuadratic ? spec->mQuadratic : "",
                          spec->mQuadraticNodes,
                          {},
                          {},
                          {},
                          {},
                          {}};
        if (spec->mQuadratic == nullptr) {
            linear.mConn.reserve(n * linear.mNodes);
            linear.mEid.reserve(n);
            linear.mPid.reserve(n);
            linear.mComp.reserve(n * 2);
            linear.mBar.reserve(n * kNmBarWidth);
        }
        std::size_t partial = 0;
        // A spring or damper grounded at its first end: the other end leads.
        const bool grounded_first =
            spec->mLinearNodes == 1 && spec->mQuadraticNodes == 2 && width >= 2;
        for (std::size_t i = 0; i < n; ++i) {
            const std::int64_t* row = card.mNodes.data() + i * width;
            std::int64_t comp[2] = {0, 0};
            if (comps != nullptr) {
                comp[0] = (*comps)[2 * i];
                comp[1] = (*comps)[2 * i + 1];
            }
            double fields[kNmBarWidth] = {};
            if (bar != nullptr)
                std::copy(bar + i * kNmBarWidth, bar + (i + 1) * kNmBarWidth, fields);
            const std::int64_t swapped[2] = {grounded_first ? row[1] : 0, 0};
            if (grounded_first && row[0] == 0) {
                row = swapped;
                comp[0] = comp[1];
                comp[1] = 0;
            }
            bool quad = false;
            if (spec->mQuadratic != nullptr && width >= spec->mQuadraticNodes) {
                std::size_t given = 0;
                for (std::size_t k = spec->mLinearNodes; k < spec->mQuadraticNodes; ++k)
                    given += row[k] != 0 ? 1 : 0;
                quad = given == spec->mQuadraticNodes - spec->mLinearNodes;
                partial += (given != 0 && !quad) ? 1 : 0;
            }
            NmBlock& b = quad ? quadratic : linear;
            // A vertex has one end: no second component.
            if (&b == &linear && spec->mLinearNodes == 1)
                comp[1] = 0;
            conn.resize(b.mNodes);
            bool ok = true;
            for (std::size_t k = 0; k < b.mNodes && ok; ++k) {
                const std::size_t src = (quad && spec->mPermutation)
                                            ? static_cast<std::size_t>(spec->mPermutation[k])
                                            : k;
                const std::size_t* it = nm_find_grid(rGridIndex, row[src]);
                if (it == nullptr) {
                    if (rScalarPoints.count(row[src]) == 0)
                        throw ReadError(rWho + ": " + card.mCard + " " +
                                        std::to_string(card.mEid[i]) + " references " +
                                        (row[src] == 0
                                             ? std::string("no node")
                                             : "undefined GRID " + std::to_string(row[src])) +
                                        " as its node " + std::to_string(src + 1));
                    ok = false;  // a scalar point, not a GRID
                } else {
                    conn[k] = static_cast<std::int64_t>(*it);
                }
            }
            if (!ok) {
                ++dropped;
                continue;
            }
            b.mConn.insert(b.mConn.end(), conn.begin(), conn.end());
            b.mEid.push_back(card.mEid[i]);
            b.mPid.push_back(card.mPid[i]);
            b.mComp.push_back(comp[0]);
            b.mComp.push_back(comp[1]);
            b.mBar.insert(b.mBar.end(), fields, fields + kNmBarWidth);
        }
        if (partial != 0)
            log::warn("{}: {} {} element(s) have only some mid-side nodes; read as {}", rWho,
                      partial, card.mCard, spec->mLinear);
        if (!linear.mEid.empty())
            blocks.push_back(std::move(linear));
        if (!quadratic.mEid.empty())
            blocks.push_back(std::move(quadratic));
    }
    if (dropped != 0)
        log::warn("{}: skipped {} element(s) that connect scalar points", rWho, dropped);

    OutT out;
    {
        std::size_t total_eids = 0;
        for (const NmBlock& b : blocks)
            if (b.mCard != "CONM2")
                total_eids += b.mEid.size();
        nm_reserve_cells(out.mCellIndex, total_eids);
        std::vector<NDArray> eids;
        std::vector<NDArray> pids;
        std::size_t shared = 0;
        for (NmBlock& b : blocks) {
            out.mOffsets.push_back(out.mNumCells);
            out.mSizes.push_back(b.mEid.size());
            if (b.mCard != "CONM2")
                for (std::size_t i = 0; i < b.mEid.size(); ++i)
                    shared +=
                        nm_insert_cell(out.mCellIndex, b.mEid[i], out.mNumCells + i) ? 0U : 1U;
            out.mNumCells += b.mEid.size();
            NDArray connectivity(DType::Int64, {b.mEid.size(), b.mNodes});
            std::copy(b.mConn.begin(), b.mConn.end(), connectivity.As<std::int64_t>());
            rMesh.AddCellBlock(b.mType, std::move(connectivity));
            eids.push_back(nm_int_array(b.mEid));
            pids.push_back(nm_int_array(b.mPid));
        }
        if (shared != 0)
            log::warn(
                "{}: {} element id(s) are used by more than one card; their element results "
                "go to the first",
                rWho, shared);
        if (!blocks.empty()) {
            rMesh.AddCellData("nastran:eid", std::move(eids));
            rMesh.AddCellData("nastran:pid", std::move(pids));
        }
    }
    if (pIds != nullptr) {
        for (const NmBlock& b : blocks) {
            const std::size_t n = b.mEid.size();
            // A block holds one card, so each card's fields are zero in every other block.
            const bool bar =
                b.mCard == "CBAR" || b.mCard == "CBEAM" || b.mCard == "CBUSH" || b.mCard == "CGAP";
            const bool spring = b.mCard == "CELAS2";
            const bool damper = b.mCard == "CDAMP2";
            std::vector<std::int64_t> card(n, nm_card_type(b.mCard));
            std::vector<std::int64_t> c1(n);
            std::vector<std::int64_t> c2(n);
            std::vector<double> x(3 * n);
            std::vector<std::int64_t> g0(n);
            std::vector<std::int64_t> pin(2 * n);
            std::vector<double> w(6 * n);
            std::vector<double> k(n);
            std::vector<double> ge(n);
            std::vector<double> s(n);
            std::vector<double> damping(n);
            for (std::size_t i = 0; i < n; ++i) {
                c1[i] = b.mComp[2 * i];
                c2[i] = b.mComp[2 * i + 1];
                const double* f = b.mBar.data() + i * kNmBarWidth;
                if (bar) {
                    std::copy(f, f + 3, x.begin() + static_cast<std::ptrdiff_t>(3 * i));
                    g0[i] = static_cast<std::int64_t>(f[3]);
                    pin[2 * i] = static_cast<std::int64_t>(f[4]);
                    pin[2 * i + 1] = static_cast<std::int64_t>(f[5]);
                    std::copy(f + 6, f + 12, w.begin() + static_cast<std::ptrdiff_t>(6 * i));
                }
                if (spring) {
                    k[i] = f[0];
                    ge[i] = f[1];
                    s[i] = f[2];
                }
                if (damper)
                    damping[i] = f[0];
            }
            if (bar)
                pIds->mHasBar = true;
            if (spring)
                pIds->mHasSpring = true;
            if (damper)
                pIds->mHasDamper = true;
            pIds->mCard.push_back(nm_int_array(card));
            pIds->mC1.push_back(nm_int_array(c1));
            pIds->mC2.push_back(nm_int_array(c2));
            NDArray xa(DType::Float64, {n, 3});
            std::copy(x.begin(), x.end(), xa.As<double>());
            pIds->mX.push_back(std::move(xa));
            pIds->mG0.push_back(nm_int_array(g0));
            NDArray pa(DType::Int64, {n, 2});
            std::copy(pin.begin(), pin.end(), pa.As<std::int64_t>());
            pIds->mPin.push_back(std::move(pa));
            NDArray wa(DType::Float64, {n, 6});
            std::copy(w.begin(), w.end(), wa.As<double>());
            pIds->mW.push_back(std::move(wa));
            pIds->mK.push_back(nm_double_array(k));
            pIds->mGe.push_back(nm_double_array(ge));
            pIds->mS.push_back(nm_double_array(s));
            pIds->mB.push_back(nm_double_array(damping));
        }
        // The point masses' values go to the mesh itself, beside the arrays above: a CMASS2's
        // mass `nastran:m` and a CONM1's mass matrix `nastran:conm1`, `(n, 21)` rows of M11,
        // M21, M22, M31, ... M66 (the record's order, the lower triangle by rows).
        bool any_mass = false;
        bool any_matrix = false;
        for (const NmBlock& b : blocks) {
            any_mass = any_mass || b.mCard == "CMASS2";
            any_matrix = any_matrix || b.mCard == "CONM1";
        }
        if (any_mass) {
            std::vector<NDArray> arrays;
            for (const NmBlock& b : blocks) {
                std::vector<double> m(b.mEid.size());
                if (b.mCard == "CMASS2")
                    for (std::size_t i = 0; i < m.size(); ++i)
                        m[i] = b.mBar[i * kNmBarWidth];
                arrays.push_back(nm_double_array(m));
            }
            rMesh.AddCellData("nastran:m", std::move(arrays));
        }
        if (any_matrix) {
            std::vector<NDArray> arrays;
            for (const NmBlock& b : blocks) {
                NDArray a(DType::Float64, {b.mEid.size(), std::size_t{21}});
                std::fill(a.As<double>(), a.As<double>() + b.mEid.size() * 21, 0.0);
                if (b.mCard == "CONM1")
                    for (std::size_t i = 0; i < b.mEid.size(); ++i)
                        std::copy(b.mBar.data() + i * kNmBarWidth,
                                  b.mBar.data() + i * kNmBarWidth + 21, a.As<double>() + i * 21);
                arrays.push_back(std::move(a));
            }
            rMesh.AddCellData("nastran:conm1", std::move(arrays));
        }
    }

    std::map<std::int64_t, std::pair<std::vector<std::int64_t>, int>> by_pid;
    for (std::size_t b = 0; b < blocks.size(); ++b) {
        const int dim = cell_type_dimension(cell_type_from_name(blocks[b].mType));
        for (std::size_t i = 0; i < blocks[b].mPid.size(); ++i) {
            const std::int64_t p = blocks[b].mPid[i];
            if (p <= 0)
                continue;
            auto& entry = by_pid[p];
            if (entry.first.empty())
                entry.second = dim;
            entry.first.push_back(static_cast<std::int64_t>(out.mOffsets[b] + i));
            entry.second = std::max(entry.second, dim);
        }
    }
    for (auto& [p, entry] : by_pid) {
        const auto it = rPtype.find(p);
        const std::string name =
            (it != rPtype.end() ? it->second : std::string("PID")) + "_" + std::to_string(p);
        rMesh.AddRegion(Region(name, RegionKind::Cell, entry.second, p, nm_int_array(entry.first)));
    }
    return out;
}

NastranCells nastran_add_cells(Mesh& rMesh, const std::vector<NastranCardRows>& rCards,
                               const std::unordered_map<std::int64_t, std::size_t>& rGridIndex,
                               const std::unordered_set<std::int64_t>& rScalarPoints,
                               const std::map<std::int64_t, std::string>& rPtype,
                               const std::string& rWho,
                               const std::vector<std::vector<std::int64_t>>& rComps,
                               const std::vector<std::vector<double>>& rBar, NastranCellIds* pIds) {
    return nastran_add_cells_impl<NastranCells>(rMesh, rCards, rGridIndex, rScalarPoints, rPtype,
                                                rWho, rComps, rBar, pIds);
}

NastranCellsFlat nastran_add_cells_flat(Mesh& rMesh, const std::vector<NastranCardRows>& rCards,
                                        const FlatIdMap<std::size_t>& rGridIndex,
                                        const std::unordered_set<std::int64_t>& rScalarPoints,
                                        const std::map<std::int64_t, std::string>& rPtype,
                                        const std::string& rWho,
                                        const std::vector<std::vector<std::int64_t>>& rComps,
                                        const std::vector<std::vector<double>>& rBar,
                                        NastranCellIds* pIds) {
    return nastran_add_cells_impl<NastranCellsFlat>(rMesh, rCards, rGridIndex, rScalarPoints,
                                                    rPtype, rWho, rComps, rBar, pIds);
}

namespace {

// Degrees to radians; one constant so both engines round the same way.
constexpr double kNmDegree = 3.14159265358979323846 / 180.0;

void nm_local_to_cartesian(int Type, const double* pLocal, double* pOut) {
    if (Type == 2) {
        const double t = pLocal[1] * kNmDegree;
        pOut[0] = pLocal[0] * std::cos(t);
        pOut[1] = pLocal[0] * std::sin(t);
        pOut[2] = pLocal[2];
    } else if (Type == 3) {
        const double t = pLocal[1] * kNmDegree;
        const double f = pLocal[2] * kNmDegree;
        pOut[0] = pLocal[0] * std::sin(t) * std::cos(f);
        pOut[1] = pLocal[0] * std::sin(t) * std::sin(f);
        pOut[2] = pLocal[0] * std::cos(t);
    } else {
        pOut[0] = pLocal[0];
        pOut[1] = pLocal[1];
        pOut[2] = pLocal[2];
    }
}

// A system from its origin A, a point B on +z and a point C in the xz plane,
// all in basic; false when they do not span one.
bool nm_system_from_points(int Type, const double* pA, const double* pB, const double* pC,
                           NastranCoordSystems::System& rOut) {
    const double z[3] = {pB[0] - pA[0], pB[1] - pA[1], pB[2] - pA[2]};
    const double nz = std::sqrt(z[0] * z[0] + z[1] * z[1] + z[2] * z[2]);
    if (!(nz > 0.0))
        return false;
    const double ez[3] = {z[0] / nz, z[1] / nz, z[2] / nz};
    const double v[3] = {pC[0] - pA[0], pC[1] - pA[1], pC[2] - pA[2]};
    const auto y = MathUtils::Cross(ez, v);
    const double ny = std::sqrt(y[0] * y[0] + y[1] * y[1] + y[2] * y[2]);
    if (!(ny > 0.0))
        return false;
    const double ey[3] = {y[0] / ny, y[1] / ny, y[2] / ny};
    const auto ex = MathUtils::Cross(ey, ez);
    rOut.mType = Type;
    for (int k = 0; k < 3; ++k) {
        rOut.mOrigin[k] = pA[k];
        rOut.mAxes[k] = ex[static_cast<std::size_t>(k)];
        rOut.mAxes[3 + k] = ey[k];
        rOut.mAxes[6 + k] = ez[k];
    }
    return true;
}

}  // namespace

NastranCoordSystems::NastranCoordSystems() {
    mSystems[0] = System{};
}

void NastranCoordSystems::ToBasic(std::int64_t Cid, const double* pLocal, double* pBasic) const {
    const System& s = mSystems.at(Cid);
    double c[3];
    nm_local_to_cartesian(s.mType, pLocal, c);
    for (int k = 0; k < 3; ++k)
        pBasic[k] =
            s.mOrigin[k] + s.mAxes[k] * c[0] + s.mAxes[3 + k] * c[1] + s.mAxes[6 + k] * c[2];
}

void NastranCoordSystems::VectorToBasic(std::int64_t Cid, const double* pBasicPoint,
                                        double* pVector) const {
    const System& s = mSystems.at(Cid);
    double w[3] = {pVector[0], pVector[1], pVector[2]};
    if (s.mType == 2 || s.mType == 3) {
        const double d[3] = {pBasicPoint[0] - s.mOrigin[0], pBasicPoint[1] - s.mOrigin[1],
                             pBasicPoint[2] - s.mOrigin[2]};
        double l[3];
        for (int j = 0; j < 3; ++j)
            l[j] = s.mAxes[3 * j] * d[0] + s.mAxes[3 * j + 1] * d[1] + s.mAxes[3 * j + 2] * d[2];
        const double ph = std::atan2(l[1], l[0]);
        const double cp = std::cos(ph);
        const double sp = std::sin(ph);
        if (s.mType == 2) {
            w[0] = pVector[0] * cp - pVector[1] * sp;
            w[1] = pVector[0] * sp + pVector[1] * cp;
        } else {
            const double th = std::atan2(std::sqrt(l[0] * l[0] + l[1] * l[1]), l[2]);
            const double ct = std::cos(th);
            const double st = std::sin(th);
            const double er[3] = {st * cp, st * sp, ct};
            const double et[3] = {ct * cp, ct * sp, -st};
            const double ep[3] = {-sp, cp, 0.0};
            for (int k = 0; k < 3; ++k)
                w[k] = pVector[0] * er[k] + pVector[1] * et[k] + pVector[2] * ep[k];
        }
    }
    for (int k = 0; k < 3; ++k)
        pVector[k] = s.mAxes[k] * w[0] + s.mAxes[3 + k] * w[1] + s.mAxes[6 + k] * w[2];
}

NastranCoordSystems nastran_apply_frames(Mesh& rMesh, const std::vector<NastranCoordCard>& rCards,
                                         const std::vector<std::int64_t>& rIds,
                                         const std::vector<std::int64_t>& rCp,
                                         const std::vector<std::int64_t>& rCd,
                                         const std::string& rWho) {
    NastranCoordSystems systems;
    const std::size_t n = rIds.size();
    const bool any_cp = std::any_of(rCp.begin(), rCp.end(), [](std::int64_t c) { return c != 0; });
    const bool any_cd = std::any_of(rCd.begin(), rCd.end(), [](std::int64_t c) { return c != 0; });
    if (!any_cp && !any_cd)
        return systems;

    // First definition of each CID wins; later ones are reported.
    std::map<std::int64_t, const NastranCoordCard*> pending;
    std::size_t duplicates = 0;
    for (const NastranCoordCard& c : rCards) {
        if (c.mCid <= 0)
            continue;
        if (!pending.emplace(c.mCid, &c).second)
            ++duplicates;
    }
    if (duplicates != 0)
        log::warn(
            "{}: {} coordinate system(s) are defined more than once; the first definition "
            "is used",
            rWho, duplicates);

    NDArray points = rMesh.Points();  // deep copy: moved to basic below, then reassigned
    double* xyz = points.As<double>();
    std::unordered_map<std::int64_t, std::size_t> index;
    index.reserve(n);
    for (std::size_t i = 0; i < n; ++i)
        index.emplace(rIds[i], i);
    std::vector<char> resolved(n, 0);
    for (std::size_t i = 0; i < n; ++i)
        resolved[i] = rCp[i] == 0 ? 1 : 0;

    // A CORD2 needs its reference system, a CORD1 its three GRIDs, and a GRID
    // its CP system: resolve whatever is ready until nothing changes.
    std::set<std::int64_t> degenerate;
    for (bool progress = true; progress;) {
        progress = false;
        for (std::size_t i = 0; i < n; ++i) {
            if (resolved[i] || !systems.Has(rCp[i]))
                continue;
            double local[3] = {xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2]};
            systems.ToBasic(rCp[i], local, xyz + 3 * i);
            resolved[i] = 1;
            progress = true;
        }
        for (auto it = pending.begin(); it != pending.end();) {
            const NastranCoordCard& c = *it->second;
            double a[3], b[3], p[3];
            bool ready = false;
            if (c.mByGrids) {
                std::size_t g[3];
                ready = true;
                for (int k = 0; k < 3 && ready; ++k) {
                    const auto found = index.find(c.mGrids[k]);
                    ready = found != index.end() && resolved[found->second];
                    if (ready)
                        g[k] = found->second;
                }
                if (ready)
                    for (int k = 0; k < 3; ++k) {
                        a[k] = xyz[3 * g[0] + static_cast<std::size_t>(k)];
                        b[k] = xyz[3 * g[1] + static_cast<std::size_t>(k)];
                        p[k] = xyz[3 * g[2] + static_cast<std::size_t>(k)];
                    }
            } else if (systems.Has(c.mRid)) {
                ready = true;
                systems.ToBasic(c.mRid, c.mAbc, a);
                systems.ToBasic(c.mRid, c.mAbc + 3, b);
                systems.ToBasic(c.mRid, c.mAbc + 6, p);
            }
            if (!ready) {
                ++it;
                continue;
            }
            NastranCoordSystems::System sys;
            if (nm_system_from_points(c.mType, a, b, p, sys))
                systems.Add(c.mCid, sys);
            else
                degenerate.insert(c.mCid);
            it = pending.erase(it);
            progress = true;
        }
    }
    if (!degenerate.empty())
        log::warn(
            "{}: {} coordinate system(s) have coincident or collinear defining points and "
            "are ignored",
            rWho, degenerate.size());

    std::size_t moved = 0, kept = 0;
    std::set<std::int64_t> missing;
    for (std::size_t i = 0; i < n; ++i) {
        if (rCp[i] == 0)
            continue;
        if (resolved[i]) {
            ++moved;
        } else {
            ++kept;
            missing.insert(rCp[i]);
        }
    }
    if (kept != 0) {
        std::string ids;
        for (std::int64_t c : missing)
            ids += (ids.empty() ? "" : ", ") + std::to_string(c);
        log::warn(
            "{}: {} GRID(s) are in coordinate system(s) {} that cannot be resolved; their "
            "coordinates are kept as written",
            rWho, kept, ids);
    }
    if (moved != 0) {
        log::info("{}: moved {} GRID(s) from local coordinate systems to basic", rWho, moved);
        rMesh.AssignPoints(std::move(points));
    }
    if (any_cp)
        rMesh.AddPointData("nastran:cp", nm_int_array(rCp));
    if (any_cd) {
        std::size_t unresolved = 0;
        for (std::int64_t c : rCd)
            unresolved += (c > 0 && !systems.Has(c)) ? 1U : 0U;
        if (unresolved != 0)
            log::warn(
                "{}: {} GRID(s) have an output system (CD) that cannot be resolved; their "
                "results stay in it",
                rWho, unresolved);
        rMesh.AddPointData("nastran:cd", nm_int_array(rCd));
    }
    return systems;
}

bool nastran_rotate_to_basic(const NastranCoordSystems& rSystems, std::int64_t Cd,
                             const double* pBasicPoint, double* pValues, std::size_t Count) {
    if (Cd <= 0 || !rSystems.Has(Cd))
        return false;
    for (std::size_t k = 0; k < Count; ++k)
        rSystems.VectorToBasic(Cd, pBasicPoint, pValues + 3 * k);
    return true;
}

}  // namespace detail
}  // namespace meshioplusplus
