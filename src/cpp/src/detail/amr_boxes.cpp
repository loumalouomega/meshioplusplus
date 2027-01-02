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
#include <utility>

// Project includes
#include "amr_boxes.hpp"
#include "lattice_cells.hpp"
#include "typed_view.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"

namespace meshioplusplus::detail {

namespace {

std::int64_t amr_floor_div(std::int64_t A, std::int64_t B) {
    return A >= 0 ? A / B : -((-A + B - 1) / B);
}

// The boxes `rFine` as cells of the level above.
std::vector<AmrBox> amr_coarsen(const AmrLevel& rCoarse, const AmrLevel& rFine) {
    std::vector<AmrBox> out = rFine.mBoxes;
    for (std::size_t a = 0; a < 3; ++a) {
        const double ratio = rCoarse.mSpacing[a] / rFine.mSpacing[a];
        const std::int64_t r =
            ratio >= 1.0 && ratio < 1e9 ? static_cast<std::int64_t>(std::nearbyint(ratio)) : 1;
        for (AmrBox& r_box : out) {
            r_box.mLo[a] = amr_floor_div(r_box.mLo[a], r);
            r_box.mHi[a] = amr_floor_div(r_box.mHi[a], r);
        }
    }
    return out;
}

// Flags the cells of `rBox` that lie in `rOther`; `pMask` holds the box's cells.
void amr_cover(const AmrBox& rBox, const AmrBox& rOther, std::uint8_t* pMask) {
    std::array<std::int64_t, 3> n{}, lo{}, hi{};
    for (std::size_t a = 0; a < 3; ++a) {
        n[a] = std::max<std::int64_t>(rBox.Cells(a), 1);
        if (rBox.Cells(a) == 0 && rOther.Cells(a) == 0)
            continue;  // flat in both
        lo[a] = std::max(rOther.mLo[a] - rBox.mLo[a], std::int64_t{0});
        hi[a] = std::min(rOther.mHi[a] - rBox.mLo[a], n[a] - 1);
        if (hi[a] < lo[a])
            return;
    }
    for (std::int64_t k = lo[2]; k <= hi[2]; ++k)
        for (std::int64_t j = lo[1]; j <= hi[1]; ++j) {
            std::uint8_t* row = pMask + (n[0] * (j + (n[1] * k)));
            std::fill(row + lo[0], row + hi[0] + 1, std::uint8_t{1});
        }
}

// One box as a mesh has it: its first point, its spacing and its cells per axis.
struct AmrLattice {
    std::array<double, 3> mCorner{}, mSpacing{};
    std::array<std::int64_t, 3> mCells{};
};

// Points `Start` on are the box's lattice of `N` nodes per axis; false when they are not.
bool amr_lattice(const double* pPoints, const std::array<std::int64_t, 3>& rN, AmrLattice& rOut) {
    const std::int64_t num_nodes = rN[0] * rN[1] * rN[2];
    for (std::size_t a = 0; a < 3; ++a) {
        rOut.mCells[a] = rN[a] - 1;
        rOut.mCorner[a] = pPoints[a];
        rOut.mSpacing[a] =
            rN[a] < 2 ? 0.0
                      : (pPoints[(static_cast<std::size_t>(num_nodes - 1) * 3) + a] - pPoints[a]) /
                            static_cast<double>(rN[a] - 1);
        if (rN[a] > 1 && !(rOut.mSpacing[a] > 0))
            return false;
    }
    const double flat = std::max({rOut.mSpacing[0], rOut.mSpacing[1], rOut.mSpacing[2]});
    for (std::int64_t n = 0; n < num_nodes; ++n) {
        const std::array<std::int64_t, 3> index{n % rN[0], (n / rN[0]) % rN[1],
                                                n / (rN[0] * rN[1])};
        for (std::size_t a = 0; a < 3; ++a) {
            const double want = pPoints[a] + (static_cast<double>(index[a]) * rOut.mSpacing[a]);
            const double size = rN[a] > 1 ? rOut.mSpacing[a] : flat;
            if (!(std::abs(pPoints[(static_cast<std::size_t>(n) * 3) + a] - want) <= 1e-6 * size))
                return false;
        }
    }
    return true;
}

// The boxes a level's cells are, from node `rStart`, which moves past them.
template <class Refuse>
std::vector<AmrLattice> amr_lattices(const NDArray& rConn, std::size_t Width,
                                     const std::vector<double>& rPoints, std::int64_t& rStart,
                                     const Refuse& rRefuse) {
    const Int64View conn(rConn);
    const std::size_t num_cells = rConn.Size() / Width;
    const auto num_points = static_cast<std::int64_t>(rPoints.size() / 3);
    std::vector<AmrLattice> out;
    std::string type;
    std::vector<std::int64_t> want;
    std::size_t width = 0;
    for (std::size_t at = 0; at < num_cells;) {
        // Node 3 of a cell is one row on, node 4 one layer.
        const std::int64_t ni = conn[(at * Width) + 3] - rStart;
        const std::int64_t nij = Width == 8 ? conn[(at * Width) + 4] - rStart : ni;
        if (conn[at * Width] != rStart || ni < 2 || nij > num_points || nij % ni != 0 ||
            (Width == 8 && nij < 2 * ni))
            rRefuse("cell " + std::to_string(at) + " starts no box with nodes of its own");
        const std::int64_t nj = nij / ni;
        const auto step = static_cast<std::size_t>(Width == 8 ? (ni - 1) * (nj - 1) : ni - 1);
        std::int64_t count = 1;
        for (std::size_t c = at; c < num_cells && num_cells - c >= step &&
                                 conn[c * Width] == rStart + ((count - 1) * nij);
             c += step)
            ++count;
        const std::array<std::int64_t, 3> n{ni, Width == 8 ? nj : count, Width == 8 ? count : 1};
        if (count > 1 && nij * count > num_points - rStart)
            rRefuse("it names points the mesh does not have");
        want.clear();
        if (count > 1)
            lattice_cells(n[0], n[1], n[2], type, want, width);
        bool same = count > 1;
        for (std::size_t i = 0; same && i < want.size(); ++i)
            same = conn[(at * Width) + i] == want[i] + rStart;
        if (!same)
            rRefuse("the cells from " + std::to_string(at) + " on are not ordered as a lattice");
        AmrLattice box;
        if (!amr_lattice(rPoints.data() + (rStart * 3), n, box))
            rRefuse("a box is not an axis-aligned lattice of uniform spacing");
        out.push_back(box);
        at += want.size() / Width;
        rStart += nij * count;
    }
    return out;
}

}  // namespace

std::size_t amr_build(const std::array<double, 3>& rOrigin, const std::vector<AmrLevel>& rLevels,
                      NDArray& rPoints, std::vector<AmrBlock>& rBlocks) {
    std::size_t num_nodes = 0;
    for (const AmrLevel& r_level : rLevels)
        for (const AmrBox& r_box : r_level.mBoxes)
            num_nodes += r_box.NumNodes();
    rPoints = NDArray(DType::Float64, {num_nodes, 3});
    double* out = rPoints.As<double>();
    std::int64_t offset = 0;
    rBlocks.clear();
    std::vector<std::int64_t> conn;
    std::vector<std::int64_t> box_conn;
    for (std::size_t li = 0; li < rLevels.size(); ++li) {
        const AmrLevel& r_level = rLevels[li];
        std::vector<AmrBox> finer;
        if (li + 1 < rLevels.size())
            finer = amr_coarsen(r_level, rLevels[li + 1]);
        AmrBlock block;
        std::size_t width = 0;
        conn.clear();
        for (const AmrBox& r_box : r_level.mBoxes) {
            std::array<std::int64_t, 3> n{};
            for (std::size_t a = 0; a < 3; ++a)
                n[a] = r_box.Cells(a) + 1;
            for (std::int64_t k = 0; k < n[2]; ++k)
                for (std::int64_t j = 0; j < n[1]; ++j)
                    for (std::int64_t i = 0; i < n[0]; ++i) {
                        const std::array<std::int64_t, 3> index{i, j, k};
                        for (std::size_t a = 0; a < 3; ++a)
                            *out++ = rOrigin[a] + (static_cast<double>(r_box.mLo[a] + index[a]) *
                                                   r_level.mSpacing[a]);
                    }
            std::string type;
            std::size_t per_cell = 0;
            lattice_cells(n[0], n[1], n[2], type, box_conn, per_cell);
            if (!block.mType.empty() && type != block.mType)
                return li;
            block.mType = type;
            width = per_cell;
            for (const std::int64_t c : box_conn)
                conn.push_back(c + offset);
            offset += static_cast<std::int64_t>(r_box.NumNodes());
            block.mNumNodes += r_box.NumNodes();
            const std::size_t first = block.mBlanked.size();
            block.mBlanked.resize(first + r_box.NumCells(), 0);
            for (const AmrBox& r_fine : finer)
                amr_cover(r_box, r_fine, block.mBlanked.data() + first);
        }
        if (width == 0) {
            block.mType = "hexahedron";
            width = 8;
        }
        block.mNumCells = conn.size() / width;
        block.mConn = NDArray(DType::Int64, {block.mNumCells, width});
        std::copy(conn.begin(), conn.end(), block.mConn.As<std::int64_t>());
        rBlocks.push_back(std::move(block));
    }
    return rLevels.size();
}

AmrHierarchy amr_recover(const Mesh& rMesh, bool AllowQuads, const std::string& rPrefix,
                         const std::string& rAdvice) {
    const std::size_t num_levels = rMesh.NumCellBlocks();
    const std::string type = num_levels > 0 ? std::string(rMesh.Cells(0).Type()) : "";
    bool uniform = type == "hexahedron" || (AllowQuads && type == "quad");
    for (const auto cb : rMesh.CellRange())
        uniform = uniform && cb.Type() == type;
    if (!uniform)
        throw WriteError(rPrefix + " needs one block of hexahedra" +
                         (AllowQuads ? " or quads" : "") + " per level");
    const std::size_t width = type == "quad" ? 4 : 8;

    const std::size_t dim = rMesh.PointDim();
    std::vector<double> points(rMesh.NumPoints() * 3, 0.0);
    const DoubleView raw(rMesh.Points());
    for (std::size_t i = 0; i < rMesh.NumPoints(); ++i)
        for (std::size_t a = 0; a < std::min<std::size_t>(dim, 3); ++a)
            points[(i * 3) + a] = raw[(i * dim) + a];

    AmrHierarchy out;
    std::vector<std::vector<AmrLattice>> found;
    std::int64_t start = 0;
    for (std::size_t lv = 0; lv < num_levels; ++lv) {
        const std::string number = std::to_string(lv);
        if (rMesh.HasCellData(kAmrLevel)) {
            const NDArray& named = rMesh.CellData(kAmrLevel, lv);
            for (std::size_t i = 0; i < named.Size(); ++i)
                if (read_double(named, i) != static_cast<double>(lv))
                    throw WriteError(rPrefix + ": '" + kAmrLevel + "' of cell block " + number +
                                     " is not " + number +
                                     "; there must be one block per level, the coarsest first");
        }
        out.mFirstNode.push_back(static_cast<std::size_t>(start));
        found.push_back(amr_lattices(
            rMesh.Cells(lv).Conn(), width, points, start, [&](const std::string& rWhy) {
                throw WriteError(rPrefix + " level " + number + " is no list of boxes: " + rWhy +
                                 rAdvice);
            }));
        if (found.back().empty())
            throw WriteError(rPrefix + " level " + number + " is empty");
    }
    out.mFirstNode.push_back(static_cast<std::size_t>(start));
    if (static_cast<std::size_t>(start) != rMesh.NumPoints())
        throw WriteError(rPrefix + " has points that belong to no box");

    out.mOrigin = found[0][0].mCorner;
    for (const AmrLattice& r_box : found[0])
        for (std::size_t a = 0; a < 3; ++a)
            out.mOrigin[a] = std::min(out.mOrigin[a], r_box.mCorner[a]);
    for (std::size_t lv = 0; lv < num_levels; ++lv) {
        AmrLevel level;
        level.mSpacing = found[lv][0].mSpacing;
        const std::array<double, 3>& spacing = level.mSpacing;
        for (const AmrLattice& r_box : found[lv]) {
            AmrBox box;
            for (std::size_t a = 0; a < 3; ++a) {
                if (a == 2 && width == 4) {  // the plane has no third axis
                    if (std::abs(r_box.mCorner[a] - out.mOrigin[a]) > 1e-6 * spacing[0])
                        throw WriteError(rPrefix + " level " + std::to_string(lv) +
                                         " is not in the plane of level 0");
                    box.mHi[a] = -1;
                    continue;
                }
                const double lo = (r_box.mCorner[a] - out.mOrigin[a]) / spacing[a];
                if (std::abs(r_box.mSpacing[a] - spacing[a]) > 1e-6 * spacing[a] ||
                    std::abs(lo - std::rint(lo)) > 1e-3 || std::abs(lo) > 2e9)
                    throw WriteError(rPrefix + ": the boxes of level " + std::to_string(lv) +
                                     " do not lie on one grid");
                box.mLo[a] = std::llround(lo);
                box.mHi[a] = box.mLo[a] + r_box.mCells[a] - 1;
            }
            level.mBoxes.push_back(box);
        }
        for (std::size_t a = 0; lv > 0 && a < (width == 4 ? 2U : 3U); ++a) {
            const double ratio = out.mLevels[lv - 1].mSpacing[a] / spacing[a];
            if (ratio < 1 - 1e-6 || std::abs(ratio - std::rint(ratio)) > 1e-3)
                throw WriteError(rPrefix + " level " + std::to_string(lv) +
                                 " does not refine level " + std::to_string(lv - 1) +
                                 " by a whole number");
        }
        out.mLevels.push_back(std::move(level));
    }
    return out;
}

}  // namespace meshioplusplus::detail
