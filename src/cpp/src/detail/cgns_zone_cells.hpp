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

#pragma once

/**
 * @file detail/cgns_zone_cells.hpp
 * @brief Which mesh cell each row of a CGNS zone's `CellCenter` array belongs to.
 *
 * A **core-private** header shared by the raw HDF5 and the cgnslib reader. Two rules
 * make the answer other than "row i, cell i": SIDS counts only the elements of the zone's
 * own dimension as its cells (a volume zone's boundary triangles have no row), and a
 * reader splits an `NFACE_n`/`NGON_n` section into one block per node count, which moves
 * its cells while the array keeps the section's order.
 */

// System includes
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <set>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/cell_type.hpp"
#include "typed_view.hpp"
#include "meshioplusplus/mesh_api.hpp"
#include "meshioplusplus/ndarray.hpp"

namespace meshioplusplus {
namespace detail {

/// The dimension of a cell type name, the face-based `polygon<N>` (2) and `polyhedron<N>`
/// (3) included, which `cell_type_from_name` does not know.
inline int cgns_block_dimension(const std::string& rType) {
    if (rType.rfind("polygon", 0) == 0)
        return 2;
    if (rType.rfind("polyhedron", 0) == 0)
        return 3;
    return cell_type_dimension(cell_type_from_name(rType));
}

/// Where the cells of a zone's regrouped sections went.
class CgnsRegroupedCells {
public:
    /// The next block takes @p rMembers (indices into the section that starts at zone cell
    /// @p SectionStart and holds @p SectionCells cells); its first cell is @p BlockStart.
    void Add(std::size_t SectionStart, std::size_t SectionCells, std::size_t BlockStart,
             const std::vector<std::size_t>& rMembers) {
        if (mSections.empty() || mSections.back().first != SectionStart)
            mSections.emplace_back(SectionStart, std::vector<std::int64_t>(SectionCells, -1));
        std::vector<std::int64_t>& r_cells = mSections.back().second;
        for (std::size_t r = 0; r < rMembers.size(); ++r)
            r_cells[rMembers[r]] = static_cast<std::int64_t>(BlockStart + r);
    }

    /// The zone cell of each `CellCenter` row, for the zone whose blocks of @p rBlockCells
    /// cells start at mesh block @p BlocksBefore. Empty when row i is cell i.
    std::vector<std::int64_t> Rows(const Mesh& rMesh, std::size_t BlocksBefore,
                                   const std::vector<std::size_t>& rBlockCells,
                                   std::size_t& rCount) const {
        const std::size_t total =
            std::accumulate(rBlockCells.begin(), rBlockCells.end(), std::size_t{0});
        std::vector<int> dims;
        for (std::size_t b = 0; b < rBlockCells.size(); ++b)
            dims.push_back(cgns_block_dimension(std::string(rMesh.Cells(BlocksBefore + b).Type())));
        const int zone_dim = dims.empty() ? 0 : *std::max_element(dims.begin(), dims.end());
        const bool one_dim =
            std::all_of(dims.begin(), dims.end(), [&](int d) { return d == zone_dim; });
        rCount = total;
        if (one_dim && mSections.empty())
            return {};
        std::vector<std::int64_t> cells(total);
        std::iota(cells.begin(), cells.end(), std::int64_t{0});
        for (const auto& [start, moved] : mSections)
            std::copy(moved.begin(), moved.end(),
                      cells.begin() + static_cast<std::ptrdiff_t>(start));
        if (!one_dim) {
            std::vector<char> keep(total);
            std::size_t at = 0;
            for (std::size_t b = 0; b < rBlockCells.size(); ++b)
                for (std::size_t c = 0; c < rBlockCells[b]; ++c)
                    keep[at++] = dims[b] == zone_dim ? 1 : 0;
            cells.erase(std::remove_if(
                            cells.begin(), cells.end(),
                            [&](std::int64_t c) { return keep[static_cast<std::size_t>(c)] == 0; }),
                        cells.end());
        }
        rCount = cells.size();
        return cells;
    }

private:
    std::vector<std::pair<std::size_t, std::vector<std::int64_t>>> mSections;
};

/// A NaN-filled Float64 array of `Rows` rows shaped like `rTemplate`'s trailing dimensions.
inline NDArray cgns_nan_like(const NDArray& rTemplate, std::size_t Rows) {
    std::vector<std::size_t> shape = rTemplate.Shape();
    if (shape.empty())
        shape = {Rows};
    else
        shape[0] = Rows;
    NDArray out(DType::Float64, shape);
    double* p = out.As<double>();
    std::fill(p, p + out.Size(), std::nan(""));
    return out;
}

/// Scatter the rows of @p rValues onto zone-local cells @p rCells (-1: skipped) of a zone
/// whose blocks hold @p rBlockCells cells: into @p rBlocks, created NaN-filled (or replaced
/// when their width differs). Marks the zone-local blocks a row lands in.
inline void cgns_scatter_cells(const NDArray& rValues, const std::vector<std::int64_t>& rCells,
                               const std::vector<std::size_t>& rBlockCells,
                               std::vector<NDArray>& rBlocks, std::set<std::size_t>& rTouched) {
    const std::size_t k = cols(rValues);
    const bool fresh =
        rBlocks.size() != rBlockCells.size() || (!rBlocks.empty() && cols(rBlocks.front()) != k);
    if (fresh) {
        rBlocks.clear();
        for (std::size_t nb : rBlockCells)
            rBlocks.push_back(cgns_nan_like(rValues, nb));
    }
    std::vector<std::size_t> start(rBlockCells.size() + 1, 0);
    for (std::size_t b = 0; b < rBlockCells.size(); ++b)
        start[b + 1] = start[b] + rBlockCells[b];
    const DoubleView v(rValues);
    for (std::size_t r = 0; r < rCells.size(); ++r) {
        if (rCells[r] < 0)
            continue;
        const auto c = static_cast<std::size_t>(rCells[r]);
        const auto b = static_cast<std::size_t>(std::upper_bound(start.begin(), start.end(), c) -
                                                start.begin() - 1);
        if (b >= rBlockCells.size())
            continue;
        double* dst = rBlocks[b].As<double>() + (c - start[b]) * k;
        for (std::size_t i = 0; i < k; ++i)
            dst[i] = v[r * k + i];
        rTouched.insert(b);
    }
}

}  // namespace detail
}  // namespace meshioplusplus
