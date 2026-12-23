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
// See surface_intersections.hpp.

// System includes
#include <cstddef>
#include <vector>

// Project includes
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/subset.hpp"
#include "meshioplusplus/operations/find_intersections.hpp"

// Project includes (private, not installed)
#include "surface_intersections.hpp"

namespace meshioplusplus::detail {

CellPairs intersecting_surface_cells(const Mesh& rMesh) {
    FindIntersectionsOptions o;
    o.mAttachFlags = false;
    o.mSegments = false;
    std::vector<std::vector<std::int64_t>> keep;
    std::vector<std::int64_t> cell_of;
    std::int64_t id = 0;
    bool all = true;
    for (const auto cb : rMesh.CellRange()) {
        const bool surface =
            !cb.IsPolyhedron() && (cb.Type().starts_with("polygon") ||
                                   cell_type_dimension(cell_type_from_name(cb.Type())) == 2);
        const auto n = static_cast<std::int64_t>(cb.NumCells());
        std::vector<std::int64_t>& r_keep = keep.emplace_back();
        for (std::int64_t c = 0; c < n; ++c, ++id)
            if (surface) {
                r_keep.push_back(c);
                cell_of.push_back(id);
            }
        all = all && surface;
    }
    if (all)
        return find_intersections(rMesh, o).mPairs;
    if (cell_of.empty())
        return {};
    CellPairs pairs =
        find_intersections(build_cell_subset(rMesh, keep, "", "", true).mMesh, o).mPairs;
    for (auto& r_pair : pairs)
        for (std::int64_t& r_cell : r_pair)
            r_cell = cell_of[static_cast<std::size_t>(r_cell)];
    return pairs;
}

}  // namespace meshioplusplus::detail
