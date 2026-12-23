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
// Turning mirrored volume cells; see operations/fix_cell_orientation.hpp.

// System includes
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/cell_edges.hpp"
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/operations/fix_cell_orientation.hpp"
#include "meshioplusplus/parallel.hpp"

// Project includes (private, not installed)
#include "../detail/cell_flip.hpp"
#include "../detail/solid_corners.hpp"
#include "../detail/surface_edit.hpp"
#include "../detail/surface_rings.hpp"

namespace meshioplusplus {

namespace {

constexpr std::size_t kFcoMaxListed = 100;

enum FcoState : std::uint8_t { kFcoGood, kFcoFlat, kFcoMirrored, kFcoTangled };

// The corners of a volume type this operation can judge and turn; 0 for others.
std::size_t fco_corners(CellType Type) {
    if (cell_type_dimension(Type) != 3 || detail::cell_flip_permutation(Type) == nullptr)
        return 0;
    return static_cast<std::size_t>(detail::cell_corner_count(Type));
}

}  // namespace

RepairStepResult fix_cell_orientation(const Mesh& rMesh,
                                      const FixCellOrientationOptions& rOptions) {
    for (const std::string& r_type : rOptions.mTypes)
        if (fco_corners(cell_type_from_name(r_type)) == 0)
            throw std::invalid_argument("meshio++: fix_cell_orientation: '" + r_type +
                                        "' is no volume cell type this operation can turn");
    RepairStepResult out;
    const std::vector<double> xyz = detail::surface_xyz(rMesh);
    const std::size_t num_points = rMesh.NumPoints();
    std::vector<std::uint8_t> state;
    std::int64_t checked = 0;
    std::size_t b = 0;
    for (const auto cb : rMesh.CellRange()) {
        const std::size_t block = b++, nc = cb.NumCells(), base = state.size();
        state.resize(base + nc, kFcoGood);
        const std::string& type = cb.Type();
        const std::string name = "block " + std::to_string(block) + " ('" + type + "')";
        if (nc == 0)
            continue;
        const CellType ct = cell_type_from_name(type);
        const std::size_t corners = cb.IsRagged() || cb.IsPolyhedron() ? 0 : fco_corners(ct);
        if (corners == 0) {
            out.mSkipped.push_back({name, cb.IsPolyhedron() || cell_type_dimension(ct) == 3
                                              ? "no orientation is defined for this cell type"
                                              : "not volume cells"});
            continue;
        }
        if (!rOptions.mTypes.empty() && std::find(rOptions.mTypes.begin(), rOptions.mTypes.end(),
                                                  type) == rOptions.mTypes.end()) {
            out.mSkipped.push_back({name, "not among the types asked for"});
            continue;
        }
        const std::size_t npc = cb.NodesPerCell();
        const NDArray& conn = cb.Conn();
        for (std::size_t i = 0; i < conn.Size(); ++i) {
            const std::int64_t p = detail::read_int(conn, i);
            if (p < 0 || static_cast<std::size_t>(p) >= num_points)
                throw std::invalid_argument(
                    "meshio++: fix_cell_orientation: a cell references point " + std::to_string(p) +
                    " but the mesh has " + std::to_string(num_points) + " points");
        }
        checked += static_cast<std::int64_t>(nc);
        parallel_for(nc, [&](std::size_t c) {
            std::array<detail::Vec3, 8> p{};
            for (std::size_t k = 0; k < corners; ++k) {
                const double* q =
                    xyz.data() + 3 * static_cast<std::size_t>(detail::read_int(conn, c * npc + k));
                p[k] = {q[0], q[1], q[2]};
            }
            const detail::SolidCorners frames = detail::solid_corners(p.data(), corners);
            state[base + c] = frames.IsTangled()                   ? kFcoTangled
                              : frames.IsMirrored()                ? kFcoMirrored
                              : frames.mMost > detail::kFlatCorner ? kFcoGood
                                                                   : kFcoFlat;
        });
    }
    std::int64_t mirrored = 0, tangled = 0, flat = 0;
    std::vector<std::uint8_t> mask(state.size(), 0);
    RepairExamples listed{"tangled_cells", 1, {}};
    for (std::size_t c = 0; c < state.size(); ++c) {
        mirrored += state[c] == kFcoMirrored ? 1 : 0;
        flat += state[c] == kFcoFlat ? 1 : 0;
        mask[c] = state[c] == kFcoMirrored ? 1 : 0;
        if (state[c] != kFcoTangled)
            continue;
        ++tangled;
        if (listed.mIds.size() < kFcoMaxListed)
            listed.mIds.push_back(static_cast<std::int64_t>(c));
    }
    out.mCounts = {{"num_cells_checked", checked}, {"num_mirrored_before", mirrored},
                   {"num_mirrored_after", 0},      {"num_flipped", mirrored},
                   {"num_tangled", tangled},       {"num_flat", flat}};
    out.mDefectsRemain = tangled > 0;
    if (tangled > 0) {
        out.mExamples.push_back(std::move(listed));
        out.mWarnings.push_back(std::to_string(tangled) +
                                " cells are tangled (corners of both signs), which no renumbering "
                                "mends: see untangle");
    }
    out.mUnchanged = mirrored == 0;
    out.mMesh = mirrored == 0 ? detail::clone_mesh(rMesh)
                              : detail::flip_cells(rMesh, mask, "fix_cell_orientation");
    out.mPointMap = detail::identity_map(num_points);
    for (const auto cb : rMesh.CellRange())
        out.mCellMaps.push_back(detail::identity_map(cb.NumCells()));
    return out;
}

}  // namespace meshioplusplus
