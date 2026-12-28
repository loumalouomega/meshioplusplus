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

// System includes
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

// Project includes
#include "gltf_common.hpp"
#include "../detail/little_endian.hpp"
#include "../detail/typed_view.hpp"
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/cell_index.hpp"
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/detail/provenance.hpp"
#include "meshioplusplus/detail/ragged_csr.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/ndarray.hpp"
#include "meshioplusplus/operations/surface.hpp"
#include "meshioplusplus/region.hpp"
#include "meshioplusplus/skin.hpp"

namespace meshioplusplus::detail {
namespace {

constexpr const char* kGltfSourcePoint = "gltf:source_point";

bool gltf_starts_with(const std::string& rText, const char* pPrefix) {
    return std::string_view(rText).starts_with(pPrefix);
}

// The ids of one cell, ragged or rectangular.
void gltf_cell_ids(const Mesh::CellView& rBlock, std::size_t Cell,
                   std::vector<std::int64_t>& rIds) {
    if (rBlock.IsRagged()) {
        const std::int64_t* row = rBlock.Row(Cell);
        rIds.assign(row, row + rBlock.RowSize(Cell));
        return;
    }
    const NDArray& conn = rBlock.Conn();
    const std::size_t npc = rBlock.NodesPerCell();
    rIds.resize(npc);
    for (std::size_t k = 0; k < npc; ++k)
        rIds[k] = read_int(conn, Cell * npc + k);
}

using GltfKey4 = std::array<std::int64_t, 4>;

GltfKey4 gltf_sorted_key(const std::int64_t* pIds, std::size_t Count) {
    GltfKey4 key{-1, -1, -1, -1};
    for (std::size_t k = 0; k < Count && k < 4; ++k)
        key[k] = pIds[k];
    std::sort(key.begin(),
              key.begin() + static_cast<std::ptrdiff_t>(std::min<std::size_t>(Count, 4)));
    return key;
}

// A copy of the geometry of @p rMesh -- points and every cell block -- without
// its regions, which `surface_extract` would only warn about dropping.
Mesh gltf_geometry_copy(const Mesh& rMesh) {
    Mesh out;
    out.AssignPoints(data_owned_copy(rMesh.Points()));
    for (const auto cb : rMesh.CellRange()) {
        if (cb.IsRagged()) {
            append_ragged_copy(cb, out);
        } else {
            out.AddCellBlock(std::string(cb.Type()), data_owned_copy(cb.Conn()));
        }
    }
    return out;
}

}  // namespace

GltfSurface gltf_collect(const Mesh& rMesh, const std::vector<std::int64_t>& rBases) {
    GltfSurface out;

    struct Flat2D {
        std::int64_t mCell;
        std::size_t mBegin;
        std::size_t mCount;
    };
    std::vector<Flat2D> flat;
    std::vector<std::int64_t> flat_ids;
    std::vector<GltfKey4> keys2d;
    std::vector<std::string> skipped;
    std::vector<std::int64_t> ids;
    // The 2-D cells' keys are only needed to win over a skin facet.
    bool has_volume = false;
    for (const auto cb : rMesh.CellRange())
        has_volume = has_volume || cb.IsPolyhedron() ||
                     cell_type_dimension(cell_type_from_name(std::string(cb.Type()))) == 3;

    std::size_t bi = 0;
    for (const auto cb : rMesh.CellRange()) {
        const std::int64_t base = rBases[bi++];
        const std::string& type = cb.Type();
        const std::size_t ncells = cb.NumCells();
        const CellType ct = cell_type_from_name(type);
        if (cb.IsPolyhedron() || cell_type_dimension(ct) == 3)
            continue;
        int kind = 0;  // 0 surface, 1 line, 2 vertex
        std::size_t corners = 0;
        if (gltf_starts_with(type, "triangle")) {
            corners = 3;
        } else if (gltf_starts_with(type, "quad")) {
            corners = 4;
        } else if (gltf_starts_with(type, "polygon")) {
            corners = 0;
        } else if (gltf_starts_with(type, "line")) {
            kind = 1;
        } else if (type == "vertex") {
            kind = 2;
        } else {
            skipped.push_back(type);
            continue;
        }
        for (std::size_t c = 0; c < ncells; ++c) {
            gltf_cell_ids(cb, c, ids);
            const std::int64_t cell = base + static_cast<std::int64_t>(c);
            if (kind == 0) {
                std::size_t k = corners == 0 ? ids.size() : std::min(corners, ids.size());
                if (k < 3)
                    continue;
                flat.push_back({cell, flat_ids.size(), k});
                flat_ids.insert(flat_ids.end(), ids.begin(),
                                ids.begin() + static_cast<std::ptrdiff_t>(k));
                if (has_volume && (k == 3 || k == 4))
                    keys2d.push_back(gltf_sorted_key(ids.data(), k));
            } else if (kind == 1) {
                if (ids.size() < 2 || ids[0] == ids[1])
                    continue;
                out.mLineVertices.push_back({ids[0], ids[1]});
                out.mLineCell.push_back(cell);
            } else {
                if (ids.empty())
                    continue;
                out.mVertexPoint.push_back(ids[0]);
                out.mVertexCell.push_back(cell);
            }
        }
    }
    if (!skipped.empty()) {
        std::string joined;
        for (std::size_t i = 0; i < skipped.size(); ++i)
            joined += (i ? ", " : "") + skipped[i];
        log::warn("gltf: cell block(s) of type {} have no glTF equivalent; skipping.", joined);
        provenance_note("cells-dropped",
                        "cell block(s) of type " + joined + " have no glTF equivalent");
    }
    std::sort(keys2d.begin(), keys2d.end());

    // The skin of the volume blocks.
    std::int64_t facet = 0;
    if (has_volume) {
        if (has_skinnable_cells(rMesh)) {
            Mesh vol = gltf_geometry_copy(rMesh);
            NDArray source = NDArray::Uninit(DType::Int64, {rMesh.NumPoints()});
            for (std::size_t i = 0; i < rMesh.NumPoints(); ++i)
                source.As<std::int64_t>()[i] = static_cast<std::int64_t>(i);
            vol.AddPointData(kGltfSourcePoint, std::move(source));
            const Mesh skin = surface_extract(vol, true, true, true, "gltf");
            const Int64View src(skin.PointData(kGltfSourcePoint));

            std::vector<std::int64_t> parents;
            const std::string parent_key = "surface:parent_cell";
            for (std::size_t b = 0; b < skin.CellDataNumBlocks(parent_key); ++b) {
                const Int64View parent_ids(skin.CellData(parent_key, b));
                for (std::size_t r = 0; r < skin.Cells(b).NumCells(); ++r)
                    parents.push_back(parent_ids[r]);
            }

            std::size_t cell_index = 0;
            for (const auto cb : skin.CellRange()) {
                const std::string& type = cb.Type();
                const std::size_t ncells = cb.NumCells();
                if (type != "triangle" && type != "quad") {
                    cell_index += ncells;
                    facet += static_cast<std::int64_t>(ncells);
                    continue;
                }
                const std::size_t npc = type == "quad" ? 4 : 3;
                const Int64View conn(cb.Conn());
                std::array<std::int64_t, 4> corner{};
                for (std::size_t c = 0; c < ncells; ++c) {
                    for (std::size_t k = 0; k < npc; ++k)
                        corner[k] = src[static_cast<std::size_t>(conn[c * npc + k])];
                    const std::int64_t parent = parents[cell_index++];
                    const std::int64_t this_facet = facet++;
                    const GltfKey4 key = gltf_sorted_key(corner.data(), npc);
                    if (std::binary_search(keys2d.begin(), keys2d.end(), key))
                        continue;
                    for (std::size_t k = 1; k + 1 < npc; ++k) {
                        const std::array<std::int64_t, 3> tri{corner[0], corner[k], corner[k + 1]};
                        if (tri[0] == tri[1] || tri[1] == tri[2] || tri[0] == tri[2])
                            continue;
                        out.mTriVertices.push_back(tri);
                        out.mTriFacet.push_back(this_facet);
                        out.mTriCell.push_back(parent);
                    }
                }
            }
        } else {
            log::warn(
                "gltf: the volume cell blocks are not supported by the skin extractor; skipping.");
        }
    }

    // The 2-D cells, fanned like convert_cells(simplexify).
    for (std::size_t f = 0; f < flat.size(); ++f) {
        const std::int64_t* p = flat_ids.data() + flat[f].mBegin;
        const std::size_t k = flat[f].mCount;
        const std::int64_t this_facet = facet + static_cast<std::int64_t>(f);
        for (std::size_t j = 1; j + 1 < k; ++j) {
            const std::array<std::int64_t, 3> tri{p[0], p[j], p[j + 1]};
            if (tri[0] == tri[1] || tri[1] == tri[2] || tri[0] == tri[2])
                continue;
            out.mTriVertices.push_back(tri);
            out.mTriFacet.push_back(this_facet);
            out.mTriCell.push_back(flat[f].mCell);
        }
    }
    return out;
}

GltfNodes gltf_assign_nodes(const Mesh& rMesh, std::size_t TotalCells, bool ByRegion) {
    GltfNodes out;
    out.mCellNode.assign(TotalCells, 0);
    std::vector<std::size_t> regions;
    for (std::size_t i = 0; i < rMesh.NumRegions(); ++i) {
        const meshioplusplus::Region& r = rMesh.Region(i);
        if (r.mKind == RegionKind::Cell && r.NumEntries() > 0)
            regions.push_back(i);
    }
    if (!ByRegion || regions.empty()) {
        out.mNames = {"mesh"};
        return out;
    }

    std::vector<std::int32_t> region_node(regions.size());
    for (std::size_t r = 0; r < regions.size(); ++r) {
        const std::string& name = rMesh.Region(regions[r]).mName;
        auto it = std::find(out.mNames.begin(), out.mNames.end(), name);
        if (it == out.mNames.end()) {
            out.mNames.push_back(name);
            it = out.mNames.end() - 1;
        }
        region_node[r] = static_cast<std::int32_t>(it - out.mNames.begin());
    }

    std::vector<std::int32_t> best(TotalCells, -1);
    std::vector<std::size_t> best_size(TotalCells, 0);
    std::vector<std::uint8_t> members(TotalCells, 0);
    for (std::size_t r = 0; r < regions.size(); ++r) {
        const meshioplusplus::Region& reg = rMesh.Region(regions[r]);
        const std::size_t size = reg.NumEntries();
        const Int64View entries(reg.mEntries);
        for (std::size_t e = 0; e < size; ++e) {
            const std::int64_t g = entries[e];
            if (g < 0 || static_cast<std::size_t>(g) >= TotalCells)
                continue;
            const std::size_t gi = static_cast<std::size_t>(g);
            if (members[gi] < 255)
                ++members[gi];
            if (best[gi] < 0 || size < best_size[gi]) {
                best[gi] = static_cast<std::int32_t>(r);
                best_size[gi] = size;
            }
        }
    }
    std::int64_t overlapping = 0;
    bool any_unassigned = false;
    for (std::size_t g = 0; g < TotalCells; ++g) {
        if (members[g] > 1)
            ++overlapping;
        if (best[g] < 0)
            any_unassigned = true;
    }
    if (any_unassigned)
        out.mNames.emplace_back("unassigned");
    for (std::size_t g = 0; g < TotalCells; ++g)
        out.mCellNode[g] = best[g] < 0 ? static_cast<std::int32_t>(out.mNames.size() - 1)
                                       : region_node[static_cast<std::size_t>(best[g])];
    if (overlapping > 0) {
        log::debug("gltf: {} cell(s) belong to more than one region; each goes to the smallest.",
                   overlapping);
        provenance_note("regions-overlap",
                        std::to_string(overlapping) +
                            " cell(s) are in more than one region and were exported "
                            "under the smallest");
    }
    return out;
}

std::string gltf_attr_name(const std::string& rName, std::vector<std::string>& rTaken) {
    std::string base = "_";
    for (const char raw_char : rName) {
        unsigned char c = static_cast<unsigned char>(raw_char);
        if (c >= 'a' && c <= 'z')
            c = static_cast<unsigned char>(c - 'a' + 'A');
        const bool ok = (c >= 'A' && c <= 'Z') || (c >= '0' && c <= '9') || c == '_';
        base += ok ? static_cast<char>(c) : '_';
    }
    std::string attr = base;
    for (int suffix = 2; std::find(rTaken.begin(), rTaken.end(), attr) != rTaken.end(); ++suffix)
        attr = base + "_" + std::to_string(suffix);
    rTaken.push_back(attr);
    return attr;
}

std::string glb_container(const std::string& rJson, const std::string& rBin) {
    const std::uint64_t json_size = (rJson.size() + 3) / 4 * 4;
    const std::uint64_t bin_size = (rBin.size() + 3) / 4 * 4;
    const std::uint64_t total = 12ull + 8ull + json_size + (bin_size == 0 ? 0ull : 8ull + bin_size);
    if (total > std::numeric_limits<std::uint32_t>::max())
        throw WriteError("meshio++: gltf: the file is larger than a GLB can hold (4 GiB)");
    std::string out;
    out.reserve(static_cast<std::size_t>(total));
    detail::append_le<std::uint32_t>(out, 0x46546C67u);
    detail::append_le<std::uint32_t>(out, 2u);
    detail::append_le(out, static_cast<std::uint32_t>(total));
    detail::append_le(out, static_cast<std::uint32_t>(json_size));
    detail::append_le<std::uint32_t>(out, 0x4E4F534Au);
    out += rJson;
    out.append(static_cast<std::size_t>(json_size - rJson.size()), ' ');
    if (bin_size > 0) {
        detail::append_le(out, static_cast<std::uint32_t>(bin_size));
        detail::append_le<std::uint32_t>(out, 0x004E4942u);
        out += rBin;
        out.append(static_cast<std::size_t>(bin_size - rBin.size()), '\0');
    }
    return out;
}

}  // namespace meshioplusplus::detail
