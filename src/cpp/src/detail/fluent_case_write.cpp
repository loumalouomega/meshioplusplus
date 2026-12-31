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
#include <filesystem>
#include <iterator>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <system_error>
#include <unordered_map>
#include <utility>
#include <vector>

// Project includes
#include "fluent_case.hpp"
#include "typed_view.hpp"
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/cell_index.hpp"
#include "meshioplusplus/detail/face_mesh.hpp"
#include "meshioplusplus/detail/provenance.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/region.hpp"

namespace meshioplusplus {
namespace detail {

namespace {

// One face of the written mesh: its nodes (0-based) wound so Fluent reads the
// right cells on either side, and the compact ids of those cells (-1: none).
struct FlcFace {
    std::vector<std::int64_t> mNodes;
    std::int64_t mC0 = -1;
    std::int64_t mC1 = -1;
};

struct FlcZone {
    std::int64_t mId = 0;
    std::string mType;                  // fluid, interior, wall
    std::vector<std::int64_t> mGlobal;  // the mesh cells it stands for (for its name)
    int mDim = 0;                       // their dimension
    std::vector<std::size_t> mMembers;  // compact cells or faces, in order
};

// Fluent element types of the cell zones (12) and the corners a cell keeps.
int flc_element_type(const std::string& rType) {
    if (rType.rfind("triangle", 0) == 0)
        return 1;
    if (rType.rfind("tetra", 0) == 0)
        return 2;
    if (rType.rfind("quad", 0) == 0)
        return 3;
    if (rType.rfind("hexahedron", 0) == 0)
        return 4;
    if (rType.rfind("pyramid", 0) == 0)
        return 5;
    if (rType.rfind("wedge", 0) == 0)
        return 6;
    return 7;  // polyhedral (3-D) or polygonal (2-D): defined by its faces
}

bool flc_is_linear(const std::string& rType) {
    static const char* const kLinear[] = {"triangle", "tetra", "quad",    "hexahedron",
                                          "pyramid",  "wedge", "polygon", "line"};
    for (const char* t : kLinear)
        if (rType == t)
            return true;
    return rType.rfind("polygon", 0) == 0 || rType.rfind("polyhedron", 0) == 0;
}

// The corner ring of a 2-D cell (a surface facet in 3-D, a cell in 2-D).
std::vector<std::int64_t> flc_ring(const Mesh::CellView& rBlock, std::size_t Cell) {
    std::vector<std::int64_t> ring;
    if (rBlock.IsRagged()) {
        const std::int64_t* p = rBlock.Row(Cell);
        ring.assign(p, p + rBlock.RowSize(Cell));
        return ring;
    }
    const std::string& t = rBlock.Type();
    const std::size_t npc = rBlock.NodesPerCell();
    std::size_t corners = npc;
    if (t.rfind("triangle", 0) == 0)
        corners = 3;
    else if (t.rfind("quad", 0) == 0)
        corners = 4;
    else if (t.rfind("line", 0) == 0)
        corners = 2;
    const NDArray& conn = rBlock.Conn();
    for (std::size_t k = 0; k < corners && k < npc; ++k)
        ring.push_back(read_int(conn, Cell * npc + k));
    return ring;
}

int flc_dimension(const Mesh::CellView& rBlock) {
    if (rBlock.IsPolyhedron())
        return 3;
    if (rBlock.IsRagged() || rBlock.Type().rfind("polygon", 0) == 0)
        return 2;
    return cell_type_dimension(cell_type_from_name(rBlock.Type()));
}

// A Fluent zone name: no blanks or parentheses.
std::string flc_name(std::string rName) {
    for (char& c : rName)
        if (c == ' ' || c == '\t' || c == '(' || c == ')' || c == '"')
            c = '_';
    return rName.empty() ? std::string("zone") : rName;
}

// The type `field_data` gives a zone the reader named, or an empty string.
std::string flc_stated_type(const Mesh& rMesh, const std::string& rName) {
    const std::string key = kFluentZoneType + rName;
    if (!rMesh.HasFieldData(key))
        return {};
    const NDArray& a = rMesh.FieldData(key);
    std::string out;
    for (std::size_t i = 0; i < a.Size(); ++i)
        out += static_cast<char>(read_int(a, i));
    return out;
}

// The codes of the boundary types that need nothing but their faces: a periodic
// boundary needs its pairs, and a fan or a porous jump lies between two cells.
std::int64_t flc_boundary_code(const std::string& rType) {
    static const std::map<std::string, std::int64_t> codes = {{"wall", 3},
                                                              {"pressure-inlet", 4},
                                                              {"inlet-vent", 4},
                                                              {"intake-fan", 4},
                                                              {"pressure-outlet", 5},
                                                              {"exhaust-fan", 5},
                                                              {"outlet-vent", 5},
                                                              {"symmetry", 7},
                                                              {"pressure-far-field", 9},
                                                              {"velocity-inlet", 10},
                                                              {"mass-flow-inlet", 20},
                                                              {"interface", 24},
                                                              {"outflow", 36},
                                                              {"axis", 37}};
    const auto it = codes.find(rType);
    return it == codes.end() ? 0 : it->second;
}

}  // namespace

FluentOut fluent_case_of(const Mesh& rMesh) {
    const std::size_t npoints = rMesh.NumPoints();
    const NDArray& points = rMesh.Points();
    const DoubleView point_values(points);
    const std::size_t pdim = rMesh.PointDim();
    if (pdim != 2 && pdim != 3)
        throw WriteError("Fluent: can only write points of dimension 2 or 3");

    // The cells are the blocks of the mesh's highest dimension (2 or 3); the
    // blocks one dimension lower name boundary zones; anything else is dropped.
    int dim = 0;
    for (const auto cb : rMesh.CellRange())
        dim = std::max(dim, flc_dimension(cb));
    if (dim < 2)
        throw WriteError("Fluent: the mesh has no 2-D or 3-D cells");
    if (dim == 3 && pdim != 3)
        throw WriteError("Fluent: 3-D cells need 3-D points");
    // A 2-D Fluent mesh lies in the xy plane: z is dropped only when it is 0.
    if (dim == 2 && pdim == 3)
        for (std::size_t i = 0; i < npoints; ++i)
            if (point_values[i * 3 + 2] != 0.0)
                throw WriteError("Fluent: a 2-D mesh must lie in the z = 0 plane (point " +
                                 std::to_string(i) +
                                 " has z != 0); Fluent has no 3-D surface meshes");
    const std::vector<std::int64_t> bases = block_bases(rMesh);
    const bool has_zone = rMesh.HasCellData("ansys:zone");
    // One view per block of `ansys:zone`, made on first use.
    std::vector<std::optional<Int64View>> zone_views(rMesh.NumCellBlocks());
    auto zone_value = [&](std::size_t Block, std::size_t Cell, std::int64_t& rOut) {
        if (!has_zone)
            return false;
        const NDArray& z = rMesh.CellData("ansys:zone", Block);
        if (Cell >= z.Size())
            return false;
        if (!zone_views[Block])
            zone_views[Block].emplace(z);
        rOut = (*zone_views[Block])[Cell];
        return rOut > 0;
    };

    // ---- faces and cells ----------------------------------------------------
    std::vector<FlcFace> faces;
    std::vector<std::int64_t> cell_to_global;  // compact cell -> global cell
    std::vector<std::size_t> cell_block;       // compact cell -> block
    std::vector<std::size_t> surface_blocks;   // blocks of dimension dim - 1
    std::size_t dropped_blocks = 0, quadratic = 0;
    if (dim == 3) {
        const GlobalFaces g = build_global_faces(rMesh);
        if (g.mNumUnorientable != 0)
            log::warn(
                "Fluent: {} cell(s) are not closed, orientable solids; their faces are "
                "written as found",
                g.mNumUnorientable);
        if (g.mNumNonManifold != 0)
            log::warn("Fluent: {} face(s) are shared by more than two cells", g.mNumNonManifold);
        cell_to_global = g.mCellToGlobal;
        cell_block.resize(g.NumCells());
        for (std::size_t c = 0; c < g.NumCells(); ++c)
            cell_block[c] = static_cast<std::size_t>(
                std::upper_bound(bases.begin(), bases.end(), g.mCellToGlobal[c]) - bases.begin() -
                1);
        faces.resize(g.NumFaces());
        for (std::size_t f = 0; f < g.NumFaces(); ++f) {
            // Stored outward from the owner; Fluent's normal points into c0.
            const std::int64_t* ring = g.Face(f);
            faces[f].mNodes.assign(std::make_reverse_iterator(ring + g.FaceSize(f)),
                                   std::make_reverse_iterator(ring));
            faces[f].mC0 = g.mOwner[f];
            faces[f].mC1 = g.mNeighbour[f];
        }
        for (std::size_t b : g.mNonCellBlocks)
            (flc_dimension(rMesh.Cells(b)) == 2 ? surface_blocks.push_back(b)
                                                : void(++dropped_blocks));
    } else {
        // Each 2-D cell counter-clockwise (in x-y); an edge a -> b of its ring
        // has it on the left, where Fluent puts c0.
        std::map<std::pair<std::int64_t, std::int64_t>, std::size_t> edge_of;
        for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
            const auto cb = rMesh.Cells(b);
            const int d = flc_dimension(cb);
            if (d != 2) {
                (d == 1 ? surface_blocks.push_back(b) : void(++dropped_blocks));
                continue;
            }
            for (std::size_t i = 0; i < cb.NumCells(); ++i) {
                std::vector<std::int64_t> ring = flc_ring(cb, i);
                double area = 0.0;
                for (std::size_t k = 0; k < ring.size(); ++k) {
                    const std::size_t p = static_cast<std::size_t>(ring[k]);
                    const std::size_t q = static_cast<std::size_t>(ring[(k + 1) % ring.size()]);
                    area += point_values[p * pdim] * point_values[q * pdim + 1] -
                            point_values[q * pdim] * point_values[p * pdim + 1];
                }
                if (area < 0.0)
                    std::reverse(ring.begin(), ring.end());
                const std::int64_t cell = static_cast<std::int64_t>(cell_to_global.size());
                cell_to_global.push_back(bases[b] + static_cast<std::int64_t>(i));
                cell_block.push_back(b);
                for (std::size_t k = 0; k < ring.size(); ++k) {
                    const std::int64_t a = ring[k], e = ring[(k + 1) % ring.size()];
                    const auto key = std::minmax(a, e);
                    const auto it = edge_of.find(key);
                    if (it == edge_of.end()) {
                        edge_of.emplace(key, faces.size());
                        faces.push_back({{a, e}, cell, -1});
                    } else if (faces[it->second].mC1 < 0) {
                        faces[it->second].mC1 = cell;
                    }
                }
            }
        }
    }
    if (cell_to_global.empty())
        throw WriteError("Fluent: the mesh has no cells Fluent can hold");
    if (dropped_blocks != 0)
        log::warn("Fluent: {} cell block(s) of other dimensions are not written", dropped_blocks);
    for (std::size_t b : std::set<std::size_t>(cell_block.begin(), cell_block.end()))
        quadratic += flc_is_linear(rMesh.Cells(b).Type()) ? 0U : 1U;
    if (quadratic != 0)
        log::warn("Fluent: cells are linear; the mid-side nodes of {} block(s) are not used",
                  quadratic);

    // ---- zones ---------------------------------------------------------------
    // ansys:zone values are kept as zone ids (the reader writes them); a block
    // without one, the interior faces, the leftover boundary faces and the
    // nodes get fresh ids.
    std::set<std::int64_t> used;
    std::vector<std::int64_t> cell_zone_id(cell_to_global.size(), 0);
    for (std::size_t c = 0; c < cell_to_global.size(); ++c) {
        std::int64_t z = 0;
        if (zone_value(cell_block[c],
                       static_cast<std::size_t>(cell_to_global[c] - bases[cell_block[c]]), z)) {
            cell_zone_id[c] = z;
            used.insert(z);
        }
    }
    const std::set<std::int64_t> cell_ids_used = used;
    std::map<std::pair<std::size_t, std::size_t>, std::int64_t> surface_explicit;  // (block, cell)
    for (std::size_t b : surface_blocks) {
        const auto cb = rMesh.Cells(b);
        for (std::size_t i = 0; i < cb.NumCells(); ++i) {
            std::int64_t z = 0;
            if (zone_value(b, i, z) && cell_ids_used.count(z) == 0) {
                surface_explicit[{b, i}] = z;
                used.insert(z);
            }
        }
    }
    std::int64_t next = used.empty() ? 1 : *used.rbegin() + 1;
    auto fresh = [&]() {
        while (used.count(next))
            ++next;
        used.insert(next);
        return next++;
    };
    std::map<std::size_t, std::int64_t> block_zone;  // a block without ansys:zone
    for (std::size_t c = 0; c < cell_to_global.size(); ++c)
        if (cell_zone_id[c] == 0) {
            auto it = block_zone.find(cell_block[c]);
            if (it == block_zone.end())
                it = block_zone.emplace(cell_block[c], fresh()).first;
            cell_zone_id[c] = it->second;
        }

    // Cell zones in first-seen order; Fluent numbers cells zone by zone.
    std::vector<FlcZone> cell_zones;
    std::map<std::int64_t, std::size_t> cell_zone_pos;
    for (std::size_t c = 0; c < cell_to_global.size(); ++c) {
        auto it = cell_zone_pos.find(cell_zone_id[c]);
        if (it == cell_zone_pos.end()) {
            it = cell_zone_pos.emplace(cell_zone_id[c], cell_zones.size()).first;
            cell_zones.push_back({cell_zone_id[c], "fluid", {}, dim, {}});
        }
        cell_zones[it->second].mMembers.push_back(c);
        cell_zones[it->second].mGlobal.push_back(cell_to_global[c]);
    }
    std::vector<std::int64_t> fluent_cell(cell_to_global.size(), 0);
    {
        std::int64_t id = 1;
        for (const FlcZone& z : cell_zones)
            for (std::size_t c : z.mMembers)
                fluent_cell[c] = id++;
    }

    // Boundary faces: the facet cell that matches one names its zone.
    std::vector<std::int64_t> face_zone(faces.size(), 0);
    std::vector<std::int64_t> face_cell(faces.size(), -1);
    std::vector<FlcZone> face_zones;
    face_zones.push_back({fresh(), "interior", {}, dim - 1, {}});
    std::map<std::int64_t, std::size_t> face_zone_pos;
    std::unordered_map<std::string, std::size_t> face_by_key;
    auto key_of = [](std::vector<std::int64_t> rIds) {
        std::sort(rIds.begin(), rIds.end());
        std::string k;
        for (std::int64_t v : rIds)
            k += std::to_string(v) + ",";
        return k;
    };
    for (std::size_t f = 0; f < faces.size(); ++f)
        if (faces[f].mC1 < 0)
            face_by_key.emplace(key_of(faces[f].mNodes), f);
    std::size_t unmatched = 0;
    for (std::size_t b : surface_blocks) {
        const auto cb = rMesh.Cells(b);
        std::int64_t block_id = 0;
        for (std::size_t i = 0; i < cb.NumCells(); ++i) {
            const auto it = face_by_key.find(key_of(flc_ring(cb, i)));
            if (it == face_by_key.end()) {
                ++unmatched;
                continue;
            }
            const std::size_t f = it->second;
            if (face_zone[f] != 0)
                continue;
            std::int64_t z = 0;
            const auto e = surface_explicit.find({b, i});
            if (e != surface_explicit.end()) {
                z = e->second;
            } else {
                if (block_id == 0)
                    block_id = fresh();
                z = block_id;
            }
            face_zone[f] = z;
            face_cell[f] = bases[b] + static_cast<std::int64_t>(i);
            auto pos = face_zone_pos.find(z);
            if (pos == face_zone_pos.end()) {
                pos = face_zone_pos.emplace(z, face_zones.size()).first;
                face_zones.push_back({z, "wall", {}, dim - 1, {}});
            }
            face_zones[pos->second].mGlobal.push_back(bases[b] + static_cast<std::int64_t>(i));
            face_zones[pos->second].mMembers.push_back(f);
        }
    }
    if (unmatched != 0)
        log::warn(
            "Fluent: {} facet cell(s) are not on the boundary of the cells and are not "
            "written",
            unmatched);
    std::int64_t default_wall = 0;
    for (std::size_t f = 0; f < faces.size(); ++f) {
        if (faces[f].mC1 >= 0) {
            face_zones[0].mMembers.push_back(f);
            continue;
        }
        if (face_zone[f] != 0)
            continue;
        if (default_wall == 0) {
            default_wall = fresh();
            face_zones.push_back({default_wall, "wall", {}, dim - 1, {}});
        }
        face_zones.back().mMembers.push_back(f);
    }
    const std::int64_t node_zone = fresh();

    // Zone names: a region the reader would have made (same tag and
    // dimension), else a region with exactly these cells, else type_<id>.
    auto zone_name = [&](const FlcZone& rZ) {
        std::vector<std::int64_t> want = rZ.mGlobal;
        std::sort(want.begin(), want.end());
        for (std::size_t r = 0; r < rMesh.NumRegions(); ++r) {
            const Region& reg = rMesh.Region(r);
            if (reg.mKind == RegionKind::Cell && reg.mTag == rZ.mId && reg.mDim == rZ.mDim)
                return flc_name(reg.mName);
        }
        if (!want.empty())
            for (std::size_t r = 0; r < rMesh.NumRegions(); ++r) {
                const Region& reg = rMesh.Region(r);
                if (reg.mKind != RegionKind::Cell || reg.NumEntries() != want.size())
                    continue;
                if (std::equal(want.begin(), want.end(), reg.Entries()))
                    return flc_name(reg.mName);
            }
        return rZ.mType + "_" + std::to_string(rZ.mId);
    };

    // ---- the case, in id order ---------------------------------------------------
    FluentOut out;
    out.mDim = dim;
    out.mNodeZone = node_zone;
    for (const FlcZone& z : cell_zones) {
        const std::string name = zone_name(z);
        const bool solid = flc_stated_type(rMesh, name) == "solid";
        const auto first = static_cast<std::int64_t>(out.mCells.size()) + 1;
        for (std::size_t c : z.mMembers) {
            out.mCells.push_back(cell_to_global[c]);
            out.mCellTypes.push_back(flc_element_type(rMesh.Cells(cell_block[c]).Type()));
        }
        out.mCellZones.push_back({z.mId, solid ? "solid" : "fluid", name, 1, first,
                                  static_cast<std::int64_t>(out.mCells.size())});
    }
    out.mFaces.reserve(faces.size());
    for (const FlcZone& z : face_zones) {
        if (z.mMembers.empty())
            continue;
        const std::string name = zone_name(z);
        std::string type = z.mType;
        std::int64_t code = kFluentInterior;
        if (type == "wall") {
            code = 3;
            const std::string stated = flc_stated_type(rMesh, name);
            if (const std::int64_t known = flc_boundary_code(stated)) {
                type = stated;
                code = known;
            }
        }
        const auto first = static_cast<std::int64_t>(out.mFaces.size()) + 1;
        for (std::size_t f : z.mMembers) {
            const FlcFace& face = faces[f];
            out.mFaces.push_back(
                {std::move(faces[f].mNodes), fluent_cell[static_cast<std::size_t>(face.mC0)],
                 face.mC1 < 0 ? 0 : fluent_cell[static_cast<std::size_t>(face.mC1)], face_cell[f]});
        }
        out.mFaceZones.push_back(
            {z.mId, type, name, code, first, static_cast<std::int64_t>(out.mFaces.size())});
    }
    return out;
}

int FluentOut::ElementType(const FluentOutZone& rZone) const {
    const auto first = mCellTypes.begin() + (rZone.mFirst - 1);
    const auto last = mCellTypes.begin() + rZone.mLast;
    return std::all_of(first, last, [&](int t) { return t == *first; }) ? *first : 0;
}

int FluentOut::FaceType(const FluentOutZone& rZone) const {
    std::size_t least = mFaces[static_cast<std::size_t>(rZone.mFirst - 1)].mNodes.size();
    std::size_t most = least;
    for (std::int64_t f = rZone.mFirst; f <= rZone.mLast; ++f) {
        const std::size_t n = mFaces[static_cast<std::size_t>(f - 1)].mNodes.size();
        least = std::min(least, n);
        most = std::max(most, n);
    }
    if (most > 4)
        return 5;
    return least == most && least >= 2 ? static_cast<int>(least) : 0;
}

std::vector<std::string> fluent_out_names(const Mesh& rMesh) {
    std::vector<std::string> out = rMesh.CellDataNames();
    out.erase(std::remove(out.begin(), out.end(), "ansys:zone"), out.end());
    return out;
}

void fluent_out_report(const Mesh& rMesh, bool Data, const std::vector<std::string>& rUnknown,
                       const std::string& rWhy) {
    bool dropped = rMesh.NumPointData() != 0 || !rUnknown.empty() ||
                   (!Data && !fluent_out_names(rMesh).empty());
    for (const std::string& name : rMesh.FieldDataNames())
        dropped = dropped || name.rfind(kFluentZoneType, 0) != 0;
    if (dropped)
        provenance_note("data-dropped", Data ? "a Fluent data file holds the values of cells"
                                             : "a Fluent mesh file holds no data arrays");
    if (rUnknown.empty())
        return;
    std::string list;
    for (const std::string& name : rUnknown)
        list += (list.empty() ? "" : ", ") + name;
    log::warn("Fluent: {}; not written: {}", rWhy, list);
}

void fluent_out_stale(const std::string& rData) {
    std::error_code ec;
    if (!rData.empty() && std::filesystem::is_regular_file(rData, ec))
        log::warn("Fluent: {} is from an earlier case, and is read with the one written now",
                  rData);
}

FluentOutField fluent_out_field(const Mesh& rMesh, const FluentOut& rOut,
                                const std::string& rName) {
    FluentOutField out;
    std::vector<double> flat;
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const NDArray& a = rMesh.CellData(rName, b);
        const std::size_t rows = rMesh.Cells(b).NumCells();
        if (rows != 0)
            out.mWidth = std::max<std::size_t>(a.Size() / rows, 1);
        out.mSingle = out.mSingle && a.Dtype() == DType::Float32;
        const DoubleView values(a);
        for (std::size_t i = 0; i < a.Size(); ++i)
            flat.push_back(values[i]);
    }
    const std::size_t w = out.mWidth;
    auto take = [&](std::vector<double>& rTo, std::int64_t Cell) {
        const std::size_t at = static_cast<std::size_t>(Cell) * w;
        for (std::size_t k = 0; k < w; ++k)
            rTo.push_back(Cell < 0 || at + k >= flat.size()
                              ? std::numeric_limits<double>::quiet_NaN()
                              : flat[at + k]);
    };
    for (std::int64_t c : rOut.mCells)
        take(out.mCells, c);
    for (const FluentOutFace& f : rOut.mFaces)
        take(out.mFaces, f.mCell);
    return out;
}

bool FluentOutField::Holds(const std::vector<double>& rValues, const FluentOutZone& rZone) const {
    const auto from = static_cast<std::size_t>(rZone.mFirst - 1) * mWidth;
    const auto to = static_cast<std::size_t>(rZone.mLast) * mWidth;
    return std::any_of(rValues.begin() + static_cast<std::ptrdiff_t>(from),
                       rValues.begin() + static_cast<std::ptrdiff_t>(to),
                       [](double v) { return !std::isnan(v); });
}

std::string fluent_data_beside(const std::string& rCase, const std::string& rSuffix) {
    const std::string cas = ".cas" + rSuffix;
    if (rCase.size() <= cas.size() ||
        rCase.compare(rCase.size() - cas.size(), cas.size(), cas) != 0)
        return {};
    return rCase.substr(0, rCase.size() - cas.size()) + ".dat" + rSuffix;
}

}  // namespace detail
}  // namespace meshioplusplus
