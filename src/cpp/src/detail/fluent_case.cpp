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
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <map>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

// Project includes
#include "fluent_case.hpp"
#include "../formats/face_cells_common.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/region.hpp"

namespace meshioplusplus {
namespace detail {

Mesh build_fluent_mesh(FluentCase&& rCase, FluentIds& rIds) {
    const std::size_t npoints = rCase.mPoints.Shape()[0], nd = rCase.mPoints.Shape()[1];
    const std::int64_t base = rCase.mBase;
    const auto& cell_zones = rCase.mCellZones;
    const auto& faces = rCase.mFaces;
    auto& parents = rCase.mParents;
    const double* pp = rCase.mPoints.As<double>();
    face_cells::P3 p3(npoints, {0.0, 0.0, 0.0});
    for (std::size_t i = 0; i < npoints; ++i)
        for (std::size_t c = 0; c < std::min<std::size_t>(nd, 3); ++c)
            p3[i][c] = pp[i * nd + c];
    for (const auto& z : cell_zones)
        rIds.mCellZones.insert(z.mZone);

    Mesh mesh;
    mesh.AssignPoints(std::move(rCase.mPoints));

    std::map<std::int64_t, std::int64_t> zone_of;  // cell id -> zone, ascending
    for (const auto& z : cell_zones)
        for (std::size_t k = 0, n = fluent_id_span(z.mFirst, z.mLast); k < n; ++k) {
            const auto id = static_cast<std::int64_t>(static_cast<std::uint64_t>(z.mFirst) + k);
            if (z.mType == kFluentInactive)
                parents.insert(id);
            else if (parents.count(id) == 0)
                zone_of[id] = z.mZone;
        }
    if (cell_zones.empty())
        for (const auto& f : faces)
            for (std::int64_t c : {f.mC0, f.mC1})
                if (c && parents.count(c) == 0)
                    zone_of.emplace(c, 0);
    auto live = [&](std::int64_t c) { return zone_of.count(c) > 0; };

    // The smaller faces a cell drops for the refined face it keeps.
    const auto& tree = rCase.mTree;
    std::unordered_map<std::int64_t, std::unordered_set<std::int64_t>> kept;
    if (!tree.empty())
        for (const auto& f : faces) {
            const auto it = tree.find(f.mId);
            if (it == tree.end())
                continue;
            for (std::int64_t c : {f.mC0, f.mC1})
                if (live(c) && rCase.mPolyhedra.count(c) == 0)
                    kept[c].insert(it->second.begin(), it->second.end());
        }
    auto refined = [&](const FluentFace& rFace) {
        return rFace.mBc == kFluentRefined || (!tree.empty() && tree.count(rFace.mId) > 0);
    };

    // Outward faces (3-D) or directed edges (2-D) per cell, in file order.
    std::unordered_map<std::int64_t, std::vector<face_cells::Face>> per_cell;
    for (const auto& f : faces) {
        face_cells::Face g(f.mNodes.size());
        for (std::size_t i = 0; i < g.size(); ++i) {
            g[i] = fluent_offset(f.mNodes[i], base);
            if (g[i] < 0 || static_cast<std::size_t>(g[i]) >= npoints)
                throw ReadError("Fluent: a face names a node outside the node zones");
        }
        const bool parent = refined(f);
        auto takes = [&](std::int64_t Cell) {
            if (!live(Cell))
                return false;
            const auto it = kept.empty() ? kept.end() : kept.find(Cell);
            return it == kept.end() ? !parent : it->second.count(f.mId) == 0;
        };
        if (takes(f.mC1))
            per_cell[f.mC1].push_back(g);
        if (takes(f.mC0))
            per_cell[f.mC0].emplace_back(g.rbegin(), g.rend());
    }

    // (zone, type) buckets in first-seen order.
    struct Bucket {
        std::int64_t mZone;
        std::string mType;
        std::vector<face_cells::Face> mConn;
        // Polyhedra as the CSR triple the mesh backends store.
        std::vector<std::int64_t> mFlat;
        std::vector<std::int64_t> mRows{0};
        std::vector<std::int64_t> mFaces{0};
        std::vector<std::int64_t> mIds;  // the Fluent cell (or face) id of each row
    };
    std::vector<Bucket> volume, surface;
    auto bucket = [](std::vector<Bucket>& rList, std::int64_t Zone,
                     const std::string& rType) -> Bucket& {
        for (auto& b : rList)
            if (b.mZone == Zone && b.mType == rType)
                return b;
        rList.push_back({Zone, rType, {}, {}, {0}, {0}, {}});
        return rList.back();
    };
    auto face_type_name = [](std::size_t N, bool Surface) -> std::string {
        if (N == 2 && Surface)
            return "line";
        if (N == 3)
            return "triangle";
        if (N == 4)
            return "quad";
        return "polygon" + std::to_string(N);
    };

    std::size_t skipped = 0;
    for (const auto& [cid, zone] : zone_of) {
        auto it = per_cell.find(cid);
        if (it == per_cell.end() || it->second.empty()) {
            ++skipped;
            continue;
        }
        const auto& cf = it->second;
        if (rCase.mDim == 2) {
            std::vector<std::array<std::int64_t, 2>> edges;
            for (const auto& f : cf)
                if (!f.empty())
                    edges.push_back({f.front(), f.back()});
            face_cells::Face ring = face_cells::polygon_from_edges(edges, p3);
            if (ring.empty()) {
                ++skipped;
                continue;
            }
            Bucket& b = bucket(volume, zone, face_type_name(ring.size(), false));
            b.mConn.push_back(ring);
            b.mIds.push_back(cid);
            continue;
        }
        auto [type, conn] = face_cells::reconstruct_cell(cf, p3);
        if (type == "polyhedron") {
            const std::string key =
                "polyhedron" + std::to_string(face_cells::unique_node_count(cf));
            Bucket& poly = bucket(volume, zone, key);
            for (const auto& face : cf) {
                poly.mFlat.insert(poly.mFlat.end(), face.begin(), face.end());
                poly.mRows.push_back(static_cast<std::int64_t>(poly.mFlat.size()));
            }
            poly.mFaces.push_back(static_cast<std::int64_t>(poly.mRows.size() - 1));
            poly.mIds.push_back(cid);
        } else if (conn.empty()) {
            ++skipped;
        } else {
            Bucket& b = bucket(volume, zone, type);
            b.mConn.push_back(std::move(conn));
            b.mIds.push_back(cid);
        }
    }
    if (skipped)
        log::warn("Fluent: {} cell(s) with no usable faces skipped", skipped);

    for (const auto& f : faces) {
        if (f.mBc == kFluentInterior && live(f.mC0) && live(f.mC1))
            continue;
        if (refined(f) || parents.count(f.mC0) > 0 || parents.count(f.mC1) > 0)
            continue;
        face_cells::Face g(f.mNodes.size());
        for (std::size_t i = 0; i < g.size(); ++i) {
            g[i] = fluent_offset(f.mNodes[i], base);
            if (g[i] < 0 || static_cast<std::size_t>(g[i]) >= npoints)
                throw ReadError("Fluent: a face names a node outside the node zones");
        }
        // Outward from the domain: the normal points into c0.
        if (live(f.mC0) && !live(f.mC1))
            std::reverse(g.begin(), g.end());
        Bucket& b = bucket(surface, f.mZone, face_type_name(g.size(), true));
        b.mConn.push_back(std::move(g));
        b.mIds.push_back(f.mId);
    }

    std::vector<NDArray> zone_data;
    // (zone, dim) -> global cell ids, first-seen order
    std::vector<std::pair<std::pair<std::int64_t, int>, std::vector<std::int64_t>>> regions;
    std::int64_t offset = 0;
    for (auto* pGroup : {&volume, &surface}) {
        const int cdim = static_cast<int>(pGroup == &volume ? rCase.mDim : rCase.mDim - 1);
        for (auto& b : *pGroup) {
            std::size_t n;
            if (b.mType.rfind("polyhedron", 0) == 0) {
                n = b.mFaces.size() - 1;
                mesh.AddPolyhedronBlock(b.mType, std::move(b.mFlat), std::move(b.mRows),
                                        std::move(b.mFaces));
            } else {
                n = b.mConn.size();
                const std::size_t k = n ? b.mConn[0].size() : 0;
                NDArray conn(DType::Int64, {n, k});
                std::int64_t* c = conn.As<std::int64_t>();
                for (std::size_t r = 0; r < n; ++r)
                    std::copy(b.mConn[r].begin(), b.mConn[r].end(), c + r * k);
                mesh.AddCellBlock(b.mType, std::move(conn));
            }
            rIds.mIds.push_back(std::move(b.mIds));
            rIds.mVolume.push_back(pGroup == &volume);
            NDArray z(DType::Int64, {n});
            std::fill(z.As<std::int64_t>(), z.As<std::int64_t>() + n, b.mZone);
            zone_data.push_back(std::move(z));
            auto key = std::make_pair(b.mZone, cdim);
            auto rit = std::find_if(regions.begin(), regions.end(),
                                    [&](const auto& r) { return r.first == key; });
            if (rit == regions.end()) {
                regions.push_back({key, {}});
                rit = regions.end() - 1;
            }
            for (std::size_t r = 0; r < n; ++r)
                rit->second.push_back(offset + static_cast<std::int64_t>(r));
            offset += static_cast<std::int64_t>(n);
        }
    }
    if (!zone_data.empty())
        mesh.AddCellData("ansys:zone", std::move(zone_data));
    for (auto& [key, ids] : regions) {
        auto nit = rCase.mNames.find(key.first);
        const std::string name =
            nit != rCase.mNames.end() ? nit->second : "zone_" + std::to_string(key.first);
        NDArray e(DType::Int64, {ids.size()});
        std::copy(ids.begin(), ids.end(), e.As<std::int64_t>());
        mesh.AddRegion(Region(name, RegionKind::Cell, key.second, key.first, std::move(e)));
    }
    // Zone types (section 39/45), by zone name.
    for (const auto& [name, type] : rCase.mZoneTypes) {
        NDArray t(DType::UInt8, {type.size()});
        std::memcpy(t.Data(), type.data(), type.size());
        mesh.AddFieldData("fluent:zone_type:" + name, std::move(t));
    }
    return mesh;
}

void add_fluent_fields(Mesh& rMesh, const FluentIds& rIds,
                       const std::map<std::string, FluentField>& rFields) {
    for (const auto& [name, f] : rFields) {
        std::vector<NDArray> blocks;
        for (std::size_t b = 0; b < rIds.mIds.size(); ++b) {
            const auto& ids = rIds.mIds[b];
            NDArray a(DType::Float64, f.mWidth == 1
                                          ? std::vector<std::size_t>{ids.size()}
                                          : std::vector<std::size_t>{ids.size(), f.mWidth});
            double* ap = a.As<double>();
            std::fill(ap, ap + a.Size(), std::nan(""));
            const auto& ranges = rIds.mVolume[b] ? f.mCell : f.mFace;
            for (std::size_t r = 0; r < ids.size(); ++r) {
                const std::int64_t id = ids[r];
                const auto hit = std::find_if(ranges.rbegin(), ranges.rend(), [&](const auto& rR) {
                    return id >= rR.mFirst && id <= rR.mLast;
                });
                if (hit == ranges.rend())
                    continue;
                const std::size_t row = fluent_id_span(hit->mFirst, id) - 1;
                std::copy_n(
                    f.mValues.begin() + static_cast<std::ptrdiff_t>(hit->mOffset + row * f.mWidth),
                    f.mWidth, ap + r * f.mWidth);
            }
            blocks.push_back(std::move(a));
        }
        if (!blocks.empty())
            rMesh.AddCellData(name, std::move(blocks));
    }
}

}  // namespace detail
}  // namespace meshioplusplus
