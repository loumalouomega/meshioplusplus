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
#include <charconv>
#include <bit>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <deque>
#include <memory>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>
#include <optional>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/formats/openfoam.hpp"
#include "meshioplusplus/detail/cell_faces.hpp"
#include "meshioplusplus/detail/cell_index.hpp"
#include "meshioplusplus/detail/compressed_input.hpp"
#include "meshioplusplus/detail/face_mesh.hpp"
#include "meshioplusplus/detail/fast_number.hpp"
#include "meshioplusplus/detail/file_source.hpp"
#include "meshioplusplus/detail/ragged_csr.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/detail/provenance.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/parallel.hpp"
#include "meshioplusplus/region.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "face_cells_common.hpp"
#include "../detail/gzip_deflate.hpp"
#include "../detail/row_writer.hpp"
#include "../detail/text_cursor.hpp"
#include "../detail/typed_view.hpp"
#include "../detail/ghost_names.hpp"
#include "../detail/text_utils.hpp"

#include "openfoam_internal.hpp"

namespace fs = std::filesystem;

namespace meshioplusplus {

using namespace detail::openfoam_detail;
using face_cells::unique_node_count;

Mesh read_openfoam(const std::string& rPathIn, OpenFoamInfo& rInfo) {
    return read_openfoam(rPathIn, ReadOptions{}, rInfo);
}

Mesh read_openfoam(const std::string& rPathIn, const ReadOptions& rOptions, OpenFoamInfo& rInfo) {
    // resolve polyMesh directory
    fs::path path(rPathIn);
    fs::path poly;
    if (path.extension() == ".foam") {
        fs::path c = path.parent_path() / "constant" / "polyMesh";
        if (fs::exists(c))
            poly = c;
    }
    if (poly.empty() && path.filename() == "polyMesh" && fs::is_directory(path))
        poly = path;
    if (poly.empty()) {
        for (const fs::path& c : {path / "constant" / "polyMesh", path / "polyMesh"}) {
            if (fs::exists(c)) {
                poly = c;
                break;
            }
        }
    }
    // Multi-region case (v11.4.0, roadmap §1 tier B2): no single
    // `constant/polyMesh`, but `<case>/constant/<region>/polyMesh` per
    // region. `case_root` is the case directory regardless of which of the
    // three `rPathIn` forms was given.
    fs::path case_root = path.extension() == ".foam" ? path.parent_path() : path;
    if (poly.empty() && !rInfo.mRegion.empty()) {
        const fs::path c = case_root / "constant" / rInfo.mRegion / "polyMesh";
        if (fs::exists(c))
            poly = c;
        else
            throw ReadError(detail::format_compat("OpenFOAM: region '{}' has no {}", rInfo.mRegion,
                                                  c.string()));
    }
    if (poly.empty()) {
        // Regions are the `constant/<name>/polyMesh` directories; `regionProperties` (the solver's
        // region families) is not needed to find them.
        std::vector<std::string> regions;
        std::error_code ec;
        for (const auto& entry : fs::directory_iterator(case_root / "constant", ec)) {
            if (entry.is_directory() && fs::exists(entry.path() / "polyMesh"))
                regions.push_back(entry.path().filename().string());
        }
        if (!regions.empty() || foam_file_exists(case_root / "constant" / "regionProperties")) {
            if (regions.empty()) {
                // regionProperties without region directories: name the regions it lists
                try {
                    for (const OpenFoamRegionGroup& group :
                         read_openfoam_region_properties(case_root.string()))
                        regions.insert(regions.end(), group.mRegions.begin(), group.mRegions.end());
                } catch (const ReadError&) {  // NOLINT(bugprone-empty-catch): optional file absent
                    // Optional companion file missing or unreadable; fall through.
                }
            }
            std::sort(regions.begin(), regions.end());
            std::string joined;
            for (std::size_t i = 0; i < regions.size(); ++i)
                joined += (i ? ", " : "") + regions[i];
            throw ReadError(detail::format_compat(
                "'{}' is a multi-region case; set OpenFoamInfo::mRegion to one of: {}", rPathIn,
                joined));
        }
    }

    // Decomposed case (v11.4.0, roadmap §1 tier B2): no single
    // `constant/polyMesh` and no `<region>` selected, but `processorN`
    // directories (or a collated `processors<N>/` directory, roadmap 2.3.5.4)
    // each carrying their own `constant/polyMesh`.
    bool decomposed = false;
    std::vector<std::size_t> proc_ids;
    CollatedCase collated;
    if (poly.empty()) {
        proc_ids = foam_processor_ids(case_root);
        if (proc_ids.empty()) {
            fs::path collated_dir;
            std::size_t n_procs = 0;
            if (foam_collated_dir(case_root, collated_dir, n_procs)) {
                collated = CollatedCase(collated_dir, n_procs);
                case_root = collated.mRoot;
                proc_ids.resize(n_procs);
                for (std::size_t i = 0; i < n_procs; ++i)
                    proc_ids[i] = i;
            }
        }
        decomposed = !proc_ids.empty();
        if (decomposed)
            poly = case_root;  // for the "Reading polyMesh from" log line below only
    }
    if (poly.empty())
        throw ReadError(detail::format_compat(
            "Could not locate polyMesh from '{}'. Expected <case>/constant/polyMesh/.", rPathIn));
    log::info("Reading polyMesh from {}", poly.string());

    RawPolyMesh raw;
    if (decomposed) {
        log::info("OpenFOAM: reconstructing {} from {} processor director{}", case_root.string(),
                  proc_ids.size(), proc_ids.size() == 1 ? "y" : "ies");
        raw = reconstruct_decomposed(case_root, proc_ids);
    } else {
        raw = read_raw_polymesh(poly);
    }
    P3 points = std::move(raw.mPoints);
    FlatFaces faces = std::move(raw.mFaces);
    std::vector<std::int64_t> owner = std::move(raw.mOwner);
    std::vector<std::int64_t> neighbour = std::move(raw.mNeighbour);
    std::vector<Patch> boundary = std::move(raw.mBoundary);
    const std::vector<std::int64_t> raw_face_of_global = std::move(raw.mFaceOfGlobal);

    std::int64_t owner_max = -1, neigh_max = -1;
    for (std::int64_t v : owner)
        owner_max = std::max(owner_max, v);
    for (std::int64_t v : neighbour)
        neigh_max = std::max(neigh_max, v);
    std::int64_t n_cells = owner.empty() ? 0 : std::max(owner_max, neigh_max) + 1;
    log::info("{} points, {} faces, {} cells, {} patches", points.size(), faces.NumFaces(), n_cells,
              boundary.size());

    // cell -> face ids
    // Flat (two-pass) rows: count the incident faces per cell, prefix-sum,
    // then scatter the face ids in the order the nested vectors held them
    // (owner pass first, then neighbour pass, each in ascending face id).
    std::vector<std::size_t> cell_face_start(static_cast<std::size_t>(n_cells) + 1, 0);
    for (const auto o : owner)
        ++cell_face_start[static_cast<std::size_t>(o) + 1];
    for (const auto nb : neighbour)
        if (nb >= 0)
            ++cell_face_start[static_cast<std::size_t>(nb) + 1];
    for (std::size_t c = 0; c < static_cast<std::size_t>(n_cells); ++c)
        cell_face_start[c + 1] += cell_face_start[c];
    std::vector<std::int64_t> cell_face_ids(cell_face_start.back());
    {
        std::vector<std::size_t> fill(cell_face_start.begin(), cell_face_start.end() - 1);
        for (std::size_t fid = 0; fid < owner.size(); ++fid)
            cell_face_ids[fill[static_cast<std::size_t>(owner[fid])]++] =
                static_cast<std::int64_t>(fid);
        for (std::size_t fid = 0; fid < neighbour.size(); ++fid)
            if (neighbour[fid] >= 0)
                cell_face_ids[fill[static_cast<std::size_t>(neighbour[fid])]++] =
                    static_cast<std::int64_t>(fid);
    }

    // reconstruct volume cells
    std::vector<std::string> vol_order;
    std::map<std::string, std::pair<std::size_t, std::vector<std::int64_t>>> vol_buckets;
    // polyhedra grouped by unique node count -> "polyhedron<N>"
    std::vector<std::string> poly_order;
    std::map<std::string, std::vector<std::vector<Face>>> poly_buckets;

    // Per-cell geometric reconstruction is the expensive part and every cell
    // only reads faces/owner/points -> compute all cells in parallel into a
    // pre-sized result array, then do the (ordered) bucket grouping
    // sequentially.
    struct CellResult {
        std::string mType;  // "" = degenerate (skipped)
        std::array<std::int64_t, 8> mConn{};
        std::uint8_t mConnLen = 0;
        std::vector<Face> mFaces;  // oriented faces, polyhedra only
    };
    std::vector<CellResult> results(static_cast<std::size_t>(n_cells));
    parallel_for(static_cast<std::size_t>(n_cells), [&](std::size_t cs) {
        const std::int64_t cid = static_cast<std::int64_t>(cs);
        const std::size_t f_begin = cell_face_start[cs];
        const std::size_t f_end = cell_face_start[cs + 1];
        const std::size_t nf = f_end - f_begin;
        thread_local std::vector<std::int64_t> scratch_nodes;
        thread_local std::vector<std::size_t> scratch_off;
        thread_local std::vector<std::span<const std::int64_t>> scratch_spans;
        scratch_nodes.clear();
        scratch_off.clear();
        scratch_off.push_back(0);
        for (std::size_t k = f_begin; k < f_end; ++k) {
            const std::int64_t fid = cell_face_ids[k];
            const auto src = faces.Face(static_cast<std::size_t>(fid));
            if (owner[static_cast<std::size_t>(fid)] != cid) {
                scratch_nodes.insert(scratch_nodes.end(), src.rbegin(), src.rend());
            } else {
                scratch_nodes.insert(scratch_nodes.end(), src.begin(), src.end());
            }
            scratch_off.push_back(scratch_nodes.size());
        }
        scratch_spans.resize(nf);
        for (std::size_t i = 0; i < nf; ++i)
            scratch_spans[i] = std::span<const std::int64_t>(scratch_nodes.data() + scratch_off[i],
                                                             scratch_off[i + 1] - scratch_off[i]);
        CellResult& cr = results[cs];
        face_cells::reconstruct_cell_inline(scratch_spans.data(), nf, points, cr.mConn, cr.mConnLen,
                                            cr.mType);
        if (cr.mType == "polyhedron") {
            cr.mFaces.resize(nf);
            for (std::size_t i = 0; i < nf; ++i)
                cr.mFaces[i].assign(scratch_spans[i].begin(), scratch_spans[i].end());
        } else if (cr.mConnLen == 0) {
            cr.mType.clear();  // degenerate topology
        }
    });

    // Original OpenFOAM cell id -> (is_poly, bucket key, row within that
    // bucket), captured as cells are bucketed so zone regions can later
    // recover each cell's position in the final Mesh (see `orig_cell_to_global`
    // below). `row == npos` marks a skipped (degenerate) cell.
    constexpr std::size_t npos = static_cast<std::size_t>(-1);
    std::vector<std::tuple<bool, std::string, std::size_t>> placement(
        static_cast<std::size_t>(n_cells),
        std::tuple<bool, std::string, std::size_t>{false, "", npos});

    std::size_t n_skipped = 0;
    std::size_t n_polyhedra = 0;
    for (std::size_t cid = 0; cid < results.size(); ++cid) {
        auto& res = results[cid];
        if (res.mType == "polyhedron") {
            std::size_t nn = unique_node_count(res.mFaces);
            std::string key = "polyhedron" + std::to_string(nn);
            if (!poly_buckets.count(key))
                poly_order.push_back(key);
            placement[cid] = {true, key, poly_buckets[key].size()};
            poly_buckets[key].push_back(std::move(res.mFaces));
            ++n_polyhedra;
        } else if (res.mType.empty()) {
            ++n_skipped;
        } else {
            auto& bucket = vol_buckets[res.mType];
            if (bucket.first == 0) {
                vol_order.push_back(res.mType);
                bucket.first = res.mConnLen;
            }
            const std::size_t row_idx = bucket.second.size() / bucket.first;
            placement[cid] = {false, res.mType, row_idx};
            bucket.second.insert(bucket.second.end(), res.mConn.begin(),
                                 res.mConn.begin() + res.mConnLen);
        }
    }
    if (n_skipped > 0)
        log::warn("{} cell(s) skipped (degenerate topology).", n_skipped);
    if (n_polyhedra > 0)
        log::info("{} general polyhedron cell(s) found.", n_polyhedra);

    // Block index of each bucket in the order blocks are about to be added
    // (volume types first, in `vol_order`, then polyhedron buckets in
    // `poly_order`) -- the boundary 2D blocks added further down come after
    // both, so this table stays valid for `detail::block_bases` once those
    // volume/polyhedron blocks are on the mesh.
    std::unordered_map<std::string, std::size_t> vol_block_index, poly_block_index;
    for (std::size_t k = 0; k < vol_order.size(); ++k)
        vol_block_index[vol_order[k]] = k;
    for (std::size_t k = 0; k < poly_order.size(); ++k)
        poly_block_index[poly_order[k]] = vol_order.size() + k;

    Mesh mesh;
    std::size_t npts = points.size();
    {
        NDArray pts(DType::Float64, {npts, 3});
        double* pdst = pts.As<double>();
        parallel_for(npts, [&](std::size_t i) {
            for (std::size_t j = 0; j < 3; ++j)
                pdst[i * 3 + j] = points[i][j];
        });
        mesh.AssignPoints(std::move(pts));
    }

    std::vector<NDArray> cell_tags;  // one per block, in final block order

    // rectangular volume blocks
    for (const std::string& t : vol_order) {
        const auto& [k, flat] = vol_buckets[t];
        const std::size_t nc = k ? flat.size() / k : 0;
        NDArray data(DType::Int64, {nc, k});
        if (!flat.empty())
            std::memcpy(data.Data(), flat.data(), flat.size() * sizeof(std::int64_t));
        mesh.AddCellBlock(t, std::move(data));
        cell_tags.emplace_back(DType::Int64, std::vector<std::size_t>{nc});  // zeros
    }
    // ragged polyhedron blocks
    for (const std::string& key : poly_order) {
        // Flattened once into the CSR the mesh stores (no per-face copy).
        auto& bucket = poly_buckets[key];
        const std::size_t nc = bucket.size();
        std::vector<std::int64_t> flat, row_offsets, face_offsets;
        detail::csr_from_cells(bucket, flat, row_offsets, face_offsets);
        decltype(poly_buckets)::mapped_type().swap(bucket);
        mesh.AddPolyhedronBlock(key, std::move(flat), std::move(row_offsets),
                                std::move(face_offsets));
        cell_tags.emplace_back(DType::Int64, std::vector<std::size_t>{nc});  // zeros
    }

    // Original OpenFOAM cell id -> global (block-major) cell index, used by
    // both the zones-as-regions block below and time-directory field
    // attachment further down. `detail::block_bases(mesh)` only needs to be
    // right for the blocks added so far (volume + polyhedron); boundary (2D)
    // blocks are always appended after, so their prefix sums never change
    // what is computed here.
    std::vector<std::int64_t> orig_cell_to_global(static_cast<std::size_t>(n_cells), -1);
    {
        const std::vector<std::int64_t> bases = detail::block_bases(mesh);
        for (std::size_t cid = 0; cid < placement.size(); ++cid) {
            const auto& [is_poly, key, row] = placement[cid];
            if (row == npos)
                continue;
            const std::size_t block = is_poly ? poly_block_index.at(key) : vol_block_index.at(key);
            orig_cell_to_global[cid] =
                detail::block_row_to_global(bases, block, static_cast<std::int64_t>(row));
        }
    }

    // ---- zones as named regions (cellZones/faceZones/pointZones) ----
    {
        // Local facet index of face `fid` within its owner cell `cid`,
        // matching the order `AddPolyhedronBlock`/`AddCellBlock` end up
        // storing: for a polyhedron, that is simply `fid`'s position in
        // the cell's row of `cell_face_ids` (the same order the per-cell reconstruction loop
        // above walked to build `oriented`, and that `AddPolyhedronBlock`
        // preserves verbatim); a named type's reconstruction instead rewinds
        // into `cell_faces.hpp`'s canonical per-type order, so the position
        // is recovered by matching each canonical face's corner *set*
        // against `fid`'s -- orientation- and start-point-independent.
        auto local_facet = [&](std::size_t cid, std::int64_t fid) -> int {
            const auto& [is_poly, key, row] = placement[cid];
            if (row == npos)
                return -1;
            if (is_poly) {
                const std::size_t first = cell_face_start[cid];
                const std::size_t count = cell_face_start[cid + 1] - first;
                for (std::size_t k = 0; k < count; ++k)
                    if (cell_face_ids[first + k] == fid)
                        return static_cast<int>(k);
                return -1;
            }
            const auto& [npc, flat] = vol_buckets.at(key);
            const std::int64_t* conn = flat.data() + row * npc;
            const auto& facedefs = detail::cell_faces(cell_type_from_name(key));
            const auto fnodes = faces.Face(static_cast<std::size_t>(fid));
            std::array<std::int64_t, 8> target_buf{};
            std::vector<std::int64_t> target_heap;
            std::int64_t* target = target_buf.data();
            if (fnodes.size() > target_buf.size()) {
                target_heap.resize(fnodes.size());
                target = target_heap.data();
            }
            std::copy(fnodes.begin(), fnodes.end(), target);
            std::sort(target, target + fnodes.size());
            const std::size_t nt =
                static_cast<std::size_t>(std::unique(target, target + fnodes.size()) - target);
            for (std::size_t k = 0; k < facedefs.size(); ++k) {
                const std::size_t nc = static_cast<std::size_t>(facedefs[k].mNumCorners);
                std::array<std::int64_t, 8> cand{};
                for (std::size_t c = 0; c < nc; ++c)
                    cand[c] = conn[facedefs[k].mNodes[c]];
                std::sort(cand.begin(), cand.begin() + static_cast<std::ptrdiff_t>(nc));
                const std::size_t ncand = static_cast<std::size_t>(
                    std::unique(cand.begin(), cand.begin() + static_cast<std::ptrdiff_t>(nc)) -
                    cand.begin());
                if (ncand == nt &&
                    std::equal(cand.begin(), cand.begin() + static_cast<std::ptrdiff_t>(ncand),
                               target))
                    return static_cast<int>(k);
            }
            return -1;
        };

        // Zones, and topoSets as zones named `set:<name>`. A decomposed case keeps them per
        // processor, in processor-local ids.
        auto read_zones = [&](const char* pFile, const char* pKey) {
            if (!decomposed)
                return foam_read_zones(poly, pFile, pKey);
            const std::string file = pFile;
            return foam_read_decomposed_zones(case_root, proc_ids, pFile, pKey,
                                              file == "cellZones"    ? "cellProcAddressing"
                                              : file == "pointZones" ? "pointProcAddressing"
                                                                     : "faceProcAddressing",
                                              file == "faceZones" ? &raw_face_of_global : nullptr);
        };

        const std::vector<Zone> cell_zones = read_zones("cellZones", "cellLabels");
        const std::vector<Zone> point_zones = read_zones("pointZones", "pointLabels");
        const std::vector<Zone> face_zones = read_zones("faceZones", "faceLabels");

        for (const Zone& z : cell_zones) {
            std::size_t n_dropped = 0;
            std::vector<std::int64_t> entries;
            entries.reserve(z.mIds.size());
            for (std::int64_t cid : z.mIds) {
                if (cid < 0 || cid >= n_cells ||
                    orig_cell_to_global[static_cast<std::size_t>(cid)] < 0) {
                    ++n_dropped;
                    continue;
                }
                entries.push_back(orig_cell_to_global[static_cast<std::size_t>(cid)]);
            }
            if (n_dropped > 0)
                log::warn("OpenFOAM: cellZone '{}' drops {} entr{} (degenerate cell)", z.mName,
                          n_dropped, n_dropped == 1 ? "y" : "ies");
            NDArray arr = NDArray::Uninit(DType::Int64, {entries.size()});
            std::copy(entries.begin(), entries.end(), arr.As<std::int64_t>());
            mesh.AddRegion(Region(z.mName, RegionKind::Cell, std::move(arr)));
        }

        for (const Zone& z : point_zones) {
            std::vector<std::int64_t> entries;
            entries.reserve(z.mIds.size());
            for (std::int64_t pid : z.mIds)
                if (pid >= 0 && static_cast<std::size_t>(pid) < npts)
                    entries.push_back(pid);
            NDArray arr = NDArray::Uninit(DType::Int64, {entries.size()});
            std::copy(entries.begin(), entries.end(), arr.As<std::int64_t>());
            mesh.AddRegion(Region(z.mName, RegionKind::Point, std::move(arr)));
        }

        for (const Zone& z : face_zones) {
            std::size_t n_dropped = 0;
            std::vector<std::int64_t> pairs;
            pairs.reserve(z.mIds.size() * 2);
            for (std::size_t k = 0; k < z.mIds.size(); ++k) {
                const std::int64_t fid = z.mIds[k];
                if (fid < 0 || static_cast<std::size_t>(fid) >= faces.NumFaces()) {
                    ++n_dropped;
                    continue;
                }
                // A flipped face's normal leaves its neighbour cell, so that cell names it.
                const bool flipped = k < z.mFlip.size() && z.mFlip[k] != 0 &&
                                     static_cast<std::size_t>(fid) < neighbour.size() &&
                                     neighbour[static_cast<std::size_t>(fid)] >= 0;
                const std::int64_t cid = flipped ? neighbour[static_cast<std::size_t>(fid)]
                                                 : owner[static_cast<std::size_t>(fid)];
                const std::int64_t global = orig_cell_to_global[static_cast<std::size_t>(cid)];
                const int facet = local_facet(static_cast<std::size_t>(cid), fid);
                if (global < 0 || facet < 0) {
                    ++n_dropped;
                    continue;
                }
                pairs.push_back(global);
                pairs.push_back(facet);
            }
            if (n_dropped > 0)
                log::warn("OpenFOAM: faceZone '{}' drops {} entr{} (degenerate owner cell)",
                          z.mName, n_dropped, n_dropped == 1 ? "y" : "ies");
            NDArray arr = NDArray::Uninit(DType::Int64, {pairs.size() / 2, 2});
            std::copy(pairs.begin(), pairs.end(), arr.As<std::int64_t>());
            mesh.AddRegion(Region(z.mName, RegionKind::Side, std::move(arr)));
        }
    }

    // boundary cells grouped by size, with patch family tags
    std::map<int, std::vector<Face>> bysize;  // 3 -> triangles, 4 -> quads
    std::map<int, std::vector<std::int64_t>> tagsize;
    std::vector<Face> poly_faces;
    std::vector<std::int64_t> poly_tags;
    // Where each boundary-file face went: its vertex count (which names its block) and its row
    // in that block, so a field's per-patch values can be attached to the right cell.
    struct BoundaryFaceDest {
        std::size_t mSize = 0;
        // Not `npos`: MSVC rejects a local class whose initializer names a local of the
        // enclosing function (C2672 on `std::construct_at`).
        std::size_t mRow = static_cast<std::size_t>(-1);
    };
    std::vector<std::vector<BoundaryFaceDest>> patch_dest(boundary.size());
    std::map<std::size_t, std::size_t> dest_rows;  // vertex count -> rows handed out so far
    for (std::size_t pidx = 0; pidx < boundary.size(); ++pidx) {
        std::int64_t fam = -(static_cast<std::int64_t>(pidx) + 1);
        rInfo.mCellTags[fam] = {boundary[pidx].mName};
        if (!boundary[pidx].mType.empty())
            rInfo.mPatchTypes[fam] = boundary[pidx].mType;
        if (boundary[pidx].mNFaces > 0)
            patch_dest[pidx].resize(
                std::min(static_cast<std::size_t>(boundary[pidx].mNFaces), faces.NumFaces()));
        for (std::int64_t fid = boundary[pidx].mStartFace;
             fid < boundary[pidx].mStartFace + boundary[pidx].mNFaces; ++fid) {
            if (fid < 0 || static_cast<std::size_t>(fid) >= faces.NumFaces())
                continue;
            const auto f = faces.Face(static_cast<std::size_t>(fid));
            const auto offset = static_cast<std::size_t>(fid - boundary[pidx].mStartFace);
            if (offset < patch_dest[pidx].size())
                patch_dest[pidx][offset] = {f.size(), dest_rows[f.size()]++};
            if (f.size() == 3) {
                bysize[3].emplace_back(f.begin(), f.end());
                tagsize[3].push_back(fam);
            } else if (f.size() == 4) {
                bysize[4].emplace_back(f.begin(), f.end());
                tagsize[4].push_back(fam);
            } else {
                poly_faces.emplace_back(f.begin(), f.end());
                poly_tags.push_back(fam);
            }
        }
    }
    auto add_boundary_block = [&](const std::string& type, const std::vector<Face>& rows,
                                  const std::vector<std::int64_t>& tags) {
        std::size_t nc = rows.size();
        std::size_t k = nc ? rows[0].size() : 0;
        NDArray data(DType::Int64, {nc, k});
        NDArray tag(DType::Int64, {nc});
        std::int64_t* dp = data.As<std::int64_t>();
        std::int64_t* tp = tag.As<std::int64_t>();
        parallel_for(nc, [&](std::size_t r) {
            for (std::size_t c = 0; c < k; ++c)
                dp[r * k + c] = rows[r][c];
            tp[r] = tags[r];
        });
        mesh.AddCellBlock(type, std::move(data));
        cell_tags.push_back(std::move(tag));
    };
    if (!bysize[3].empty())
        add_boundary_block("triangle", bysize[3], tagsize[3]);
    if (!bysize[4].empty())
        add_boundary_block("quad", bysize[4], tagsize[4]);
    if (!poly_faces.empty()) {
        // group boundary polygons by vertex count -> polygon<N>
        std::map<std::size_t, std::vector<Face>> by_n;
        std::map<std::size_t, std::vector<std::int64_t>> tag_n;
        for (std::size_t i = 0; i < poly_faces.size(); ++i) {
            by_n[poly_faces[i].size()].push_back(poly_faces[i]);
            tag_n[poly_faces[i].size()].push_back(poly_tags[i]);
        }
        for (auto& kv : by_n)
            add_boundary_block("polygon" + std::to_string(kv.first), kv.second, tag_n[kv.first]);
    }

    // Each patch is also a `cell` region of its boundary cells, which is how another format
    // gets to keep its name. An empty patch stays as an empty region; `defaultFaces` is
    // OpenFOAM's name for the faces no patch was given, so it is none.
    {
        const std::vector<std::int64_t> bases = detail::block_bases(mesh);
        std::vector<std::vector<std::int64_t>> members(boundary.size());
        for (std::size_t b = vol_order.size() + poly_order.size(); b < cell_tags.size(); ++b) {
            const std::int64_t* fam = cell_tags[b].As<std::int64_t>();
            for (std::size_t r = 0; r < cell_tags[b].Size(); ++r)
                members[static_cast<std::size_t>(-fam[r] - 1)].push_back(
                    detail::block_row_to_global(bases, b, static_cast<std::int64_t>(r)));
        }
        for (std::size_t pidx = 0; pidx < boundary.size(); ++pidx) {
            if (boundary[pidx].mName == "defaultFaces")
                continue;
            NDArray arr = NDArray::Uninit(DType::Int64, {members[pidx].size()});
            std::copy(members[pidx].begin(), members[pidx].end(), arr.As<std::int64_t>());
            mesh.AddRegion(Region(boundary[pidx].mName, RegionKind::Cell, 2, -1, std::move(arr)));
        }
    }

    if (!cell_tags.empty())
        mesh.AddCellData("cell_tags", std::move(cell_tags));

    // Boundary-face block of each vertex count, and each patch by name (first wins).
    std::map<std::size_t, std::size_t> size_block;
    for (std::size_t b = vol_order.size() + poly_order.size(); b < mesh.NumCellBlocks(); ++b) {
        const std::string type(mesh.Cells(b).Type());
        size_block[type == "triangle" ? 3
                   : type == "quad"
                       ? 4
                       : static_cast<std::size_t>(std::strtoll(type.c_str() + 7, nullptr, 10))] = b;
    }
    std::unordered_map<std::string, std::size_t> patch_by_name;
    for (std::size_t pidx = 0; pidx < boundary.size(); ++pidx)
        patch_by_name.emplace(boundary[pidx].mName, pidx);

    // ---- time-directory fields (v11.4.0, roadmap §1 tier B2) ----
    if (rOptions.WantsAnyData()) {
        // A decomposed case lists its times under the first processor; a region's fields live
        // in `<time>/<region>/`.
        const fs::path time_root =
            decomposed ? case_root / ("processor" + std::to_string(proc_ids.front())) : case_root;
        const std::string time_region = decomposed ? std::string() : rInfo.mRegion;
        const std::vector<FoamTimeDir> time_dirs = foam_time_dirs(time_root, time_region);
        if (!time_dirs.empty()) {
            const std::size_t step = rOptions.ResolveTimeStep(time_dirs.size());
            const fs::path time_dir = time_region.empty()
                                          ? time_root / time_dirs[step].mName
                                          : time_root / time_dirs[step].mName / time_region;
            for (const std::string& field_name : foam_field_files(time_dir)) {
                if (!rOptions.WantsArray(field_name))
                    continue;
                const fs::path field_path = time_dir / field_name;
                const std::string cls = foam_field_file_class(field_path);
                const FoamFieldClass fc = foam_field_class(cls);
                if (!fc.mSupported) {
                    log::warn(
                        "OpenFOAM: field '{}' has class '{}', which has no point/cell home; "
                        "skipped",
                        field_name, cls.empty() ? "?" : cls);
                    continue;
                }
                const FoamField values =
                    decomposed ? foam_read_decomposed_field(
                                     case_root, proc_ids, time_dirs[step].mName, field_name,
                                     fc.mComponents, fc.mIsPoint,
                                     fc.mIsPoint ? static_cast<std::int64_t>(npts) : n_cells)
                               : foam_read_internal_field(field_path, fc.mComponents);
                const std::size_t ncomp = static_cast<std::size_t>(fc.mComponents);
                // A value list shorter than its declared count (a line that
                // gave too few numbers, a truncated file) is refused here, not
                // read past: the checks below compare the declared count only.
                if (values.mUniform
                        ? values.mFlat.size() < ncomp
                        : values.mFlat.size() != static_cast<std::size_t>(values.mCount) * ncomp) {
                    log::warn(
                        "OpenFOAM: field '{}' holds {} number(s), which does not match its "
                        "declaration; skipped",
                        field_name, values.mFlat.size());
                    continue;
                }

                if (fc.mIsPoint) {
                    if (!values.mUniform && static_cast<std::size_t>(values.mCount) != npts) {
                        log::warn(
                            "OpenFOAM: field '{}' has {} value(s), expected {} point(s); skipped",
                            field_name, values.mCount, npts);
                        continue;
                    }
                    NDArray arr = NDArray::Uninit(DType::Float64,
                                                  {npts, static_cast<std::size_t>(fc.mComponents)});
                    double* dst = arr.As<double>();
                    if (values.mUniform) {
                        for (std::size_t i = 0; i < npts; ++i)
                            for (int c = 0; c < fc.mComponents; ++c)
                                dst[i * static_cast<std::size_t>(fc.mComponents) +
                                    static_cast<std::size_t>(c)] =
                                    values.mFlat[static_cast<std::size_t>(c)];
                    } else {
                        std::copy(values.mFlat.begin(), values.mFlat.end(), dst);
                    }
                    mesh.AddPointData(field_name, std::move(arr));
                    continue;
                }

                if (!values.mUniform && values.mCount != n_cells) {
                    log::warn("OpenFOAM: field '{}' has {} value(s), expected {} cell(s); skipped",
                              field_name, values.mCount, n_cells);
                    continue;
                }
                std::vector<NDArray> blocks(mesh.NumCellBlocks());
                for (std::size_t b = 0; b < mesh.NumCellBlocks(); ++b) {
                    NDArray arr = NDArray::Uninit(
                        DType::Float64,
                        {mesh.Cells(b).NumCells(), static_cast<std::size_t>(fc.mComponents)});
                    double* dst = arr.As<double>();
                    std::fill(dst, dst + arr.Size(), std::numeric_limits<double>::quiet_NaN());
                    blocks[b] = std::move(arr);
                }
                for (std::size_t cid = 0; cid < placement.size(); ++cid) {
                    const auto& [is_poly, key, row] = placement[cid];
                    if (row == npos)
                        continue;
                    const std::size_t block =
                        is_poly ? poly_block_index.at(key) : vol_block_index.at(key);
                    double* dst = blocks[block].As<double>();
                    for (int c = 0; c < fc.mComponents; ++c)
                        dst[row * static_cast<std::size_t>(fc.mComponents) +
                            static_cast<std::size_t>(c)] =
                            values.mUniform
                                ? values.mFlat[static_cast<std::size_t>(c)]
                                : values.mFlat[cid * static_cast<std::size_t>(fc.mComponents) +
                                               static_cast<std::size_t>(c)];
                }

                // Boundary-face blocks: the `value` of each patch's `boundaryField` entry (a patch
                // without one, or a processor patch, keeps the NaN). A decomposed case reads each
                // processor's copy of the patch face by face.
                auto set_face = [&](std::size_t pidx, std::size_t face, const FoamField& rValue,
                                    std::size_t index) {
                    const BoundaryFaceDest& d = patch_dest[pidx][face];
                    if (d.mRow == npos)
                        return;
                    double* dst = blocks[size_block.at(d.mSize)].As<double>();
                    for (std::size_t c = 0; c < ncomp; ++c)
                        dst[d.mRow * ncomp + c] =
                            rValue.mUniform ? rValue.mFlat[c] : rValue.mFlat[index * ncomp + c];
                };
                auto usable = [&](const FoamField& rValue) {
                    return rValue.mUniform ? rValue.mFlat.size() == ncomp
                                           : rValue.mFlat.size() ==
                                                 static_cast<std::size_t>(rValue.mCount) * ncomp;
                };
                if (!patch_dest.empty() && !size_block.empty()) {
                    if (!decomposed) {
                        for (const FoamPatchField& pf :
                             foam_read_boundary_field(field_path, fc.mComponents)) {
                            const auto it = patch_by_name.find(pf.mName);
                            if (it == patch_by_name.end() || pf.mValue.mFlat.empty() ||
                                !usable(pf.mValue))
                                continue;
                            const std::size_t pidx = it->second;
                            if (!pf.mValue.mUniform && pf.mValue.mCount != boundary[pidx].mNFaces) {
                                log::warn(
                                    "OpenFOAM: field '{}' patch '{}' has {} value(s), expected {} "
                                    "face(s); skipped",
                                    field_name, pf.mName, pf.mValue.mCount, boundary[pidx].mNFaces);
                                continue;
                            }
                            for (std::size_t j = 0; j < patch_dest[pidx].size(); ++j)
                                set_face(pidx, j, pf.mValue, j);
                        }
                    } else {
                        std::vector<std::vector<FoamPatchField>> per_proc(proc_ids.size());
                        for (std::size_t k = 0; k < proc_ids.size(); ++k) {
                            const fs::path file = case_root /
                                                  ("processor" + std::to_string(proc_ids[k])) /
                                                  time_dirs[step].mName / field_name;
                            if (foam_file_exists(file))
                                per_proc[k] = foam_read_boundary_field(file, fc.mComponents);
                        }
                        for (std::size_t pidx = 0;
                             pidx < boundary.size() && pidx < raw.mBoundarySource.size(); ++pidx) {
                            std::vector<const FoamPatchField*> local(proc_ids.size(), nullptr);
                            for (std::size_t k = 0; k < proc_ids.size(); ++k)
                                for (const FoamPatchField& pf : per_proc[k])
                                    if (pf.mName == boundary[pidx].mName && usable(pf.mValue) &&
                                        !pf.mValue.mFlat.empty()) {
                                        local[k] = &pf;
                                        break;
                                    }
                            const auto& sources = raw.mBoundarySource[pidx];
                            for (std::size_t j = 0;
                                 j < sources.size() && j < patch_dest[pidx].size(); ++j) {
                                const FoamPatchField* pf = local[sources[j].first];
                                const std::int64_t at = sources[j].second;
                                if (pf == nullptr || at < 0 ||
                                    (!pf->mValue.mUniform && at >= pf->mValue.mCount))
                                    continue;
                                set_face(pidx, j, pf->mValue, static_cast<std::size_t>(at));
                            }
                        }
                    }
                }
                mesh.AddCellData(field_name, std::move(blocks));
            }
        }
    }

    return mesh;
}

MeshMetadata read_openfoam_metadata(const std::string& rPathIn, const ReadOptions& rOptions) {
    const fs::path path(rPathIn);
    const fs::path case_root = path.extension() == ".foam" ? path.parent_path() : path;

    std::vector<double> times;
    const std::vector<std::size_t> procs = foam_processor_ids(case_root);
    const bool decomposed_case = !fs::exists(case_root / "constant" / "polyMesh") && !procs.empty();
    fs::path time_root =
        decomposed_case ? case_root / ("processor" + std::to_string(procs.front())) : case_root;
    if (!decomposed_case && !fs::exists(case_root / "constant" / "polyMesh")) {
        fs::path collated_dir;
        std::size_t n_procs = 0;
        if (foam_collated_dir(case_root, collated_dir, n_procs))
            time_root = collated_dir;
    }
    for (const FoamTimeDir& t : foam_time_dirs(time_root))
        times.push_back(t.mValue);

    OpenFoamInfo info;
    MeshMetadata meta = metadata_from_mesh(read_openfoam(rPathIn, rOptions, info));
    meta.mTimeValues = std::move(times);
    meta.mFellBackToFullRead = true;
    return meta;
}

// ==========================================================================
//                                  WRITER
// ==========================================================================

namespace {

std::vector<std::array<double, 3>> foam_cloud_cell_centres(const RawPolyMesh& rRaw) {
    const std::size_t nfaces = rRaw.mFaces.NumFaces();
    std::int64_t max_cell = -1;
    for (std::int64_t c : rRaw.mOwner)
        max_cell = std::max(max_cell, c);
    for (std::int64_t c : rRaw.mNeighbour)
        max_cell = std::max(max_cell, c);
    if (max_cell < 0)
        return {};
    const std::size_t ncells = static_cast<std::size_t>(max_cell + 1);

    std::vector<std::array<double, 3>> fc(nfaces, {0.0, 0.0, 0.0});
    std::vector<std::array<double, 3>> sf(nfaces, {0.0, 0.0, 0.0});
    for (std::size_t f = 0; f < nfaces; ++f) {
        const auto face = rRaw.mFaces.Face(f);
        const std::size_t nf = face.size();
        if (nf < 3)
            continue;
        std::array<double, 3> f_est{0.0, 0.0, 0.0};
        for (std::int64_t vi : face) {
            const auto& p = rRaw.mPoints[static_cast<std::size_t>(vi)];
            f_est[0] += p[0];
            f_est[1] += p[1];
            f_est[2] += p[2];
        }
        const double inv = 1.0 / static_cast<double>(nf);
        f_est[0] *= inv;
        f_est[1] *= inv;
        f_est[2] *= inv;

        std::array<double, 3> sum_sf{0.0, 0.0, 0.0};
        std::array<double, 3> sum_c{0.0, 0.0, 0.0};
        double sum_a = 0.0;
        for (std::size_t i = 0; i < nf; ++i) {
            const auto& p1 = rRaw.mPoints[static_cast<std::size_t>(face[i])];
            const auto& p2 = rRaw.mPoints[static_cast<std::size_t>(face[(i + 1) % nf])];
            const double ax = p1[0] - f_est[0], ay = p1[1] - f_est[1], az = p1[2] - f_est[2];
            const double bx = p2[0] - f_est[0], by = p2[1] - f_est[1], bz = p2[2] - f_est[2];
            const double cx = 0.5 * (ay * bz - az * by);
            const double cy = 0.5 * (az * bx - ax * bz);
            const double cz = 0.5 * (ax * by - ay * bx);
            const double area = std::sqrt(cx * cx + cy * cy + cz * cz);
            sum_sf[0] += cx;
            sum_sf[1] += cy;
            sum_sf[2] += cz;
            sum_a += area;
            const double tx = (f_est[0] + p1[0] + p2[0]) / 3.0;
            const double ty = (f_est[1] + p1[1] + p2[1]) / 3.0;
            const double tz = (f_est[2] + p1[2] + p2[2]) / 3.0;
            sum_c[0] += area * tx;
            sum_c[1] += area * ty;
            sum_c[2] += area * tz;
        }
        sf[f] = sum_sf;
        if (sum_a > 0.0) {
            fc[f] = {sum_c[0] / sum_a, sum_c[1] / sum_a, sum_c[2] / sum_a};
        } else {
            fc[f] = f_est;
        }
    }

    std::vector<std::array<double, 3>> c_est(ncells, {0.0, 0.0, 0.0});
    std::vector<std::size_t> c_cnt(ncells, 0);
    for (std::size_t f = 0; f < rRaw.mOwner.size(); ++f) {
        const std::size_t c = static_cast<std::size_t>(rRaw.mOwner[f]);
        for (int k = 0; k < 3; ++k)
            c_est[c][static_cast<std::size_t>(k)] += fc[f][static_cast<std::size_t>(k)];
        ++c_cnt[c];
    }
    for (std::size_t f = 0; f < rRaw.mNeighbour.size(); ++f) {
        if (rRaw.mNeighbour[f] < 0)
            continue;  // a boundary face, in a list padded to every face
        const std::size_t c = static_cast<std::size_t>(rRaw.mNeighbour[f]);
        for (int k = 0; k < 3; ++k)
            c_est[c][static_cast<std::size_t>(k)] += fc[f][static_cast<std::size_t>(k)];
        ++c_cnt[c];
    }
    for (std::size_t c = 0; c < ncells; ++c)
        if (c_cnt[c] > 0)
            for (int k = 0; k < 3; ++k)
                c_est[c][static_cast<std::size_t>(k)] /= static_cast<double>(c_cnt[c]);

    std::vector<std::array<double, 3>> cc(ncells, {0.0, 0.0, 0.0});
    std::vector<double> cvol(ncells, 0.0);
    auto accum = [&](std::size_t Cell, std::size_t FaceIdx, double Sign) {
        const double dx = fc[FaceIdx][0] - c_est[Cell][0];
        const double dy = fc[FaceIdx][1] - c_est[Cell][1];
        const double dz = fc[FaceIdx][2] - c_est[Cell][2];
        const double v =
            (Sign * (sf[FaceIdx][0] * dx + sf[FaceIdx][1] * dy + sf[FaceIdx][2] * dz)) / 3.0;
        cvol[Cell] += v;
        for (int k = 0; k < 3; ++k) {
            const double pk = 0.75 * fc[FaceIdx][static_cast<std::size_t>(k)] +
                              0.25 * c_est[Cell][static_cast<std::size_t>(k)];
            cc[Cell][static_cast<std::size_t>(k)] += v * pk;
        }
    };
    for (std::size_t f = 0; f < rRaw.mOwner.size(); ++f)
        accum(static_cast<std::size_t>(rRaw.mOwner[f]), f, 1.0);
    for (std::size_t f = 0; f < rRaw.mNeighbour.size(); ++f)
        if (rRaw.mNeighbour[f] >= 0)
            accum(static_cast<std::size_t>(rRaw.mNeighbour[f]), f, -1.0);
    for (std::size_t c = 0; c < ncells; ++c) {
        if (std::abs(cvol[c]) > 0.0) {
            for (int k = 0; k < 3; ++k)
                cc[c][static_cast<std::size_t>(k)] /= cvol[c];
        } else {
            cc[c] = c_est[c];
        }
    }
    return cc;
}

std::vector<std::array<double, 3>> foam_cloud_barycentric_to_cartesian(
    const fs::path& rCaseRoot, const std::vector<std::array<double, 4>>& rBary,
    const std::vector<std::int64_t>& rCelli, const std::vector<std::int64_t>& rTetFacei,
    const std::vector<std::int64_t>& rTetPti) {
    const std::size_t n = rBary.size();
    if (rCelli.size() != n || rTetFacei.size() != n || rTetPti.size() != n)
        throw ReadError("OpenFOAM: cloud barycentric arrays disagree in length");
    const fs::path poly = rCaseRoot / "constant" / "polyMesh";
    if (!foam_file_exists(poly / "points") || !foam_file_exists(poly / "faces") ||
        !foam_file_exists(poly / "owner"))
        throw ReadError(
            "OpenFOAM: barycentric cloud reconstruction requires constant/polyMesh "
            "(points, faces, owner)");
    const RawPolyMesh raw = read_raw_polymesh(poly);
    foam_check_polymesh(raw);
    const std::vector<std::array<double, 3>> cc = foam_cloud_cell_centres(raw);
    std::vector<std::int64_t> base_pts;
    if (foam_file_exists(poly / "tetBasePtIs"))
        base_pts = read_int_list(poly / "tetBasePtIs");

    std::vector<std::array<double, 3>> out(n);
    for (std::size_t i = 0; i < n; ++i) {
        const std::int64_t ci = rCelli[i];
        const std::int64_t fi = rTetFacei[i];
        const std::int64_t pi = rTetPti[i];
        if (ci < 0 || static_cast<std::size_t>(ci) >= cc.size())
            throw ReadError("OpenFOAM: cloud particle celli out of range");
        if (fi < 0 || static_cast<std::size_t>(fi) >= raw.mFaces.NumFaces())
            throw ReadError("OpenFOAM: cloud particle tetFacei out of range");
        const auto face = raw.mFaces.Face(static_cast<std::size_t>(fi));
        const std::size_t nf = face.size();
        if (nf < 3 || pi < 1 || static_cast<std::size_t>(pi) >= nf - 1)
            throw ReadError("OpenFOAM: cloud particle tetPti out of range");
        std::size_t base = 0;
        if (static_cast<std::size_t>(fi) < base_pts.size() &&
            base_pts[static_cast<std::size_t>(fi)] >= 0)
            base = static_cast<std::size_t>(base_pts[static_cast<std::size_t>(fi)]) % nf;
        const std::size_t i1 = base;
        const std::size_t i2 = (base + static_cast<std::size_t>(pi)) % nf;
        const std::size_t i3 = (base + static_cast<std::size_t>(pi) + 1) % nf;
        const bool is_owner = static_cast<std::size_t>(fi) < raw.mOwner.size() &&
                              raw.mOwner[static_cast<std::size_t>(fi)] == ci;
        const auto& v0 = cc[static_cast<std::size_t>(ci)];
        const auto& v1 = raw.mPoints[static_cast<std::size_t>(face[i1])];
        const auto& v2 = raw.mPoints[static_cast<std::size_t>(face[is_owner ? i2 : i3])];
        const auto& v3 = raw.mPoints[static_cast<std::size_t>(face[is_owner ? i3 : i2])];
        const auto& b = rBary[i];
        for (std::size_t k = 0; k < 3; ++k)
            out[i][k] = b[0] * v0[k] + b[1] * v1[k] + b[2] * v2[k] + b[3] * v3[k];
    }
    return out;
}

std::vector<std::array<double, 4>> foam_read_barycentric_field(const fs::path& rPath) {
    const FoamText source = read_whole(rPath.string());
    const std::string_view raw = source.View();
    const FoamFormat fmt = detect_format(raw);
    if (fmt.mBinary) {
        auto [n, start] = data_start(raw);
        if (n < 0)
            throw ReadError("OpenFOAM: negative barycentric coordinate count");
        const std::size_t count = static_cast<std::size_t>(n);
        const std::size_t sb = static_cast<std::size_t>(fmt.mScalarBytes);
        foam_check_binary_extent(raw, start, n, 4 * sb, "barycentric coordinates");
        std::vector<std::array<double, 4>> out(count);
        const char* p = raw.data() + start;
        for (std::size_t i = 0; i < count; ++i)
            for (std::size_t c = 0; c < 4; ++c) {
                const char* src = p + (i * 4 + c) * sb;
                out[i][c] = sb == 4 ? static_cast<double>(detail::load_le<float>(src))
                                    : detail::load_le<double>(src);
            }
        return out;
    }
    std::string body = strip_comments_and_header(raw);
    const std::size_t open = body.find('(');
    if (open == std::string::npos)
        throw ReadError("OpenFOAM: malformed barycentric coordinates file");
    const long long n = std::strtoll(body.substr(0, open).c_str(), nullptr, 10);
    if (n < 0)
        throw ReadError("OpenFOAM: negative barycentric coordinate count");
    std::vector<double> vals;
    detail::TextStream ts(std::string_view(body).substr(open + 1));
    std::string tok;
    while (ts >> tok) {
        for (char& ch : tok)
            if (ch == '(' || ch == ')')
                ch = ' ';
        detail::TextStream inner(tok);
        double v = 0.0;
        while (inner >> v)
            vals.push_back(v);
    }
    const std::size_t count = static_cast<std::size_t>(n);
    if (vals.size() < count * 4)
        throw ReadError("OpenFOAM: truncated barycentric coordinates file");
    std::vector<std::array<double, 4>> out(count);
    for (std::size_t i = 0; i < count; ++i)
        for (std::size_t c = 0; c < 4; ++c)
            out[i][c] = vals[i * 4 + c];
    return out;
}

/// The particles of a cloud's `positions` or `coordinates` file: Cartesian points, or
/// barycentric coordinates in a tetrahedron of the mesh (`mBary`, with the cell, the face and the
/// face's point that name it, the last two empty when the file does not carry them).
struct FoamCloudEntries {
    std::vector<std::array<double, 3>> mCartesian;
    std::vector<std::array<double, 4>> mBary;
    std::vector<std::int64_t> mCell, mTetFace, mTetPoint;
};

/// One binary particle list with @p Coords coordinates and @p Labels labels per `( ... )`
/// entry; false when the brackets do not fall where that entry size puts them.
bool foam_scan_binary_cloud(std::string_view Raw, std::size_t Start, std::size_t Count,
                            const FoamFormat& rFormat, std::size_t Coords, std::size_t Labels,
                            FoamCloudEntries& rOut) {
    const auto sb = static_cast<std::size_t>(rFormat.mScalarBytes);
    const auto lb = static_cast<std::size_t>(rFormat.mLabelBytes);
    const std::size_t entry = Coords * sb + Labels * lb;
    if (Count > (Raw.size() - Start) / (entry + 2))
        return false;
    FoamCloudEntries out;
    std::size_t p = Start;
    for (std::size_t i = 0; i < Count; ++i) {
        while (p < Raw.size() && std::isspace(static_cast<unsigned char>(Raw[p])) != 0)
            ++p;
        if (p + entry + 2 > Raw.size() || Raw[p] != '(' || Raw[p + entry + 1] != ')')
            return false;
        const char* base = Raw.data() + p + 1;
        std::array<double, 4> v{};
        for (std::size_t c = 0; c < Coords; ++c)
            v[c] = sb == 4 ? static_cast<double>(detail::load_le<float>(base + c * sb))
                           : detail::load_le<double>(base + c * sb);
        std::array<std::int64_t, 3> ids{};
        base += Coords * sb;
        for (std::size_t c = 0; c < Labels; ++c)
            ids[c] = lb == 4
                         ? static_cast<std::int64_t>(detail::load_le<std::int32_t>(base + c * lb))
                         : detail::load_le<std::int64_t>(base + c * lb);
        if (Coords == 3) {
            out.mCartesian.push_back({v[0], v[1], v[2]});
        } else {
            out.mBary.push_back(v);
            out.mTetFace.push_back(ids[1]);
            out.mTetPoint.push_back(ids[2]);
        }
        out.mCell.push_back(ids[0]);
        p += entry + 2;
    }
    rOut = std::move(out);
    return true;
}

/// Read a `(x y z) cell` or `(a b c d) cell [tetFace tetPoint]` list, text or binary.
FoamCloudEntries foam_read_cloud_entries(const fs::path& rPath) {
    const FoamText source = read_whole(rPath.string());
    const std::string_view raw = source.View();
    const FoamFormat fmt = detect_format(raw);
    const std::string where = "'" + rPath.string() + "'";
    FoamCloudEntries out;
    if (fmt.mBinary) {
        const auto [count, start] = data_start(raw);
        const auto n = static_cast<std::size_t>(count);
        // Without an `arch` entry (the Foundation's files) the widths are the ones that fit.
        std::vector<FoamFormat> widths{fmt};
        if (raw.substr(0, foam_body_start(raw)).find("arch") == std::string_view::npos)
            widths = {{true, 4, 8}, {true, 8, 8}, {true, 4, 4}, {true, 8, 4}};
        const bool read =
            n == 0 ||
            std::any_of(widths.begin(), widths.end(),
                        [&, offset = start](const FoamFormat& rFormat) {
                            return foam_scan_binary_cloud(raw, offset, n, rFormat, 3, 1, out) ||
                                   foam_scan_binary_cloud(raw, offset, n, rFormat, 4, 3, out);
                        });
        if (!read)
            throw ReadError("OpenFOAM: the binary particle list " + where +
                            " does not hold the entries its count names");
        return out;
    }
    std::string body = strip_comments_and_header(raw);
    const std::size_t outer = body.find('(');
    if (outer == std::string::npos)
        throw ReadError("OpenFOAM: malformed `positions` file " + where);
    const long long n_raw = std::strtoll(body.substr(0, outer).c_str(), nullptr, 10);
    if (n_raw < 0)
        throw ReadError("OpenFOAM: negative particle count in `positions`");
    const auto n = static_cast<std::size_t>(n_raw);
    const std::string_view text(body);
    std::size_t pos = outer + 1;
    for (std::size_t i = 0; i < n; ++i) {
        std::size_t lp = text.find('(', pos);
        if (lp == std::string_view::npos)
            throw ReadError("OpenFOAM: truncated `positions` file " + where);
        // Both `((a b c d) cell)` and `(a b c d) cell` are written.
        const std::size_t inner = text.find_first_not_of(" \t\r\n", lp + 1);
        if (inner != std::string_view::npos && text[inner] == '(')
            lp = inner;
        const std::size_t rp = text.find(')', lp + 1);
        if (rp == std::string_view::npos)
            throw ReadError("OpenFOAM: truncated tuple in `positions` file");
        const std::vector<double> tuple = foam_list_numbers(text.substr(lp + 1, rp - lp - 1));
        const bool is_bary = tuple.size() == 4;
        if ((tuple.size() != 3 && !is_bary) || (i > 0 && is_bary != !out.mBary.empty()))
            throw ReadError("OpenFOAM: unexpected coordinate tuple size in `positions`");
        const std::size_t next = std::min(text.find_first_of("()", rp + 1), text.size());
        const std::vector<double> ids = foam_list_numbers(text.substr(rp + 1, next - rp - 1));
        if (ids.empty())
            throw ReadError("OpenFOAM: missing celli after tuple in `positions`");
        out.mCell.push_back(static_cast<std::int64_t>(ids[0]));
        if (is_bary) {
            out.mBary.push_back({tuple[0], tuple[1], tuple[2], tuple[3]});
            if (ids.size() >= 3) {
                out.mTetFace.push_back(static_cast<std::int64_t>(ids[1]));
                out.mTetPoint.push_back(static_cast<std::int64_t>(ids[2]));
            }
        } else {
            out.mCartesian.push_back({tuple[0], tuple[1], tuple[2]});
        }
        pos = next < text.size() && text[next] == ')' ? next + 1 : next;
    }
    return out;
}

/// The particles' Cartesian positions. OpenCFD's OpenFOAM writes them into `positions` and the
/// barycentric form into `coordinates`; the Foundation's writes the barycentric form into
/// `positions`; `coordinates` can also be a plain vector list, or a barycentric field with its
/// cells, faces and face points in files of their own.
std::vector<std::array<double, 3>> foam_read_cloud_positions(const fs::path& rCaseRoot,
                                                             const fs::path& rCloudDir,
                                                             const std::string& rCloud) {
    const bool has_coordinates = foam_file_exists(rCloudDir / "coordinates");
    const bool has_positions = foam_file_exists(rCloudDir / "positions");
    if (!has_coordinates && !has_positions)
        throw ReadError("OpenFOAM: the cloud '" + rCloud +
                        "' has neither a `coordinates` nor a `positions` file");
    FoamCloudEntries entries;
    if (has_positions) {
        entries = foam_read_cloud_entries(rCloudDir / "positions");
        if (entries.mBary.empty() && (!entries.mCartesian.empty() || !has_coordinates))
            return entries.mCartesian;
    }
    if (entries.mBary.empty()) {
        const std::string cls = foam_field_file_class(rCloudDir / "coordinates");
        if (cls.find("barycentric") != std::string::npos) {
            if (!foam_file_exists(rCloudDir / "celli") ||
                !foam_file_exists(rCloudDir / "tetFacei") ||
                !foam_file_exists(rCloudDir / "tetPti"))
                throw ReadError("OpenFOAM: barycentric coordinates in cloud '" + rCloud +
                                "' require sibling celli, tetFacei and tetPti files");
            return foam_cloud_barycentric_to_cartesian(
                rCaseRoot, foam_read_barycentric_field(rCloudDir / "coordinates"),
                read_int_list(rCloudDir / "celli"), read_int_list(rCloudDir / "tetFacei"),
                read_int_list(rCloudDir / "tetPti"));
        }
        if (!cls.starts_with("Cloud<"))
            return read_points(rCloudDir / "coordinates");
        entries = foam_read_cloud_entries(rCloudDir / "coordinates");
        if (entries.mBary.empty())
            return entries.mCartesian;
    }
    if (entries.mTetFace.size() != entries.mBary.size()) {
        if (!foam_file_exists(rCloudDir / "tetFacei") || !foam_file_exists(rCloudDir / "tetPti"))
            throw ReadError("OpenFOAM: barycentric `positions` in cloud '" + rCloud +
                            "' require sibling `tetFacei` and `tetPti` files");
        entries.mTetFace = read_int_list(rCloudDir / "tetFacei");
        entries.mTetPoint = read_int_list(rCloudDir / "tetPti");
    }
    return foam_cloud_barycentric_to_cartesian(rCaseRoot, entries.mBary, entries.mCell,
                                               entries.mTetFace, entries.mTetPoint);
}

}  // namespace

Mesh read_openfoam_cloud(const std::string& rPath, const std::string& rCloud,
                         const ReadOptions& rOptions) {
    const fs::path path(rPath);
    const fs::path case_root = path.extension() == ".foam" ? path.parent_path() : path;
    // The time directories that hold the cloud, ascending by time.
    std::vector<FoamTimeDir> times;
    std::error_code ec;
    for (const auto& entry : fs::directory_iterator(case_root, ec)) {
        double t = 0.0;
        if (!entry.is_directory() || !foam_parse_time_dir_name(entry.path().filename().string(), t))
            continue;
        if (fs::is_directory(entry.path() / "lagrangian" / rCloud, ec))
            times.push_back({t, entry.path().filename().string()});
    }
    if (times.empty())
        throw ReadError("OpenFOAM: no time directory of '" + case_root.string() +
                        "' holds a lagrangian cloud '" + rCloud + "'");
    std::sort(times.begin(), times.end(),
              [](const FoamTimeDir& a, const FoamTimeDir& b) { return a.mValue < b.mValue; });
    const fs::path dir =
        case_root / times[rOptions.ResolveTimeStep(times.size())].mName / "lagrangian" / rCloud;
    const std::vector<std::array<double, 3>> coords =
        foam_read_cloud_positions(case_root, dir, rCloud);
    const std::size_t n = coords.size();
    Mesh mesh;
    NDArray pts(DType::Float64, {n, 3});
    double* pp = pts.As<double>();
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t c = 0; c < 3; ++c)
            pp[i * 3 + c] = coords[i][c];
    mesh.AssignPoints(std::move(pts));
    if (n > 0) {
        NDArray conn = NDArray::Uninit(DType::Int64, {n, std::size_t{1}});
        for (std::size_t i = 0; i < n; ++i)
            conn.As<std::int64_t>()[i] = static_cast<std::int64_t>(i);
        mesh.AddCellBlock("vertex", std::move(conn));
    }
    // The per-particle fields: ASCII or binary list files of `n` entries.
    std::string ragged_fields;
    for (const std::string& name : foam_field_files(dir)) {
        if (name == "coordinates" || name == "positions" || !rOptions.WantsAnyData() ||
            !rOptions.WantsArray(name))
            continue;
        const fs::path fpath = dir / name;
        const FoamText source = read_whole(fpath.string());
        const std::string_view raw = source.View();
        const FoamFormat fmt = detect_format(raw);
        const std::string cls = foam_header_class(raw);
        // A list per particle (collision records) has no place in an array of rows.
        if (cls.ends_with("FieldField") || cls.ends_with("CompactField")) {
            ragged_fields += (ragged_fields.empty() ? "" : ", ") + name;
            continue;
        }
        if (fmt.mBinary) {
            std::size_t width = 0;
            bool is_label = false;
            if (cls == "scalarField" || cls == "scalarIOField") {
                width = 1;
            } else if (cls == "vectorField" || cls == "vectorIOField") {
                width = 3;
            } else if (cls == "symmTensorField" || cls == "symmTensorIOField") {
                width = 6;
            } else if (cls == "tensorField" || cls == "tensorIOField") {
                width = 9;
            } else if (cls == "labelField" || cls == "labelIOField") {
                width = 1;
                is_label = true;
            } else {
                log::warn("OpenFOAM: binary cloud field '{}' of class '{}' is not read", name, cls);
                continue;
            }
            auto [count, start] = data_start(raw);
            if (count < 0 || static_cast<std::size_t>(count) != n)
                continue;
            if (is_label) {
                const auto lb = static_cast<std::size_t>(
                    foam_number_width(raw, start, count, 1, fmt.mLabelBytes, 4));
                foam_check_binary_extent(raw, start, count, lb, name.c_str());
                NDArray arr(DType::Int64, {n});
                auto* dst = arr.As<std::int64_t>();
                const char* p = raw.data() + start;
                for (std::size_t i = 0; i < n; ++i)
                    dst[i] =
                        lb == 4
                            ? static_cast<std::int64_t>(detail::load_le<std::int32_t>(p + i * 4))
                            : detail::load_le<std::int64_t>(p + i * 8);
                mesh.AddPointData(name, std::move(arr));
            } else {
                const auto sb = static_cast<std::size_t>(
                    foam_number_width(raw, start, count, width, fmt.mScalarBytes, 8));
                foam_check_binary_extent(raw, start, count, width * sb, name.c_str());
                NDArray arr(DType::Float64, width == 1 ? std::vector<std::size_t>{n}
                                                       : std::vector<std::size_t>{n, width});
                auto* dst = arr.As<double>();
                const char* p = raw.data() + start;
                for (std::size_t i = 0; i < n * width; ++i)
                    dst[i] = sb == 4 ? static_cast<double>(detail::load_le<float>(p + i * 4))
                                     : detail::load_le<double>(p + i * 8);
                mesh.AddPointData(name, std::move(arr));
            }
            continue;
        }
        std::string body = strip_comments_and_header(raw);
        // `N ( v v v ... )`, `N ( (a b c) ... )`, or one value for every particle, `N{v}`.
        std::vector<double> values;
        if (const auto list = foam_short_list(body)) {
            if (static_cast<std::size_t>(list->mCount) != n)
                continue;  // not a per-particle list
            values = foam_list_numbers(list->mInside);
            if (list->mUniform) {
                const std::vector<double> one = std::move(values);
                values.clear();
                values.reserve(one.size() * n);
                for (std::size_t i = 0; i < n; ++i)
                    values.insert(values.end(), one.begin(), one.end());
            }
        } else {
            const std::size_t open = body.find('(');
            if (open == std::string::npos)
                continue;
            const long long count = std::strtoll(body.substr(0, open).c_str(), nullptr, 10);
            if (count < 0 || static_cast<std::size_t>(count) != n)
                continue;  // not a per-particle list
            values = foam_list_numbers(std::string_view(body).substr(open + 1));
        }
        if (n == 0 || values.empty() || values.size() % n != 0)
            continue;
        const std::size_t width = values.size() / n;
        if (cls.starts_with("label") && width == 1) {
            NDArray ids(DType::Int64, {n});
            std::transform(values.begin(), values.end(), ids.As<std::int64_t>(),
                           [](double v) { return static_cast<std::int64_t>(v); });
            mesh.AddPointData(name, std::move(ids));
            continue;
        }
        NDArray arr(DType::Float64,
                    width == 1 ? std::vector<std::size_t>{n} : std::vector<std::size_t>{n, width});
        std::copy(values.begin(), values.end(), arr.As<double>());
        mesh.AddPointData(name, std::move(arr));
    }
    if (!ragged_fields.empty())
        log::warn("OpenFOAM: cloud '{}': fields that hold a list per particle are not read: {}",
                  rCloud, ragged_fields);
    return mesh;
}

}  // namespace meshioplusplus
