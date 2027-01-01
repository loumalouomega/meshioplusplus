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

namespace {

/// One boundary patch as it will be written.
struct FoamPatchOut {
    std::string mName;
    std::string mType = "patch";
    std::int64_t mNFaces = 0;
    std::int64_t mStartFace = 0;
    std::string mExtra;  ///< further dictionary lines (a processor patch's neighbour)
};

/// The written face order plus the patch table describing its tail.
struct FoamFaceOrder {
    std::vector<std::int64_t> mNewToOld;  ///< written face id -> GlobalFaces id
    std::int64_t mNumInternal = 0;
    std::vector<FoamPatchOut> mPatches;  ///< ascending mStartFace
};

/**
 * @brief Patch types that survive a round trip unchanged.
 *
 * Everything else needs companion dictionary entries `OpenFoamInfo` does not
 * carry -- `cyclic`/`cyclicAMI` need `neighbourPatch`, `processor` needs
 * `myProcNo`/`neighbProcNo`, `mapped*` needs `sample*` -- and OpenFOAM refuses
 * to *load* a case whose patch declares such a type without them. Downgrading
 * to `patch` yields a case that loads and solves with visibly wrong boundary
 * conditions, which is strictly better than one that does not open.
 */
bool foam_type_is_self_contained(const std::string& rType) {
    return rType == "patch" || rType == "wall" || rType == "symmetry" || rType == "symmetryPlane" ||
           rType == "empty" || rType == "wedge";
}

/// Resolve the polyMesh directory. One function for both directions, so the
/// reader's resolution and the writer's cannot drift apart.
fs::path foam_polymesh_dir(const fs::path& rPath, bool ForWrite) {
    if (rPath.extension() == ".foam") {
        const fs::path c = rPath.parent_path() / "constant" / "polyMesh";
        if (ForWrite || fs::exists(c))
            return c;
    }
    if (rPath.filename() == "polyMesh" && (ForWrite || fs::is_directory(rPath)))
        return rPath;
    if (!ForWrite) {
        for (const fs::path& c : {rPath / "constant" / "polyMesh", rPath / "polyMesh"}) {
            if (fs::exists(c))
                return c;
        }
        return {};
    }
    return rPath / "constant" / "polyMesh";
}

/// Standard FoamFile header. `detect_format` reads only `format` and `arch`,
/// but the rest is what makes the file legible to OpenFOAM itself.
void foam_write_header(std::ostream& rOs, const std::string& rClass, const std::string& rObject,
                       const OpenFoamWriteOptions& rOpts,
                       const char* pLocation = "constant/polyMesh") {
    // The credit cell is fixed-width (48 chars before the closing box edge) so
    // the banner stays aligned regardless of how long the release string is.
    std::string credit = detail::provenance_lines(detail::SlotTier::Bounded)[0];
    if (credit.size() < 48)
        credit.append(48 - credit.size(), ' ');
    rOs << "/*--------------------------------*- C++ -*----------------------------------*\\\n"
           "| =========                 |                                                 |\n"
           "| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |\n"
           "|  \\\\    /   O peration     |                                                 |\n"
           "|   \\\\  /    A nd           | "
        << credit
        << "|\n"
           "|    \\\\/     M anipulation  |                                                 |\n"
           "\\*---------------------------------------------------------------------------*/\n"
           "FoamFile\n"
           "{\n"
           "    version     2.0;\n"
           "    format      "
        << (rOpts.mBinary ? "binary" : "ascii") << ";\n";
    if (rOpts.mBinary)
        rOs << "    arch        \"LSB;label=" << rOpts.mLabelBits << ";scalar=" << rOpts.mScalarBits
            << "\";\n";
    rOs << "    class       " << rClass
        << ";\n"
           "    location    \""
        << pLocation
        << "\";\n"
           "    object      "
        << rObject
        << ";\n"
           "}\n"
           "// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //\n\n";
}

// ---- binary body writers ----
// Raw little-endian bytes, matching read_binary_points/read_binary_labels/
// read_binary_faces's own expectations exactly (this file's read side, not
// invented independently) -- see foam_write_header's arch line for the
// widths a reader needs to parse these back.

void foam_write_binary_label(std::ostream& rOs, std::int64_t v, int LabelBits) {
    if (LabelBits == 32) {
        const std::int32_t v32 = static_cast<std::int32_t>(v);
        rOs.write(reinterpret_cast<const char*>(&v32), sizeof(v32));
    } else {
        rOs.write(reinterpret_cast<const char*>(&v), sizeof(v));
    }
}

void foam_write_binary_scalar(std::ostream& rOs, double v, int ScalarBits) {
    if (ScalarBits == 32) {
        const float f = static_cast<float>(v);
        rOs.write(reinterpret_cast<const char*>(&f), sizeof(f));
    } else {
        rOs.write(reinterpret_cast<const char*>(&v), sizeof(v));
    }
}

/// Which patch every boundary face goes to: per `GlobalFaces` face its patch index, `-1` for an
/// internal face.
struct FoamPatchAssignment {
    std::vector<std::int64_t> mFacePatch;
    /// per face, the global (block-major) index of the boundary-face cell that claimed it, or -1
    /// -- where a patch face's cell-data values come from
    std::vector<std::int64_t> mFaceSource;
    std::vector<FoamPatchOut> mPatches;
    std::int64_t mNumOrphan = 0;          ///< 2D cell matching no face at all
    std::int64_t mNumInternalTagged = 0;  ///< 2D cell matching an INTERNAL face
};

/// A region named `set:<name>` is a topoSet (`polyMesh/sets/<name>`), not a zone.
bool foam_is_set_region(const std::string& rName) {
    return rName.size() > 4 && rName.compare(0, 4, "set:") == 0;
}

/// A region that can only name surface cells, or sides: what a patch is made of when the mesh
/// has no `cell_tags` of its own. `gmsh:` regions are that format's bookkeeping.
bool foam_is_surface_region(const meshioplusplus::Region& rRegion) {
    return rRegion.mKind != RegionKind::Point && (rRegion.mDim == 2 || rRegion.mDim < 0) &&
           !foam_is_set_region(rRegion.mName) && rRegion.mName.compare(0, 5, "gmsh:") != 0;
}

/// `rName` as an OpenFOAM word: a dictionary key ends at a blank, a quote or a bracket.
std::string foam_patch_word(const std::string& rName) {
    std::string word = rName.empty() ? "patch" : rName;
    for (char& c : word)
        if (static_cast<unsigned char>(c) <= ' ' ||
            std::string_view("\"'/;{}()").find(c) != std::string_view::npos)
            c = '_';
    return word;
}

/// The patches that the surface regions of `rMesh` name, for boundary faces no family tag has
/// claimed: `cell` regions of boundary cells (`rCellFace`: global cell index -> face, or -1),
/// then `side` regions. A face in several regions goes to the first.
void foam_patches_from_regions(const Mesh& rMesh, const detail::GlobalFaces& rFaces,
                               const std::vector<std::int64_t>& rCellFace,
                               FoamPatchAssignment& rOut) {
    std::vector<std::int64_t> compact;  // global cell index -> compact volume cell
    std::int64_t num_shared = 0;
    for (const RegionKind kind : {RegionKind::Cell, RegionKind::Side}) {
        for (std::size_t i = 0; i < rMesh.NumRegions(); ++i) {
            const meshioplusplus::Region& r = rMesh.Region(i);
            if (r.mKind != kind || !foam_is_surface_region(r))
                continue;
            if (kind == RegionKind::Side && compact.empty()) {
                compact.assign(rCellFace.size(), -1);
                for (std::size_t c = 0; c < rFaces.mCellToGlobal.size(); ++c)
                    compact[static_cast<std::size_t>(rFaces.mCellToGlobal[c])] =
                        static_cast<std::int64_t>(c);
            }
            const auto patch = static_cast<std::int64_t>(rOut.mPatches.size());
            bool used = false;
            const std::int64_t* e = r.Entries();
            for (std::size_t k = 0; k < r.NumEntries(); ++k) {
                const std::int64_t cell = e[k * r.Stride()];
                if (cell < 0 || static_cast<std::size_t>(cell) >= rCellFace.size())
                    continue;
                std::int64_t face = rCellFace[static_cast<std::size_t>(cell)];
                if (kind == RegionKind::Side) {
                    const std::int64_t c = compact[static_cast<std::size_t>(cell)];
                    const std::int64_t facet = e[2 * k + 1];
                    if (c < 0 || facet < 0 ||
                        static_cast<std::size_t>(facet) >=
                            rFaces.NumCellFaces(static_cast<std::size_t>(c)))
                        continue;
                    face = std::abs(rFaces.CellFaces(static_cast<std::size_t>(c))[facet]) - 1;
                }
                if (face < 0 || rFaces.mNeighbour[static_cast<std::size_t>(face)] >= 0)
                    continue;
                std::int64_t& owner = rOut.mFacePatch[static_cast<std::size_t>(face)];
                num_shared += owner >= 0 && owner != patch && kind == RegionKind::Cell;
                if (owner < 0) {
                    owner = patch;
                    used = true;
                }
            }
            if (used) {
                FoamPatchOut p;
                p.mName = foam_patch_word(r.mName);
                rOut.mPatches.push_back(std::move(p));
            }
        }
    }
    if (num_shared > 0)
        log::warn(
            "OpenFOAM: {} boundary face(s) are in more than one surface region; a face is on one "
            "patch, the first",
            num_shared);
}

/// Assign every boundary face to a patch: by family tag, then by surface region.
FoamPatchAssignment foam_assign_patches(const Mesh& rMesh, const detail::GlobalFaces& rFaces,
                                        const OpenFoamInfo& rInfo) {
    FoamPatchAssignment out;
    out.mFacePatch.assign(rFaces.NumFaces(), -1);
    out.mFaceSource.assign(rFaces.NumFaces(), -1);
    const std::vector<std::int64_t> bases = detail::block_bases(rMesh);

    // Family ids in the reader's own order (ascending -fam == ascending patch
    // index), so an OpenFOAM round trip preserves the boundary file's order.
    std::vector<std::int64_t> fams;
    fams.reserve(rInfo.mCellTags.size());
    for (const auto& kv : rInfo.mCellTags)
        fams.push_back(kv.first);
    std::sort(fams.begin(), fams.end(), [](std::int64_t a, std::int64_t b) { return a > b; });

    std::unordered_map<std::int64_t, std::size_t> fam_to_patch;
    for (std::int64_t fam : fams) {
        FoamPatchOut p;
        const auto& names = rInfo.mCellTags.at(fam);
        p.mName = names.empty() ? ("patch" + std::to_string(-fam)) : names.front();
        const auto it = rInfo.mPatchTypes.find(fam);
        if (it != rInfo.mPatchTypes.end() && !it->second.empty()) {
            if (foam_type_is_self_contained(it->second)) {
                p.mType = it->second;
            } else {
                log::warn(
                    "OpenFOAM: patch '{}' has type '{}', which needs dictionary entries meshio++ "
                    "does not carry; writing 'patch' instead so the case still loads",
                    p.mName, it->second);
                detail::provenance_note(
                    "data-dropped", "patch '" + p.mName + "' downgraded from type '" + it->second +
                                        "' to 'patch' -- its companion dictionary entries "
                                        "are not carried");
            }
        }
        fam_to_patch[fam] = out.mPatches.size();
        out.mPatches.push_back(std::move(p));
    }

    const detail::FaceLookup lookup(rFaces);
    std::vector<std::int64_t> cell_face(static_cast<std::size_t>(detail::total_cells(bases)), -1);
    const bool have_tags = rMesh.HasCellData("cell_tags");

    for (std::size_t block : rFaces.mNonCellBlocks) {
        const auto cb = rMesh.Cells(block);
        if (cell_type_dimension(cell_type_from_name(cb.Type())) != 2)
            continue;
        const NDArray* tags =
            have_tags && rMesh.CellDataNumBlocks("cell_tags") == rMesh.NumCellBlocks()
                ? &rMesh.CellData("cell_tags", block)
                : nullptr;

        std::vector<std::int64_t> ids;
        std::optional<detail::Int64View> conn_values;
        if (!cb.IsRagged())
            conn_values.emplace(cb.Conn());
        std::optional<detail::Int64View> tag_values;
        if (tags)
            tag_values.emplace(*tags);
        for (std::size_t i = 0; i < cb.NumCells(); ++i) {
            ids.clear();
            if (cb.IsRagged()) {
                const std::size_t n = cb.RowSize(i);
                const std::int64_t* row = cb.Row(i);
                ids.assign(row, row + n);
            } else {
                const std::size_t npc = cb.NodesPerCell();
                for (std::size_t k = 0; k < npc; ++k)
                    ids.push_back((*conn_values)[i * npc + k]);
            }
            const std::int64_t fid = lookup.Find(ids.data(), ids.size());
            if (fid < 0) {
                ++out.mNumOrphan;
                continue;
            }
            if (rFaces.mNeighbour[static_cast<std::size_t>(fid)] >= 0) {
                // A face between two cells cannot also be a patch member --
                // OpenFOAM would refuse the case. Legitimate input (an interior
                // baffle), so drop it rather than throw.
                ++out.mNumInternalTagged;
                continue;
            }
            const std::int64_t global =
                detail::block_row_to_global(bases, block, static_cast<std::int64_t>(i));
            cell_face[static_cast<std::size_t>(global)] = fid;
            if (out.mFacePatch[static_cast<std::size_t>(fid)] >= 0)
                continue;  // first claim wins
            // A claim by a cell the patch table cannot place (no tag) still carries its values
            // to `defaultFaces`; a tagged claim below replaces it.
            std::int64_t& source = out.mFaceSource[static_cast<std::size_t>(fid)];
            if (source < 0)
                source = global;
            std::int64_t fam = 0;
            if (tag_values && i < tags->Shape()[0])
                fam = (*tag_values)[i];
            const auto it = fam_to_patch.find(fam);
            if (fam < 0 && it != fam_to_patch.end()) {
                out.mFacePatch[static_cast<std::size_t>(fid)] =
                    static_cast<std::int64_t>(it->second);
                source = global;
            }
        }
    }
    // The named groups of a mesh from another format, whose cells carry no family tag.
    foam_patches_from_regions(rMesh, rFaces, cell_face, out);

    // Everything still unassigned joins `defaultFaces` -- blockMesh's own name
    // for exactly this, so the result is a valid single-patch case rather than
    // an error or an invented decomposition.
    std::int64_t n_unassigned = 0;
    for (std::size_t f = 0; f < rFaces.NumFaces(); ++f)
        if (rFaces.mNeighbour[f] < 0 && out.mFacePatch[f] < 0)
            ++n_unassigned;
    if (n_unassigned > 0) {
        const std::int64_t idx = static_cast<std::int64_t>(out.mPatches.size());
        FoamPatchOut p;
        p.mName = "defaultFaces";
        p.mType = "patch";
        out.mPatches.push_back(std::move(p));
        for (std::size_t f = 0; f < rFaces.NumFaces(); ++f)
            if (rFaces.mNeighbour[f] < 0 && out.mFacePatch[f] < 0)
                out.mFacePatch[f] = idx;
    }

    // An empty patch is legal but checkMesh flags it, and its emptiness always
    // means something went wrong upstream.
    std::vector<std::int64_t> counts(out.mPatches.size(), 0);
    for (std::size_t f = 0; f < rFaces.NumFaces(); ++f)
        if (out.mFacePatch[f] >= 0)
            ++counts[static_cast<std::size_t>(out.mFacePatch[f])];
    std::vector<FoamPatchOut> kept;
    std::vector<std::int64_t> remap(out.mPatches.size(), -1);
    for (std::size_t p = 0; p < out.mPatches.size(); ++p) {
        if (counts[p] == 0) {
            log::warn("OpenFOAM: patch '{}' has no faces and is not written",
                      out.mPatches[p].mName);
            detail::provenance_note("regions-dropped", "patch '" + out.mPatches[p].mName +
                                                           "' dropped -- it has no faces");
            continue;
        }
        remap[p] = static_cast<std::int64_t>(kept.size());
        kept.push_back(out.mPatches[p]);
    }
    for (std::size_t f = 0; f < rFaces.NumFaces(); ++f)
        if (out.mFacePatch[f] >= 0)
            out.mFacePatch[f] = remap[static_cast<std::size_t>(out.mFacePatch[f])];
    out.mPatches = std::move(kept);
    return out;
}

/// Order the faces the way OpenFOAM requires.
FoamFaceOrder foam_order_faces(const detail::GlobalFaces& rFaces,
                               const FoamPatchAssignment& rAssign) {
    FoamFaceOrder order;
    order.mPatches = rAssign.mPatches;

    std::vector<std::int64_t> internal, boundary;
    for (std::size_t f = 0; f < rFaces.NumFaces(); ++f)
        (rFaces.mNeighbour[f] >= 0 ? internal : boundary).push_back(static_cast<std::int64_t>(f));

    // Upper-triangular order. The face id is a THIRD key, not decoration: two
    // cells can share two distinct faces, so (owner, neighbour) alone is not a
    // strict weak ordering and std::sort would be undefined behaviour on it.
    std::sort(internal.begin(), internal.end(), [&](std::int64_t a, std::int64_t b) {
        const std::size_t ia = static_cast<std::size_t>(a), ib = static_cast<std::size_t>(b);
        if (rFaces.mOwner[ia] != rFaces.mOwner[ib])
            return rFaces.mOwner[ia] < rFaces.mOwner[ib];
        if (rFaces.mNeighbour[ia] != rFaces.mNeighbour[ib])
            return rFaces.mNeighbour[ia] < rFaces.mNeighbour[ib];
        return a < b;
    });
    // Boundary faces contiguous per patch, patches in table order.
    std::stable_sort(boundary.begin(), boundary.end(), [&](std::int64_t a, std::int64_t b) {
        return rAssign.mFacePatch[static_cast<std::size_t>(a)] <
               rAssign.mFacePatch[static_cast<std::size_t>(b)];
    });

    order.mNumInternal = static_cast<std::int64_t>(internal.size());
    order.mNewToOld = std::move(internal);
    order.mNewToOld.insert(order.mNewToOld.end(), boundary.begin(), boundary.end());

    std::int64_t start = order.mNumInternal;
    for (std::size_t p = 0; p < order.mPatches.size(); ++p) {
        std::int64_t n = 0;
        for (std::int64_t f : boundary)
            if (rAssign.mFacePatch[static_cast<std::size_t>(f)] == static_cast<std::int64_t>(p))
                ++n;
        order.mPatches[p].mStartFace = start;
        order.mPatches[p].mNFaces = n;
        start += n;
    }
    return order;
}

/**
 * @brief Check every clause of the polyMesh ordering contract.
 *
 * Runs in release builds too, deliberately: release is exactly where someone
 * writes a ten-million-cell case, the cost is a handful of flops per face
 * against ASCII formatting that costs far more, and a failure means we were
 * about to hand a solver a corrupt mesh.
 *
 * @return "" when valid, else the first violated clause, named.
 */
std::string foam_validate_order(const detail::GlobalFaces& rFaces, const FoamFaceOrder& rOrder,
                                const FoamPatchAssignment& rAssign, const NDArray& rPoints,
                                std::size_t PointDim, std::size_t NumPoints) {
    const std::size_t nf = rOrder.mNewToOld.size();
    if (nf != rFaces.NumFaces())
        return "C0: the written face list does not cover every face";

    // Cell centroids, for the two normal-direction clauses.
    std::vector<detail::Vec3> centroid(rFaces.NumCells(), detail::Vec3{0, 0, 0});
    for (std::size_t c = 0; c < rFaces.NumCells(); ++c) {
        detail::Vec3 acc{0, 0, 0};
        std::size_t n = 0;
        for (std::size_t k = 0; k < rFaces.NumCellFaces(c); ++k) {
            const std::size_t f = static_cast<std::size_t>(std::abs(rFaces.CellFaces(c)[k]) - 1);
            for (std::size_t j = 0; j < rFaces.FaceSize(f); ++j) {
                const detail::Vec3 p = detail::read_point(rPoints, PointDim, rFaces.Face(f)[j]);
                acc[0] += p[0];
                acc[1] += p[1];
                acc[2] += p[2];
                ++n;
            }
        }
        if (n)
            for (int a = 0; a < 3; ++a)
                acc[static_cast<std::size_t>(a)] /= static_cast<double>(n);
        centroid[c] = acc;
    }

    std::vector<detail::Vec3> ring;
    for (std::size_t i = 0; i < nf; ++i) {
        const std::size_t f = static_cast<std::size_t>(rOrder.mNewToOld[i]);
        const bool is_internal = i < static_cast<std::size_t>(rOrder.mNumInternal);

        // C2: internal faces first.
        if (is_internal != (rFaces.mNeighbour[f] >= 0))
            return detail::format_compat("C2: face {} is {} but sits in the {} range", i,
                                         rFaces.mNeighbour[f] >= 0 ? "internal" : "boundary",
                                         is_internal ? "internal" : "boundary");

        // C7: node ids in range, ring big enough to bound an area.
        if (rFaces.FaceSize(f) < 3)
            return detail::format_compat("C7: face {} has fewer than three nodes", i);
        for (std::size_t k = 0; k < rFaces.FaceSize(f); ++k) {
            const std::int64_t id = rFaces.Face(f)[k];
            if (id < 0 || static_cast<std::size_t>(id) >= NumPoints)
                return detail::format_compat("C7: face {} references node {}, out of range", i, id);
        }

        ring.clear();
        for (std::size_t k = 0; k < rFaces.FaceSize(f); ++k)
            ring.push_back(detail::read_point(rPoints, PointDim, rFaces.Face(f)[k]));
        const detail::Vec3 nrm = detail::polygon_area_vector(ring.data(), ring.size());
        detail::Vec3 fc{0, 0, 0};
        for (const detail::Vec3& p : ring)
            for (int a = 0; a < 3; ++a)
                fc[static_cast<std::size_t>(a)] +=
                    p[static_cast<std::size_t>(a)] / static_cast<double>(ring.size());

        if (is_internal) {
            // C1: owner < neighbour.
            if (!(rFaces.mOwner[f] < rFaces.mNeighbour[f]))
                return detail::format_compat("C1: face {} has owner {} >= neighbour {}", i,
                                             rFaces.mOwner[f], rFaces.mNeighbour[f]);
            // C3: strictly increasing (owner, neighbour).
            if (i > 0) {
                const std::size_t g = static_cast<std::size_t>(rOrder.mNewToOld[i - 1]);
                const bool ok = rFaces.mOwner[g] < rFaces.mOwner[f] ||
                                (rFaces.mOwner[g] == rFaces.mOwner[f] &&
                                 rFaces.mNeighbour[g] <= rFaces.mNeighbour[f]);
                if (!ok)
                    return detail::format_compat(
                        "C3: face {} has (owner,neighbour)=({},{}) after ({},{})", i,
                        rFaces.mOwner[f], rFaces.mNeighbour[f], rFaces.mOwner[g],
                        rFaces.mNeighbour[g]);
            }
            // C4: normal points owner -> neighbour.
            const detail::Vec3& co = centroid[static_cast<std::size_t>(rFaces.mOwner[f])];
            const detail::Vec3& cn = centroid[static_cast<std::size_t>(rFaces.mNeighbour[f])];
            const double d =
                nrm[0] * (cn[0] - co[0]) + nrm[1] * (cn[1] - co[1]) + nrm[2] * (cn[2] - co[2]);
            if (!(d > 0.0))
                return detail::format_compat(
                    "C4: internal face {} does not point from owner to neighbour", i);
        } else {
            // C5: boundary normal points out of the domain.
            const detail::Vec3& co = centroid[static_cast<std::size_t>(rFaces.mOwner[f])];
            const double d =
                nrm[0] * (fc[0] - co[0]) + nrm[1] * (fc[1] - co[1]) + nrm[2] * (fc[2] - co[2]);
            if (!(d > 0.0))
                return detail::format_compat("C5: boundary face {} is wound inward", i);
        }
    }

    // C6: patches partition the boundary range exactly -- AND every face in a
    // patch's range really belongs to that patch. Checking only that the
    // start/count table tiles the range is not enough: the table is built by
    // counting, so it describes a contiguity the face order may simply not
    // have, and the resulting case is silently wrong.
    std::int64_t expect = rOrder.mNumInternal;
    for (std::size_t p = 0; p < rOrder.mPatches.size(); ++p) {
        const FoamPatchOut& patch = rOrder.mPatches[p];
        if (patch.mStartFace != expect)
            return detail::format_compat("C6: patch '{}' starts at {}, expected {}", patch.mName,
                                         patch.mStartFace, expect);
        for (std::int64_t i = patch.mStartFace; i < patch.mStartFace + patch.mNFaces; ++i) {
            const std::size_t f =
                static_cast<std::size_t>(rOrder.mNewToOld[static_cast<std::size_t>(i)]);
            if (rAssign.mFacePatch[f] != static_cast<std::int64_t>(p))
                return detail::format_compat(
                    "C6: face {} sits in patch '{}'s range but belongs to patch {}", i, patch.mName,
                    rAssign.mFacePatch[f]);
        }
        expect += patch.mNFaces;
    }
    if (expect != static_cast<std::int64_t>(nf))
        return detail::format_compat("C6: patches cover {} faces, expected {}",
                                     expect - rOrder.mNumInternal,
                                     static_cast<std::int64_t>(nf) - rOrder.mNumInternal);
    return "";
}

/// `<rPath>.gz`, the name `writeCompression on` gives a case file.
fs::path foam_gz_path(const fs::path& rPath) {
    fs::path gz = rPath;
    gz += ".gz";
    return gz;
}

/**
 * @brief One case file being written, plain or gzipped (roadmap 2.3.5.1).
 *
 * An `std::ostream` either way, so the writers below stream into it as they
 * did into the plain `std::ofstream`. Gzipped, the text gathers in memory and
 * is deflated into `<name>.gz` when the stream goes out of scope; the output
 * file is opened up front, so an unwritable directory still fails at the open.
 * Writing either form removes the other, so a case never holds both `points`
 * and `points.gz` (OpenFOAM reads the plain one and would ignore the update).
 */
class FoamOut : public std::ostream {
public:
    FoamOut(const fs::path& rPath, bool Compress) : std::ostream(nullptr), mCompress(Compress) {
        if (mCompress && !detail::gzip_compress_available())
            throw WriteError(
                "OpenFOAM: writing a compressed case needs a build with zlib "
                "(-DMESHIOPLUSPLUS_WITH_ZLIB=ON)");
        const fs::path target = mCompress ? foam_gz_path(rPath) : rPath;
        std::error_code ec;
        fs::remove(mCompress ? rPath : foam_gz_path(rPath), ec);
        mFile = detail::make_classic_ofstream(target, std::ios::binary);
        if (!mFile)
            throw WriteError("OpenFOAM: could not open for writing: " + target.string());
        mTarget = target.string();
        detail::imbue_classic(*this);
        rdbuf(mCompress ? static_cast<std::streambuf*>(&mBuffer) : mFile.rdbuf());
    }
    FoamOut(const FoamOut&) = delete;
    FoamOut& operator=(const FoamOut&) = delete;
    ~FoamOut() override {
        if (!mCompress)
            return;
        // A destructor cannot throw: a failure here is logged, as a failed
        // flush of the plain std::ofstream it replaces went unreported.
        try {
            const std::string gz = detail::gzip_compress(mBuffer.view(), "OpenFOAM");
            mFile.write(gz.data(), static_cast<std::streamsize>(gz.size()));
            if (!mFile) {
                try {
                    log::error("OpenFOAM: failed writing {}", mTarget);
                } catch (...) {  // NOLINT(bugprone-empty-catch): destructor/cleanup best-effort
                }
            }
        } catch (const std::exception& err) {
            try {
                log::error("OpenFOAM: failed writing {}: {}", mTarget, err.what());
            } catch (...) {  // NOLINT(bugprone-empty-catch): destructor/cleanup best-effort
            }
        } catch (...) {  // NOLINT(bugprone-empty-catch): destructor/cleanup best-effort
            try {
                log::error("OpenFOAM: failed writing {}", mTarget);
            } catch (...) {  // NOLINT(bugprone-empty-catch): destructor/cleanup best-effort
            }
        }
    }

private:
    bool mCompress;
    std::string mTarget;
    // Opened by the constructor through make_classic_ofstream (the classic locale).
    decltype(detail::make_classic_ofstream()) mFile = detail::make_classic_ofstream();
    std::stringbuf mBuffer;
};

FoamOut foam_open(const fs::path& rPath, bool Compress) {
    return {rPath, Compress};
}

/// Remove a case file in both its forms (`name` and `name.gz`); true when
/// either was there.
bool foam_remove_case_file(const fs::path& rPath) {
    std::error_code ec;
    const bool plain = fs::remove(rPath, ec);
    const bool gz = fs::remove(foam_gz_path(rPath), ec);
    return plain || gz;
}

/// One zone as it will be written: a name plus its member ids, already
/// converted to the OpenFOAM numbering (compact cell id / point id / written
/// face id -- see the three `foam_collect_*_zones` callers), and for faces which
/// of them the zone sees from the neighbour cell (`flipMap`).
struct FoamZoneOut {
    std::string mName;
    std::vector<std::int64_t> mIds;
    std::vector<std::uint8_t> mFlip = {};
};

void foam_write_zone_file(const fs::path& rPath, const char* pObject, const char* pZoneType,
                          const char* pLabelKey, const std::vector<FoamZoneOut>& rZones,
                          const OpenFoamWriteOptions& rOpts) {
    auto f = foam_open(rPath, rOpts.mCompress);
    // The class OpenFOAM's own zone lists carry; it refuses to read another.
    foam_write_header(f, "regIOobject", pObject, rOpts);
    const bool faces = std::string_view(pZoneType) == "faceZone";
    f << rZones.size() << "\n(\n";
    for (const auto& [name, ids, flip] : rZones) {
        f << name << "\n{\n";
        f << "    type " << pZoneType << ";\n";
        if (rOpts.mBinary && ids.empty()) {  // no entries, so no brackets
            f << "    " << pLabelKey << " List<label> 0;\n"
              << (faces ? "    flipMap List<bool> 0;\n}\n" : "}\n");
            continue;
        }
        f << "    " << pLabelKey << " List<label>\n    " << ids.size() << "\n    (";
        if (rOpts.mBinary) {
            for (std::int64_t id : ids)
                foam_write_binary_label(f, id, rOpts.mLabelBits);
            f << ");\n";
        } else {
            f << "\n";
            for (std::int64_t id : ids)
                f << "    " << id << "\n";
            f << "    );\n";
        }
        if (faces) {  // required: a faceZone without it is an error
            f << "    flipMap List<bool>\n    " << ids.size() << "\n    (";
            for (std::size_t i = 0; i < ids.size(); ++i) {
                const bool flipped = i < flip.size() && flip[i] != 0;
                if (rOpts.mBinary)
                    f.put(flipped ? '\1' : '\0');
                else
                    f << (i % 40 == 0 ? "\n    " : " ") << (flipped ? '1' : '0');
            }
            f << (rOpts.mBinary ? ");\n" : "\n    );\n");
        }
        f << "}\n";
    }
    f << ")\n";
}

/// `Region`s of kind `Cell` -> `cellZones` entries: a global cell index maps
/// 1:1 onto a written OpenFOAM cell id via `rG2C` (`GlobalFaces::mCellToGlobal`
/// inverted) -- cells are never reordered on write, unlike faces.
std::vector<FoamZoneOut> foam_collect_cell_zones(
    const Mesh& rMesh, const std::unordered_map<std::int64_t, std::int64_t>& rG2C,
    bool Sets = false) {
    std::vector<FoamZoneOut> zones;
    for (std::size_t i = 0; i < rMesh.NumRegions(); ++i) {
        const meshioplusplus::Region& r = rMesh.Region(i);
        if (r.mKind != RegionKind::Cell || foam_is_set_region(r.mName) != Sets)
            continue;
        if (!Sets && r.mDim == 2)
            continue;  // a patch, not a zone
        std::vector<std::int64_t> ids;
        const std::int64_t* e = r.Entries();
        std::size_t n_dropped = 0;
        for (std::size_t k = 0; k < r.NumEntries(); ++k) {
            const auto it = rG2C.find(e[k]);
            if (it == rG2C.end()) {
                ++n_dropped;
                continue;
            }
            ids.push_back(it->second);
        }
        if (!Sets && ids.empty() && n_dropped > 0 && foam_is_surface_region(r))
            continue;  // boundary cells alone: a patch too
        if (n_dropped > 0)
            log::warn("OpenFOAM: cellZone '{}' drops {} entr{} outside the volume mesh", r.mName,
                      n_dropped, n_dropped == 1 ? "y" : "ies");
        zones.push_back({Sets ? r.mName.substr(4) : r.mName, std::move(ids)});
    }
    return zones;
}

/// `Region`s of kind `Point` -> `pointZones` entries: a point index needs no
/// conversion, since points are never reordered on write either.
std::vector<FoamZoneOut> foam_collect_point_zones(const Mesh& rMesh, bool Sets = false) {
    std::vector<FoamZoneOut> zones;
    for (std::size_t i = 0; i < rMesh.NumRegions(); ++i) {
        const meshioplusplus::Region& r = rMesh.Region(i);
        if (r.mKind != RegionKind::Point || foam_is_set_region(r.mName) != Sets)
            continue;
        const std::int64_t* e = r.Entries();
        zones.emplace_back(Sets ? r.mName.substr(4) : r.mName,
                           std::vector<std::int64_t>(e, e + r.NumEntries()));
    }
    return zones;
}

/// `Region`s of kind `Side` -> `faceZones` entries. A `(global cell, local
/// facet)` pair becomes a written face id via `rG2C` (global -> compact cell),
/// `GlobalFaces::CellFaces` (compact cell + local facet -> signed GlobalFaces
/// face id) and `rOldToNew` (`FoamFaceOrder::mNewToOld` inverted). A face named from
/// its neighbour cell is flipped: the zone's normal leaves the cell the region names.
std::vector<FoamZoneOut> foam_collect_face_zones(
    const Mesh& rMesh, const detail::GlobalFaces& rFaces,
    const std::unordered_map<std::int64_t, std::int64_t>& rG2C,
    const std::vector<std::int64_t>& rOldToNew, bool Sets = false) {
    std::vector<FoamZoneOut> zones;
    for (std::size_t i = 0; i < rMesh.NumRegions(); ++i) {
        const meshioplusplus::Region& r = rMesh.Region(i);
        if (r.mKind != RegionKind::Side || foam_is_set_region(r.mName) != Sets)
            continue;
        std::vector<std::int64_t> ids;
        std::vector<std::uint8_t> flip;
        const std::int64_t* e = r.Entries();
        std::size_t n_dropped = 0;
        for (std::size_t k = 0; k < r.NumEntries(); ++k) {
            const std::int64_t global_cell = e[2 * k];
            const std::int64_t facet = e[2 * k + 1];
            const auto it = rG2C.find(global_cell);
            if (it == rG2C.end()) {
                ++n_dropped;
                continue;
            }
            const std::size_t compact = static_cast<std::size_t>(it->second);
            if (facet < 0 || static_cast<std::size_t>(facet) >= rFaces.NumCellFaces(compact)) {
                ++n_dropped;
                continue;
            }
            const std::int64_t signed_face = rFaces.CellFaces(compact)[facet];
            const std::size_t old_face = static_cast<std::size_t>(std::abs(signed_face) - 1);
            ids.push_back(rOldToNew[old_face]);
            flip.push_back(rFaces.mOwner[old_face] != it->second);
        }
        if (n_dropped > 0)
            log::warn("OpenFOAM: faceZone '{}' drops {} entr{} outside the volume mesh", r.mName,
                      n_dropped, n_dropped == 1 ? "y" : "ies");
        zones.push_back({Sets ? r.mName.substr(4) : r.mName, std::move(ids), std::move(flip)});
    }
    return zones;
}

/// One field to write into the time directory: a name, its OpenFOAM class, and
/// `mComponents` values per entry in OpenFOAM's own entry order.
struct FoamFieldOut {
    std::string mName;
    const char* mClass;
    const char* mListType;  // scalar, vector, symmTensor or tensor
    std::size_t mComponents;
    bool mIsPoint;
    std::vector<double> mValues;  // entries x components
    /// A boundary patch's face values, taken from the boundary-face cell blocks.
    struct PatchValues {
        std::size_t mPatch;           ///< index into the written patch table
        std::vector<double> mValues;  ///< the patch's faces in written order x components
    };
    std::vector<PatchValues> mPatches;  ///< only patches whose every face carries a finite value
};

const char* foam_field_class_name(std::size_t Components, bool IsPoint, const char** pListType) {
    switch (Components) {
        case 1:
            *pListType = "scalar";
            return IsPoint ? "pointScalarField" : "volScalarField";
        case 3:
            *pListType = "vector";
            return IsPoint ? "pointVectorField" : "volVectorField";
        case 6:
            *pListType = "symmTensor";
            return IsPoint ? nullptr : "volSymmTensorField";
        case 9:
            *pListType = "tensor";
            return IsPoint ? nullptr : "volTensorField";
        default:
            return nullptr;
    }
}

/// Patch types whose field patches are fixed by OpenFOAM (`empty`, `wedge`, `symmetry`,
/// `symmetryPlane`): a `calculated` entry there is refused, so the field names the patch's own
/// type.
bool foam_is_constraint_patch(const std::string& rType) {
    return rType == "empty" || rType == "wedge" || rType == "symmetry" || rType == "symmetryPlane";
}

/// `point_data` and `cell_data` as OpenFOAM fields, the inverse of the reader: volume cell data
/// in OpenFOAM's compact cell order, point data in point order. The values of the
/// boundary-face cell blocks become per-patch `boundaryField` values, for every patch whose
/// faces all carry a finite value (so the NaN the reader fills a field without patch values
/// with writes nothing) and that is not a constraint patch. Arrays with no OpenFOAM field
/// class (component counts other than 1/3/6/9, vectors-only on points) are skipped with a
/// warning.
std::vector<FoamFieldOut> foam_collect_fields(const Mesh& rMesh, const detail::GlobalFaces& rFaces,
                                              const FoamFaceOrder& rOrder,
                                              const FoamPatchAssignment& rAssign) {
    std::vector<FoamFieldOut> out;
    auto usable_name = [](const std::string& rName) {
        return !rName.empty() && rName != "cell_tags" &&
               rName.find_first_of("/\\") == std::string::npos && rName[0] != '.';
    };
    auto components_of = [](const NDArray& rArr) {
        return rArr.Shape().size() >= 2 ? detail::cols(rArr) : std::size_t{1};
    };
    for (const std::string& name : rMesh.PointDataNames()) {
        if (!usable_name(name))
            continue;
        const NDArray& arr = rMesh.PointData(name);
        const std::size_t nc = components_of(arr);
        FoamFieldOut f{name, nullptr, nullptr, nc, true, {}, {}};
        f.mClass = foam_field_class_name(nc, true, &f.mListType);
        if (f.mClass == nullptr) {
            log::warn(
                "OpenFOAM: point data '{}' has {} component(s); OpenFOAM point fields hold "
                "1 or 3. Not written",
                name, nc);
            continue;
        }
        const detail::DoubleView values(arr);
        f.mValues.assign(values.Data(), values.Data() + arr.Size());
        out.push_back(std::move(f));
    }
    const std::vector<std::int64_t> bases = detail::block_bases(rMesh);
    for (const std::string& name : rMesh.CellDataNames()) {
        if (!usable_name(name))
            continue;
        if (rMesh.CellDataNumBlocks(name) != rMesh.NumCellBlocks()) {
            log::warn("OpenFOAM: cell data '{}' is not present on every cell block. Not written",
                      name);
            continue;
        }
        const std::size_t nc = components_of(rMesh.CellData(name, 0));
        FoamFieldOut f{name, nullptr, nullptr, nc, false, {}, {}};
        f.mClass = foam_field_class_name(nc, false, &f.mListType);
        if (f.mClass == nullptr) {
            log::warn(
                "OpenFOAM: cell data '{}' has {} component(s); OpenFOAM cell fields hold "
                "1, 3, 6 or 9. Not written",
                name, nc);
            continue;
        }
        std::deque<detail::DoubleView> views;  // views are neither copyable nor movable
        for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b)
            views.emplace_back(rMesh.CellData(name, b));
        f.mValues.resize(rFaces.NumCells() * nc);
        for (std::size_t cell = 0; cell < rFaces.NumCells(); ++cell) {
            const auto [block, row] =
                detail::global_to_block_row(bases, rFaces.mCellToGlobal[cell]);
            for (std::size_t c = 0; c < nc; ++c)
                f.mValues[cell * nc + c] = views[block][static_cast<std::size_t>(row) * nc + c];
        }
        for (std::size_t pi = 0; pi < rOrder.mPatches.size(); ++pi) {
            const FoamPatchOut& patch = rOrder.mPatches[pi];
            if (patch.mNFaces <= 0 || foam_is_constraint_patch(patch.mType))
                continue;
            FoamFieldOut::PatchValues pv{pi, {}};
            pv.mValues.reserve(static_cast<std::size_t>(patch.mNFaces) * nc);
            bool complete = true;
            for (std::int64_t k = 0; k < patch.mNFaces && complete; ++k) {
                const auto gf = static_cast<std::size_t>(
                    rOrder.mNewToOld[static_cast<std::size_t>(patch.mStartFace + k)]);
                const std::int64_t source =
                    gf < rAssign.mFaceSource.size() ? rAssign.mFaceSource[gf] : -1;
                if (source < 0) {
                    complete = false;
                    break;
                }
                const auto [block, row] = detail::global_to_block_row(bases, source);
                for (std::size_t c = 0; c < nc; ++c) {
                    const double v = views[block][static_cast<std::size_t>(row) * nc + c];
                    if (!std::isfinite(v))
                        complete = false;
                    pv.mValues.push_back(v);
                }
            }
            if (complete)
                f.mPatches.push_back(std::move(pv));
        }
        out.push_back(std::move(f));
    }
    return out;
}

/// Write fields into `<rDir>` (a time directory); `rLocation` is the header's `location`.
/// A `nonuniform List<T>` value, from the type keyword to the closing `)` plus @p pClose: the
/// count on a line of its own, then the entries (binary: packed scalars, ASCII: one per line).
void foam_write_value_list(std::ostream& rOs, const FoamFieldOut& rField,
                           const std::vector<double>& rValues, const OpenFoamWriteOptions& rOpts,
                           const char* pClose) {
    const std::size_t entries = rValues.size() / rField.mComponents;
    rOs << "nonuniform List<" << rField.mListType << ">\n" << entries << "\n";
    if (rOpts.mBinary && entries == 0) {  // a binary list without entries has no brackets
        rOs << pClose;
        return;
    }
    rOs << "(";
    if (rOpts.mBinary) {
        for (const double v : rValues)
            foam_write_binary_scalar(rOs, v, rOpts.mScalarBits);
        rOs << ")" << pClose;
        return;
    }
    rOs << "\n";
    const detail::CNumber num;
    std::string buf;
    for (std::size_t i = 0; i < entries; ++i) {
        if (rField.mComponents > 1)
            buf += '(';
        for (std::size_t c = 0; c < rField.mComponents; ++c) {
            if (c)
                buf += ' ';
            num.Append(buf, "%.16g", rValues[i * rField.mComponents + c]);
        }
        buf += rField.mComponents > 1 ? ")\n" : "\n";
    }
    rOs << buf << ")" << pClose;
}

void foam_emit_fields(const fs::path& rDir, const std::string& rLocation,
                      const std::vector<FoamFieldOut>& rFields,
                      const std::vector<FoamPatchOut>& rPatches,
                      const OpenFoamWriteOptions& rOpts) {
    if (rFields.empty())
        return;
    const std::vector<FoamFieldOut>& out = rFields;
    const fs::path& dir = rDir;
    const std::string& location = rLocation;
    std::error_code ec;
    fs::create_directories(dir, ec);
    if (ec && !fs::is_directory(dir))
        throw WriteError("OpenFOAM: could not create directory " + dir.string() + ": " +
                         ec.message());
    for (const FoamFieldOut& field : out) {
        auto f = foam_open(dir / field.mName, rOpts.mCompress);
        foam_write_header(f, field.mClass, field.mName, rOpts, location.c_str());
        f << "dimensions      [0 0 0 0 0 0 0];\n\n";
        f << "internalField   ";
        foam_write_value_list(f, field, field.mValues, rOpts, "\n;\n");
        // Patches whose boundary-face blocks carry values get them as explicit entries; a
        // catch-all patch value keeps the case loadable for every other patch, and a solver
        // replaces these with its real conditions.
        f << "\nboundaryField\n{\n";
        for (const FoamPatchOut& patch : rPatches)
            if (foam_is_constraint_patch(patch.mType) ||
                (field.mIsPoint && patch.mType == "processor"))
                f << "    " << patch.mName << "\n    {\n        type            " << patch.mType
                  << ";\n    }\n";
        for (const FoamFieldOut::PatchValues& pv : field.mPatches) {
            const FoamPatchOut& patch = rPatches[pv.mPatch];
            f << "    " << patch.mName << "\n    {\n        type            "
              << (patch.mType == "processor" ? "processor" : "calculated")
              << ";\n        value           ";
            foam_write_value_list(f, field, pv.mValues, rOpts, "\n        ;\n");
            f << "    }\n";
        }
        f << "    \".*\"\n    {\n        type            calculated;\n"
             "        value           uniform ";
        if (field.mComponents == 1) {
            f << "0";
        } else {
            f << "(0";
            for (std::size_t c = 1; c < field.mComponents; ++c)
                f << " 0";
            f << ")";
        }
        f << ";\n    }\n}\n";
    }
}

void foam_write_fields(const fs::path& rCaseRoot, const Mesh& rMesh,
                       const detail::GlobalFaces& rFaces, const FoamFaceOrder& rOrder,
                       const FoamPatchAssignment& rAssign, const OpenFoamWriteOptions& rOpts,
                       const std::string& rTime = "0", const std::string& rRegion = {}) {
    const std::vector<FoamFieldOut> out = foam_collect_fields(rMesh, rFaces, rOrder, rAssign);
    const fs::path dir = rRegion.empty() ? rCaseRoot / rTime : rCaseRoot / rTime / rRegion;
    foam_emit_fields(dir, rRegion.empty() ? rTime : rTime + "/" + rRegion, out, rOrder.mPatches,
                     rOpts);
}

}  // namespace

namespace {

/// What a write touches: the whole case, or only the fields of one time directory (the later
/// steps of a series, over a mesh the first step already wrote).
enum class FoamWriteMode { Full, FieldsOnly, Decomposed };

/// Where a write goes: an empty region is the single-region layout.
struct FoamTarget {
    std::string mRegion;
    std::string mTime = "0";
    const std::vector<std::int64_t>* mParts =
        nullptr;  ///< Decomposed: a processor per compact cell
};

fs::path foam_region_polymesh_dir(const fs::path& rPath, const std::string& rRegion) {
    if (rRegion.empty())
        return foam_polymesh_dir(rPath, /*ForWrite=*/true);
    if (rRegion.find_first_of("/\\") != std::string::npos || rRegion[0] == '.')
        throw WriteError("OpenFOAM: invalid region name '" + rRegion + "'");
    if (rPath.filename() == "polyMesh")
        throw WriteError(
            "OpenFOAM: a region needs a case path (a .foam file or a case directory), not a "
            "polyMesh directory");
    const fs::path root = rPath.extension() == ".foam" ? rPath.parent_path() : rPath;
    return root / "constant" / rRegion / "polyMesh";
}

/// The case directory above `constant/[<region>/]polyMesh`.
fs::path foam_case_root(const fs::path& rPoly, const std::string& rRegion) {
    fs::path root = rPoly.parent_path().parent_path();
    return rRegion.empty() ? root : root.parent_path();
}

/// One face of a processor's mesh: the written (serial) face it is, and whether the processor's
/// copy is the reversed one (its cell is the serial face's neighbour).
struct FoamLocalFace {
    std::int64_t mSerial = 0;
    bool mFlipped = false;
};

/// The zones of a mesh in the serial case's numbering (compact cell ids, point ids, written face
/// ids), which a decomposed write splits per processor.
struct FoamZonesOut {
    std::vector<FoamZoneOut> mCell, mPoint, mFace;
    std::vector<FoamZoneOut> mCellSets, mPointSets, mFaceSets;
};

void foam_emit_label_list(const fs::path& rFile, const char* pObject,
                          const std::vector<std::int64_t>& rValues,
                          const OpenFoamWriteOptions& rOpts, const char* pClass = "labelList",
                          bool AsText = false) {
    auto f = foam_open(rFile, rOpts.mCompress);
    foam_write_header(f, pClass, pObject, rOpts);
    if (rOpts.mBinary && !AsText && rValues.empty()) {
        f << "0\n";  // a binary list without entries has no brackets
    } else if (rOpts.mBinary && !AsText) {
        f << rValues.size() << "\n(";
        for (const std::int64_t v : rValues)
            foam_write_binary_label(f, v, rOpts.mLabelBits);
        f << ")\n";
    } else {
        f << rValues.size() << "\n(\n";
        for (const std::int64_t v : rValues)
            f << v << "\n";
        f << ")\n";
    }
}

/// topoSets of one class, each its own file under `polyMesh/sets/`. A set is a hash table, whose
/// entries are text in a binary file too.
void foam_write_sets(const fs::path& rPoly, const std::vector<FoamZoneOut>& rSets,
                     const char* pClass, const OpenFoamWriteOptions& rOpts) {
    for (const FoamZoneOut& set : rSets) {
        std::error_code ec;
        fs::create_directories(rPoly / "sets", ec);
        foam_emit_label_list(rPoly / "sets" / set.mName, set.mName.c_str(), set.mIds, rOpts, pClass,
                             true);
    }
}

/// A decomposed case, `decomposePar`'s layout: for each processor `processorN/constant/polyMesh`
/// holding its cells' faces (internal faces, then the original patches, then a `processor` patch
/// per neighbour) plus the four addressing lists the reader reassembles the global case from, and
/// its share of the fields in `processorN/<time>/`.
void foam_write_decomposed(const std::string& rPath, const Mesh& rMesh,
                           const detail::GlobalFaces& rFaces, const FoamFaceOrder& rOrder,
                           const FoamPatchAssignment& rAssign, const OpenFoamWriteOptions& rOpts,
                           const std::vector<std::int64_t>& rParts, const std::string& rTime,
                           const FoamZonesOut& rZones) {
    const fs::path given(rPath);
    const fs::path root = given.extension() == ".foam" ? given.parent_path() : given;
    if (fs::exists(root / "constant" / "polyMesh"))
        log::warn(
            "OpenFOAM: {} already holds a serial constant/polyMesh, which a reader prefers to the "
            "processor directories; write a decomposed case into a fresh directory",
            root.string());
    std::error_code ec;
    fs::create_directories(root, ec);
    if (ec && !fs::is_directory(root))
        throw WriteError("OpenFOAM: could not create directory " + root.string() + ": " +
                         ec.message());
    if (given.extension() == ".foam")
        auto marker = detail::make_classic_ofstream(rPath, std::ios::binary);

    const std::size_t ncells = rFaces.NumCells();
    std::set<std::int64_t> proc_set(rParts.begin(), rParts.end());
    if (!proc_set.empty() && *proc_set.begin() < 0)
        throw WriteError("OpenFOAM: partition:part holds a negative processor number");
    const std::size_t nfaces = rOrder.mNewToOld.size();
    std::vector<std::int64_t> face_patch(nfaces, -1);
    for (std::size_t pi = 0; pi < rOrder.mPatches.size(); ++pi)
        for (std::int64_t k = 0; k < rOrder.mPatches[pi].mNFaces; ++k)
            face_patch[static_cast<std::size_t>(rOrder.mPatches[pi].mStartFace + k)] =
                static_cast<std::int64_t>(pi);
    const std::vector<FoamFieldOut> fields = foam_collect_fields(rMesh, rFaces, rOrder, rAssign);
    const NDArray& pts = rMesh.Points();
    const std::size_t dim = rMesh.PointDim();

    for (const std::int64_t proc : proc_set) {
        const fs::path pdir = root / ("processor" + std::to_string(proc));
        const fs::path poly = pdir / "constant" / "polyMesh";
        fs::create_directories(poly, ec);
        if (ec && !fs::is_directory(poly))
            throw WriteError("OpenFOAM: could not create directory " + poly.string() + ": " +
                             ec.message());
        std::vector<std::int64_t> cell_addr, cell_local(ncells, -1);
        for (std::size_t c = 0; c < ncells; ++c)
            if (rParts[c] == proc) {
                cell_local[c] = static_cast<std::int64_t>(cell_addr.size());
                cell_addr.push_back(static_cast<std::int64_t>(c));
            }

        std::vector<FoamLocalFace> internal;
        std::vector<std::vector<FoamLocalFace>> by_patch(rOrder.mPatches.size());
        std::map<std::int64_t, std::vector<FoamLocalFace>> by_proc;
        for (std::size_t sf = 0; sf < nfaces; ++sf) {
            const auto gf = static_cast<std::size_t>(rOrder.mNewToOld[sf]);
            const std::int64_t o = rFaces.mOwner[gf];
            const std::int64_t n = rFaces.mNeighbour[gf];
            const auto serial = static_cast<std::int64_t>(sf);
            if (static_cast<std::int64_t>(sf) < rOrder.mNumInternal) {
                const std::int64_t po = rParts[static_cast<std::size_t>(o)];
                const std::int64_t pn = rParts[static_cast<std::size_t>(n)];
                if (po == proc && pn == proc)
                    internal.push_back({serial, false});
                else if (po == proc)
                    by_proc[pn].push_back({serial, false});
                else if (pn == proc)
                    by_proc[po].push_back({serial, true});
            } else if (rParts[static_cast<std::size_t>(o)] == proc && face_patch[sf] >= 0) {
                by_patch[static_cast<std::size_t>(face_patch[sf])].push_back({serial, false});
            }
        }

        // the processor's faces in written order
        std::vector<FoamLocalFace> all = internal;
        std::vector<FoamPatchOut> patches;
        std::vector<std::int64_t> boundary_addr;
        for (std::size_t pi = 0; pi < rOrder.mPatches.size(); ++pi) {
            FoamPatchOut p = rOrder.mPatches[pi];
            p.mStartFace = static_cast<std::int64_t>(all.size());
            p.mNFaces = static_cast<std::int64_t>(by_patch[pi].size());
            p.mExtra.clear();
            all.insert(all.end(), by_patch[pi].begin(), by_patch[pi].end());
            patches.push_back(std::move(p));
            boundary_addr.push_back(static_cast<std::int64_t>(pi));
        }
        for (const auto& [other, list] : by_proc) {
            FoamPatchOut p;
            p.mName = "procBoundary" + std::to_string(proc) + "to" + std::to_string(other);
            p.mType = "processor";
            p.mStartFace = static_cast<std::int64_t>(all.size());
            p.mNFaces = static_cast<std::int64_t>(list.size());
            p.mExtra =
                "        inGroups        List<word> 1(processor);\n"
                "        matchTolerance  0.0001;\n"
                "        transform       unknown;\n"
                "        myProcNo        " +
                std::to_string(proc) + ";\n        neighbProcNo    " + std::to_string(other) +
                ";\n";
            all.insert(all.end(), list.begin(), list.end());
            patches.push_back(std::move(p));
            boundary_addr.push_back(-1);
        }

        // local points: the nodes of those faces, in global order
        std::vector<std::int64_t> point_local(rMesh.NumPoints(), -1);
        for (const FoamLocalFace& lf : all) {
            const auto gf =
                static_cast<std::size_t>(rOrder.mNewToOld[static_cast<std::size_t>(lf.mSerial)]);
            for (std::size_t k = 0; k < rFaces.FaceSize(gf); ++k)
                point_local[static_cast<std::size_t>(rFaces.Face(gf)[k])] = 0;
        }
        std::vector<std::int64_t> point_addr;
        for (std::size_t i = 0; i < point_local.size(); ++i)
            if (point_local[i] == 0) {
                point_local[i] = static_cast<std::int64_t>(point_addr.size());
                point_addr.push_back(static_cast<std::int64_t>(i));
            }

        {
            auto f = foam_open(poly / "points", rOpts.mCompress);
            foam_write_header(f, "vectorField", "points", rOpts);
            if (rOpts.mBinary) {
                f << point_addr.size() << "\n(";
                for (const std::int64_t gp : point_addr)
                    for (const double c : detail::read_point(pts, dim, gp))
                        foam_write_binary_scalar(f, c, rOpts.mScalarBits);
                f << ")\n";
            } else {
                f << point_addr.size() << "\n(\n";
                const detail::CNumber num;
                std::string buf;
                for (const std::int64_t gp : point_addr) {
                    const detail::Vec3 p = detail::read_point(pts, dim, gp);
                    buf += '(';
                    num.Append(buf, "%.16g", p[0]);
                    buf += ' ';
                    num.Append(buf, "%.16g", p[1]);
                    buf += ' ';
                    num.Append(buf, "%.16g", p[2]);
                    buf += ")\n";
                }
                f << buf << ")\n";
            }
        }
        std::vector<std::int64_t> owner, neighbour, face_addr;
        {
            auto f = foam_open(poly / "faces", rOpts.mCompress);
            foam_write_header(f, "faceList", "faces", rOpts);
            f << all.size() << (rOpts.mBinary ? "\n(" : "\n(\n");
            for (std::size_t li = 0; li < all.size(); ++li) {
                const FoamLocalFace& lf = all[li];
                const auto gf = static_cast<std::size_t>(
                    rOrder.mNewToOld[static_cast<std::size_t>(lf.mSerial)]);
                const std::size_t size = rFaces.FaceSize(gf);
                std::vector<std::int64_t> ring(size);
                for (std::size_t k = 0; k < size; ++k) {
                    // OpenFOAM's reverseFace: the first point stays, the rest run backwards
                    const std::size_t src = lf.mFlipped ? (k == 0 ? 0 : size - k) : k;
                    ring[k] = point_local[static_cast<std::size_t>(rFaces.Face(gf)[src])];
                }
                if (rOpts.mBinary) {
                    f << size << "(";
                    for (const std::int64_t v : ring)
                        foam_write_binary_label(f, v, rOpts.mLabelBits);
                    f << ")";
                } else {
                    f << size << "(";
                    for (std::size_t k = 0; k < size; ++k)
                        f << (k ? " " : "") << ring[k];
                    f << ")\n";
                }
                const std::int64_t o = rFaces.mOwner[gf];
                const std::int64_t n = rFaces.mNeighbour[gf];
                owner.push_back(cell_local[static_cast<std::size_t>(lf.mFlipped ? n : o)]);
                if (static_cast<std::int64_t>(li) < static_cast<std::int64_t>(internal.size()))
                    neighbour.push_back(cell_local[static_cast<std::size_t>(n)]);
                face_addr.push_back(lf.mFlipped ? -(lf.mSerial + 1) : lf.mSerial + 1);
            }
            f << ")\n";
        }
        foam_emit_label_list(poly / "owner", "owner", owner, rOpts);
        foam_emit_label_list(poly / "neighbour", "neighbour", neighbour, rOpts);
        {
            auto f = foam_open(poly / "boundary", rOpts.mCompress);
            foam_write_header(f, "polyBoundaryMesh", "boundary", rOpts);
            f << patches.size() << "\n(\n";
            for (const FoamPatchOut& p : patches) {
                f << "    " << p.mName << "\n    {\n";
                f << "        type            " << p.mType << ";\n";
                f << p.mExtra;
                f << "        nFaces          " << p.mNFaces << ";\n";
                f << "        startFace       " << p.mStartFace << ";\n";
                f << "    }\n";
            }
            f << ")\n";
        }
        foam_emit_label_list(poly / "pointProcAddressing", "pointProcAddressing", point_addr,
                             rOpts);
        foam_emit_label_list(poly / "cellProcAddressing", "cellProcAddressing", cell_addr, rOpts);
        foam_emit_label_list(poly / "faceProcAddressing", "faceProcAddressing", face_addr, rOpts);
        foam_emit_label_list(poly / "boundaryProcAddressing", "boundaryProcAddressing",
                             boundary_addr, rOpts);

        // This processor's zones, as decomposePar writes them: every zone on every processor
        // (an empty list where it has no member), with processor-local ids. A face on a
        // processor boundary is in both processors' zones.
        {
            std::vector<std::int64_t> face_local(nfaces, -1);
            for (std::size_t li = 0; li < all.size(); ++li)
                face_local[static_cast<std::size_t>(all[li].mSerial)] =
                    static_cast<std::int64_t>(li);
            auto localize = [&](const std::vector<FoamZoneOut>& rGlobal,
                                const std::vector<std::int64_t>& rMap) {
                std::vector<FoamZoneOut> local;
                for (const auto& [name, ids, flip] : rGlobal) {
                    FoamZoneOut z{name, {}};
                    for (std::size_t i = 0; i < ids.size(); ++i) {
                        const std::int64_t l = rMap[static_cast<std::size_t>(ids[i])];
                        if (l < 0)
                            continue;
                        z.mIds.push_back(l);
                        if (i < flip.size())  // a face turned on this processor turns back
                            z.mFlip.push_back((flip[i] != 0) !=
                                              all[static_cast<std::size_t>(l)].mFlipped);
                    }
                    local.push_back(std::move(z));
                }
                return local;
            };
            auto emit = [&](const char* pFile, const std::vector<FoamZoneOut>& rLocal,
                            const char* pType, const char* pKey) {
                if (rLocal.empty()) {
                    foam_remove_case_file(poly / pFile);
                    return;
                }
                foam_write_zone_file(poly / pFile, pFile, pType, pKey, rLocal, rOpts);
            };
            emit("cellZones", localize(rZones.mCell, cell_local), "cellZone", "cellLabels");
            emit("pointZones", localize(rZones.mPoint, point_local), "pointZone", "pointLabels");
            emit("faceZones", localize(rZones.mFace, face_local), "faceZone", "faceLabels");
            foam_write_sets(poly, localize(rZones.mCellSets, cell_local), "cellSet", rOpts);
            foam_write_sets(poly, localize(rZones.mPointSets, point_local), "pointSet", rOpts);
            foam_write_sets(poly, localize(rZones.mFaceSets, face_local), "faceSet", rOpts);
        }

        // this processor's share of the fields
        std::vector<FoamFieldOut> local;
        for (const FoamFieldOut& field : fields) {
            FoamFieldOut part{
                field.mName, field.mClass, field.mListType, field.mComponents, field.mIsPoint, {},
                {}};
            const std::vector<std::int64_t>& addr = field.mIsPoint ? point_addr : cell_addr;
            for (const std::int64_t g : addr)
                for (std::size_t c = 0; c < field.mComponents; ++c)
                    part.mValues.push_back(
                        field.mValues[static_cast<std::size_t>(g) * field.mComponents + c]);
            // A processor keeps the values of the faces of each original patch it holds.
            for (const FoamFieldOut::PatchValues& pv : field.mPatches) {
                if (by_patch[pv.mPatch].empty())
                    continue;
                FoamFieldOut::PatchValues lpv{pv.mPatch, {}};
                for (const FoamLocalFace& lf : by_patch[pv.mPatch]) {
                    const auto at = static_cast<std::size_t>(lf.mSerial -
                                                             rOrder.mPatches[pv.mPatch].mStartFace);
                    for (std::size_t c = 0; c < field.mComponents; ++c)
                        lpv.mValues.push_back(pv.mValues[at * field.mComponents + c]);
                }
                part.mPatches.push_back(std::move(lpv));
            }
            // A `processor` patch holds the values of the cells across it.
            std::size_t patch = rOrder.mPatches.size();
            for (const auto& [other, list] : by_proc) {
                FoamFieldOut::PatchValues across{patch++, {}};
                if (field.mIsPoint)
                    continue;
                for (const FoamLocalFace& lf : list) {
                    const auto gf = static_cast<std::size_t>(
                        rOrder.mNewToOld[static_cast<std::size_t>(lf.mSerial)]);
                    const auto cell = static_cast<std::size_t>(lf.mFlipped ? rFaces.mOwner[gf]
                                                                           : rFaces.mNeighbour[gf]);
                    for (std::size_t c = 0; c < field.mComponents; ++c)
                        across.mValues.push_back(field.mValues[cell * field.mComponents + c]);
                }
                part.mPatches.push_back(std::move(across));
            }
            local.push_back(std::move(part));
        }
        foam_emit_fields(pdir / rTime, rTime, local, patches, rOpts);
    }
    log::info("Wrote {} processor directories under {}", proc_set.size(), root.string());
}

void foam_write_impl(const std::string& rPath, const Mesh& rMesh, const OpenFoamInfo& rInfo,
                     const OpenFoamWriteOptions& rOpts, const FoamTarget& rTarget,
                     FoamWriteMode Mode) {
    if (rOpts.mBinary && std::endian::native == std::endian::big)
        throw WriteError(
            "OpenFOAM: binary write requested on a big-endian host; OpenFOAM binary files are "
            "little-endian only, and writing big-endian bytes under a 'LSB' arch header would "
            "silently corrupt every value read back");
    if (rOpts.mBinary && rOpts.mLabelBits != 32 && rOpts.mLabelBits != 64)
        throw WriteError("OpenFOAM: label_bits must be 32 or 64");
    if (rOpts.mBinary && rOpts.mScalarBits != 32 && rOpts.mScalarBits != 64)
        throw WriteError("OpenFOAM: scalar_bits must be 32 or 64");

    const detail::GlobalFaces faces = detail::build_global_faces(rMesh);

    if (Mode == FoamWriteMode::FieldsOnly) {
        // The mesh is already on disk; its patch table is rebuilt (quietly: the first step
        // reported any dropped cell) only to know which patch each boundary face went to.
        FoamPatchAssignment assign;
        FoamFaceOrder order;
        if (!faces.mNonCellBlocks.empty() && faces.NumCells() > 0) {
            assign = foam_assign_patches(rMesh, faces, rInfo);
            order = foam_order_faces(faces, assign);
        }
        const fs::path only = foam_region_polymesh_dir(fs::path(rPath), rTarget.mRegion);
        foam_write_fields(foam_case_root(only, rTarget.mRegion), rMesh, faces, order, assign, rOpts,
                          rTarget.mTime, rTarget.mRegion);
        return;
    }

    if (faces.NumCells() == 0)
        throw WriteError(
            "OpenFOAM: the mesh has no volume cells; a polyMesh needs at least one "
            "tetra/pyramid/wedge/hexahedron/polyhedron cell");
    // A 3D block we could not turn into faces would be a silently dropped solid.
    for (std::size_t block : faces.mNonCellBlocks) {
        const auto cb = rMesh.Cells(block);
        const std::string& type = cb.Type();
        if (cell_type_dimension(cell_type_from_name(type)) == 3)
            throw WriteError(detail::format_compat(
                "OpenFOAM: cell type '{}' is 3D but has no face topology in meshio++, so writing "
                "it would silently drop those cells",
                type));
    }
    if (faces.mNumNonManifold > 0)
        throw WriteError(detail::format_compat(
            "OpenFOAM: {} face(s) are shared by three or more cells; a polyMesh face has at most "
            "an owner and one neighbour",
            faces.mNumNonManifold));
    if (faces.mNumUnorientable > 0)
        log::warn(
            "OpenFOAM: {} cell(s) are not closed orientable surfaces; their faces are "
            "written with the winding they arrived with",
            faces.mNumUnorientable);
    if (faces.mNumFlipped > 0)
        log::info("OpenFOAM: rewound {} inverted cell(s) so their faces point outward",
                  faces.mNumFlipped);

    const FoamPatchAssignment assign = foam_assign_patches(rMesh, faces, rInfo);
    if (assign.mNumOrphan > 0) {
        log::warn("OpenFOAM: {} boundary cell(s) match no cell face and are not written",
                  assign.mNumOrphan);
        detail::provenance_note("cells-dropped",
                                std::to_string(assign.mNumOrphan) +
                                    " boundary cell(s) dropped -- they match no cell face");
    }
    if (assign.mNumInternalTagged > 0) {
        log::warn(
            "OpenFOAM: {} boundary cell(s) coincide with an INTERNAL face; OpenFOAM cannot "
            "put such a face on a patch, so they are not written",
            assign.mNumInternalTagged);
        detail::provenance_note("cells-dropped",
                                std::to_string(assign.mNumInternalTagged) +
                                    " boundary cell(s) dropped -- they coincide with an internal "
                                    "face, which OpenFOAM cannot put on a patch");
    }

    const FoamFaceOrder order = foam_order_faces(faces, assign);
    const std::string bad = foam_validate_order(faces, order, assign, rMesh.Points(),
                                                rMesh.PointDim(), rMesh.NumPoints());
    if (!bad.empty())
        throw WriteError("OpenFOAM: internal error, the written face order violates " + bad);

    if (Mode == FoamWriteMode::Decomposed) {
        std::unordered_map<std::int64_t, std::int64_t> global_to_compact;
        for (std::size_t c = 0; c < faces.mCellToGlobal.size(); ++c)
            global_to_compact[faces.mCellToGlobal[c]] = static_cast<std::int64_t>(c);
        std::vector<std::int64_t> old_to_new(faces.NumFaces());
        for (std::size_t i = 0; i < order.mNewToOld.size(); ++i)
            old_to_new[static_cast<std::size_t>(order.mNewToOld[i])] = static_cast<std::int64_t>(i);
        FoamZonesOut zones;
        zones.mCell = foam_collect_cell_zones(rMesh, global_to_compact);
        zones.mPoint = foam_collect_point_zones(rMesh);
        zones.mFace = foam_collect_face_zones(rMesh, faces, global_to_compact, old_to_new);
        zones.mCellSets = foam_collect_cell_zones(rMesh, global_to_compact, true);
        zones.mPointSets = foam_collect_point_zones(rMesh, true);
        zones.mFaceSets =
            foam_collect_face_zones(rMesh, faces, global_to_compact, old_to_new, true);
        foam_write_decomposed(rPath, rMesh, faces, order, assign, rOpts, *rTarget.mParts,
                              rTarget.mTime, zones);
        return;
    }

    const fs::path poly = foam_region_polymesh_dir(fs::path(rPath), rTarget.mRegion);
    std::error_code ec;
    fs::create_directories(poly, ec);
    if (ec && !fs::is_directory(poly))
        throw WriteError("OpenFOAM: could not create directory " + poly.string() + ": " +
                         ec.message());
    if (fs::path(rPath).extension() == ".foam") {
        // The marker file is what makes the case openable by ParaView and by
        // this reader's own `.foam` branch.
        auto marker = detail::make_classic_ofstream(rPath, std::ios::binary);
    }

    // Companion files this writer does not produce but OpenFOAM would read.
    // Leaving a stale one behind corrupts the case, so remove exactly these --
    // never the whole directory, which may hold a user's own files.
    // `cellZones`/`faceZones`/`pointZones` are handled separately below: this
    // writer produces them once the mesh carries the matching `Region` kind,
    // and only deletes a stale one when it no longer does (so an old zone
    // file is not left behind once its region is removed from the mesh).
    for (const char* name : {"meshModifiers", "boundaryProcAddressing", "cellProcAddressing",
                             "faceProcAddressing", "pointProcAddressing", "cellLevel", "pointLevel",
                             "level0Edge", "refinementHistory", "surfaceIndex"}) {
        if (foam_remove_case_file(poly / name))
            log::info("OpenFOAM: removed stale {}", name);
    }

    const NDArray& pts = rMesh.Points();
    const std::size_t dim = rMesh.PointDim();
    const std::size_t np = rMesh.NumPoints();

    {
        auto f = foam_open(poly / "points", rOpts.mCompress);
        foam_write_header(f, "vectorField", "points", rOpts);
        // The count MUST be on a line of its own: every ASCII parser here takes
        // "the first line that is entirely digits" as the count, so `8(` would
        // be read as data and the list would come back EMPTY, not as an error.
        if (rOpts.mBinary) {
            f << np << "\n(";
            for (std::size_t i = 0; i < np; ++i) {
                const detail::Vec3 p = detail::read_point(pts, dim, static_cast<std::int64_t>(i));
                for (double c : p)
                    foam_write_binary_scalar(f, c, rOpts.mScalarBits);
            }
            f << ")\n";
        } else {
            f << np << "\n(\n";
            // `f << std::setprecision(16) << x` on this classic-locale stream,
            // with no float field set, prints exactly printf's "%.16g"; rows are
            // formatted that way in parallel chunks (row_writer.hpp).
            const detail::CNumber num;
            detail::write_row_chunks(
                f, np, [&](std::size_t First, std::size_t Last, std::string& rBuf) {
                    for (std::size_t i = First; i < Last; ++i) {
                        const detail::Vec3 p =
                            detail::read_point(pts, dim, static_cast<std::int64_t>(i));
                        rBuf += '(';
                        num.Append(rBuf, "%.16g", p[0]);
                        rBuf += ' ';
                        num.Append(rBuf, "%.16g", p[1]);
                        rBuf += ' ';
                        num.Append(rBuf, "%.16g", p[2]);
                        rBuf += ")\n";
                    }
                });
            f << ")\n";
        }
    }
    {
        auto f = foam_open(poly / "faces", rOpts.mCompress);
        foam_write_header(f, "faceList", "faces", rOpts);
        // Non-contiguous, so each face is its own length-prefixed labelList,
        // in binary exactly as in ASCII -- the same shape read_binary_faces
        // (this file's own reader) expects, not CompactListList.
        if (rOpts.mBinary) {
            f << order.mNewToOld.size() << "\n(";
            for (std::int64_t old : order.mNewToOld) {
                const std::size_t fi = static_cast<std::size_t>(old);
                f << faces.FaceSize(fi) << "(";
                for (std::size_t k = 0; k < faces.FaceSize(fi); ++k)
                    foam_write_binary_label(f, faces.Face(fi)[k], rOpts.mLabelBits);
                f << ")";
            }
            f << ")\n";
        } else {
            f << order.mNewToOld.size() << "\n(\n";
            for (std::int64_t old : order.mNewToOld) {
                const std::size_t fi = static_cast<std::size_t>(old);
                f << faces.FaceSize(fi) << "(";
                for (std::size_t k = 0; k < faces.FaceSize(fi); ++k)
                    f << (k ? " " : "") << faces.Face(fi)[k];
                f << ")\n";
            }
            f << ")\n";
        }
    }
    {
        auto f = foam_open(poly / "owner", rOpts.mCompress);
        foam_write_header(f, "labelList", "owner", rOpts);
        if (rOpts.mBinary) {
            f << order.mNewToOld.size() << "\n(";
            for (std::int64_t old : order.mNewToOld)
                foam_write_binary_label(f, faces.mOwner[static_cast<std::size_t>(old)],
                                        rOpts.mLabelBits);
            f << ")\n";
        } else {
            f << order.mNewToOld.size() << "\n(\n";
            for (std::int64_t old : order.mNewToOld)
                f << faces.mOwner[static_cast<std::size_t>(old)] << "\n";
            f << ")\n";
        }
    }
    {
        // Always written, even with zero entries: a stale `neighbour` left from
        // a previous, larger case is one of the nastiest ways to corrupt one.
        // OpenFOAM's `neighbour` holds ONLY internal faces -- our own reader
        // also accepts a -1-padded full-length list, which is exactly why a
        // round trip through it is a weak oracle for this writer.
        auto f = foam_open(poly / "neighbour", rOpts.mCompress);
        foam_write_header(f, "labelList", "neighbour", rOpts);
        if (rOpts.mBinary) {
            f << order.mNumInternal << "\n(";
            for (std::int64_t i = 0; i < order.mNumInternal; ++i)
                foam_write_binary_label(f,
                                        faces.mNeighbour[static_cast<std::size_t>(
                                            order.mNewToOld[static_cast<std::size_t>(i)])],
                                        rOpts.mLabelBits);
            f << ")\n";
        } else {
            f << order.mNumInternal << "\n(\n";
            for (std::int64_t i = 0; i < order.mNumInternal; ++i)
                f << faces.mNeighbour[static_cast<std::size_t>(
                         order.mNewToOld[static_cast<std::size_t>(i)])]
                  << "\n";
            f << ")\n";
        }
    }
    {
        auto f = foam_open(poly / "boundary", rOpts.mCompress);
        foam_write_header(f, "polyBoundaryMesh", "boundary", rOpts);
        f << order.mPatches.size() << "\n(\n";
        for (const FoamPatchOut& p : order.mPatches) {
            f << "    " << p.mName << "\n    {\n";
            f << "        type            " << p.mType << ";\n";
            f << "        nFaces          " << p.mNFaces << ";\n";
            f << "        startFace       " << p.mStartFace << ";\n";
            f << "    }\n";
        }
        f << ")\n";
    }

    // ---- zones from named regions (cellZones/faceZones/pointZones) ----
    {
        std::unordered_map<std::int64_t, std::int64_t> global_to_compact;
        for (std::size_t c = 0; c < faces.mCellToGlobal.size(); ++c)
            global_to_compact[faces.mCellToGlobal[c]] = static_cast<std::int64_t>(c);
        std::vector<std::int64_t> old_to_new(faces.NumFaces());
        for (std::size_t i = 0; i < order.mNewToOld.size(); ++i)
            old_to_new[static_cast<std::size_t>(order.mNewToOld[i])] = static_cast<std::int64_t>(i);

        auto write_or_remove = [&](const char* pFile, const std::vector<FoamZoneOut>& rZones,
                                   const char* pZoneType, const char* pLabelKey) {
            if (rZones.empty()) {
                if (foam_remove_case_file(poly / pFile))
                    log::info("OpenFOAM: removed stale {}", pFile);
                return;
            }
            foam_write_zone_file(poly / pFile, pFile, pZoneType, pLabelKey, rZones, rOpts);
        };

        write_or_remove("cellZones", foam_collect_cell_zones(rMesh, global_to_compact), "cellZone",
                        "cellLabels");
        write_or_remove("pointZones", foam_collect_point_zones(rMesh), "pointZone", "pointLabels");
        write_or_remove("faceZones",
                        foam_collect_face_zones(rMesh, faces, global_to_compact, old_to_new),
                        "faceZone", "faceLabels");

        // Regions named `set:<name>` go to `polyMesh/sets/<name>`.
        const auto write_sets = [&](const std::vector<FoamZoneOut>& rSets, const char* pClass) {
            foam_write_sets(poly, rSets, pClass, rOpts);
        };
        write_sets(foam_collect_cell_zones(rMesh, global_to_compact, true), "cellSet");
        write_sets(foam_collect_point_zones(rMesh, true), "pointSet");
        write_sets(foam_collect_face_zones(rMesh, faces, global_to_compact, old_to_new, true),
                   "faceSet");
    }

    foam_write_fields(foam_case_root(poly, rTarget.mRegion), rMesh, faces, order, assign, rOpts,
                      rTarget.mTime, rTarget.mRegion);

    log::info("Wrote polyMesh to {} ({} cells, {} faces, {} internal, {} patches)", poly.string(),
              faces.NumCells(), order.mNewToOld.size(), order.mNumInternal, order.mPatches.size());
}

/// A time directory's name for a time value: the shortest %.15g form, the way OpenFOAM
/// names them (`0.5`, `1e-05`).
std::string foam_time_name(double Time) {
    const detail::CNumber num;
    std::string name;
    num.Append(name, "%.15g", Time);
    return name;
}

}  // namespace

void write_openfoam(const std::string& rPath, const Mesh& rMesh, const OpenFoamInfo& rInfo,
                    const OpenFoamWriteOptions& rOpts) {
    foam_write_impl(rPath, rMesh, rInfo, rOpts, FoamTarget{}, FoamWriteMode::Full);
}

void write_openfoam(const std::string& rPath, const Mesh& rMesh, const OpenFoamInfo& rInfo) {
    write_openfoam(rPath, rMesh, rInfo, OpenFoamWriteOptions{});
}

void write_openfoam_region(const std::string& rPath, const Mesh& rMesh, const OpenFoamInfo& rInfo,
                           const OpenFoamWriteOptions& rOpts, const std::string& rRegion) {
    FoamTarget target;
    target.mRegion = rRegion;
    foam_write_impl(rPath, rMesh, rInfo, rOpts, target, FoamWriteMode::Full);
}

void write_openfoam_decomposed(const std::string& rPath, const Mesh& rMesh,
                               const OpenFoamInfo& rInfo, const OpenFoamWriteOptions& rOptions) {
    if (!rMesh.HasCellData(detail::kPartitionPart) ||
        rMesh.CellDataNumBlocks(detail::kPartitionPart) != rMesh.NumCellBlocks())
        throw WriteError(
            "OpenFOAM: a decomposed case needs cell_data[\"partition:part\"] on every cell "
            "block (meshioplusplus.partition_labels)");
    const detail::GlobalFaces faces = detail::build_global_faces(rMesh);
    const std::vector<std::int64_t> bases = detail::block_bases(rMesh);
    std::vector<std::int64_t> parts(faces.NumCells());
    for (std::size_t c = 0; c < parts.size(); ++c) {
        const auto [block, row] = detail::global_to_block_row(bases, faces.mCellToGlobal[c]);
        parts[c] = detail::read_int(rMesh.CellData(detail::kPartitionPart, block),
                                    static_cast<std::size_t>(row));
    }
    FoamTarget target;
    target.mParts = &parts;
    foam_write_impl(rPath, rMesh, rInfo, rOptions, target, FoamWriteMode::Decomposed);
}

namespace {

/// `constant/regionProperties` of the case @p rPath names (a `.foam` file or a case directory).
fs::path foam_region_properties_path(const std::string& rPath) {
    const fs::path given(rPath);
    const fs::path root = given.extension() == ".foam" ? given.parent_path() : given;
    return root / "constant" / "regionProperties";
}

/// A name that can sit in a `regionProperties` list unquoted: one OpenFOAM word.
bool foam_region_properties_word_ok(const std::string& rWord) {
    if (rWord.empty())
        return false;
    for (const char c : rWord)
        if (static_cast<unsigned char>(c) <= ' ' || static_cast<unsigned char>(c) >= 127 ||
            std::strchr("(){};\"'#$/\\", c) != nullptr)
            return false;
    return true;
}

/// The words of @p rText, with `(`, `)` and `;` as words of their own.
std::vector<std::string> foam_region_properties_tokens(const std::string& rText) {
    std::vector<std::string> tokens;
    std::string word;
    const auto flush = [&] {
        if (!word.empty())
            tokens.push_back(std::move(word));
        word.clear();
    };
    for (const char c : rText) {
        if (std::isspace(static_cast<unsigned char>(c))) {
            flush();
        } else if (c == '(' || c == ')' || c == ';') {
            flush();
            tokens.emplace_back(1, c);
        } else {
            word.push_back(c);
        }
    }
    flush();
    return tokens;
}

}  // namespace

void write_openfoam_region_properties(const std::string& rPath,
                                      const std::vector<OpenFoamRegionGroup>& rGroups) {
    if (rGroups.empty())
        throw WriteError("OpenFOAM: regionProperties needs at least one family of regions");
    if (fs::path(rPath).filename() == "polyMesh")
        throw WriteError(
            "OpenFOAM: regionProperties belongs to a case (a .foam file or a case directory), not "
            "a polyMesh directory");
    std::set<std::string> families, regions;
    for (const OpenFoamRegionGroup& group : rGroups) {
        if (!foam_region_properties_word_ok(group.mFamily))
            throw WriteError("OpenFOAM: invalid regionProperties family name '" + group.mFamily +
                             "'");
        if (!families.insert(group.mFamily).second)
            throw WriteError("OpenFOAM: regionProperties lists the family '" + group.mFamily +
                             "' twice");
        if (group.mRegions.empty())
            throw WriteError("OpenFOAM: regionProperties family '" + group.mFamily +
                             "' has no region");
        for (const std::string& region : group.mRegions) {
            if (!foam_region_properties_word_ok(region) || region[0] == '.')
                throw WriteError("OpenFOAM: invalid region name '" + region + "'");
            if (!regions.insert(region).second)
                throw WriteError("OpenFOAM: regionProperties lists the region '" + region +
                                 "' twice");
        }
    }
    const fs::path file = foam_region_properties_path(rPath);
    std::error_code ec;
    fs::create_directories(file.parent_path(), ec);
    if (ec && !fs::is_directory(file.parent_path()))
        throw WriteError("OpenFOAM: could not create directory " + file.parent_path().string() +
                         ": " + ec.message());
    auto f = foam_open(file, false);
    foam_write_header(f, "dictionary", "regionProperties", OpenFoamWriteOptions{}, "constant");
    f << "regions\n(\n";
    for (const OpenFoamRegionGroup& group : rGroups) {
        f << "    " << group.mFamily << " (";
        for (std::size_t i = 0; i < group.mRegions.size(); ++i)
            f << (i ? " " : "") << group.mRegions[i];
        f << ")\n";
    }
    f << ");\n";
}

std::vector<OpenFoamRegionGroup> read_openfoam_region_properties(const std::string& rPath) {
    const fs::path file = foam_region_properties_path(rPath);
    if (!foam_file_exists(file))
        throw ReadError("OpenFOAM: no " + file.string());
    const std::vector<std::string> tokens =
        foam_region_properties_tokens(strip_comments_and_header(read_whole(file.string()).View()));
    const auto bad = [&](const std::string& rWhy) {
        return ReadError("OpenFOAM: " + file.string() + ": " + rWhy);
    };
    std::size_t i = 0;
    while (i < tokens.size() && tokens[i] != "regions")
        ++i;
    if (i + 1 >= tokens.size() || tokens[i + 1] != "(")
        throw bad("no `regions ( family (names) ... )` list");
    std::vector<OpenFoamRegionGroup> groups;
    for (i += 2;;) {
        if (i >= tokens.size())
            throw bad("the `regions` list is not closed");
        if (tokens[i] == ")")
            break;
        OpenFoamRegionGroup group;
        group.mFamily = tokens[i++];
        if (group.mFamily == "(" || group.mFamily == ";" || i >= tokens.size() || tokens[i] != "(")
            throw bad("expected `family (regions)`, found '" + group.mFamily + "'");
        for (++i;; ++i) {
            if (i >= tokens.size() || tokens[i] == "(" || tokens[i] == ";")
                throw bad("the region list of '" + group.mFamily + "' is not closed");
            if (tokens[i] == ")") {
                ++i;
                break;
            }
            group.mRegions.push_back(tokens[i]);
        }
        groups.push_back(std::move(group));
    }
    return groups;
}

struct OpenFoamSeriesWriter::Impl {
    std::string mPath;
    OpenFoamInfo mInfo;
    OpenFoamWriteOptions mOptions;
    std::string mRegion;
    std::size_t mSteps = 0;
    std::size_t mPoints = 0;
    std::vector<std::pair<std::string, std::size_t>> mBlocks;  // type, cells
    std::vector<std::string> mTimes;
};

OpenFoamSeriesWriter::OpenFoamSeriesWriter(const std::string& rPath, const OpenFoamInfo& rInfo,
                                           const OpenFoamWriteOptions& rOptions,
                                           const std::string& rRegion)
    : mpImpl(std::make_unique<Impl>()) {
    mpImpl->mPath = rPath;
    mpImpl->mInfo = rInfo;
    mpImpl->mOptions = rOptions;
    mpImpl->mRegion = rRegion;
}

OpenFoamSeriesWriter::~OpenFoamSeriesWriter() = default;
OpenFoamSeriesWriter::OpenFoamSeriesWriter(OpenFoamSeriesWriter&&) noexcept = default;
OpenFoamSeriesWriter& OpenFoamSeriesWriter::operator=(OpenFoamSeriesWriter&&) noexcept = default;

void OpenFoamSeriesWriter::Write(double Time, const Mesh& rMesh) {
    if (!mpImpl)
        throw WriteError("OpenFOAM: series: the writer was moved from");
    Impl& s = *mpImpl;
    std::vector<std::pair<std::string, std::size_t>> blocks;
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b)
        blocks.emplace_back(std::string(rMesh.Cells(b).Type()), rMesh.Cells(b).NumCells());
    const std::string name = foam_time_name(Time);
    if (std::find(s.mTimes.begin(), s.mTimes.end(), name) != s.mTimes.end())
        throw WriteError("OpenFOAM: series: two steps share the time directory '" + name + "'");
    FoamTarget target;
    target.mRegion = s.mRegion;
    target.mTime = name;
    if (s.mSteps == 0) {
        s.mPoints = rMesh.NumPoints();
        s.mBlocks = blocks;
        foam_write_impl(s.mPath, rMesh, s.mInfo, s.mOptions, target, FoamWriteMode::Full);
    } else {
        if (rMesh.NumPoints() != s.mPoints || blocks != s.mBlocks)
            throw WriteError("OpenFOAM: series: step " + std::to_string(s.mSteps) +
                             "'s points or cells differ from the first step's; a case holds one "
                             "polyMesh -- write one case per step with '{step}'");
        foam_write_impl(s.mPath, rMesh, s.mInfo, s.mOptions, target, FoamWriteMode::FieldsOnly);
    }
    s.mTimes.push_back(name);
    ++s.mSteps;
}

std::size_t OpenFoamSeriesWriter::NumSteps() const noexcept {
    return mpImpl ? mpImpl->mSteps : 0;
}

void OpenFoamSeriesWriter::Finalize() {
    if (mpImpl && mpImpl->mSteps == 0)
        throw WriteError("OpenFOAM: series: no step was written");
}

}  // namespace meshioplusplus
