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
#pragma once

/**
 * @file formats/gid_common.hpp
 * @brief Path/flavour helpers shared by the GiD writer and reader.
 *
 * A **format-private** header (the `formats/xdmf_doc.hpp` precedent, included
 * by both `xdmf.cpp` and `xdmf_time_series.cpp`): it lives beside the `.cpp`
 * files rather than under `src/cpp/include/`, because nothing outside this
 * format needs it and no installed header may name it. The amalgamator
 * resolves a quoted include against the including file's own directory first,
 * so it is inlined exactly once with no generator change.
 *
 * These three helpers used to sit in `gid.cpp`'s anonymous namespace **inside**
 * its `#ifdef MESHIOPLUSPLUS_HAS_GIDPOST` guard. They moved here for two
 * reasons, and both matter:
 *
 *  1. The **reader needs them but must not be behind that guard.** gidpost is
 *     a write-only library; reading a GiD file is ordinary text/record parsing
 *     whose real dependencies are per-flavour (ASCII: none, binary: zlib,
 *     HDF5: HDF5), not "was gidpost compiled in". Leaving them behind the
 *     guard would have forced the reader behind it too, and a zlib-less build
 *     (the statically-linked release CLI binaries, the Windows wheels) would
 *     then carry no GiD reader for no reason at all.
 *  2. They are in a **named** namespace, not an anonymous one, because the
 *     amalgamation concatenates every `.cpp` under `src/cpp/src/` into a single
 *     translation unit -- two files each carrying an anonymous-namespace
 *     `gid_has_suffix` would be a redefinition there even though they compile
 *     fine separately.
 */

// System includes
#include <array>
#include <cstddef>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/formats/gid.hpp"
#include "../detail/text_utils.hpp"
#include "meshioplusplus/detail/node_order.hpp"

namespace meshioplusplus {
namespace gid_detail {

/// True when @p rS ends with @p rSuffix.
inline bool gid_has_suffix(const std::string& rS, const std::string& rSuffix) {
    return std::string_view(rS).ends_with(rSuffix);
}

/**
 * @brief Resolves `GidMode::Auto` against a path's extension.
 *
 * `.post.bin` -> Binary, `.post.h5` -> Hdf5, anything else (including
 * `.post.msh`/`.post.res`) -> Ascii. A non-`Auto` mode passes through.
 *
 * @note On the READ side this is only the first guess: `read_gid` additionally
 * sniffs the leading bytes, because a `.post.msh` may legitimately be gzipped
 * (gidpost's `GiD_PostAsciiZipped` writes the same ASCII text through
 * `gzprintf`), and the extension alone cannot say so.
 */
inline GidMode gid_resolve_mode(const std::string& rPath, GidMode mode) {
    if (mode != GidMode::Auto)
        return mode;
    if (gid_has_suffix(rPath, ".post.bin"))
        return GidMode::Binary;
    if (gid_has_suffix(rPath, ".post.h5"))
        return GidMode::Hdf5;
    return GidMode::Ascii;
}

/**
 * @brief `"<stem>.post.msh"` <-> `"<stem>.post.res"`.
 *
 * An arbitrary path is treated as the stem itself (the
 * `ensight_case_geo_paths` precedent, generalized to a third case since gid's
 * two known suffixes share the same length).
 *
 * @return `{mesh path, result path}`.
 */
inline std::pair<std::string, std::string> gid_ascii_paths(const std::string& rPath) {
    if (gid_has_suffix(rPath, ".post.msh"))
        return {rPath, rPath.substr(0, rPath.size() - 3) + "res"};
    if (gid_has_suffix(rPath, ".post.res"))
        return {rPath.substr(0, rPath.size() - 3) + "msh", rPath};
    return {rPath + ".post.msh", rPath + ".post.res"};
}

/**
 * @brief The one `{GidResultType, GiD spelling, legal component counts}`
 * table, shared by the writer and the reader.
 *
 * Counts are gidpost's own `_ResultTypeInfo` (`gidpostInt.c`); spellings are
 * what `GetResultTypeName` emits and what a `.post.res` `Result` header
 * therefore carries. A single table because the reader validates counts it
 * parsed and the writer validates counts it is about to emit -- two
 * transcriptions of an irregular nine-row table would drift, and a wrong row
 * produces a plausible-looking file rather than an error.
 *
 * A zero terminates the count list (gidpost's own convention).
 */
struct GidResultTypeEntry {
    GidResultType mType;
    const char* mName;
    std::array<std::size_t, 3> mDims;  // zero-terminated
};

inline const std::vector<GidResultTypeEntry>& gid_result_type_table() {
    static const std::vector<GidResultTypeEntry> table = {
        {GidResultType::Scalar, "Scalar", {1, 0, 0}},
        {GidResultType::Vector, "Vector", {2, 3, 4}},
        {GidResultType::Matrix, "Matrix", {3, 6, 0}},
        {GidResultType::PlainDeformationMatrix, "PlainDeformationMatrix", {4, 0, 0}},
        {GidResultType::MainMatrix, "MainMatrix", {12, 0, 0}},
        {GidResultType::LocalAxes, "LocalAxes", {3, 0, 0}},
        {GidResultType::ComplexScalar, "ComplexScalar", {2, 0, 0}},
        {GidResultType::ComplexVector, "ComplexVector", {4, 6, 0}},
        {GidResultType::ComplexMatrix, "ComplexMatrix", {6, 12, 0}},
    };
    return table;
}

/// The entry for @p type, or nullptr when @p type is out of range (which a
/// caller-supplied `field_data` value can be).
inline const GidResultTypeEntry* gid_find_result_type(GidResultType type) {
    for (const GidResultTypeEntry& e : gid_result_type_table())
        if (e.mType == type)
            return &e;
    return nullptr;
}

/// Human-readable legal counts for @p type, for an error message.
inline std::string gid_legal_dims_text(const GidResultTypeEntry& rEntry) {
    std::string out;
    for (std::size_t d : rEntry.mDims) {
        if (d == 0)
            break;
        if (!out.empty())
            out += ", ";
        out += std::to_string(d);
    }
    return out;
}

/**
 * @brief The type the writer picks for a @p k -component array with no
 * declaration, or nullptr when it would split the array into k scalars.
 *
 * Shared so the reader can decide whether a declaration carries information:
 * it records one only when the file's declared type differs from what this
 * would have inferred, which is what keeps an ordinary scalar/3-vector round
 * trip free of `gid:result_type:*` noise (the all-zero-material-column rule).
 */
inline const GidResultTypeEntry* gid_inferred_result_type(std::size_t k) {
    if (k == 1)
        return gid_find_result_type(GidResultType::Scalar);
    if (k == 2 || k == 3)
        return gid_find_result_type(GidResultType::Vector);
    return nullptr;
}

/**
 * @brief Node-slot permutations for the three quadratic cell types whose GiD
 * ordering was, until now, "not independently verified" -- `hexahedron27`,
 * `wedge15`, `pyramid13`.
 *
 * Shared between the writer and the reader for the same reason the result
 * type table above is: a permutation transcribed twice risks two silently
 * different tables, and a wrong entry here does not fail loudly -- it writes
 * or reads a plausible file with quietly transposed quadratic nodes.
 *
 * ## Derivation
 *
 * Every entry meshio++ already supported was cross-checked against Kratos
 * Multiphysics's production GiD writer; these three were refused because no
 * such cross-check existed. Read from Kratos's own geometry classes
 * (`kratos/geometries/hexahedra_3d_27.h`, `prism_3d_15.h`, `pyramid_3d_13.h`)
 * and independently confirmed against Kratos's Kratos-to-VTK conversion
 * utility (`kratos/input_output/vtk_output.cpp`, mirrored in
 * `ensight_output.cpp`) -- an Element-agnostic source, unlike the
 * Hexahedra3D20 reorder in `gid_mesh_container.h`, which the research
 * confirming this table found lives only in that file's *Conditions*-writing
 * path (elements are written with no reorder at all). That does not change
 * `hexahedron20`'s own identity mapping below -- `vtk_output.cpp`'s
 * conversion, which every Hexahedra3D20 element or condition goes through for
 * VTK/EnSight output, independently reproduces the identical swap -- but it
 * is the more precise citation and the one these three lean on, since two of
 * them (`hexahedron27`, `wedge15`) have no GiD-specific Kratos precedent at
 * all beyond "no reorder is applied", and the third (`pyramid13`) has no
 * Kratos GiD precedent whatsoever -- Kratos never registers a GiD mesh
 * container for any pyramid, of any order, so its ordering rests on Kratos's
 * internal geometry convention alone (confirmed to already equal VTK's own
 * convention by `vtk_output.cpp` explicitly skipping it: `Pyramid3D13` falls
 * through that function's `else` branch, needing no conversion).
 *
 * `hexahedron27`: meshio++'s own table (`cell_subdivision.cpp`) orders edges
 * 8-11 bottom ring, 12-15 TOP ring, 16-19 verticals; Kratos's internal order
 * is 8-11 bottom ring, 12-15 VERTICALS, 16-19 top ring -- the reverse split.
 * Face centres 20-25 also disagree: meshio++ orders them x-min/x-max/y-min/
 * y-max/bottom/top, Kratos orders them bottom/y-min/x-max/y-max/x-min/top.
 * Body centre 26 agrees. The permutation (the node-ordering registry's "gid"
 * entry) is `dst[c] = src[p[c]]` (the
 * `med_node_perm()`/`flatten_f`/`unflatten_f` convention already used
 * elsewhere in this repo, reused rather than reinvented) mapping a
 * GiD/Kratos slot to the meshio++ index holding the same edge/face/body; it
 * is self-inverse (an involution), like every other permutation this
 * convention has produced so far, and matches `vtk_output.cpp`'s own
 * Kratos-index array verbatim.
 *
 * `wedge15`: meshio++ orders edges 6-8 bottom triangle, 9-11 TOP triangle,
 * 12-14 verticals; Kratos orders 6-8 bottom triangle, 9-11 VERTICALS, 12-14
 * top triangle -- the same reverse-split pattern, and again self-inverse.
 *
 * `pyramid13`: identical in both conventions (base-ring edges 5-8, apex
 * edges 9-12) -- no permutation.
 */
/// The gather table for @p rMeshioName / @p nnode, or nullptr for identity
/// (either because the type needs none, like `pyramid13`, or because it is
/// not in the table at all -- every OTHER GiD-supported type is identity).
/// The tables are the "gid" entries of the node-ordering registry
/// (detail/node_order.cpp): with @p ToMeshio, meshio++ slot j receives GiD
/// file slot perm[j] (reading); otherwise GiD slot j receives meshio++ node
/// perm[j] (writing).
inline const int* gid_cell_perm(const std::string& rMeshioName, std::size_t nnode, bool ToMeshio) {
    const detail::NodeOrder* order = detail::node_order("gid", rMeshioName);
    if (!order || order->mToMeshio.size() != nnode)
        return nullptr;
    return ToMeshio ? order->mToMeshio.data() : order->mFromMeshio.data();
}

/**
 * @brief Which Gauss-point counts GiD can place itself (`Natural Coordinates:
 * Internal`), per meshio++ cell type, and how many natural-coordinate
 * components a `Given` point needs for that type.
 *
 * Transcribed from CIMNE's GiD Customization Manual. Shared between the writer
 * (which must refuse an Internal-impossible count that supplies no
 * coordinates) and the reader (which must know a Given set's coordinate width
 * to round-trip it) -- two transcriptions of an irregular six-row table would
 * drift silently, and the failure mode is a file GiD rejects rather than an
 * error meshio++ raises.
 *
 * `mCoordDim == 0` marks the line family, which is special twice over: it
 * accepts **any** count Internally (equally spaced), and GiD forbids `Given`
 * for it outright. `mAnyCount` therefore implies "never needs coordinates".
 *
 * A zero terminates the count list, the same convention
 * `GidResultTypeEntry::mDims` uses.
 */
struct GidGaussCountEntry {
    const char* mMeshioName;
    std::array<std::size_t, 3> mInternalCounts;  // zero-terminated
    bool mAnyCount;                              // line family: any G, Given forbidden
    std::size_t mCoordDim;                       // 0 = Given not permitted
};

inline const std::vector<GidGaussCountEntry>& gid_gauss_count_table() {
    static const std::vector<GidGaussCountEntry> table = {
        // 2-D families: natural coordinates are (a, b).
        {"triangle", {1, 3, 6}, false, 2},
        {"quad", {1, 4, 9}, false, 2},
        // 3-D families: natural coordinates are (a, b, c).
        {"tetra", {1, 4, 10}, false, 3},
        {"hexahedron", {1, 8, 27}, false, 3},
        {"wedge", {1, 6, 0}, false, 3},
        {"pyramid", {1, 5, 0}, false, 3},
        // Line elements: any count, equally spaced; Given is forbidden.
        {"line", {0, 0, 0}, true, 0},
    };
    return table;
}

/**
 * @brief The Gauss-count entry governing @p rMeshioName, or nullptr.
 *
 * Higher-order variants share their base family's Gauss-point rules (a
 * `tetra10` is still a tetrahedron as far as quadrature goes), so the lookup
 * matches on the longest table name that prefixes the type -- `hexahedron27`
 * -> `hexahedron`, `triangle6` -> `triangle`, `line3` -> `line`. Matching on
 * the longest entry matters: `quad` must not swallow a name that a longer
 * entry would claim, and this keeps the table one row per family rather than
 * one per concrete type.
 */
inline const GidGaussCountEntry* gid_find_gauss_counts(const std::string& rMeshioName) {
    const GidGaussCountEntry* best = nullptr;
    for (const GidGaussCountEntry& e : gid_gauss_count_table()) {
        const std::string name = e.mMeshioName;
        if (rMeshioName.rfind(name, 0) != 0)
            continue;
        if (best == nullptr || name.size() > std::string(best->mMeshioName).size())
            best = &e;
    }
    return best;
}

/// Whether GiD can place @p g points itself for @p rMeshioName (so the set may
/// be written `Natural Coordinates: Internal`). An unknown type is permissive:
/// only counts we positively know to be impossible are refused.
inline bool gid_gauss_count_is_internal(const std::string& rMeshioName, std::size_t g) {
    const GidGaussCountEntry* e = gid_find_gauss_counts(rMeshioName);
    if (e == nullptr)
        return true;
    if (e->mAnyCount)
        return g >= 1;
    for (std::size_t c : e->mInternalCounts) {
        if (c == 0)
            break;
        if (c == g)
            return true;
    }
    return false;
}

/// Human-readable Internal-legal counts for @p rMeshioName, for an error
/// message ("any count" for the line family).
inline std::string gid_internal_counts_text(const GidGaussCountEntry& rEntry) {
    if (rEntry.mAnyCount)
        return "any count";
    std::string out;
    for (std::size_t c : rEntry.mInternalCounts) {
        if (c == 0)
            break;
        if (!out.empty())
            out += ", ";
        out += std::to_string(c);
    }
    return out;
}

/// The `field_data` key carrying a `(cell type, G)` set's natural coordinates.
inline std::string gid_gauss_coords_key(const std::string& rMeshioName, std::size_t g) {
    return std::string(kGidGaussCoordsPrefix) + rMeshioName + ":" + std::to_string(g);
}

}  // namespace gid_detail
}  // namespace meshioplusplus
