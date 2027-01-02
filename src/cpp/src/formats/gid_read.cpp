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
// The GiD postprocess READER. See gid.hpp for the format's documentation.
//
// Deliberately a separate translation unit from gid.cpp (the vtu.cpp /
// vtu_read.cpp split precedent), and deliberately OUTSIDE that file's
// MESHIOPLUSPLUS_HAS_GIDPOST guard: gidpost is a write-only library, so
// reading needs none of it. The reader's real dependencies are per flavour --
// ASCII needs nothing, the gzip-wrapped flavours need zlib, HDF5 needs HDF5 --
// which is what makes `gid` readable in strictly more build configurations
// than it is writable.

// System includes
#include <cstdint>
#include <cstdlib>
#include <algorithm>
#include <cctype>
#include <cstring>
#include <optional>
#include <map>
#include <string>
#include <stdexcept>
#include <unordered_map>
#include <vector>

// Project includes
#include "../detail/library_lock.hpp"
#include "meshioplusplus/detail/fast_number.hpp"
#include "meshioplusplus/detail/file_source.hpp"
#include "../detail/text_cursor.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/detail/zlib_inflate.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/gid.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/ndarray.hpp"

#include "gid_common.hpp"

#ifdef MESHIOPLUSPLUS_HAS_HDF5
#include "meshioplusplus/detail/hdf5_util.hpp"
#include "../detail/typed_view.hpp"
#endif

namespace meshioplusplus {

namespace {

using gid_detail::gid_ascii_paths;
using gid_detail::gid_resolve_mode;

// ---------------------------------------------------------------------------
// Cell-type mapping: (GiD ElemType name, Nnode) -> meshio++ type.
//
// The inverse of gid.cpp's own write table, and deliberately no larger. GiD's
// legal Nnode values per type (from gidpost's own ValidateConnectivity) are
// wider than what meshio++ can map: Hexahedra also admits 27, Prism 15 and
// Pyramid 13. Those three are exactly the orderings the writer refuses because
// they were never independently verified against GiD's own geometry -- so the
// reader refuses them too, by name. Reading a permutation we could not write
// would be the same unverified guess in the other direction.
//
// Sphere/Circle are refused for a different reason: they have no meshio++
// counterpart, AND their element rows are not all-integer (they embed a radius
// and, for Circle, a normal vector), so they need a different row parser
// entirely rather than merely a type name.
/**
 * @brief Case-insensitive ASCII comparison of a keyword token.
 *
 * GiD's own specification is explicit that the structural keywords are not
 * case-sensitive -- "MESH, dimension, elemtype, nnode: are keywords that are
 * not case-sensitive", and likewise for the `coordinates`/`end coordinates`
 * and `elements`/`end elements` pairs. This is not a tolerance we are adding:
 * the manual's own worked example writes `Coordinates` capitalised but closes
 * it with a lower-case `end coordinates`, so a reader matching exact case
 * rejects the specification's own example file.
 *
 * ASCII-only by construction (`std::tolower` with an `unsigned char` cast):
 * every keyword in the grammar is ASCII, and a locale-sensitive fold would be
 * both wrong and non-deterministic here.
 */
bool gid_keyword_is(std::string_view rTok, const char* pKeyword) {
    std::size_t i = 0;
    for (; i < rTok.size() && pKeyword[i] != '\0'; ++i) {
        const auto a = static_cast<unsigned char>(rTok[i]);
        const auto b = static_cast<unsigned char>(pKeyword[i]);
        if (std::tolower(a) != std::tolower(b))
            return false;
    }
    return i == rTok.size() && pKeyword[i] == '\0';
}

struct GidReadType {
    const char* mGidName;
    int mNumNodes;
    const char* mMeshioName;
};

const std::vector<GidReadType>& gid_read_type_table() {
    static const std::vector<GidReadType> table = {
        {"Point", 1, "vertex"},
        {"Linear", 2, "line"},
        {"Linear", 3, "line3"},
        // GiD spells the 1-D type two ways and accepts both: gidpost -- CIMNE's
        // own writer, vendored here -- emits "Linear" (gidpostFILES.c's
        // strElementType), while CIMNE's current published grammar names it
        // "Line". Files in the wild therefore carry either, so read both.
        // The writer is unaffected: it goes through gidpost and emits "Linear".
        {"Line", 2, "line"},
        {"Line", 3, "line3"},
        {"Triangle", 3, "triangle"},
        {"Triangle", 6, "triangle6"},
        {"Quadrilateral", 4, "quad"},
        {"Quadrilateral", 8, "quad8"},
        {"Quadrilateral", 9, "quad9"},
        {"Tetrahedra", 4, "tetra"},
        {"Tetrahedra", 10, "tetra10"},
        {"Hexahedra", 8, "hexahedron"},
        {"Hexahedra", 20, "hexahedron20"},
        {"Hexahedra", 27, "hexahedron27"},
        {"Prism", 6, "wedge"},
        {"Prism", 15, "wedge15"},
        {"Pyramid", 5, "pyramid"},
        {"Pyramid", 13, "pyramid13"},
    };
    return table;
}

std::string gid_meshio_type(const std::string& rGidName, int nnode) {
    for (const GidReadType& e : gid_read_type_table())
        if (gid_keyword_is(rGidName, e.mGidName) && nnode == e.mNumNodes)
            return e.mMeshioName;
    throw ReadError("GiD: element type '" + rGidName + "' with Nnode " + std::to_string(nnode) +
                    " has no verified meshio++ mapping");
}

// ---------------------------------------------------------------------------
// Tokenization. Floats go through detail::parse_double (fast_number.hpp),
// which honours this exact rule -- std::from_chars where trustworthy, never
// unconditionally, since its floating-point overload is a real
// Emscripten/libc++ hazard -- so every reader gets it without repeating the
// reasoning; integers still go straight through std::strtoll, which has no
// such hazard and is not locale-sensitive.

class GidNumberToken {
public:
    // NOLINTNEXTLINE(cppcoreguidelines-pro-type-member-init): mSmall is filled below or unused
    explicit GidNumberToken(std::string_view Token) : mSize(Token.size()) {
        if (mSize < sizeof mSmall) {
            Token.copy(mSmall, mSize);
            mSmall[mSize] = '\0';
        } else {
            mLarge.assign(Token);
        }
    }
    const char* Data() const { return mSize < sizeof mSmall ? mSmall : mLarge.c_str(); }

private:
    std::size_t mSize;
    char mSmall[64];
    std::string mLarge;
};

double gid_to_double(std::string_view rTok, const char* pWhat) {
    const GidNumberToken token(rTok);
    const char* start = token.Data();
    const char* end = nullptr;
    const double v = detail::parse_double(start, end);
    if (end == start)
        throw ReadError(std::string("GiD: expected a number for ") + pWhat + ", got '" +
                        std::string(rTok) + "'");
    return v;
}

std::int64_t gid_to_int(std::string_view rTok, const char* pWhat) {
    const GidNumberToken token(rTok);
    const char* start = token.Data();
    char* end = nullptr;
    const long long v = std::strtoll(start, &end, 10);
    if (end == start)
        throw ReadError(std::string("GiD: expected an integer for ") + pWhat + ", got '" +
                        std::string(rTok) + "'");
    return static_cast<std::int64_t>(v);
}

/// Splits on whitespace, keeping `"quoted strings"` (which gidpost guarantees
/// contain no embedded quote: change_quotes() rewrites any `"` inside a user
/// string to `'` BEFORE embedding it, so "up to the next quote" is exact, not
/// a heuristic). The quotes themselves are stripped from the returned token.
std::vector<std::string_view> gid_split(std::string_view rLine) {
    std::vector<std::string_view> out;
    std::size_t i = 0;
    while (i < rLine.size()) {
        while (i < rLine.size() && detail::text_is_blank(rLine[i]))
            ++i;
        if (i >= rLine.size())
            break;
        if (rLine[i] == '"') {
            const std::size_t close = rLine.find('"', i + 1);
            if (close == std::string::npos)
                throw ReadError("GiD: unterminated quoted string: " + std::string(rLine));
            out.push_back(rLine.substr(i + 1, close - i - 1));
            i = close + 1;
        } else {
            const std::size_t start = i;
            while (i < rLine.size() && !detail::text_is_blank(rLine[i]))
                ++i;
            out.push_back(rLine.substr(start, i - start));
        }
    }
    return out;
}

/// True when `rLine` *starts* a keyword phrase such as "End Coordinates",
/// ignoring case and collapsing the run of spaces between the two words.
bool gid_line_starts_with(const std::string& rLine, const char* pFirst, const char* pSecond) {
    // Called once per row of every Coordinates/Elements/Values block, so the
    // common case -- a data row, which never begins with the keyword's first
    // letter -- must not pay for a tokenisation. Peek at the first non-space
    // character before doing any allocation.
    std::size_t i = 0;
    while (i < rLine.size() && detail::text_is_blank(rLine[i]))
        ++i;
    if (i >= rLine.size() || std::tolower(static_cast<unsigned char>(rLine[i])) !=
                                 std::tolower(static_cast<unsigned char>(pFirst[0])))
        return false;

    const auto tok = gid_split(rLine);
    if (tok.size() < 2)
        return false;
    return gid_keyword_is(tok[0], pFirst) && gid_keyword_is(tok[1], pSecond);
}

/// True when the line's first non-space character is `#`.
///
/// gidpost emits `# <Name>: <Value>` user attributes (where meshio++'s own
/// provenance block goes) and `# color <r> <g> <b>`, at file scope, after a
/// MESH header and after a Result header. There is no lexer-level restriction
/// on where they appear, so the reader simply drops them everywhere. The
/// provenance block is recovered separately, from the file's bytes, by
/// detail::read_provenance_lines -- not from here.
bool gid_is_comment(const std::string& rLine) {
    for (char ch : rLine) {
        if (std::isspace(static_cast<unsigned char>(ch)))
            continue;
        return ch == '#';
    }
    return false;  // blank
}

bool gid_is_blank(const std::string& rLine) {
    for (char ch : rLine)
        if (!std::isspace(static_cast<unsigned char>(ch)))
            return false;
    return true;
}

// ---------------------------------------------------------------------------
// The line cursor. ASCII and gzip-inflated-ASCII share it verbatim -- the
// gzipped flavour (gidpost's GiD_PostAsciiZipped) is the SAME text, so
// inflating up front is the whole of its support.
class GidLineCursor : private detail::TextCursor {
public:
    explicit GidLineCursor(std::string_view text) : detail::TextCursor(text) {}

    /// Next line that is neither blank nor a comment; empty when exhausted.
    bool Next(std::string& rOut) {
        while (!AtEnd()) {
            const std::string_view raw = Line(true);
            // A Values row may legitimately begin with whitespace -- see the
            // id-suppression rule in gid_read_values -- so leading space must
            // NOT disqualify a line here; only blank and comment lines are
            // dropped.
            std::string line(raw);
            if (gid_is_blank(line) || gid_is_comment(line))
                continue;
            mRawStartedWithSpace =
                !raw.empty() && std::isspace(static_cast<unsigned char>(raw.front()));
            rOut = std::move(line);
            return true;
        }
        return false;
    }

    /// Whether the line just returned by Next() began with whitespace.
    bool LastStartedWithSpace() const { return mRawStartedWithSpace; }

private:
    bool mRawStartedWithSpace = false;
};

// ---------------------------------------------------------------------------
// Staged mesh, assembled across every MESH block before anything is committed.

struct GidBlock {
    std::string mMeshName;
    std::string mMeshioType;
    int mNumNodes = 0;
    std::vector<std::int64_t> mConn;      // global node ids, row-major
    std::vector<std::int64_t> mElemIds;   // as written; may restart per block
    std::vector<std::int64_t> mMaterial;  // empty when the file carried none
    /// The `Group` that wraps this block, or empty for an ungrouped block.
    /// A GiD `Group` holds ONE mesh serving a consecutive run of steps -- it
    /// is a re-meshing construct, not an entity set -- so blocks from
    /// different groups must never be merged into one mesh.
    std::string mGroup;
};

struct GidStaged {
    // One GLOBAL node table keyed by id, de-duplicated. Real files repeat the
    // full table in every MESH block (Kratos does); meshio++'s own writer
    // writes it once and emits empty Coordinates pairs thereafter. Both are
    // legal and both land here identically. std::map, not unordered_map:
    // iteration order defines the emitted point order, so it must be stable.
    std::map<std::int64_t, std::array<double, 3>> mNodes;
    std::vector<GidBlock> mBlocks;
    bool mAnyThirdCoord = false;  // false only when every row carried 2 coords
};

/// One result, still in file terms (ids not yet resolved to rows).
struct GidResult {
    std::string mName;
    std::string mAnalysis;
    double mStep = 0.0;
    std::string mType;      // Scalar / Vector / Matrix / ...
    std::string mLocation;  // OnNodes / OnGaussPoints / OnNurbs*
    std::string mGaussName;
    std::size_t mNumComponents = 0;
    std::vector<std::int64_t> mIds;
    std::vector<double> mValues;  // mIds.size() * mNumComponents
    /// The `OnGroup` that wraps this result, or empty when ungrouped.
    std::string mGroup;
};

/// A `GaussPoints` declaration: what it is called, which mesh it is on, how
/// many points it holds, and -- when the file supplies them rather than
/// letting GiD place them -- their natural coordinates, flat and point-major.
struct GidGaussSet {
    std::string mMeshName;
    int mNumPoints = 1;
    bool mGivenCoords = false;
    std::vector<double> mCoords;
};

// ---------------------------------------------------------------------------
// Geometry parsing (.post.msh).

void gid_read_coordinates(GidLineCursor& rCur, GidStaged& rStaged) {
    std::string line;
    while (rCur.Next(line)) {
        if (gid_line_starts_with(line, "End", "Coordinates"))
            return;
        const auto tok = gid_split(line);
        // gidpost's block writer always emits 3 coordinates, but the per-node
        // GiD_WriteCoordinates2D ASCII path emits only 2 -- so count, never
        // assume 4 tokens.
        if (tok.size() < 3 || tok.size() > 4)
            throw ReadError("GiD: malformed coordinate row: " + line);
        const std::int64_t id = gid_to_int(tok[0], "a node id");
        std::array<double, 3> xyz{0.0, 0.0, 0.0};
        for (std::size_t c = 0; c + 1 < tok.size(); ++c)
            xyz[c] = gid_to_double(tok[c + 1], "a node coordinate");
        if (tok.size() == 4)
            rStaged.mAnyThirdCoord = true;
        // Repeats are expected (the Kratos case) -- keep the first, which
        // makes a repeated-but-identical table a no-op.
        rStaged.mNodes.emplace(id, xyz);
    }
    throw ReadError("GiD: unterminated Coordinates block");
}

void gid_read_elements(GidLineCursor& rCur, GidBlock& rBlock) {
    const std::size_t nn = static_cast<std::size_t>(rBlock.mNumNodes);
    std::string line;
    bool material_seen = false;
    while (rCur.Next(line)) {
        if (gid_line_starts_with(line, "End", "Elements")) {
            if (!material_seen)
                rBlock.mMaterial.clear();
            return;
        }
        const auto tok = gid_split(line);
        // THE material-column ambiguity. There is no separator between the
        // connectivity and an optional trailing material id, so Nnode -- from
        // this block's own MESH header -- is the only disambiguator:
        //   1 + Nnode      tokens -> id + connectivity
        //   1 + Nnode + 1  tokens -> id + connectivity + material
        // Anything else is malformed, and saying so beats guessing.
        const bool has_mat = tok.size() == nn + 2;
        if (tok.size() != nn + 1 && !has_mat)
            throw ReadError("GiD: element row has " + std::to_string(tok.size()) +
                            " values; expected " + std::to_string(nn + 1) + " or " +
                            std::to_string(nn + 2) + " for Nnode " + std::to_string(nn) + ": " +
                            line);
        rBlock.mElemIds.push_back(gid_to_int(tok[0], "an element id"));
        for (std::size_t k = 0; k < nn; ++k)
            rBlock.mConn.push_back(gid_to_int(tok[k + 1], "an element node"));
        if (has_mat) {
            material_seen = true;
            rBlock.mMaterial.push_back(gid_to_int(tok[nn + 1], "a material id"));
        } else {
            rBlock.mMaterial.push_back(0);
        }
    }
    throw ReadError("GiD: unterminated Elements block");
}

/// Skips to a matching `End <what>` line, for constructs meshio++ understands
/// structurally but does not map (`Group`, `ResultRangesTable`, `OnGroup`).
void gid_skip_to_end(GidLineCursor& rCur, const char* pWhat) {
    const std::string terminator = std::string("End ") + pWhat;
    std::string line;
    while (rCur.Next(line))
        if (line.starts_with(terminator))
            return;
    throw ReadError(std::string("GiD: unterminated ") + pWhat + " block");
}

void gid_parse_mesh_text(std::string_view text, GidStaged& rStaged) {
    GidLineCursor cur(text);
    std::string line;
    std::string group;  // the Group currently open, empty when ungrouped
    while (cur.Next(line)) {
        const auto tok = gid_split(line);
        if (tok.empty())
            continue;

        if (gid_keyword_is(tok[0], "MESH")) {
            // MESH "<name>" dimension <2|3> ElemType <T> Nnode <K>
            GidBlock block;
            std::string gid_type;
            int nnode = 0;
            // The name is OPTIONAL -- the specification's own example writes
            // `MESH dimension 3 ElemType Linear Nnode 2` with none. It is a
            // name exactly when it is not the next grammar keyword; taking
            // tok[1] unconditionally names such a mesh "dimension", which then
            // mis-binds any GaussPoints set that refers to a mesh by name.
            std::size_t i = 1;
            if (i < tok.size() && !gid_keyword_is(tok[i], "dimension")) {
                block.mMeshName = tok[i];
                ++i;
            }
            for (; i + 1 < tok.size(); ++i) {
                if (gid_keyword_is(tok[i], "ElemType"))
                    gid_type = tok[i + 1];
                else if (gid_keyword_is(tok[i], "Nnode"))
                    nnode = static_cast<int>(gid_to_int(tok[i + 1], "Nnode"));
            }
            if (gid_type.empty() || nnode <= 0)
                throw ReadError("GiD: malformed MESH header: " + line);
            block.mNumNodes = nnode;
            block.mMeshioType = gid_meshio_type(gid_type, nnode);
            block.mGroup = group;
            rStaged.mBlocks.push_back(std::move(block));
            continue;
        }

        if (gid_keyword_is(tok[0], "Coordinates")) {
            gid_read_coordinates(cur, rStaged);
            continue;
        }
        if (gid_keyword_is(tok[0], "Elements")) {
            if (rStaged.mBlocks.empty())
                throw ReadError("GiD: Elements block before any MESH header");
            gid_read_elements(cur, rStaged.mBlocks.back());
            continue;
        }
        if (gid_keyword_is(tok[0], "Group")) {
            // A GiD Group holds ONE mesh serving a consecutive run of steps --
            // it exists for re-meshing and adaptive analyses, NOT as an entity
            // set. Its blocks are therefore TAGGED, not merged: this used to
            // skip the wrapper and read every group's MESH blocks into one
            // mesh, which silently garbles any genuinely re-meshed file.
            group = tok.size() > 1 ? tok[1] : std::string();
            continue;
        }
        if (gid_line_starts_with(line, "End", "Group")) {
            group.clear();
            continue;
        }
        if (gid_keyword_is(tok[0], "End") || gid_keyword_is(tok[0], "Unit"))
            continue;  // "End Mesh"-style closers, and mesh units
        // Anything else at mesh scope is a construct we do not map; ignoring it
        // is safe because every block we DO map is self-delimiting.
    }
}

// ---------------------------------------------------------------------------
// Results parsing (.post.res).

/// Legal component counts per GiD result type, from the shared table (which
/// transcribes gidpost's own `_ResultTypeInfo`). Used to sanity-check the
/// count inferred from the row width, because a plain `Result` header carries
/// no `:N` dimension suffix -- `Vector` alone does not say whether rows hold
/// 2, 3 or 4 components. An unknown type name accepts whatever the rows say.
bool gid_dim_is_legal(const std::string& rType, std::size_t k) {
    for (const gid_detail::GidResultTypeEntry& e : gid_detail::gid_result_type_table())
        if (gid_keyword_is(rType, e.mName))
            return gid_result_dim_is_legal(e.mType, k);
    return true;
}

/**
 * @brief Records an array's declared GiD result type, when that declaration
 * carries information.
 *
 * A declaration is attached only when the file's type differs from the one the
 * writer would have *inferred* from the component count -- so a plain
 * `Scalar`, `Vector:2` or `Vector:3` adds nothing, and an ordinary round trip
 * stays free of `gid:result_type:*` keys. Same reasoning as the all-zero
 * material column: materializing a declaration that changes nothing would make
 * the flavours disagree on a round trip and surprise every caller that never
 * asked about result types.
 *
 * An unrecognized type name is left unrecorded rather than guessed at.
 */
void gid_record_result_type(Mesh& rMesh, const std::string& rName, const std::string& rType,
                            std::size_t k) {
    const gid_detail::GidResultTypeEntry* declared = nullptr;
    for (const gid_detail::GidResultTypeEntry& e : gid_detail::gid_result_type_table())
        if (gid_keyword_is(rType, e.mName))
            declared = &e;
    if (declared == nullptr)
        return;
    const gid_detail::GidResultTypeEntry* inferred = gid_detail::gid_inferred_result_type(k);
    if (inferred != nullptr && inferred->mType == declared->mType)
        return;

    NDArray decl(DType::Int64, std::vector<std::size_t>{1});
    decl.As<std::int64_t>()[0] = static_cast<std::int64_t>(declared->mType);
    rMesh.AddFieldData(std::string(kGidResultTypePrefix) + rName, std::move(decl));
}

/**
 * @brief Records an array's Gauss-point count, when it carries information.
 *
 * Only for `g != 1`: one point per element is the historical layout and needs
 * no declaration, so an ordinary round trip stays free of
 * `gid:gauss_points:*` keys -- the same "declare only what changes something"
 * rule `gid_record_result_type` follows.
 */
void gid_record_gauss_points(Mesh& rMesh, const std::string& rName, std::size_t g) {
    if (g == 1)
        return;
    NDArray decl(DType::Int64, std::vector<std::size_t>{1});
    decl.As<std::int64_t>()[0] = static_cast<std::int64_t>(g);
    rMesh.AddFieldData(std::string(kGidGaussPointsPrefix) + rName, std::move(decl));
}

/**
 * @brief Records a Gauss-point set's given natural coordinates, keyed by
 * `(cell type, G)` exactly as the writer looks them up.
 *
 * Only for sets the file declared `Natural Coordinates: Given`. Without this
 * a non-standard count could be read but never written back -- GiD cannot
 * place those points itself, so the writer would refuse for want of the very
 * coordinates the file supplied.
 */
void gid_record_gauss_coords(Mesh& rMesh, const std::string& rMeshioType, const GidGaussSet& rSet) {
    if (!rSet.mGivenCoords || rSet.mCoords.empty())
        return;
    const std::string key =
        gid_detail::gid_gauss_coords_key(rMeshioType, static_cast<std::size_t>(rSet.mNumPoints));
    if (rMesh.HasFieldData(key))
        return;  // two sets on one (type, G) share coordinates by construction
    NDArray arr(DType::Float64, std::vector<std::size_t>{rSet.mCoords.size()});
    double* dst = arr.As<double>();
    for (std::size_t i = 0; i < rSet.mCoords.size(); ++i)
        dst[i] = rSet.mCoords[i];
    rMesh.AddFieldData(key, std::move(arr));
}

/**
 * @brief Reads a `Values` ... `End Values` block.
 *
 * Handles gidpost's **id-suppression rule**: inside a Values block the row id
 * is omitted whenever it equals the previous row's, so a result with G>1 Gauss
 * points per element writes the element id on the first row only and the next
 * G-1 rows begin with whitespace. A row that carries fewer tokens than
 * `1 + ncomp` -- or that begins with whitespace once the width is known -- is
 * therefore a continuation of the preceding id, not a new one.
 *
 * The component count itself is inferred from the FIRST row's width, since the
 * header cannot supply it.
 */
void gid_read_values(GidLineCursor& rCur, GidResult& rResult, std::size_t KnownWidth = 0) {
    std::string line;
    bool first = true;
    std::int64_t last_id = 0;
    while (rCur.Next(line)) {
        if (gid_line_starts_with(line, "End", "Values"))
            return;
        const auto tok = gid_split(line);
        if (tok.empty())
            continue;

        if (first) {
            if (tok.size() < 2)
                throw ReadError("GiD: malformed first Values row: " + line);
            if (KnownWidth != 0) {
                // A ResultGroup states every member's width up front, so the
                // total is known rather than inferred -- and a row that
                // disagrees means the columns would be mis-associated across
                // members, which must be an error, never a silent re-split.
                if (tok.size() - 1 != KnownWidth)
                    throw ReadError("GiD: ResultGroup '" + rResult.mName + "' rows carry " +
                                    std::to_string(tok.size() - 1) +
                                    " values but its members total " + std::to_string(KnownWidth) +
                                    ": " + line);
                rResult.mNumComponents = KnownWidth;
            } else {
                rResult.mNumComponents = tok.size() - 1;
                if (!gid_dim_is_legal(rResult.mType, rResult.mNumComponents))
                    throw ReadError("GiD: result '" + rResult.mName + "' declares type " +
                                    rResult.mType + " but its rows carry " +
                                    std::to_string(rResult.mNumComponents) +
                                    " components, which that type does not admit");
            }
            first = false;
        }

        const std::size_t k = rResult.mNumComponents;
        const bool continuation = tok.size() == k && rCur.LastStartedWithSpace();
        if (!continuation && tok.size() != k + 1)
            throw ReadError("GiD: Values row has " + std::to_string(tok.size()) +
                            " tokens; expected " + std::to_string(k + 1) + " (or " +
                            std::to_string(k) + " for a suppressed repeated id): " + line);

        const std::size_t base = continuation ? 0 : 1;
        if (!continuation)
            last_id = gid_to_int(tok[0], "a result id");
        rResult.mIds.push_back(last_id);
        for (std::size_t c = 0; c < k; ++c)
            rResult.mValues.push_back(gid_to_double(tok[base + c], "a result value"));
    }
    throw ReadError("GiD: unterminated Values block");
}

/**
 * @brief One member of a `ResultGroup`: its name, its GiD type spelling, and
 * how many components of the shared `Values` row it owns.
 */
struct GidGroupMember {
    std::string mName;
    std::string mType;
    std::size_t mWidth = 0;
};

/**
 * @brief Splits a `ResultDescription`'s `Type[:N]` into its parts and resolves
 * the member's component width.
 *
 * `:N` wins when present -- it is the one place GiD states a width explicitly
 * (a plain `Result` header carries no such suffix, which is why that path has
 * to infer from the row). Absent it, the manual fixes the widths *inside a
 * ResultGroup*: "Vectors in a ResultGroup always have three components",
 * "Matrices ... always have six". Types with a single legal width take it.
 *
 * A type with several legal widths and no `:N` -- the `Complex*` family --
 * is REFUSED by name rather than guessed: picking one would silently
 * mis-associate every column after it, which is the whole failure this parser
 * must not have.
 */
GidGroupMember gid_group_member(const std::string& rName, const std::string& rTypeSpec) {
    GidGroupMember m;
    m.mName = rName;
    const std::size_t colon = rTypeSpec.find(':');
    m.mType = colon == std::string::npos ? rTypeSpec : rTypeSpec.substr(0, colon);
    if (colon != std::string::npos) {
        m.mWidth = static_cast<std::size_t>(
            gid_to_int(rTypeSpec.substr(colon + 1), "a ResultDescription component count"));
        if (m.mWidth == 0)
            throw ReadError("GiD: ResultDescription '" + rName + "' declares 0 components");
        return m;
    }

    const gid_detail::GidResultTypeEntry* e = nullptr;
    for (const gid_detail::GidResultTypeEntry& c : gid_detail::gid_result_type_table())
        if (gid_keyword_is(m.mType, c.mName))
            e = &c;
    if (e == nullptr)
        throw ReadError("GiD: ResultDescription '" + rName + "' has unknown type '" + m.mType +
                        "'");

    // Inside a ResultGroup, Vector is always 3 and Matrix always 6 -- stated
    // by the manual, and narrower than the widths those types admit in a plain
    // Result.
    if (gid_keyword_is(m.mType, "Vector")) {
        m.mWidth = 3;
        return m;
    }
    if (gid_keyword_is(m.mType, "Matrix")) {
        m.mWidth = 6;
        return m;
    }
    if (e->mDims[1] != 0)
        throw ReadError("GiD: ResultDescription '" + rName + "' has type '" + m.mType +
                        "', which admits several component counts (" +
                        gid_detail::gid_legal_dims_text(*e) +
                        "); a ResultGroup member must state one explicitly as 'Type:N'");
    m.mWidth = e->mDims[0];
    return m;
}

void gid_parse_res_text(std::string_view text, std::vector<GidResult>& rResults,
                        std::unordered_map<std::string, GidGaussSet>& rGauss) {
    GidLineCursor cur(text);
    std::string line;
    std::string group;  // the OnGroup currently open, empty when ungrouped
    while (cur.Next(line)) {
        const auto tok = gid_split(line);
        if (tok.empty())
            continue;

        if (gid_keyword_is(tok[0], "GaussPoints")) {
            // GaussPoints "<gp>" ElemType <T> ["<meshname>"]
            // There is NO OnMeshName keyword -- the mesh name is a bare
            // trailing quoted string, which is why it is found positionally.
            GidGaussSet set;
            const std::string gp_name(tok.size() > 1 ? tok[1] : std::string_view());
            if (tok.size() >= 5)
                set.mMeshName = tok[4];
            std::string inner;
            while (cur.Next(inner)) {
                if (gid_line_starts_with(inner, "End", "GaussPoints"))
                    break;
                const auto it = gid_split(inner);
                if (it.empty())
                    continue;
                if (it.size() >= 5 && gid_keyword_is(it[0], "Number") &&
                    gid_keyword_is(it[1], "Of")) {
                    set.mNumPoints = static_cast<int>(gid_to_int(it[4], "a Gauss point count"));
                    continue;
                }
                // "Natural Coordinates: Given" turns every following non-keyword
                // line into one point's coordinates, which must be captured or a
                // round trip could not re-declare the set (GiD cannot place a
                // non-standard count itself). "Internal" needs nothing.
                if (gid_keyword_is(it[0], "Natural") && it.size() >= 3) {
                    set.mGivenCoords = gid_keyword_is(it[2], "Given");
                    continue;
                }
                if (gid_keyword_is(it[0], "Nodes"))
                    continue;  // line-element only; GiD's own default is what we emit
                if (set.mGivenCoords)
                    for (const auto v : it)
                        set.mCoords.push_back(gid_to_double(v, "a Gauss-point coordinate"));
            }
            rGauss[gp_name] = set;
            continue;
        }

        if (gid_keyword_is(tok[0], "Result")) {
            // Result "<name>" "<analysis>" <step> <Type> <Location> ["<gp>"]
            if (tok.size() < 6)
                throw ReadError("GiD: malformed Result header: " + line);
            GidResult res;
            res.mName = tok[1];
            res.mAnalysis = tok[2];
            res.mStep = gid_to_double(tok[3], "a result step");
            res.mType = tok[4];
            res.mLocation = tok[5];
            if (tok.size() >= 7)
                res.mGaussName = tok[6];
            // Optional ResultRangesTable / ComponentNames / Unit lines may sit
            // between the header and Values, in that fixed order.
            std::string inner;
            while (cur.Next(inner)) {
                const auto it = gid_split(inner);
                if (!it.empty() && gid_keyword_is(it[0], "Values")) {
                    gid_read_values(cur, res);
                    break;
                }
                if (!it.empty() &&
                    (gid_keyword_is(it[0], "ResultRangesTable") ||
                     gid_keyword_is(it[0], "ComponentNames") || gid_keyword_is(it[0], "Unit")))
                    continue;
                throw ReadError("GiD: unexpected line in result '" + res.mName + "': " + inner);
            }
            res.mGroup = group;
            rResults.push_back(std::move(res));
            continue;
        }

        if (gid_keyword_is(tok[0], "ResultRangesTable")) {
            gid_skip_to_end(cur, "ResultRangesTable");
            continue;
        }
        if (gid_keyword_is(tok[0], "ResultGroup")) {
            // ResultGroup "<analysis>" <step> <Location> ["<gp>"]
            //   ResultDescription "<name>" <Type[:N]>          (one per member)
            //   [ResultRangesTable / ComponentNames / Unit]    (interleaved)
            //   Values
            //     <id> v v v ...        every member's components on ONE line
            //   End Values              (there is no "End ResultGroup")
            //
            // Unpacked into one ORDINARY GidResult per member, appended to the
            // same vector a plain Result feeds. Everything downstream --
            // point_data/cell_data routing, Gauss-point handling and the flat
            // (ncells, G*k) layout, result-type recording, time-step selection
            // -- then applies unchanged, with no second apply path to drift.
            if (tok.size() < 4)
                throw ReadError("GiD: malformed ResultGroup header: " + line);
            const std::string analysis(tok[1]);
            const double step = gid_to_double(tok[2], "a ResultGroup step");
            const std::string location(tok[3]);
            const std::string gauss_name(tok.size() >= 5 ? tok[4] : std::string_view());

            std::vector<GidGroupMember> members;
            bool saw_values = false;
            std::string inner;
            while (cur.Next(inner)) {
                const auto it = gid_split(inner);
                if (it.empty())
                    continue;
                if (gid_keyword_is(it[0], "ResultDescription")) {
                    if (it.size() < 3)
                        throw ReadError("GiD: malformed ResultDescription: " + inner);
                    members.push_back(gid_group_member(std::string(it[1]), std::string(it[2])));
                    continue;
                }
                if (gid_keyword_is(it[0], "ResultRangesTable") ||
                    gid_keyword_is(it[0], "ComponentNames") || gid_keyword_is(it[0], "Unit"))
                    continue;  // per-member properties meshio++ does not model
                if (gid_keyword_is(it[0], "Values")) {
                    saw_values = true;
                    break;
                }
                throw ReadError("GiD: unexpected line in ResultGroup '" + analysis + "': " + inner);
            }
            if (members.empty())
                throw ReadError("GiD: ResultGroup '" + analysis + "' declares no members");
            if (!saw_values)
                throw ReadError("GiD: ResultGroup '" + analysis + "' has no Values block");

            std::size_t total = 0;
            for (const GidGroupMember& mem : members)
                total += mem.mWidth;

            // Read the shared rows as ONE wide pseudo-result, then slice. The
            // width is known up front from the descriptions -- better than the
            // plain-Result path, which must infer it from the first row -- and
            // gid_read_values' own continuation rule (a narrower row beginning
            // with whitespace repeats the previous id) still applies, which is
            // what makes a G>1 OnGaussPoints group work here for free.
            GidResult wide;
            wide.mName = analysis;
            wide.mType = "Scalar";  // suppresses the type/width cross-check below
            wide.mNumComponents = total;
            gid_read_values(cur, wide, /*KnownWidth=*/total);

            std::size_t offset = 0;
            for (const GidGroupMember& mem : members) {
                GidResult res;
                res.mName = mem.mName;
                res.mAnalysis = analysis;
                res.mStep = step;
                res.mType = mem.mType;
                res.mLocation = location;
                res.mGaussName = gauss_name;
                res.mNumComponents = mem.mWidth;
                res.mIds = wide.mIds;
                res.mValues.reserve(wide.mIds.size() * mem.mWidth);
                for (std::size_t r = 0; r < wide.mIds.size(); ++r)
                    for (std::size_t c = 0; c < mem.mWidth; ++c)
                        res.mValues.push_back(wide.mValues[r * total + offset + c]);
                res.mGroup = group;
                offset += mem.mWidth;
                rResults.push_back(std::move(res));
            }
            continue;
        }
        if (gid_keyword_is(tok[0], "OnGroup")) {
            // Used to drop every result inside. They are now tagged with the
            // group whose mesh they belong to -- the counterpart to the mesh
            // side's Group tagging.
            group = tok.size() > 1 ? tok[1] : std::string();
            continue;
        }
        if (gid_line_starts_with(line, "End", "OnGroup")) {
            group.clear();
            continue;
        }
        // Everything else at result scope (the file magic, End markers, ...)
        // is skipped.
    }
}

// ---------------------------------------------------------------------------
// Assembly: staged file structures -> Mesh.

void gid_apply_results(Mesh& rMesh, const GidStaged& rStaged,
                       const std::map<std::int64_t, std::size_t>& rNodeRow,
                       const std::vector<GidResult>& rResults,
                       const std::unordered_map<std::string, GidGaussSet>& rGauss, double wanted) {
    // Per-block element-id -> row. Element ids may RESTART per block in real
    // files (Kratos does exactly that), so this must never be one global map.
    // Same-named results are accumulated here and committed once, in
    // first-seen order, so a cell_data array split across blocks survives.
    std::map<std::string, std::vector<NDArray>> pending;
    std::vector<std::string> order;

    std::vector<std::map<std::int64_t, std::size_t>> elem_rows(rStaged.mBlocks.size());
    for (std::size_t b = 0; b < rStaged.mBlocks.size(); ++b)
        for (std::size_t r = 0; r < rStaged.mBlocks[b].mElemIds.size(); ++r)
            elem_rows[b].emplace(rStaged.mBlocks[b].mElemIds[r], r);

    for (const GidResult& res : rResults) {
        if (res.mStep != wanted)
            continue;
        if (res.mNumComponents == 0)
            continue;

        if (res.mLocation == "OnNodes") {
            NDArray arr(DType::Float64,
                        res.mNumComponents == 1
                            ? std::vector<std::size_t>{rNodeRow.size()}
                            : std::vector<std::size_t>{rNodeRow.size(), res.mNumComponents});
            double* dst = arr.As<double>();
            for (std::size_t i = 0; i < res.mIds.size(); ++i) {
                auto it = rNodeRow.find(res.mIds[i]);
                if (it == rNodeRow.end())
                    continue;  // a value for a node the geometry never defined
                for (std::size_t c = 0; c < res.mNumComponents; ++c)
                    dst[it->second * res.mNumComponents + c] =
                        res.mValues[i * res.mNumComponents + c];
            }
            rMesh.AddPointData(res.mName, std::move(arr));
            gid_record_result_type(rMesh, res.mName, res.mType, res.mNumComponents);
            continue;
        }

        if (res.mLocation != "OnGaussPoints") {
            log::warn(
                "gid: result '{}' has location '{}', which has no meshio++ counterpart "
                "-- skipped",
                res.mName, res.mLocation);
            continue;
        }

        auto gp = rGauss.find(res.mGaussName);
        if (gp == rGauss.end()) {
            log::warn(
                "gid: result '{}' names Gauss-point set '{}', which the file never "
                "declares -- skipped",
                res.mName, res.mGaussName);
            continue;
        }

        std::size_t block = rStaged.mBlocks.size();
        for (std::size_t b = 0; b < rStaged.mBlocks.size(); ++b)
            if (rStaged.mBlocks[b].mMeshName == gp->second.mMeshName)
                block = b;
        if (block == rStaged.mBlocks.size()) {
            log::warn(
                "gid: Gauss-point set '{}' is on mesh '{}', which matches no MESH block "
                "-- result '{}' skipped",
                res.mGaussName, gp->second.mMeshName, res.mName);
            continue;
        }

        // A cell_data array spanning several cell blocks is written as several
        // Result blocks SHARING ONE NAME, each against its own block's
        // Gauss-point set. So same-named results must be MERGED into one array
        // set here: AddCellData is insert-or-assign, and calling it once per
        // Result block would leave every block but the last zeroed.
        // G Gauss points per element means G rows per element, flattened into
        // one (ncells, G*k) row -- Gauss-point-major, which is the order the
        // rows themselves arrive in, so nothing is re-packed. G == 1 makes
        // width == k and this is the historical single-value layout exactly.
        const auto g = static_cast<std::size_t>(gp->second.mNumPoints);
        const std::size_t width = g * res.mNumComponents;

        auto slot = pending.find(res.mName);
        if (slot == pending.end()) {
            std::vector<NDArray> blocks;
            for (const auto& r_block : rStaged.mBlocks) {
                const std::size_t n = r_block.mElemIds.size();
                blocks.emplace_back(DType::Float64, width == 1
                                                        ? std::vector<std::size_t>{n}
                                                        : std::vector<std::size_t>{n, width});
            }
            slot = pending.emplace(res.mName, std::move(blocks)).first;
            order.push_back(res.mName);
            // Recorded at first sight, on the same first-seen key the block
            // list uses: the same result name may span several blocks, and
            // every one of them declares the same type. The result type's
            // legal widths are checked against the COMPONENT count, never
            // against g*k.
            gid_record_result_type(rMesh, res.mName, res.mType, res.mNumComponents);
            gid_record_gauss_points(rMesh, res.mName, g);
            gid_record_gauss_coords(rMesh, rStaged.mBlocks[block].mMeshioType, gp->second);
        }
        if (slot->second[block].Shape().size() >= 2 && slot->second[block].Shape()[1] != width) {
            log::warn(
                "gid: result '{}' has {} components on mesh '{}' but a different width "
                "elsewhere -- this block skipped",
                res.mName, res.mNumComponents, gp->second.mMeshName);
            continue;
        }
        double* dst = slot->second[block].As<double>();
        // Rows arrive in element order, G consecutive rows per element, so the
        // point index is the run position within one element id rather than
        // anything the file states -- `seen` counts it. A row for an element
        // this block never defined is skipped without advancing anything.
        std::unordered_map<std::int64_t, std::size_t> seen;
        for (std::size_t i = 0; i < res.mIds.size(); ++i) {
            auto it = elem_rows[block].find(res.mIds[i]);
            if (it == elem_rows[block].end())
                continue;  // a value for an element this block never defined
            const std::size_t p = seen[res.mIds[i]]++;
            if (p >= g) {
                log::warn(
                    "gid: result '{}' gives element {} more than the {} Gauss-point rows its "
                    "set declares -- extra rows ignored",
                    res.mName, res.mIds[i], g);
                continue;
            }
            for (std::size_t c = 0; c < res.mNumComponents; ++c)
                dst[it->second * width + p * res.mNumComponents + c] =
                    res.mValues[i * res.mNumComponents + c];
        }
    }

    for (const std::string& name : order)
        rMesh.AddCellData(name, std::move(pending[name]));
}

Mesh gid_assemble(const GidStaged& rStagedIn, const std::vector<GidResult>& rResultsIn,
                  const std::unordered_map<std::string, GidGaussSet>& rGauss, int time_step) {
    Mesh mesh;

    // Resolve the requested step against the GLOBAL step list, before any group
    // filtering: with several groups the filtered list is only that group's
    // steps, so an index resolved against it would name the wrong step (or go
    // out of range) the moment the requested one lives in a later group.
    std::vector<double> steps;
    for (const GidResult& r : rResultsIn) {
        bool seen = false;
        for (double v : steps)
            seen = seen || v == r.mStep;
        if (!seen)
            steps.push_back(r.mStep);
    }
    double wanted = steps.empty() ? 0.0 : steps.front();
    if (!steps.empty()) {
        std::int64_t idx = time_step;
        if (idx < 0)
            idx += static_cast<std::int64_t>(steps.size());
        if (idx < 0 || idx >= static_cast<std::int64_t>(steps.size()))
            throw ReadError("GiD: time step " + std::to_string(time_step) + " out of range (" +
                            std::to_string(steps.size()) + " available)");
        wanted = steps[static_cast<std::size_t>(idx)];
    }

    // A GiD `Group` holds ONE mesh serving a run of steps (re-meshing), so the
    // step just resolved decides WHICH mesh this call is about. With no groups
    // anywhere every tag is empty, the filters below keep everything, and this
    // is the historical single-mesh path unchanged.
    bool any_group = false;
    for (const GidBlock& b : rStagedIn.mBlocks)
        any_group = any_group || !b.mGroup.empty();

    std::string owner;  // the group owning `wanted`
    if (any_group)
        for (const GidResult& r : rResultsIn)
            if (r.mStep == wanted && !r.mGroup.empty()) {
                owner = r.mGroup;
                break;
            }

    GidStaged staged_owned;
    std::vector<GidResult> results_owned;
    const GidStaged* p_staged = &rStagedIn;
    const std::vector<GidResult>* p_results = &rResultsIn;
    if (any_group) {
        staged_owned.mAnyThirdCoord = rStagedIn.mAnyThirdCoord;
        for (const GidBlock& b : rStagedIn.mBlocks)
            if (b.mGroup == owner)
                staged_owned.mBlocks.push_back(b);
        // Each group carries its own coordinates, so keep only the nodes this
        // group's blocks actually reference -- otherwise a re-meshed step would
        // come back carrying every other step's nodes as orphans.
        for (const GidBlock& b : staged_owned.mBlocks)
            for (std::int64_t id : b.mConn) {
                auto it = rStagedIn.mNodes.find(id);
                if (it != rStagedIn.mNodes.end())
                    staged_owned.mNodes.emplace(id, it->second);
            }
        for (const GidResult& r : rResultsIn)
            if (r.mGroup == owner)
                results_owned.push_back(r);
        p_staged = &staged_owned;
        p_results = &results_owned;
    }
    const GidStaged& r_staged = *p_staged;
    const std::vector<GidResult>& r_results = *p_results;

    // Points, in ascending node id (std::map order). Ids may be gapped and
    // non-contiguous, so connectivity is remapped through this table -- the
    // abaqus/mdpa precedent.
    const std::size_t dim = r_staged.mAnyThirdCoord ? 3 : 2;
    NDArray points(DType::Float64, {r_staged.mNodes.size(), dim});
    double* pp = points.As<double>();
    std::map<std::int64_t, std::size_t> node_row;
    {
        std::size_t row = 0;
        for (const auto& kv : r_staged.mNodes) {
            node_row.emplace(kv.first, row);
            for (std::size_t c = 0; c < dim; ++c)
                pp[row * dim + c] = kv.second[c];
            ++row;
        }
    }
    mesh.AssignPoints(std::move(points));

    for (const GidBlock& block : r_staged.mBlocks) {
        const std::size_t nn = static_cast<std::size_t>(block.mNumNodes);
        const std::size_t ncells = block.mElemIds.size();
        NDArray conn(DType::Int64, {ncells, nn});
        std::int64_t* cp = conn.As<std::int64_t>();
        // `perm`, when non-null, is `hexahedron27`/`wedge15`'s node-order
        // permutation (gid_common.hpp's derivation, self-inverse): meshio++
        // slot j receives GiD file slot perm[j] -- the same table the writer
        // uses, applied in the opposite (gather) direction.
        const int* perm = gid_detail::gid_cell_perm(block.mMeshioType, nn, true);
        for (std::size_t r = 0; r < ncells; ++r) {
            for (std::size_t j = 0; j < nn; ++j) {
                const std::size_t src_j = perm ? static_cast<std::size_t>(perm[j]) : j;
                const std::int64_t node_id = block.mConn[r * nn + src_j];
                auto it = node_row.find(node_id);
                if (it == node_row.end())
                    throw ReadError("GiD: element in mesh '" + block.mMeshName +
                                    "' references node id " + std::to_string(node_id) +
                                    ", which no Coordinates block defines");
                cp[r * nn + j] = static_cast<std::int64_t>(it->second);
            }
        }
        mesh.AddCellBlock(block.mMeshioType, std::move(conn));
    }

    // The material column round-trips through "gmsh:physical" -- the exact
    // inverse of the key write_gid consumes.
    // Only when the file actually carries material information. The binary and
    // HDF5 flavours ALWAYS emit a material column (unlike ASCII, which omits it
    // when there is nothing to say), so an all-zero column means "no materials"
    // -- surfacing it as a gmsh:physical array would invent data the source
    // mesh never had, and would make the three flavours disagree on round trip.
    bool any_material = false;
    for (const GidBlock& b : r_staged.mBlocks)
        for (std::int64_t v : b.mMaterial)
            any_material = any_material || v != 0;
    if (any_material) {
        std::vector<NDArray> mats;
        for (const GidBlock& b : r_staged.mBlocks) {
            NDArray a(DType::Int64, {b.mElemIds.size()});
            std::int64_t* ap = a.As<std::int64_t>();
            for (std::size_t i = 0; i < b.mElemIds.size(); ++i)
                ap[i] = i < b.mMaterial.size() ? b.mMaterial[i] : 0;
            mats.push_back(std::move(a));
        }
        mesh.AddCellData("gmsh:physical", std::move(mats));
    }

    gid_apply_results(mesh, r_staged, node_row, r_results, rGauss, wanted);
    return mesh;
}

// ---------------------------------------------------------------------------
// Flavour detection and decompression.

bool gid_looks_gzip(std::string_view bytes) {
    return bytes.size() >= 2 && static_cast<unsigned char>(bytes[0]) == 0x1f &&
           static_cast<unsigned char>(bytes[1]) == 0x8b;
}

#ifdef MESHIOPLUSPLUS_HAS_ZLIB
/// Inflates a whole gzip stream (windowBits 15 + 16).
std::string gid_gunzip(std::string_view bytes) {
    return detail::zlib_inflate(bytes, 15 + 16, nullptr, "GiD");
}
#endif  // MESHIOPLUSPLUS_HAS_ZLIB

#ifdef MESHIOPLUSPLUS_HAS_HDF5
// ---------------------------------------------------------------------------
// HDF5 flavour. A genuinely different traversal from the two text-shaped ones,
// so it gets its own function rather than a third cursor: gidpost stores the
// same logical model as HDF5 groups whose ATTRIBUTES carry what the ASCII
// header line carries. Layout (verified against a real written file):
//
//   /                       attrs: "GiD Post Results File", WriteStatus
//   /Meshes/<n>             attrs: Name, Dimension, ElemType, Nnode
//   /Meshes/<n>/Coordinates dataset
//   /Meshes/<n>/Elements    dataset
//   /GaussPoints/<n>        attrs: Name, ElemType, MeshName, GP_number, ...
//   /Results/<n>            attrs: Name, Analysis, Step, ResultType, ResultLocation
//
// Group names are integers as STRINGS ("1", "2", ...), so they are visited in
// HDF5 link-creation order, matching the order the writer emitted them.
/// Reads one column-group ("Coordinates", "Elements", a Results group) as a
/// list of 1-D column datasets named "1", "2", ... in creation order.
std::vector<NDArray> gid_h5_columns(hid_t loc) {
    std::vector<NDArray> cols;
    for (const std::string& key : h5::group_links_crt(loc))
        cols.push_back(h5::read_dataset(loc, key));
    return cols;
}

Mesh gid_read_hdf5(const std::string& rPath, const ReadOptions& rOptions) {
    h5::Hid file = h5::open_file_read(rPath);

    GidStaged staged;
    staged.mAnyThirdCoord = true;  // the HDF5 writer always stores three coordinate columns

    if (h5::exists(file, "Meshes")) {
        h5::Hid meshes = h5::open_group(file, "Meshes");
        for (const std::string& key : h5::group_links_crt(meshes)) {
            h5::Hid g = h5::open_group(meshes, key);
            GidBlock block;
            block.mMeshName = h5::has_attr(g, "Name") ? h5::read_attr_string(g, "Name") : key;
            // gidpost stores every attribute as a STRING, even the numeric ones.
            const std::string etype =
                h5::has_attr(g, "ElemType") ? h5::read_attr_string(g, "ElemType") : std::string();
            const std::string nnode_s =
                h5::has_attr(g, "Nnode") ? h5::read_attr_string(g, "Nnode") : std::string("0");
            const int nnode = static_cast<int>(gid_to_int(nnode_s, "Nnode"));
            block.mNumNodes = nnode;
            block.mMeshioType = gid_meshio_type(etype, nnode);

            if (h5::exists(g, "Coordinates")) {
                h5::Hid cg = h5::open_group(g, "Coordinates");
                const std::vector<NDArray> cols = gid_h5_columns(cg);
                // Column-oriented: 1 = ids, 2..4 = x, y, z.
                if (cols.size() >= 2) {
                    const std::size_t n = cols[0].Size();
                    const detail::Int64View ids(cols[0]);
                    std::array<std::optional<detail::DoubleView>, 3> coords;
                    for (std::size_t k = 0; k + 1 < cols.size() && k < 3; ++k)
                        coords[k].emplace(cols[k + 1]);
                    for (std::size_t r = 0; r < n; ++r) {
                        std::array<double, 3> xyz{0.0, 0.0, 0.0};
                        for (std::size_t k = 0; k + 1 < cols.size() && k < 3; ++k)
                            // NOLINTNEXTLINE(bugprone-unchecked-optional-access): made above
                            xyz[k] = (*coords[k])[r];
                        staged.mNodes.emplace(ids[r], xyz);
                    }
                }
            }

            if (h5::exists(g, "Elements")) {
                h5::Hid eg = h5::open_group(g, "Elements");
                const std::vector<NDArray> cols = gid_h5_columns(eg);
                // 1 = element ids, then Nnode connectivity columns, then --
                // always, as in the binary flavour -- one material column.
                if (static_cast<int>(cols.size()) >= nnode + 1) {
                    const std::size_t n = cols[0].Size();
                    const bool has_mat = static_cast<int>(cols.size()) >= nnode + 2;
                    block.mElemIds.reserve(block.mElemIds.size() + n);
                    block.mConn.reserve(block.mConn.size() + n * static_cast<std::size_t>(nnode));
                    block.mMaterial.reserve(block.mMaterial.size() + n);
                    // One view per column (ids, connectivity, material), made before the rows.
                    std::vector<std::optional<detail::Int64View>> views(cols.size());
                    const std::size_t used = static_cast<std::size_t>(nnode) + (has_mat ? 2 : 1);
                    for (std::size_t k = 0; k < used; ++k)
                        views[k].emplace(cols[k]);
                    // NOLINTBEGIN(bugprone-unchecked-optional-access): the used ones were just made
                    for (std::size_t r = 0; r < n; ++r) {
                        block.mElemIds.push_back((*views[0])[r]);
                        for (int k = 0; k < nnode; ++k)
                            block.mConn.push_back((*views[static_cast<std::size_t>(k) + 1])[r]);
                        block.mMaterial.push_back(
                            has_mat ? (*views[static_cast<std::size_t>(nnode) + 1])[r] : 0);
                    }
                    // NOLINTEND(bugprone-unchecked-optional-access)
                    if (!has_mat)
                        block.mMaterial.clear();
                }
            }
            staged.mBlocks.push_back(std::move(block));
        }
    }

    std::unordered_map<std::string, GidGaussSet> gauss;
    if (h5::exists(file, "GaussPoints")) {
        h5::Hid gps = h5::open_group(file, "GaussPoints");
        for (const std::string& key : h5::group_links_crt(gps)) {
            h5::Hid g = h5::open_group(gps, key);
            GidGaussSet set;
            if (h5::has_attr(g, "MeshName"))
                set.mMeshName = h5::read_attr_string(g, "MeshName");
            if (h5::has_attr(g, "GP_number"))
                set.mNumPoints =
                    static_cast<int>(gid_to_int(h5::read_attr_string(g, "GP_number"), "GP_number"));
            gauss[h5::has_attr(g, "Name") ? h5::read_attr_string(g, "Name") : key] = set;
        }
    }

    std::vector<GidResult> results;
    if (h5::exists(file, "Results")) {
        h5::Hid res_root = h5::open_group(file, "Results");
        for (const std::string& key : h5::group_links_crt(res_root)) {
            h5::Hid g = h5::open_group(res_root, key);
            GidResult res;
            res.mName = h5::has_attr(g, "Name") ? h5::read_attr_string(g, "Name") : key;
            if (h5::has_attr(g, "Analysis"))
                res.mAnalysis = h5::read_attr_string(g, "Analysis");
            if (h5::has_attr(g, "Step"))
                res.mStep = gid_to_double(h5::read_attr_string(g, "Step"), "a step");
            if (h5::has_attr(g, "ResultType"))
                res.mType = h5::read_attr_string(g, "ResultType");
            if (h5::has_attr(g, "ResultLocation"))
                res.mLocation = h5::read_attr_string(g, "ResultLocation");
            if (h5::has_attr(g, "GaussPointsName"))
                res.mGaussName = h5::read_attr_string(g, "GaussPointsName");

            // 1 = ids, then one dataset per component.
            const std::vector<NDArray> cols = gid_h5_columns(g);
            if (cols.size() >= 2) {
                res.mNumComponents = cols.size() - 1;
                const std::size_t n = cols[0].Size();
                res.mIds.reserve(n);
                res.mValues.reserve(n * res.mNumComponents);
                const detail::Int64View ids(cols[0]);
                std::vector<std::optional<detail::DoubleView>> components(res.mNumComponents);
                for (std::size_t k = 0; k < res.mNumComponents; ++k)
                    components[k].emplace(cols[k + 1]);
                for (std::size_t r = 0; r < n; ++r) {
                    res.mIds.push_back(ids[r]);
                    for (std::size_t k = 0; k < res.mNumComponents; ++k)
                        // NOLINTNEXTLINE(bugprone-unchecked-optional-access): made above
                        res.mValues.push_back((*components[k])[r]);
                }
            }
            results.push_back(std::move(res));
        }
    }

    return gid_assemble(staged, results, gauss, rOptions.mTimeStep);
}
#endif  // MESHIOPLUSPLUS_HAS_HDF5

#ifdef MESHIOPLUSPLUS_HAS_ZLIB
// ---------------------------------------------------------------------------
// Compressed-binary flavour (.post.bin).
//
// A gzip stream wrapping gidpost's own record layout (gidpostInt.c's
// CPostBinary):
//
//   int  0x91d              magic, and the endianness detector
//   then a stream of:
//     string  -> int length (INCLUDING the NUL) + that many bytes
//     int     -> raw 4-byte int
//     real    -> raw 4-byte FLOAT (gidpost narrows every double on the way out,
//                which is why binary round trips are float-precision, not a bug)
//
// The keyword vocabulary is the ASCII one with a distinct spelling for the
// three block openers: "Coordinates -1 Indexed", "Elements -1 Indexed",
// "Values -1 Indexed". `End Values` is preceded by a bare int -1.
class GidBinaryCursor {
public:
    explicit GidBinaryCursor(const std::string& rBytes) : mBytes(rBytes) {
        std::int32_t magic = 0;
        if (!RawInt(magic))
            throw ReadError("GiD: truncated binary file (no magic)");
        if (magic == 0x91d)
            mSwap = false;
        else if (ByteSwap(magic) == 0x91d)
            mSwap = true;  // foreign byte order, the ensight precedent
        else
            throw ReadError("GiD: not a GiD binary post file (bad magic)");
    }

    bool AtEnd() const { return mPos >= mBytes.size(); }

    std::int32_t NextInt() {
        std::int32_t v = 0;
        if (!RawInt(v))
            throw ReadError("GiD: truncated binary file (expected an int)");
        return mSwap ? ByteSwap(v) : v;
    }

    double NextReal() {
        float f = 0.0F;
        if (mPos + sizeof(float) > mBytes.size())
            throw ReadError("GiD: truncated binary file (expected a real)");
        std::memcpy(&f, mBytes.data() + mPos, sizeof(float));
        mPos += sizeof(float);
        if (mSwap) {
            std::int32_t bits = 0;
            std::memcpy(&bits, &f, sizeof(bits));
            bits = ByteSwap(bits);
            std::memcpy(&f, &bits, sizeof(f));
        }
        return static_cast<double>(f);
    }

    /// Reads a length-prefixed string record.
    std::string NextString() {
        const std::int32_t len = NextInt();
        if (len < 0 || mPos + static_cast<std::size_t>(len) > mBytes.size())
            throw ReadError("GiD: truncated binary file (bad string length)");
        std::string s(mBytes.data() + mPos, static_cast<std::size_t>(len));
        mPos += static_cast<std::size_t>(len);
        if (!s.empty() && s.back() == '\0')
            s.pop_back();  // the length includes the terminator
        return s;
    }

    std::size_t Tell() const { return mPos; }
    void Seek(std::size_t p) { mPos = p; }

    /**
     * @brief Consumes the next record iff it is the string @p pExpected.
     *
     * Binary blocks are terminated by a **string record** ("End Coordinates",
     * "End Elements", "End Values"), not by a sentinel value -- verified
     * against real inflated bytes. A row id and a string's length prefix are
     * both plain ints, so the only sound way to tell a further row from the
     * terminator is to try to decode the terminator and rewind on failure.
     * Comparing the FULL content (not just a plausible length) is what makes
     * this exact rather than heuristic: a false positive would need float
     * payload bytes to literally spell "End Coordinates".
     */
    bool TryTerminator(const char* pExpected) {
        const std::size_t save = mPos;
        std::int32_t len = 0;
        if (!RawInt(len)) {
            mPos = save;
            return false;
        }
        if (mSwap)
            len = ByteSwap(len);
        if (len <= 0 || mPos + static_cast<std::size_t>(len) > mBytes.size()) {
            mPos = save;
            return false;
        }
        std::string s(mBytes.data() + mPos, static_cast<std::size_t>(len));
        if (!s.empty() && s.back() == '\0')
            s.pop_back();
        if (s != pExpected) {
            mPos = save;
            return false;
        }
        mPos += static_cast<std::size_t>(len);
        return true;
    }

    /// Consumes the next int iff it equals @p want (the `-1` that precedes
    /// binary's "End Values" record).
    bool TryInt(std::int32_t want) {
        const std::size_t save = mPos;
        std::int32_t v = 0;
        if (!RawInt(v)) {
            mPos = save;
            return false;
        }
        if (mSwap)
            v = ByteSwap(v);
        if (v != want) {
            mPos = save;
            return false;
        }
        return true;
    }

private:
    bool RawInt(std::int32_t& rOut) {
        if (mPos + sizeof(std::int32_t) > mBytes.size())
            return false;
        std::memcpy(&rOut, mBytes.data() + mPos, sizeof(std::int32_t));
        mPos += sizeof(std::int32_t);
        return true;
    }
    static std::int32_t ByteSwap(std::int32_t v) {
        std::uint32_t u = static_cast<std::uint32_t>(v);
        u = ((u & 0x000000FFU) << 24) | ((u & 0x0000FF00U) << 8) | ((u & 0x00FF0000U) >> 8) |
            ((u & 0xFF000000U) >> 24);
        return static_cast<std::int32_t>(u);
    }

    const std::string& mBytes;
    std::size_t mPos = 0;
    bool mSwap = false;
};

/// The binary block openers carry a `-1 Indexed` suffix the ASCII ones do not.
bool gid_binary_keyword_is(const std::string& rRecord, const char* pKeyword) {
    const std::string kw(pKeyword);
    return rRecord == kw || rRecord.starts_with(kw + " ");
}

Mesh gid_read_binary(const std::string& rBytes, const ReadOptions& rOptions) {
    GidBinaryCursor cur(rBytes);
    GidStaged staged;
    staged.mAnyThirdCoord = true;  // the binary writer always emits three columns
    std::vector<GidResult> results;
    std::unordered_map<std::string, GidGaussSet> gauss;

    while (!cur.AtEnd()) {
        std::string rec;
        try {
            rec = cur.NextString();
        } catch (const ReadError&) {
            break;  // trailing padding: a clean end of stream
        }
        const auto tok = gid_split(rec);
        if (tok.empty())
            continue;

        if (gid_keyword_is(tok[0], "MESH")) {
            GidBlock block;
            std::string gid_type;
            int nnode = 0;
            // The name is OPTIONAL -- the specification's own example writes
            // `MESH dimension 3 ElemType Linear Nnode 2` with none. It is a
            // name exactly when it is not the next grammar keyword; taking
            // tok[1] unconditionally names such a mesh "dimension", which then
            // mis-binds any GaussPoints set that refers to a mesh by name.
            std::size_t i = 1;
            if (i < tok.size() && !gid_keyword_is(tok[i], "dimension")) {
                block.mMeshName = tok[i];
                ++i;
            }
            for (; i + 1 < tok.size(); ++i) {
                if (gid_keyword_is(tok[i], "ElemType"))
                    gid_type = tok[i + 1];
                else if (gid_keyword_is(tok[i], "Nnode"))
                    nnode = static_cast<int>(gid_to_int(tok[i + 1], "Nnode"));
            }
            if (gid_type.empty() || nnode <= 0)
                throw ReadError("GiD: malformed binary MESH header: " + rec);
            block.mNumNodes = nnode;
            block.mMeshioType = gid_meshio_type(gid_type, nnode);
            staged.mBlocks.push_back(std::move(block));
            continue;
        }

        if (gid_binary_keyword_is(rec, "Coordinates")) {
            while (!cur.TryTerminator("End Coordinates")) {
                const std::int32_t id = cur.NextInt();
                std::array<double, 3> xyz{0.0, 0.0, 0.0};
                for (std::size_t k = 0; k < 3; ++k)
                    xyz[k] = cur.NextReal();
                staged.mNodes.emplace(static_cast<std::int64_t>(id), xyz);
            }
            continue;
        }

        if (gid_binary_keyword_is(rec, "Elements")) {
            if (staged.mBlocks.empty())
                throw ReadError("GiD: binary Elements block before any MESH header");
            GidBlock& block = staged.mBlocks.back();
            const int nn = block.mNumNodes;
            while (!cur.TryTerminator("End Elements")) {
                block.mElemIds.push_back(static_cast<std::int64_t>(cur.NextInt()));
                for (int k = 0; k < nn; ++k)
                    block.mConn.push_back(static_cast<std::int64_t>(cur.NextInt()));
                // gidpost's binary element writer ALWAYS emits the material
                // column (verified in the inflated bytes), so unlike ASCII
                // there is no row-width ambiguity to resolve here.
                block.mMaterial.push_back(static_cast<std::int64_t>(cur.NextInt()));
            }
            continue;
        }

        if (gid_keyword_is(tok[0], "GaussPoints")) {
            GidGaussSet set;
            const std::string gp_name(tok.size() > 1 ? tok[1] : std::string_view());
            if (tok.size() >= 5)
                set.mMeshName = tok[4];
            while (!cur.AtEnd()) {
                const std::size_t save = cur.Tell();
                std::string inner;
                try {
                    inner = cur.NextString();
                } catch (const ReadError&) {
                    break;
                }
                if (gid_line_starts_with(inner, "End", "GaussPoints"))
                    break;
                const auto it = gid_split(inner);
                if (it.size() >= 5 && gid_keyword_is(it[0], "Number") &&
                    gid_keyword_is(it[1], "Of"))
                    set.mNumPoints = static_cast<int>(gid_to_int(it[4], "a Gauss point count"));
                else if (it.empty())
                    cur.Seek(save);
            }
            gauss[gp_name] = set;
            continue;
        }

        if (gid_keyword_is(tok[0], "Result")) {
            if (tok.size() < 6)
                throw ReadError("GiD: malformed binary Result header: " + rec);
            GidResult res;
            res.mName = tok[1];
            res.mAnalysis = tok[2];
            res.mStep = gid_to_double(tok[3], "a result step");
            res.mType = tok[4];
            res.mLocation = tok[5];
            if (tok.size() >= 7)
                res.mGaussName = tok[6];
            // The binary stream carries no component count either, and unlike
            // ASCII there is no row width to infer it from -- so the declared
            // type's own canonical dimension is the only source.
            res.mNumComponents = res.mType == "Scalar"   ? 1
                                 : res.mType == "Vector" ? 3
                                 : res.mType == "Matrix" ? 6
                                                         : 0;
            if (res.mNumComponents == 0)
                throw ReadError("GiD: binary result '" + res.mName + "' has type '" + res.mType +
                                "', whose component count this reader cannot infer");
            std::string opener;
            while (!cur.AtEnd()) {
                opener = cur.NextString();
                if (gid_binary_keyword_is(opener, "Values"))
                    break;
            }
            // The binary writer suppresses a repeated id exactly as the ASCII
            // one does -- gidpost's CPostBinary_WriteValues writes the id only
            // when it CHANGES, with its own source calling that out as "only
            // useful when writing values for gauss points in elements". Binary
            // has no whitespace cue to spot a continuation, so the only way to
            // know how many reals follow an id is the Gauss-point count of the
            // set this result names: exactly G*k, since m_LastID is reset per
            // Values block and element ids are unique within one.
            std::size_t gpn = 1;
            {
                auto git = gauss.find(res.mGaussName);
                if (git != gauss.end() && git->second.mNumPoints > 1)
                    gpn = static_cast<std::size_t>(git->second.mNumPoints);
            }
            while (!cur.TryInt(-1) && !cur.TryTerminator("End Values")) {
                const auto id = static_cast<std::int64_t>(cur.NextInt());
                for (std::size_t p = 0; p < gpn; ++p) {
                    res.mIds.push_back(id);
                    for (std::size_t k = 0; k < res.mNumComponents; ++k)
                        res.mValues.push_back(cur.NextReal());
                }
            }
            cur.TryTerminator("End Values");  // consume it if the -1 ended the loop
            results.push_back(std::move(res));
            continue;
        }
        if (gid_keyword_is(tok[0], "ResultGroup")) {
            // Refused by name rather than skipped. Falling through to the
            // catch-all below would drop every member of the group silently,
            // with no diagnostic at all -- strictly worse than the ASCII path,
            // which has always refused. Unpacking it here needs the binary
            // record layout of ResultDescription/Values, which no file
            // available here exercises; ASCII is supported, this is not.
            throw ReadError(
                "GiD: ResultGroup blocks are not supported in the binary flavour (the ascii "
                "flavour reads them); a documented gap");
        }
        // Anything else is a keyword record we do not map.
    }

    return gid_assemble(staged, results, gauss, rOptions.mTimeStep);
}
#endif  // MESHIOPLUSPLUS_HAS_ZLIB

[[maybe_unused]] std::string gid_missing_flavour_message(GidMode mode) {
    if (mode == GidMode::Hdf5)
        return "meshio++: reading the 'gid' HDF5 flavour needs a build with "
               "-DMESHIOPLUSPLUS_WITH_HDF5=ON";
    return "meshio++: reading the 'gid' compressed flavours needs a build with "
           "-DMESHIOPLUSPLUS_WITH_ZLIB=ON";
}

}  // namespace

// ---------------------------------------------------------------------------
// Public entry points.

// ---------------------------------------------------------------------------
// Result-type vocabulary.
//
// Defined in this translation unit rather than gid.cpp because this one is
// unconditional: gid.cpp's body is behind MESHIOPLUSPLUS_HAS_GIDPOST, and a
// build that cannot write GiD still reads it, so these must resolve there.

const char* gid_result_type_name(GidResultType type) {
    const gid_detail::GidResultTypeEntry* e = gid_detail::gid_find_result_type(type);
    if (e == nullptr)
        throw std::invalid_argument("meshio++: gid: unknown GidResultType value " +
                                    std::to_string(static_cast<std::int64_t>(type)));
    return e->mName;
}

GidResultType gid_result_type_from_name(const std::string& rName) {
    for (const gid_detail::GidResultTypeEntry& e : gid_detail::gid_result_type_table())
        if (gid_keyword_is(rName, e.mName))
            return e.mType;
    throw std::invalid_argument("meshio++: gid: unknown result type '" + rName + "'");
}

bool gid_result_dim_is_legal(GidResultType type, std::size_t k) {
    const gid_detail::GidResultTypeEntry* e = gid_detail::gid_find_result_type(type);
    if (e == nullptr)
        return false;
    for (std::size_t d : e->mDims) {
        if (d == 0)
            break;
        if (d == k)
            return true;
    }
    return false;
}

bool gid_readable(GidMode mode) {
#ifdef MESHIOPLUSPLUS_HAS_HDF5
    constexpr bool kHdf5 = true;
#else
    constexpr bool kHdf5 = false;
#endif
#ifdef MESHIOPLUSPLUS_HAS_ZLIB
    constexpr bool kZlib = true;
#else
    constexpr bool kZlib = false;
#endif
    if (mode == GidMode::Hdf5)
        return kHdf5;
    if (mode == GidMode::Binary)
        return kZlib;
    return true;  // Ascii (and Auto, which resolves to it)
}

Mesh read_gid(const std::string& rPath, const ReadOptions& rOptions) {
    const GidMode resolved = gid_resolve_mode(rPath, GidMode::Auto);

    if (resolved == GidMode::Hdf5) {
#ifdef MESHIOPLUSPLUS_HAS_HDF5
        detail::LibraryLock lock;  // the HDF5 flavour only; ASCII and binary reads need no lock
        return gid_read_hdf5(rPath, rOptions);
#else
        throw ReadError(gid_missing_flavour_message(GidMode::Hdf5));
#endif
    }

    if (resolved == GidMode::Binary) {
#ifdef MESHIOPLUSPLUS_HAS_ZLIB
        const detail::FileSource src(rPath, rOptions.mMmap);
        return gid_read_binary(gid_gunzip(src.View()), rOptions);
#else
        throw ReadError(gid_missing_flavour_message(GidMode::Binary));
#endif
    }

    // ASCII (possibly gzipped: GiD_PostAsciiZipped writes the same text
    // through gzprintf, and the extension cannot say so -- only the bytes can).
    const auto paths = gid_ascii_paths(rPath);

    const detail::FileSource mesh_src = [&] {
        try {
            return detail::FileSource(paths.first, rOptions.mMmap);
        } catch (const ReadError&) {
            throw ReadError("GiD: could not open geometry file: " + paths.first);
        }
    }();

    std::string mesh_owned;
    std::string_view mesh_text = mesh_src.View();
    if (gid_looks_gzip(mesh_text)) {
#ifdef MESHIOPLUSPLUS_HAS_ZLIB
        mesh_owned = gid_gunzip(mesh_text);
        mesh_text = mesh_owned;
#else
        throw ReadError(gid_missing_flavour_message(GidMode::Binary));
#endif
    }

    GidStaged staged;
    gid_parse_mesh_text(mesh_text, staged);

    // The results sibling is OPTIONAL (the triangle .node/.ele precedent): a
    // geometry file with no results reads back as geometry only.
    std::vector<GidResult> results;
    std::unordered_map<std::string, GidGaussSet> gauss;
    try {
        const detail::FileSource res_src(paths.second, rOptions.mMmap);
        std::string res_owned;
        std::string_view res_text = res_src.View();
        if (gid_looks_gzip(res_text)) {
#ifdef MESHIOPLUSPLUS_HAS_ZLIB
            res_owned = gid_gunzip(res_text);
            res_text = res_owned;
#else
            throw ReadError(gid_missing_flavour_message(GidMode::Binary));
#endif
        }
        // A MALFORMED results file is deliberately not fatal -- the geometry is
        // still good, and the alternative is refusing a file GiD itself opens
        // -- but it must not be SILENT either. Without this the reader's
        // refusals ("ResultGroup in the binary flavour", a member width that
        // disagrees with its row) were unreachable from read_gid: they were
        // caught below and every result vanished with no diagnostic at all,
        // including the ones that had already parsed cleanly.
        try {
            gid_parse_res_text(res_text, results, gauss);
        } catch (const ReadError& e) {
            log::warn("gid: '{}' could not be read ({}) -- reading geometry only", paths.second,
                      e.what());
            results.clear();
            gauss.clear();
        }
    } catch (const ReadError&) {
        // The sibling is ABSENT or unopenable, which is normal and silent: the
        // results file is optional (the triangle .node/.ele precedent).
        results.clear();
        gauss.clear();
    }

    return gid_assemble(staged, results, gauss, rOptions.mTimeStep);
}

namespace {

/**
 * @brief The distinct step values a `.post.res` declares, sorted.
 *
 * A **header-only** scan: it reads `Result`/`ResultGroup` headers for their
 * step field and skips each `Values` body wholesale, never tokenising a single
 * value. That is the point -- `read_gid_metadata` exists to be cheap, and
 * reusing `gid_parse_res_text` would materialise every array in the file just
 * to count its steps.
 *
 * Tolerant by design: this feeds metadata, so a malformed header is skipped
 * rather than thrown on. A real read of the same file still reports the
 * problem through its own diagnostics.
 */
std::vector<double> gid_scan_step_values(std::string_view text) {
    GidLineCursor cur(text);
    std::vector<double> steps;
    std::string line;
    while (cur.Next(line)) {
        std::vector<std::string_view> tok;
        try {
            tok = gid_split(line);
        } catch (const ReadError&) {
            continue;  // an unterminated quote: not this scan's problem
        }
        if (tok.empty())
            continue;

        // Both spellings put the step in a fixed slot:
        //   Result      "<name>" "<analysis>" <step> <Type> <Location>
        //   ResultGroup "<analysis>" <step> <Location>
        std::size_t slot = 0;
        if (gid_keyword_is(tok[0], "Result") && tok.size() >= 4)
            slot = 3;
        else if (gid_keyword_is(tok[0], "ResultGroup") && tok.size() >= 3)
            slot = 2;
        if (slot == 0)
            continue;
        try {
            steps.push_back(gid_to_double(tok[slot], "a result step"));
        } catch (const ReadError&) {
            continue;
        }

        // Skip this block's Values body without reading any of it.
        std::string inner;
        while (cur.Next(inner))
            if (gid_line_starts_with(inner, "End", "Values"))
                break;
    }
    std::sort(steps.begin(), steps.end());
    steps.erase(std::unique(steps.begin(), steps.end()), steps.end());
    return steps;
}

}  // namespace

MeshMetadata read_gid_metadata(const std::string& rPath, const ReadOptions& rOptions) {
    // Deliberately minimal: this declines (by throwing) for everything except
    // the plain ASCII flavour, and registry_read_metadata then falls back to a
    // full read. Declining costs a slower answer, never a failed one.
    if (gid_resolve_mode(rPath, GidMode::Auto) != GidMode::Ascii)
        throw ReadError("GiD: no cheap metadata path for this flavour");

    const auto paths = gid_ascii_paths(rPath);
    const detail::FileSource src(paths.first, rOptions.mMmap);
    if (gid_looks_gzip(src.View()))
        throw ReadError("GiD: no cheap metadata path for a gzipped file");

    // Walk MESH headers and count rows, without building any array.
    GidStaged staged;
    gid_parse_mesh_text(src.View(), staged);

    MeshMetadata meta;
    meta.mNumPoints = staged.mNodes.size();
    meta.mPointDim = staged.mAnyThirdCoord ? 3 : 2;
    for (const GidBlock& b : staged.mBlocks) {
        CellBlockInfo info;
        info.mType = b.mMeshioType;
        info.mNumCells = b.mElemIds.size();
        info.mNodesPerCell = static_cast<std::size_t>(b.mNumNodes);
        meta.mCellBlocks.push_back(info);
    }

    // Steps live in the RESULTS sibling, which this used to never open -- so
    // gid reported one step however many it had, and the whole sequence layer
    // (sequence_num_steps, fan-out, `info --fast`, TimeSeries) saw a single
    // step even though the reader has always honoured ReadOptions::mTimeStep.
    // The sibling is optional, so its absence is silent, exactly as a full
    // read treats it.
    try {
        const detail::FileSource res_src(paths.second, rOptions.mMmap);
        if (!gid_looks_gzip(res_src.View()))
            meta.mTimeValues = gid_scan_step_values(res_src.View());
    } catch (const ReadError&) {
        // Ignored: no results sibling, geometry only, and no steps to report.
    }
    return meta;
}

}  // namespace meshioplusplus
