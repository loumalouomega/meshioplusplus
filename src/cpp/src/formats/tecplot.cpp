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
#include <atomic>
#include <bit>
#include <cctype>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <limits>
#include <optional>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

// Project includes
#include "../detail/library_lock.hpp"
#include "meshioplusplus/formats/tecplot.hpp"
#include "meshioplusplus/formats/szplt.hpp"
#include "meshioplusplus/detail/binary_stream.hpp"
#include "meshioplusplus/detail/byteswap.hpp"
#include "meshioplusplus/detail/cell_index.hpp"
#include "meshioplusplus/detail/file_source.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/detail/provenance.hpp"
#include "meshioplusplus/detail/parse_guard.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/parallel.hpp"
#include "meshioplusplus/region.hpp"
#include "meshioplusplus/detail/fast_number.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"

// Project includes (private, not installed)
#include "../detail/row_writer.hpp"
#include "../detail/chunked_parse.hpp"
#include "../detail/open_source.hpp"
#include "../detail/text_cursor.hpp"
#include "../detail/typed_view.hpp"
#include "../detail/ghost_names.hpp"
#include "../detail/text_utils.hpp"

#ifdef MESHIOPLUSPLUS_HAS_TECIO
// External includes
#include "TECIO.h"
#endif

namespace meshioplusplus {

namespace {

/// The solution time the zones of an ASCII write carry (with `STRANDID = 1`), set around a write by
/// the series writer; null for a plain write, which writes a static file.
thread_local const double* tecplot_series_time = nullptr;

std::string tecplot_upper(const std::string& s) {
    return meshioplusplus::detail::TextUtils::Upper(s);
}
/// Data tokens as views into @p Line (appended to @p rOut, cleared first):
/// blanks and commas separate values, as replacing the commas with blanks
/// and splitting on whitespace did.
void tecplot_tokens_view(std::string_view Line, std::vector<std::string_view>& rOut) {
    rOut.clear();
    std::size_t i = 0;
    const std::size_t n = Line.size();
    const auto sep = [](char c) { return c == ',' || detail::text_is_blank(c); };
    while (true) {
        while (i < n && sep(Line[i]))
            ++i;
        if (i >= n)
            return;
        const std::size_t b = i;
        while (i < n && !sep(Line[i]))
            ++i;
        rOut.push_back(Line.substr(b, i - b));
    }
}

/// How many tokens tecplot_tokens_view gives for @p Line, without building them.
std::size_t tecplot_count_tokens(std::string_view Line) {
    std::size_t count = 0;
    bool in_token = false;
    for (const char c : Line) {
        const bool sep = c == ',' || detail::text_is_blank(c);
        if (!sep && !in_token)
            ++count;
        in_token = !sep;
    }
    return count;
}

// Lines handled as one block, and blocks per wave, by the parallel token loops.
constexpr std::size_t kTecplotLineBlock = 256;

/// The first line past the `Want` tokens that start at line `Li` (whole lines;
/// the last line when they run out). In parallel by waves of line blocks, so a
/// zone reads no further than one wave past its end.
std::size_t tecplot_skip_tokens(const std::vector<std::string_view>& rLines, std::size_t Li,
                                std::size_t Want) {
    std::size_t got = 0;
    if (detail::chunked_parse_worthwhile(Want)) {
        std::vector<std::size_t> count(16 * detail::parallel_workers());
        while (Li < rLines.size()) {
            parallel_for(
                count.size(),
                [&](std::size_t b) {
                    std::size_t n = 0;
                    for (std::size_t l = std::min(rLines.size(), Li + b * kTecplotLineBlock),
                                     e = std::min(rLines.size(), l + kTecplotLineBlock);
                         l < e; ++l)
                        n += tecplot_count_tokens(rLines[l]);
                    count[b] = n;
                },
                1);
            std::size_t b = 0;
            for (; b < count.size() && got + count[b] < Want; ++b)
                got += count[b];
            Li = std::min(rLines.size(), Li + b * kTecplotLineBlock);
            if (b < count.size())
                break;  // the block the zone ends in, or the end of the file
        }
    }
    for (; got < Want && Li < rLines.size(); ++Li)
        got += tecplot_count_tokens(rLines[Li]);
    return Li;
}

/// `rParse(token)` of every token from line `rLi` on, whole lines at a time until
/// `rOut` holds `Want` or the lines run out; `rLi` is left past the last one read.
template <class T, class TParse>
void tecplot_parse_tokens(const std::vector<std::string_view>& rLines, std::size_t& rLi,
                          std::size_t Want, TParse&& rParse, std::vector<T>& rOut) {
    std::vector<std::string_view> toks;  // reused
    if (detail::chunked_parse_worthwhile(Want)) {
        std::vector<std::vector<T>> block(16 * detail::parallel_workers());
        while (rLi < rLines.size()) {
            parallel_for(
                block.size(),
                [&](std::size_t b) {
                    static thread_local std::vector<std::string_view> line_toks;
                    block[b].clear();
                    for (std::size_t l = std::min(rLines.size(), rLi + b * kTecplotLineBlock),
                                     e = std::min(rLines.size(), l + kTecplotLineBlock);
                         l < e; ++l) {
                        tecplot_tokens_view(rLines[l], line_toks);
                        for (const std::string_view t : line_toks)
                            block[b].push_back(rParse(t));
                    }
                },
                1);
            std::size_t b = 0;
            for (; b < block.size() && rOut.size() + block[b].size() < Want; ++b)
                rOut.insert(rOut.end(), block[b].begin(), block[b].end());
            rLi = std::min(rLines.size(), rLi + b * kTecplotLineBlock);
            if (b < block.size())
                break;  // the block the zone ends in, or the end of the file
        }
    }
    for (; rOut.size() < Want && rLi < rLines.size(); ++rLi) {
        tecplot_tokens_view(rLines[rLi], toks);
        for (const std::string_view t : toks)
            rOut.push_back(rParse(t));
    }
}

bool is_float_token(const std::string& rS) {
    if (rS.empty())
        return false;
    const char* endp = nullptr;
    detail::parse_double(rS.c_str(), endp);
    return endp == rS.c_str() + rS.size();
}

/// Splits a joined header (e.g. `ZONE T = "VARLOCATION" N=4 ...`) into tokens,
/// keeping a quoted `"..."` span or a parenthesized `(...)` span as one
/// token (quotes/parens included) rather than letting their commas, `=` or
/// spaces fall through to the general splitter -- a title can legitimately
/// contain any of those (a real adversarial fixture: `T = "VARLOCATION"`,
/// where a naive substring search for the VARLOCATION *field* would instead
/// find this title). `=` becomes its own one-character token; everything
/// else splits on whitespace/commas exactly like tecplot_tokens.
std::vector<std::string> tecplot_header_tokens(const std::string& rS) {
    std::vector<std::string> out;
    std::size_t i = 0;
    const std::size_t n = rS.size();
    while (i < n) {
        const char c = rS[i];
        if (c == ' ' || c == '\t' || c == ',') {
            ++i;
        } else if (c == '=') {
            out.emplace_back("=");
            ++i;
        } else if (c == '"') {
            std::size_t j = rS.find('"', i + 1);
            if (j == std::string::npos)
                j = n - 1;
            out.push_back(rS.substr(i, j - i + 1));
            i = j + 1;
        } else if (c == '(') {
            std::size_t j = rS.find(')', i + 1);
            if (j == std::string::npos)
                j = n - 1;
            out.push_back(rS.substr(i, j - i + 1));
            i = j + 1;
        } else {
            std::size_t j = i;
            while (j < n && rS[j] != ' ' && rS[j] != '\t' && rS[j] != ',' && rS[j] != '=' &&
                   rS[j] != '"' && rS[j] != '(')
                ++j;
            out.push_back(rS.substr(i, j - i));
            i = j;
        }
    }
    return out;
}

/// Strips the surrounding quotes of a token tecplot_header_tokens quoted
/// (a no-op on a token that was never quoted).
std::string tecplot_unquote(const std::string& rTok) {
    if (rTok.size() >= 2 && rTok.front() == '"' && rTok.back() == '"')
        return rTok.substr(1, rTok.size() - 2);
    return rTok;
}

/// Splits `rInner` on commas that are not inside a `[...]` range, so
/// `"[1,2]=1,[4-6]=2"` splits into `{"[1,2]=1", "[4-6]=2"}` rather than
/// breaking the first range apart. Used for VARLOCATION/VARSHARELIST's
/// `([range]=target, ...)` value and for PASSIVEVARLIST's `([range])`.
std::vector<std::string> tecplot_split_entries(const std::string& rInner) {
    std::vector<std::string> out;
    std::string cur;
    int depth = 0;
    for (char c : rInner) {
        if (c == '[')
            ++depth;
        else if (c == ']')
            --depth;
        if (c == ',' && depth == 0) {
            out.push_back(cur);
            cur.clear();
        } else {
            cur += c;
        }
    }
    if (!cur.empty())
        out.push_back(cur);
    return out;
}

/// Expands a `[a,b,c-d,...]` (or bare, bracket-less) range spec into 0-based
/// indices. Tecplot variable/zone numbers are 1-based in the file.
std::vector<std::size_t> tecplot_parse_ranges(std::string rSpec) {
    if (!rSpec.empty() && rSpec.front() == '[')
        rSpec = rSpec.substr(1);
    if (!rSpec.empty() && rSpec.back() == ']')
        rSpec.pop_back();
    std::vector<std::size_t> out;
    for (const std::string& part : tecplot_split_entries(rSpec)) {
        const std::size_t dash = part.find('-');
        if (dash == std::string::npos) {
            if (!part.empty())
                out.push_back(static_cast<std::size_t>(std::stoul(part) - 1));
        } else {
            const int a = std::stoi(part.substr(0, dash));
            const int b = std::stoi(part.substr(dash + 1));
            // A range names variables or zones, of which a file has few; an
            // unbounded one would only exhaust memory.
            if (b >= a && static_cast<long long>(b) - a > (1 << 20))
                throw ReadError("Tecplot: the range '" + part + "' is implausibly large");
            for (int k = a; k <= b; ++k)
                out.push_back(static_cast<std::size_t>(k - 1));
        }
    }
    return out;
}

std::string tecplot_to_meshio(const std::string& rZ) {
    std::string u = tecplot_upper(rZ);
    if (u == "LINESEG" || u == "FELINESEG")
        return "line";
    if (u == "TRIANGLE" || u == "FETRIANGLE")
        return "triangle";
    if (u == "QUADRILATERAL" || u == "FEQUADRILATERAL")
        return "quad";
    if (u == "TETRAHEDRON" || u == "FETETRAHEDRON")
        return "tetra";
    if (u == "BRICK" || u == "FEBRICK")
        return "hexahedron";
    return "";
}
std::string meshio_to_tecplot(const std::string& rM) {
    if (rM == "line")
        return "FELINESEG";
    if (rM == "triangle")
        return "FETRIANGLE";
    if (rM == "quad")
        return "FEQUADRILATERAL";
    if (rM == "tetra")
        return "FETETRAHEDRON";
    if (rM == "pyramid" || rM == "wedge" || rM == "hexahedron")
        return "FEBRICK";
    if (rM.starts_with("polygon"))
        return "FEPOLYGON";
    if (rM.starts_with("polyhedron"))
        return "FEPOLYHEDRON";
    return "";
}
const std::vector<int>& tecplot_order(const std::string& rM) {
    static const std::map<std::string, std::vector<int>> o = {
        {"line", {0, 1}},
        {"triangle", {0, 1, 2}},
        {"quad", {0, 1, 2, 3}},
        {"tetra", {0, 1, 2, 3}},
        {"pyramid", {0, 1, 2, 3, 4, 4, 4, 4}},
        {"wedge", {0, 1, 4, 3, 2, 2, 5, 5}},
        {"hexahedron", {0, 1, 2, 3, 4, 5, 6, 7}},
    };
    static const std::vector<int> empty;
    auto it = o.find(rM);
    return it == o.end() ? empty : it->second;
}

}  // namespace

namespace {

// The zone model both the ASCII and the binary (.plt) reader decode into: a
// zone's header fields normalised (0-based sharing, ordered I/J/K, per-variable
// location), so the sharing resolution, the ordered connectivity, the
// timeline and the mesh assembly below are one code path for both encodings.
// read_tecplot and read_tecplot_metadata start from the same scan, so which
// zones a step holds and which zones the metadata lists never drift.
struct TecplotZone {
    std::string mTitle;                 // unquoted; empty if not given
    std::string mTypeName = "ORDERED";  // ORDERED, FELINESEG, ..., FEPOLYHEDRON
    bool mOrdered = false;
    std::size_t mI = 1, mJ = 1, mK = 1;
    std::size_t mNumNodes = 0;
    std::size_t mNumCells = 0;
    std::vector<int> mCellCentered;  // per variable
    // Variable index -> the 0-based zone it is shared from (VARSHARELIST):
    // that variable has no data of its own here.
    std::map<std::size_t, std::size_t> mVarShareZone;
    // Variables with no data anywhere for this zone (PASSIVEVARLIST).
    std::set<std::size_t> mPassiveVars;
    // 0-based zone this zone's connectivity is shared from, or -1.
    long long mConnShareZone = -1;
    bool mHasSolutionTime = false;
    double mSolutionTime = 0.0;
    bool mHasStrandId = false;
    int mStrandId = 0;

    // ASCII: BLOCK (else POINT) packing and the first data line.
    bool mBlock = true;
    std::size_t mDataStart = 0;
    // Binary: where each owned variable's values start and their data format
    // (1 float, 2 double, 3 int32, 4 int16, 5 byte), and the connectivity.
    // A point-packed zone (Tecplot 7 and before 112) interleaves the owned
    // variables per node: each offset is then its first value, the record
    // mRecordSize bytes long. mVersion is the file's #!TDV version.
    std::map<std::size_t, std::pair<std::size_t, int>> mVarData;
    std::size_t mRecordSize = 0;
    int mVersion = 112;
    std::size_t mConnOffset = 0;
    bool mHasConn = false;
    int mRawFaceNeighbors = 0;
    int mMiscFaceNeighbors = 0;
    int mFaceNeighborMode = 0;
    // Face-based (FEPOLYGON/FEPOLYHEDRON) zones: the face map's sizes. The
    // boundary counts are as the encoding stores them (a .plt counts one
    // extra boundary face for "no neighbour" when there is any).
    std::size_t mNumFaces = 0;
    std::size_t mTotalFaceNodes = 0;
    std::size_t mNumBoundaryFaces = 0;
    std::size_t mNumBoundaryConns = 0;

    bool IsPoly() const { return mTypeName == "FEPOLYGON" || mTypeName == "FEPOLYHEDRON"; }
    bool IsPolyhedron() const { return mTypeName == "FEPOLYHEDRON"; }

    bool Owns(std::size_t Var) const {
        return !mVarShareZone.count(Var) && !mPassiveVars.count(Var);
    }
    std::size_t DataLength(std::size_t Var) const {
        // A zone read before VARIABLES has no per-variable table yet.
        return Var < mCellCentered.size() && mCellCentered[Var] ? mNumCells : mNumNodes;
    }
    // Node and cell counts of an ordered zone: lines, quads or hexahedra over
    // the dimensions longer than one; a single point is one vertex.
    void FinishOrdered() {
        // The product of the non-zero dimensions must not wrap: a wrapped count
        // would size the columns from a number the file does not describe. A zero
        // dimension empties the zone but does not excuse the others from the check.
        std::size_t product = 1;
        bool zero = false;
        for (std::size_t d : {mI, mJ, mK}) {
            if (d == 0) {
                zero = true;
                continue;
            }
            if (product > std::numeric_limits<std::size_t>::max() / d)
                throw ReadError("Tecplot: ordered zone dimensions overflow");
            product *= d;
        }
        mNumNodes = zero ? 0 : product;
        std::size_t cells = 1;
        bool any = false;
        for (std::size_t d : {mI, mJ, mK}) {
            if (d > 1) {
                cells *= d - 1;
                any = true;
            }
        }
        mNumCells = any ? cells : 1;
    }
    std::size_t OrderedDims() const {
        return static_cast<std::size_t>(mI > 1) + static_cast<std::size_t>(mJ > 1) +
               static_cast<std::size_t>(mK > 1);
    }
};

std::string tecplot_zone_meshio_type(const TecplotZone& rZ) {
    if (rZ.mOrdered) {
        static const char* const kTypes[] = {"vertex", "line", "quad", "hexahedron"};
        return kTypes[rZ.OrderedDims()];
    }
    if (rZ.mTypeName == "FEPOLYGON")
        return "polygon";
    if (rZ.mTypeName == "FEPOLYHEDRON")
        return "polyhedron";
    const std::string mtype = tecplot_to_meshio(rZ.mTypeName);
    if (mtype.empty())
        throw ReadError("Tecplot: unsupported zone type " + rZ.mTypeName);
    return mtype;
}

std::size_t tecplot_nodes_per_cell(const std::string& rMeshioType) {
    if (rMeshioType == "vertex")
        return 1;
    if (rMeshioType == "line")
        return 2;
    if (rMeshioType == "triangle")
        return 3;
    if (rMeshioType == "quad" || rMeshioType == "tetra")
        return 4;
    return 8;
}

/// The cells of an ordered zone over its node index `i + I*(j + J*k)`, in VTK
/// corner order and `i` fastest (the order of its cell-centred values). Unit
/// dimensions are dropped first, so a J- or JK-ordered zone meshes like an I-
/// or IJ-ordered one.
NDArray tecplot_ordered_connectivity(const TecplotZone& rZ) {
    const std::size_t dims[3] = {rZ.mI, rZ.mJ, rZ.mK};
    const std::size_t stride[3] = {1, rZ.mI, rZ.mI * rZ.mJ};
    std::vector<std::size_t> n, s;
    for (int a = 0; a < 3; ++a) {
        if (dims[a] > 1) {
            n.push_back(dims[a]);
            s.push_back(stride[a]);
        }
    }
    if (n.empty()) {
        NDArray conn(DType::Int64, {1, 1});
        conn.As<std::int64_t>()[0] = 0;
        return conn;
    }
    const std::size_t npc = std::size_t{1} << n.size();
    NDArray conn(DType::Int64, {rZ.mNumCells, npc});
    std::int64_t* cp = conn.As<std::int64_t>();
    const std::size_t ni = n[0] - 1;
    const std::size_t nj = n.size() > 1 ? n[1] - 1 : 1;
    const std::size_t nk = n.size() > 2 ? n[2] - 1 : 1;
    const std::size_t sj = n.size() > 1 ? s[1] : 0;
    const std::size_t sk = n.size() > 2 ? s[2] : 0;
    std::size_t c = 0;
    for (std::size_t k = 0; k < nk; ++k) {
        for (std::size_t j = 0; j < nj; ++j) {
            for (std::size_t i = 0; i < ni; ++i, ++c) {
                const std::size_t b = i * s[0] + j * sj + k * sk;
                std::int64_t* row = cp + c * npc;
                if (n.size() == 1) {
                    row[0] = static_cast<std::int64_t>(b);
                    row[1] = static_cast<std::int64_t>(b + s[0]);
                    continue;
                }
                const std::size_t q[4] = {b, b + s[0], b + s[0] + sj, b + sj};
                for (int m = 0; m < 4; ++m)
                    row[m] = static_cast<std::int64_t>(q[m]);
                if (n.size() == 3)
                    for (int m = 0; m < 4; ++m)
                        row[4 + m] = static_cast<std::int64_t>(q[m] + sk);
            }
        }
    }
    return conn;
}

/// The face map of an FEPOLYGON/FEPOLYHEDRON zone: every face's nodes and the
/// two elements it separates, all 0-based. A neighbour in another zone (a
/// boundary connection) or none at all is -1: only this zone's cells are
/// assembled from it, and a face with no neighbour on one side still bounds
/// the cell on the other.
struct TecplotFaceMap {
    std::vector<std::int64_t> mStart;  // NumFaces + 1 offsets into mNodes
    std::vector<std::int64_t> mNodes;
    std::vector<std::int64_t> mLeft;
    std::vector<std::int64_t> mRight;
};

/// Checks and stores a zone's face map from its raw arrays: `rCounts` is empty
/// for a polygonal zone (every face is an edge), node and element numbers are
/// 1-based in ASCII (0 = no neighbour) and 0-based in a .plt (-1 = none); a
/// negative element names a boundary connection, i.e. another zone.
TecplotFaceMap tecplot_face_map(const TecplotZone& rZ, std::size_t ZoneIdx,
                                const std::vector<std::int64_t>& rCounts,
                                std::vector<std::int64_t> Nodes, std::vector<std::int64_t> Left,
                                std::vector<std::int64_t> Right, bool OneBased) {
    const std::string where = "Tecplot: zone " + std::to_string(ZoneIdx + 1);
    const std::int64_t base = OneBased ? 1 : 0;
    TecplotFaceMap fm;
    fm.mStart.reserve(rZ.mNumFaces + 1);
    fm.mStart.push_back(0);
    for (std::size_t f = 0; f < rZ.mNumFaces; ++f) {
        const std::int64_t n = rCounts.empty() ? 2 : rCounts[f];
        if (n < 2)
            throw ReadError(where + ": face " + std::to_string(f + 1) + " has " +
                            std::to_string(n) + " nodes");
        // Checked against the node list as it grows, so a count from the file
        // cannot overflow the running sum.
        if (n > static_cast<std::int64_t>(Nodes.size()) - fm.mStart.back())
            throw ReadError(where + ": face " + std::to_string(f + 1) + " names more nodes " +
                            "than TOTALNUMFACENODES holds");
        fm.mStart.push_back(fm.mStart.back() + n);
    }
    if (static_cast<std::size_t>(fm.mStart.back()) != Nodes.size())
        throw ReadError(where + ": the face node counts add up to " +
                        std::to_string(fm.mStart.back()) + ", not TOTALNUMFACENODES " +
                        std::to_string(Nodes.size()));
    const auto num_nodes = static_cast<std::int64_t>(rZ.mNumNodes);
    for (std::int64_t& v : Nodes) {
        v -= base;
        if (v < 0 || v >= num_nodes)
            throw ReadError(where + ": face node " + std::to_string(v + base) + " is out of range");
    }
    const auto num_cells = static_cast<std::int64_t>(rZ.mNumCells);
    for (std::vector<std::int64_t>* p_side : {&Left, &Right}) {
        for (std::int64_t& e : *p_side) {
            if (e < 0) {
                e = -1;  // a boundary connection: the neighbour is in another zone
                continue;
            }
            e -= base;
            if (e >= num_cells)
                throw ReadError(where + ": face neighbour " + std::to_string(e + base) +
                                " is out of range");
        }
    }
    fm.mNodes = std::move(Nodes);
    fm.mLeft = std::move(Left);
    fm.mRight = std::move(Right);
    return fm;
}

/// How many integers a face-based zone's face map holds after its data: the
/// node count per face (polyhedra only), the face nodes, the left and the
/// right elements, then the boundary connections (ASCII: a count per
/// connected boundary face, then that many elements and as many zones).
std::size_t tecplot_ascii_face_map_tokens(const TecplotZone& rZ) {
    std::size_t n = (rZ.IsPolyhedron() ? rZ.mNumFaces : 0) + rZ.mTotalFaceNodes + 2 * rZ.mNumFaces;
    if (rZ.mNumBoundaryFaces > 0)
        n += rZ.mNumBoundaryFaces + 2 * rZ.mNumBoundaryConns;
    return n;
}

/// A zone's own data -- the variables it neither shares nor leaves passive,
/// and its own FE connectivity (0-based) or face map -- from wherever the
/// encoding keeps them.
class TecplotSource {
public:
    virtual ~TecplotSource() = default;
    /// Fills `rCols[v]` for every owned variable `v` and, for an FE zone that
    /// does not share its connectivity, `rConn` (cell-based zones) or `rFaces`
    /// (face-based zones).
    virtual void OwnData(std::size_t ZoneIdx, std::vector<std::vector<double>>& rCols,
                         NDArray& rConn, TecplotFaceMap& rFaces) const = 0;
};

// --- ASCII --------------------------------------------------------------------

/// The zone type, packing and cell-centred variables from its header fields.
/// `F=` is the old form (FEPOINT/FEBLOCK with `ET=`, or POINT/BLOCK for an
/// ordered zone); otherwise ZONETYPE (default ORDERED) and DATAPACKING
/// (default BLOCK, as the Data Format Guide specifies).
void tecplot_ascii_zone_kind(TecplotZone& rZ, const std::map<std::string, std::string>& rFields,
                             const std::string& rVarloc, std::size_t NumVariables) {
    auto field = [&](const char* pKey, const char* pDefault) {
        const auto it = rFields.find(pKey);
        return tecplot_upper(it != rFields.end() ? it->second : std::string(pDefault));
    };
    const std::string f = field("F", "");
    if (!f.empty()) {
        if (f == "FEPOINT" || f == "FEBLOCK") {
            const std::string et = field("ET", "");
            rZ.mTypeName = et.starts_with("FE") ? et : "FE" + et;
            rZ.mBlock = f == "FEBLOCK";
        } else {
            rZ.mTypeName = "ORDERED";
            rZ.mBlock = f == "BLOCK";
        }
    } else {
        rZ.mTypeName = field("ZONETYPE", "ORDERED");
        rZ.mBlock = field("DATAPACKING", "BLOCK") == "BLOCK";
    }
    rZ.mOrdered = rZ.mTypeName == "ORDERED";

    rZ.mCellCentered.assign(NumVariables, 0);
    if (!rZ.mBlock)
        return;  // POINT packing is nodal only
    if (rFields.count("NV") && !rZ.mOrdered) {
        const int nv = std::stoi(rFields.at("NV"));
        for (std::size_t k = static_cast<std::size_t>(nv); k < NumVariables; ++k)
            rZ.mCellCentered[k] = 1;
    } else if (!rVarloc.empty()) {
        const std::string vc = rVarloc.substr(1, rVarloc.size() - 2);  // strip outer ()
        for (const std::string& entry : tecplot_split_entries(vc)) {
            const std::size_t eq = entry.find('=');
            if (eq == std::string::npos)
                continue;
            if (tecplot_upper(entry.substr(eq + 1)) != "CELLCENTERED")
                continue;
            for (std::size_t idx : tecplot_parse_ranges(entry.substr(0, eq)))
                if (idx < NumVariables)
                    rZ.mCellCentered[idx] = 1;
        }
    }
}

// How many numeric tokens this zone's data block holds: BLOCK is one run per
// *owned* variable (cell-centred ones NumCells long, the rest NumNodes long);
// a shared or passive variable has no data here. POINT is NumNodes rows of
// every variable.
std::size_t tecplot_ascii_token_count(const TecplotZone& rZ, std::size_t NumVariables) {
    if (!rZ.mBlock)
        return rZ.mNumNodes * NumVariables;
    std::size_t total = 0;
    for (std::size_t k = 0; k < NumVariables; ++k)
        if (rZ.Owns(k))
            total += rZ.DataLength(k);
    return total;
}

// One pass over every line, splitting VARIABLES from every ZONE header and
// locating each zone's data section by counting off its own token budget plus
// its connectivity lines -- Tecplot ASCII has no fixed tokens-per-line
// convention, so this is the only reliable way to find where one zone's data
// ends and the next one's header begins. Anything else (TEXT, GEOMETRY,
// DATASETAUXDATA, face-neighbour lines) is skipped.
std::vector<TecplotZone> tecplot_scan_zones(const std::vector<std::string_view>& rLines,
                                            std::vector<std::string>& rVariables) {
    std::vector<TecplotZone> zones;
    std::size_t i = 0;
    while (i < rLines.size()) {
        const std::string u = tecplot_upper(std::string(rLines[i]));
        if (u.starts_with("VARIABLES")) {
            std::string joined(rLines[i]);
            while (i + 1 < rLines.size() && rLines[i + 1][0] == '"') {
                joined += " ";
                joined += rLines[++i];
            }
            rVariables.clear();
            const std::string rhs = joined.substr(joined.find('=') + 1);
            std::size_t p = 0;
            while (p < rhs.size()) {
                if (rhs[p] == '"') {
                    std::size_t q = rhs.find('"', p + 1);
                    if (q == std::string::npos)
                        q = rhs.size();
                    rVariables.push_back(rhs.substr(p + 1, q - p - 1));
                    p = q + 1;
                } else if (std::isspace(static_cast<unsigned char>(rhs[p])) || rhs[p] == ',') {
                    ++p;
                } else {
                    std::size_t q = p;
                    while (q < rhs.size() && !std::isspace(static_cast<unsigned char>(rhs[q])) &&
                           rhs[q] != ',')
                        ++q;
                    rVariables.push_back(rhs.substr(p, q - p));
                    p = q;
                }
            }
            ++i;
            continue;
        }
        if (!u.starts_with("ZONE")) {
            ++i;
            continue;
        }

        TecplotZone z;
        std::string joined(rLines[i]);
        // A header continues until the first line that starts with a number
        // (a blank line has no first token, so it continues too).
        std::vector<std::string_view> first;
        auto continues = [&](std::string_view Line) {
            tecplot_tokens_view(Line, first);
            return first.empty() || !is_float_token(std::string(first[0]));
        };
        while (i + 1 < rLines.size() && continues(rLines[i + 1])) {
            joined += " ";
            joined += rLines[++i];
        }
        z.mDataStart = i + 1;

        // tk[0] is the "ZONE" keyword itself; the rest is KEY = VALUE triples,
        // where a quoted or parenthesized VALUE is already one token (so a
        // title like T = "VARLOCATION" cannot be mistaken for the field of
        // the same name).
        std::map<std::string, std::string> fields;
        std::string varloc;
        const std::vector<std::string> tk = tecplot_header_tokens(joined);
        for (std::size_t k = 1; k + 2 < tk.size();) {
            if (tk[k + 1] != "=") {
                ++k;  // resync: not a KEY = VALUE triple after all
                continue;
            }
            const std::string key = tecplot_upper(tk[k]);
            const std::string& val = tk[k + 2];
            if (key == "NODES" || key == "N" || key == "ELEMENTS" || key == "E" ||
                key == "DATAPACKING" || key == "ZONETYPE" || key == "F" || key == "ET" ||
                key == "NV" || key == "I" || key == "J" || key == "K" || key == "FACES" ||
                key == "TOTALNUMFACENODES" || key == "NUMCONNECTEDBOUNDARYFACES" ||
                key == "TOTALNUMBOUNDARYCONNECTIONS") {
                fields[key] = val;
            } else if (key == "T") {
                z.mTitle = tecplot_unquote(val);
            } else if (key == "SOLUTIONTIME") {
                z.mSolutionTime = detail::parse_double(val);
                z.mHasSolutionTime = true;
            } else if (key == "STRANDID") {
                z.mStrandId = std::stoi(val);
                z.mHasStrandId = true;
            } else if (key == "VARLOCATION") {
                varloc = val;
                varloc.erase(std::remove(varloc.begin(), varloc.end(), ' '), varloc.end());
            } else if (key == "VARSHARELIST") {
                const std::string inner = val.substr(1, val.size() - 2);  // strip outer ()
                for (const std::string& entry : tecplot_split_entries(inner)) {
                    const std::size_t eq = entry.find('=');
                    // No zone number: shared from the previous zone.
                    const long long src = eq == std::string::npos
                                              ? static_cast<long long>(zones.size()) - 1
                                              : std::stoll(entry.substr(eq + 1)) - 1;
                    if (src < 0)
                        throw ReadError("Tecplot: VARSHARELIST names no earlier zone");
                    for (std::size_t idx : tecplot_parse_ranges(entry.substr(0, eq)))
                        z.mVarShareZone[idx] = static_cast<std::size_t>(src);
                }
            } else if (key == "PASSIVEVARLIST") {
                const std::string inner = val.substr(1, val.size() - 2);  // strip outer ()
                for (std::size_t idx : tecplot_parse_ranges(inner))
                    z.mPassiveVars.insert(idx);
            } else if (key == "CONNECTIVITYSHAREZONE") {
                z.mConnShareZone = std::stoll(val) - 1;
            }
            k += 3;
        }
        if (rVariables.empty())
            throw ReadError("Tecplot: no VARIABLES");
        tecplot_ascii_zone_kind(z, fields, varloc, rVariables.size());
        try {
            if (z.mOrdered) {
                z.mI = fields.count("I") ? std::stoull(fields.at("I")) : 1;
                z.mJ = fields.count("J") ? std::stoull(fields.at("J")) : 1;
                z.mK = fields.count("K") ? std::stoull(fields.at("K")) : 1;
                z.FinishOrdered();
            } else {
                auto get = [&](const char* pA, const char* pB) {
                    auto it = fields.find(pA);
                    if (it == fields.end())
                        it = fields.find(pB);
                    return it == fields.end() ? std::string() : it->second;
                };
                z.mNumNodes = std::stoull(get("NODES", "N"));
                z.mNumCells = std::stoull(get("ELEMENTS", "E"));
            }
        } catch (const std::logic_error&) {
            throw ReadError(z.mOrdered ? "Tecplot: bad I/J/K in an ordered zone"
                                       : "Tecplot: an FE zone needs NODES and ELEMENTS");
        }
        if (z.IsPoly()) {
            auto count = [&](const char* pKey, bool Required, std::size_t Default) {
                const auto it = fields.find(pKey);
                if (it == fields.end()) {
                    if (Required)
                        throw ReadError("Tecplot: a " + z.mTypeName + " zone needs " + pKey);
                    return Default;
                }
                try {
                    return static_cast<std::size_t>(std::stoull(it->second));
                } catch (const std::logic_error&) {
                    throw ReadError(std::string("Tecplot: bad ") + pKey);
                }
            };
            z.mNumFaces = count("FACES", true, 0);
            z.mTotalFaceNodes = count("TOTALNUMFACENODES", z.IsPolyhedron(), 2 * z.mNumFaces);
            z.mNumBoundaryFaces = count("NUMCONNECTEDBOUNDARYFACES", false, 0);
            z.mNumBoundaryConns = count("TOTALNUMBOUNDARYCONNECTIONS", false, 0);
            if (!z.mBlock)
                throw ReadError("Tecplot: a " + z.mTypeName + " zone must be DATAPACKING=BLOCK");
        }

        const std::size_t want = tecplot_ascii_token_count(z, rVariables.size());
        std::size_t li = tecplot_skip_tokens(rLines, z.mDataStart, want);
        if (!z.mOrdered && z.mConnShareZone < 0) {
            if (z.IsPoly()) {
                // The face map is a token stream, not one line per anything.
                li = tecplot_skip_tokens(rLines, li, tecplot_ascii_face_map_tokens(z));
            } else {
                li += z.mNumCells;  // one connectivity line per cell -- none if shared
            }
        }
        zones.push_back(std::move(z));
        i = li;
    }
    if (rVariables.empty())
        throw ReadError("Tecplot: no VARIABLES");
    if (zones.empty())
        throw ReadError("Tecplot: no ZONE");
    return zones;
}

class TecplotAsciiSource final : public TecplotSource {
public:
    TecplotAsciiSource(const std::vector<std::string_view>& rLines,
                       const std::vector<TecplotZone>& rZones, std::size_t NumVariables)
        : mrLines(rLines), mrZones(rZones), mNumVariables(NumVariables) {}

    void OwnData(std::size_t ZoneIdx, std::vector<std::vector<double>>& rCols, NDArray& rConn,
                 TecplotFaceMap& rFaces) const override {
        const TecplotZone& z = mrZones[ZoneIdx];
        const std::size_t nv = mNumVariables;
        const std::size_t want = tecplot_ascii_token_count(z, nv);
        std::vector<double> flat;
        // `want` comes from the zone header, not from the bytes present: cap the
        // reservation, the loop below stops at the end of the lines anyway.
        flat.reserve(std::min<std::size_t>(want, 1u << 20));
        std::size_t li = z.mDataStart;
        tecplot_parse_tokens(mrLines, li, want, detail::parse_double_prefix, flat);
        if (flat.size() < want)
            throw ReadError("Tecplot: zone " + std::to_string(ZoneIdx + 1) +
                            " has fewer values than its header announces");
        if (z.mBlock) {
            std::size_t off = 0;
            for (std::size_t k = 0; k < nv; ++k) {
                if (!z.Owns(k))
                    continue;
                const std::size_t n = z.DataLength(k);
                rCols[k].assign(flat.begin() + static_cast<std::ptrdiff_t>(off),
                                flat.begin() + static_cast<std::ptrdiff_t>(off + n));
                off += n;
            }
        } else {
            for (std::size_t k = 0; k < nv; ++k) {
                if (!z.Owns(k))
                    continue;
                rCols[k].resize(z.mNumNodes);
                for (std::size_t r = 0; r < z.mNumNodes; ++r)
                    rCols[k][r] = flat[r * nv + k];
            }
        }
        if (z.mOrdered || z.mConnShareZone >= 0)
            return;
        if (z.IsPoly()) {
            const std::size_t want_ints = tecplot_ascii_face_map_tokens(z);
            std::vector<std::int64_t> ints;
            ints.reserve(std::min<std::size_t>(want_ints, 1u << 20));
            tecplot_parse_tokens(mrLines, li, want_ints, detail::strtoll_token, ints);
            if (ints.size() < want_ints)
                throw ReadError("Tecplot: zone " + std::to_string(ZoneIdx + 1) +
                                " face map is truncated");
            auto take = [&, pos = std::size_t{0}](std::size_t N) mutable {
                std::vector<std::int64_t> out(ints.begin() + static_cast<std::ptrdiff_t>(pos),
                                              ints.begin() + static_cast<std::ptrdiff_t>(pos + N));
                pos += N;
                return out;
            };
            const std::vector<std::int64_t> counts =
                z.IsPolyhedron() ? take(z.mNumFaces) : std::vector<std::int64_t>{};
            std::vector<std::int64_t> nodes = take(z.mTotalFaceNodes);
            std::vector<std::int64_t> left = take(z.mNumFaces);
            std::vector<std::int64_t> right = take(z.mNumFaces);
            rFaces = tecplot_face_map(z, ZoneIdx, counts, std::move(nodes), std::move(left),
                                      std::move(right), true);
            return;
        }
        const std::size_t nn = tecplot_nodes_per_cell(tecplot_zone_meshio_type(z));
        rConn = NDArray(DType::Int64, {z.mNumCells, nn});
        std::int64_t* cp = rConn.As<std::int64_t>();
        if (nn > 0 && detail::chunked_parse_worthwhile(z.mNumCells * nn) &&
            z.mNumCells <= mrLines.size() - li) {
            // One line per cell. A line the loop below would refuse stops this
            // one, and that loop then names the first of them.
            std::atomic<bool> refused{false};
            parallel_for(z.mNumCells, [&](std::size_t c) {
                static thread_local std::vector<std::string_view> line_toks;
                tecplot_tokens_view(mrLines[li + c], line_toks);
                bool ok = line_toks.size() >= nn;
                for (std::size_t j = 0; ok && j < nn; ++j) {
                    const std::int64_t id = detail::strtoll_token(line_toks[j]);
                    ok = id >= 1 && id <= static_cast<std::int64_t>(z.mNumNodes);
                    cp[c * nn + j] = ok ? id - 1 : 0;
                }
                if (!ok)
                    refused.store(true);
            });
            if (!refused.load())
                return;
        }
        std::vector<std::string_view> toks;  // reused
        for (std::size_t c = 0; c < z.mNumCells; ++c) {
            if (li >= mrLines.size())
                throw ReadError("Tecplot: zone " + std::to_string(ZoneIdx + 1) +
                                " connectivity is truncated");
            tecplot_tokens_view(mrLines[li++], toks);
            if (toks.size() < nn)
                throw ReadError("Tecplot: zone " + std::to_string(ZoneIdx + 1) +
                                " has a short connectivity line");
            for (std::size_t j = 0; j < nn; ++j) {
                // Checked as a 1-based id, before the subtraction and before any point
                // offset is added: the lenient parse saturates an id near INT64_MAX,
                // and adding an offset to that overflows (UBSan).
                const std::int64_t id = detail::strtoll_token(toks[j]);
                if (id < 1 || id > static_cast<std::int64_t>(z.mNumNodes))
                    throw ReadError("Tecplot: zone " + std::to_string(ZoneIdx + 1) +
                                    " connectivity node " + std::to_string(id) +
                                    " is out of range");
                cp[c * nn + j] = id - 1;
            }
        }
    }

private:
    const std::vector<std::string_view>& mrLines;
    const std::vector<TecplotZone>& mrZones;
    std::size_t mNumVariables;
};

// --- binary (.plt) --------------------------------------------------------------
//
// Appendix A of the Data Format Guide ("Binary Data File Format"), #!TDV112.
// Older versions (#!TDV71/75 of Tecplot 7, 100-111) follow VisIt's
// TecplotFile.C (BSD) and the files VisIt tests with: see
// tecplot_plt_zone_record and tecplot_plt_scan_data for what changes.
// Facts checked against files TecIO (the library preplot is built on) wrote,
// in both byte orders:
// * every header string is int32 per character, 0-terminated;
// * a zone record's strand is 0-based (-1 static), its "not used" word -1;
// * a geometry record carries coordinate system, scope and draw order before
//   its anchor (the order TecIO's own reader expects for V112);
// * the data section repeats the 299.0 marker per zone, then per-variable data
//   formats, the passive and sharing lists, the connectivity share zone and
//   one min/max pair per owned variable before the values;
// * a cell-centred variable of an ordered zone is stored over the node
//   dimensions with the last one longer than 1 shortened by one (note 5), so
//   the other directions carry a ghost value at their end: I-1 values for an
//   I-ordered zone, I*(J-1) for IJ, I*J*(K-1) for IJK;
// * FE connectivity is zero-based int32.

constexpr float kTecplotZoneMarker = 299.0F;
constexpr float kTecplotGeometryMarker = 399.0F;
constexpr float kTecplotTextMarker = 499.0F;
constexpr float kTecplotLabelMarker = 599.0F;
constexpr float kTecplotUserRecMarker = 699.0F;
constexpr float kTecplotDataSetAuxMarker = 799.0F;
constexpr float kTecplotVarAuxMarker = 899.0F;
constexpr float kTecplotEohMarker = 357.0F;

bool tecplot_is_plt(const char* pData, std::size_t Size) {
    return Size >= 5 && std::memcmp(pData, "#!TDV", 5) == 0;
}

bool tecplot_plt_v7(int Version) {
    return Version == 71 || Version == 75;
}

/// The #!TDVnnn version: 71 and 75 (Tecplot 7), 100-113.
int tecplot_plt_version(const char* pData, std::size_t Size) {
    const std::string tag = Size >= 8 ? std::string(pData + 5, 3) : std::string();
    int version = 0;
    for (char c : tag) {
        if (c == ' ')
            break;
        if (c < '0' || c > '9') {
            version = 0;
            break;
        }
        version = version * 10 + (c - '0');
    }
    if (!tecplot_plt_v7(version) && (version < 100 || version > 113))
        throw ReadError("Tecplot .plt: version '" + tag +
                        "' is not supported (#!TDV71, 75 and 100-113 are read)");
    return version;
}

std::string tecplot_plt_string(detail::ByteCursor& rCur) {
    std::string s;
    for (std::int32_t c = rCur.I32(); c != 0; c = rCur.I32())
        s += static_cast<char>(c);
    return s;
}

void tecplot_plt_skip_geometry(detail::ByteCursor& rCur, int Version) {
    const std::int32_t coord_sys = rCur.I32();  // 4 = Grid3D: polylines carry Z too
    if (tecplot_plt_v7(Version)) {
        // Tecplot 7: a 2-D anchor, three zone-attachment words, no clipping
        rCur.Skip(4 + 2 * 8);  // scope, anchor
        rCur.Skip(std::size_t{6} * 4);  // zone attachment (3), color, fill color, is filled
    } else {
        rCur.Skip(std::size_t{2} * 4);  // scope, draw order
        rCur.Skip(std::size_t{3} * 8);  // anchor
        rCur.Skip(std::size_t{4} * 4);  // zone, color, fill color, is filled
    }
    const std::int32_t gtype = rCur.I32();
    rCur.Skip(4);              // line pattern
    rCur.Skip(std::size_t{2} * 8);  // pattern length, line thickness
    rCur.Skip(std::size_t{3} * 4);  // ellipse points, arrowhead style and attachment
    rCur.Skip(std::size_t{2} * 8);  // arrowhead size and angle
    tecplot_plt_string(rCur);  // macro function command
    const std::size_t width = rCur.I32() == 2 ? 8 : 4;
    if (!tecplot_plt_v7(Version))
        rCur.Skip(4);  // clipping
    if (gtype == 0) {
        const std::int32_t lines = rCur.I32();
        for (std::int32_t l = 0; l < lines; ++l) {
            const std::size_t n = static_cast<std::size_t>(rCur.I32());
            rCur.Skip((coord_sys == 4 ? 3 : 2) * n * width);
        }
    } else if (gtype == 1 || gtype == 4) {
        rCur.Skip(2 * width);  // rectangle / ellipse
    } else if (gtype == 2 || gtype == 3) {
        rCur.Skip(width);  // square / circle
    } else {
        throw ReadError("Tecplot .plt: unknown geometry type " + std::to_string(gtype));
    }
}

void tecplot_plt_skip_text(detail::ByteCursor& rCur, int Version) {
    if (tecplot_plt_v7(Version)) {
        // Tecplot 7: a 2-D anchor; anchor, two zone-attachment words and the
        // color then the text, no macro command or clipping
        rCur.Skip(2 * 4 + 2 * 8);  // coordinate system, scope, anchor
        rCur.Skip(2 * 4 + 8);      // font, height units, height
        rCur.Skip(4 + 2 * 8);      // box type, margin, line width
        rCur.Skip(2 * 4 + 2 * 8);  // box colors, angle, line spacing
        rCur.Skip(std::size_t{4} * 4);
        tecplot_plt_string(rCur);
        return;
    }
    rCur.Skip(std::size_t{2} * 4);  // coordinate system, scope
    rCur.Skip(std::size_t{3} * 8);  // anchor
    rCur.Skip(std::size_t{2} * 4);  // font, height units
    rCur.Skip(8);              // height
    rCur.Skip(4);              // box type
    rCur.Skip(std::size_t{2} * 8);  // box margin, line width
    rCur.Skip(std::size_t{2} * 4);  // box outline, fill colors
    rCur.Skip(std::size_t{2} * 8);  // angle, line spacing
    rCur.Skip(std::size_t{3} * 4);  // anchor, zone, color
    tecplot_plt_string(rCur);  // macro function command
    rCur.Skip(4);              // clipping
    tecplot_plt_string(rCur);  // the text
}

// One 299.0 zone record of the header. Versions differ (VisIt's
// TecplotFile.C is the map, the VisIt test files the check): Tecplot 7 files
// keep only the zone kind (0 block / 1 point ordered, 2 FE block / 3 FE
// point), an unused word and the sizes, the FE element type last; up to 102
// the zone type follows an unused -1; from 103 strand, solution time and color
// come first, the point/block packing word follows the type until 112, the
// parent zone appears from 107 and the user face-neighbour words from 108.
TecplotZone tecplot_plt_zone_record(detail::ByteCursor& rCur, int Version, std::size_t NumVars) {
    static const char* const kTypes[] = {"ORDERED",         "FELINESEG",     "FETRIANGLE",
                                         "FEQUADRILATERAL", "FETETRAHEDRON", "FEBRICK",
                                         "FEPOLYGON",       "FEPOLYHEDRON"};
    TecplotZone z;
    z.mVersion = Version;
    z.mTitle = tecplot_plt_string(rCur);
    z.mCellCentered.assign(NumVars, 0);
    std::int32_t strand = -1, ztype = 0;
    double time = 0.0;
    std::int32_t ijk[3] = {1, 1, 1};
    std::int32_t pts = 0, elems = 0;
    if (tecplot_plt_v7(Version)) {
        const std::int32_t kind = rCur.I32();
        rCur.Skip(4);  // color
        if (kind < 0 || kind > 3)
            throw ReadError("Tecplot .plt: unknown Tecplot 7 zone kind " + std::to_string(kind));
        z.mBlock = kind % 2 == 0;
        if (kind < 2) {
            for (std::int32_t& d : ijk)
                d = rCur.I32();
        } else {
            pts = rCur.I32();
            elems = rCur.I32();
            const std::int32_t et = rCur.I32();  // triangle, quadrilateral, tetrahedron, brick
            if (et < 0 || et > 3)
                throw ReadError("Tecplot .plt: unknown Tecplot 7 element type " +
                                std::to_string(et));
            ztype = et + 2;
        }
    } else {
        if (Version > 106)
            rCur.Skip(4);  // parent zone
        if (Version <= 102) {
            rCur.Skip(4);  // not used (-1)
            ztype = rCur.I32();
        } else {
            strand = rCur.I32();
            time = rCur.F64();
            rCur.Skip(4);  // color (-1)
            ztype = rCur.I32();
            if (Version < 112)
                z.mBlock = rCur.I32() == 0;
        }
        if (ztype < 0 || ztype > 7)
            throw ReadError("Tecplot .plt: unknown zone type " + std::to_string(ztype));
        if (rCur.I32() == 1)
            for (std::size_t v = 0; v < NumVars; ++v)
                z.mCellCentered[v] = rCur.I32() == 1 ? 1 : 0;
        z.mRawFaceNeighbors = rCur.I32();
        if (Version > 107) {
            z.mMiscFaceNeighbors = rCur.I32();
            if (z.mMiscFaceNeighbors != 0) {
                z.mFaceNeighborMode = rCur.I32();
                if (ztype != 0)
                    rCur.Skip(4);  // FE face neighbours completely specified
            }
        }
        if (ztype == 0) {
            for (std::int32_t& d : ijk)
                d = rCur.I32();
        } else {
            pts = rCur.I32();
            if (ztype == 6 || ztype == 7) {
                // faces, face nodes, boundary faces (+1 when any) and connections
                std::int32_t counts[4];
                for (std::int32_t& c : counts) {
                    c = rCur.I32();
                    if (c < 0)
                        throw ReadError("Tecplot .plt: negative face map size");
                }
                z.mNumFaces = static_cast<std::size_t>(counts[0]);
                z.mTotalFaceNodes = static_cast<std::size_t>(counts[1]);
                z.mNumBoundaryFaces = static_cast<std::size_t>(counts[2]);
                z.mNumBoundaryConns = static_cast<std::size_t>(counts[3]);
            }
            elems = rCur.I32();
            rCur.Skip(std::size_t{3} * 4);  // I/J/K cell dimensions, unused
        }
        while (rCur.I32() == 1) {  // auxiliary name/value pairs
            tecplot_plt_string(rCur);
            rCur.Skip(4);
            tecplot_plt_string(rCur);
        }
    }
    z.mTypeName = kTypes[ztype];
    z.mOrdered = ztype == 0;
    if (z.mOrdered) {
        if (ijk[0] < 1 || ijk[1] < 1 || ijk[2] < 1)
            throw ReadError("Tecplot .plt: bad I/J/K in an ordered zone");
        z.mI = static_cast<std::size_t>(ijk[0]);
        z.mJ = static_cast<std::size_t>(ijk[1]);
        z.mK = static_cast<std::size_t>(ijk[2]);
        z.FinishOrdered();
    } else {
        if (pts < 0 || elems < 0)
            throw ReadError("Tecplot .plt: negative node or element count");
        z.mNumNodes = static_cast<std::size_t>(pts);
        z.mNumCells = static_cast<std::size_t>(elems);
    }
    if (!z.mBlock && (z.IsPoly() || std::any_of(z.mCellCentered.begin(), z.mCellCentered.end(),
                                                [](int c) { return c != 0; })))
        throw ReadError("Tecplot .plt: point packing with cell-centred or polytope data");
    // The file's strands are 0-based (-1 static); only the grouping by
    // strand matters, so the ASCII STRANDID's 1-based numbering is moot.
    z.mHasSolutionTime = strand != -1 || time != 0.0;
    z.mSolutionTime = time;
    z.mHasStrandId = strand >= 0;
    z.mStrandId = strand;
    return z;
}

// The header section: variables and every zone record, up to the 357.0 marker.
std::vector<TecplotZone> tecplot_plt_header(detail::ByteCursor& rCur, int Version,
                                            std::vector<std::string>& rVariables) {
    if (Version >= 111)
        rCur.Skip(4);          // FileType: full, grid or solution -- all read the same way
    tecplot_plt_string(rCur);  // title
    const std::int32_t nvar = rCur.I32();
    if (nvar <= 0)
        throw ReadError("Tecplot .plt: bad variable count " + std::to_string(nvar));
    for (std::int32_t v = 0; v < nvar; ++v)
        rVariables.push_back(tecplot_plt_string(rCur));
    const std::size_t nv = rVariables.size();

    std::vector<TecplotZone> zones;
    for (;;) {
        const float marker = rCur.F32();
        if (marker == kTecplotZoneMarker) {
            zones.push_back(tecplot_plt_zone_record(rCur, Version, nv));
        } else if (marker == kTecplotGeometryMarker) {
            tecplot_plt_skip_geometry(rCur, Version);
        } else if (marker == kTecplotTextMarker) {
            tecplot_plt_skip_text(rCur, Version);
        } else if (marker == kTecplotLabelMarker) {
            const std::int32_t n = rCur.I32();
            for (std::int32_t l = 0; l < n; ++l)
                tecplot_plt_string(rCur);
        } else if (marker == kTecplotUserRecMarker) {
            tecplot_plt_string(rCur);
        } else if (marker == kTecplotDataSetAuxMarker) {
            tecplot_plt_string(rCur);
            rCur.Skip(4);
            tecplot_plt_string(rCur);
        } else if (marker == kTecplotVarAuxMarker) {
            rCur.Skip(4);
            tecplot_plt_string(rCur);
            rCur.Skip(4);
            tecplot_plt_string(rCur);
        } else if (marker == kTecplotEohMarker) {
            break;
        } else {
            throw ReadError("Tecplot .plt: unexpected header marker " + std::to_string(marker) +
                            " at byte " + std::to_string(rCur.Offset() - 4));
        }
    }
    if (zones.empty())
        throw ReadError("Tecplot: no ZONE");
    return zones;
}

std::size_t tecplot_plt_format_width(int Format) {
    switch (Format) {
        case 1:
        case 3:
            return 4;
        case 2:
            return 8;
        case 4:
            return 2;
        case 5:
            return 1;
        default:
            return 0;
    }
}

/// The stored dimensions (and length) of an ordered zone's cell-centred
/// variable: the node dimensions with the last one longer than 1 shortened
/// from version 104 (before, it keeps its ghost too: TecIO's tecxxx.cpp).
std::size_t tecplot_plt_ordered_cc_stored(const TecplotZone& rZ, std::size_t* pStored) {
    std::size_t dims[3] = {rZ.mI, rZ.mJ, rZ.mK};
    for (int a = 2; a >= 0 && rZ.mVersion >= 104; --a) {
        if (dims[a] > 1) {
            --dims[a];
            break;
        }
    }
    for (int a = 0; a < 3; ++a)
        pStored[a] = dims[a];
    return dims[0] * dims[1] * dims[2];
}

void tecplot_plt_skip_face_neighbors(detail::ByteCursor& rCur, const TecplotZone& rZ) {
    for (int c = 0; c < rZ.mMiscFaceNeighbors; ++c) {
        switch (rZ.mFaceNeighborMode) {
            case 0:  // local one-to-one: cz, fz, cz
                rCur.Skip(std::size_t{3} * 4);
                break;
            case 2:  // global one-to-one: cz, fz, ZZ, CZ
                rCur.Skip(std::size_t{4} * 4);
                break;
            case 1:
            case 3: {  // one-to-many: cz, fz, oz, nz, then nz cells (or zone/cell pairs)
                rCur.Skip(std::size_t{3} * 4);
                const std::int32_t nz = rCur.I32();
                if (nz < 0)
                    throw ReadError("Tecplot .plt: bad face-neighbour count");
                rCur.Skip(static_cast<std::size_t>(nz) * (rZ.mFaceNeighborMode == 1 ? 4 : 8));
                break;
            }
            default:
                throw ReadError("Tecplot .plt: unknown face-neighbour mode " +
                                std::to_string(rZ.mFaceNeighborMode));
        }
    }
}

// Walks every zone's data section, recording where each owned variable and the
// connectivity start, and the sharing a binary file keeps here, not in the
// header. Tecplot 7 files have one extra word before the formats (and before
// FE connectivity) and neither passive, sharing nor min/max lists; before 103
// the min/max pairs and the passive list are absent too.
void tecplot_plt_scan_data(detail::ByteCursor& rCur, int Version,
                           const std::vector<std::string>& rVariables,
                           std::vector<TecplotZone>& rZones) {
    const std::size_t nv = rVariables.size();
    const bool v7 = tecplot_plt_v7(Version);
    for (std::size_t zi = 0; zi < rZones.size(); ++zi) {
        TecplotZone& z = rZones[zi];
        const float marker = rCur.F32();
        if (marker != kTecplotZoneMarker)
            throw ReadError("Tecplot .plt: expected the data marker of zone " +
                            std::to_string(zi + 1) + ", got " + std::to_string(marker));
        if (v7)
            rCur.Skip(4);  // repeat flag
        std::vector<int> formats(nv);
        for (std::size_t v = 0; v < nv; ++v)
            formats[v] = rCur.I32();
        if (!v7) {
            if (Version > 102 && rCur.I32() != 0)
                for (std::size_t v = 0; v < nv; ++v)
                    if (rCur.I32() != 0)
                        z.mPassiveVars.insert(v);
            if (rCur.I32() != 0) {
                for (std::size_t v = 0; v < nv; ++v) {
                    const std::int32_t src = rCur.I32();
                    if (src >= 0)
                        z.mVarShareZone[v] = static_cast<std::size_t>(src);
                }
            }
            z.mConnShareZone = rCur.I32();
        }
        std::size_t owned = 0;
        for (std::size_t v = 0; v < nv; ++v)
            owned += z.Owns(v) ? 1U : 0U;
        if (Version > 102)
            rCur.Skip(owned * 2 * 8);  // min/max pairs
        for (std::size_t v = 0; v < nv; ++v) {
            if (!z.Owns(v))
                continue;
            if (formats[v] == 6)
                throw ReadError("Tecplot .plt: variable '" + rVariables[v] +
                                "' is BIT-packed, which is not supported");
            if (tecplot_plt_format_width(formats[v]) == 0)
                throw ReadError("Tecplot .plt: unknown data format " + std::to_string(formats[v]));
        }
        if (!z.mBlock) {
            // point packing: one record of every owned variable per node
            const std::size_t base = rCur.Offset();
            for (std::size_t v = 0; v < nv; ++v) {
                if (!z.Owns(v))
                    continue;
                z.mVarData[v] = {base + z.mRecordSize, formats[v]};
                z.mRecordSize += tecplot_plt_format_width(formats[v]);
            }
            rCur.Skip(z.mRecordSize * z.mNumNodes);
        }
        for (std::size_t v = 0; v < nv && z.mBlock; ++v) {
            if (!z.Owns(v))
                continue;
            const std::size_t width = tecplot_plt_format_width(formats[v]);
            std::size_t n = z.DataLength(v);
            if (z.mOrdered && z.mCellCentered[v]) {
                std::size_t stored[3];
                n = tecplot_plt_ordered_cc_stored(z, stored);
            }
            z.mVarData[v] = {rCur.Offset(), formats[v]};
            rCur.Skip(n * width);
        }
        if (z.mOrdered) {
            if (z.mConnShareZone < 0 && z.mMiscFaceNeighbors != 0)
                tecplot_plt_skip_face_neighbors(rCur, z);
            continue;
        }
        const std::string mtype = tecplot_zone_meshio_type(z);
        if (z.IsPoly()) {
            if (z.mConnShareZone < 0) {
                // Face node offsets (polyhedra only), face nodes, left and right
                // elements, then the boundary connections: offsets over the
                // (already +1) boundary face count plus one, elements and zones.
                z.mHasConn = true;
                z.mConnOffset = rCur.Offset();
                std::size_t n =
                    (z.IsPolyhedron() ? z.mNumFaces + 1 : 0) + z.mTotalFaceNodes + 2 * z.mNumFaces;
                if (z.mNumBoundaryFaces > 0)
                    n += z.mNumBoundaryFaces + 1 + 2 * z.mNumBoundaryConns;
                rCur.Skip(n * 4);
            }
            continue;
        }
        if (z.mConnShareZone < 0) {
            static const std::map<std::string, std::size_t> kFaces = {
                {"line", 0}, {"triangle", 3}, {"quad", 4}, {"tetra", 4}, {"hexahedron", 6}};
            if (v7)
                rCur.Skip(4);  // repeat flag of the connectivity
            z.mHasConn = true;
            z.mConnOffset = rCur.Offset();
            rCur.Skip(tecplot_nodes_per_cell(mtype) * z.mNumCells * 4);
            if (z.mRawFaceNeighbors != 0)
                rCur.Skip(kFaces.at(mtype) * z.mNumCells * 4);
            if (z.mMiscFaceNeighbors != 0)
                tecplot_plt_skip_face_neighbors(rCur, z);
        }
    }
}

class TecplotPltSource final : public TecplotSource {
public:
    TecplotPltSource(const char* pData, std::size_t Size, bool BigEndian,
                     const std::vector<TecplotZone>& rZones)
        : mpData(pData), mSize(Size), mBigEndian(BigEndian), mrZones(rZones) {}

    void OwnData(std::size_t ZoneIdx, std::vector<std::vector<double>>& rCols, NDArray& rConn,
                 TecplotFaceMap& rFaces) const override {
        const TecplotZone& z = mrZones[ZoneIdx];
        detail::ByteCursor cur(mpData, mSize, mBigEndian, "Tecplot .plt");
        const bool swap = mBigEndian != (std::endian::native == std::endian::big);
        for (const auto& [v, where] : z.mVarData) {
            const auto [offset, format] = where;
            std::size_t stored[3] = {0, 0, 0};
            const bool ghosts = z.mOrdered && z.mCellCentered[v];
            const std::size_t n =
                ghosts ? tecplot_plt_ordered_cc_stored(z, stored) : z.DataLength(v);
            std::vector<double> raw(n);
            cur.Seek(offset);
            for (std::size_t r = 0; r < n; ++r) {
                if (!z.mBlock)
                    cur.Seek(offset + r * z.mRecordSize);
                switch (format) {
                    case 1:
                        raw[r] = cur.F32();
                        break;
                    case 2:
                        raw[r] = cur.F64();
                        break;
                    case 3:
                        raw[r] = cur.I32();
                        break;
                    case 4: {
                        std::uint16_t u = 0;
                        std::memcpy(&u, cur.Bytes(2).data(), 2);
                        if (swap)
                            u = detail::bswap16(u);
                        raw[r] = static_cast<std::int16_t>(u);
                        break;
                    }
                    default:
                        raw[r] = static_cast<unsigned char>(cur.Bytes(1)[0]);
                        break;
                }
            }
            if (!ghosts) {
                rCols[v] = std::move(raw);
                continue;
            }
            // Keep i < I-1, j < J-1, k < K-1 (index 0 of a unit dimension).
            const std::size_t keep_i = z.mI > 1 ? z.mI - 1 : 1;
            const std::size_t keep_j = z.mJ > 1 ? z.mJ - 1 : 1;
            const std::size_t keep_k = z.mK > 1 ? z.mK - 1 : 1;
            std::vector<double>& col = rCols[v];
            col.clear();
            col.reserve(z.mNumCells);
            for (std::size_t k = 0; k < keep_k; ++k)
                for (std::size_t j = 0; j < keep_j; ++j)
                    for (std::size_t i = 0; i < keep_i; ++i)
                        col.push_back(raw[i + stored[0] * (j + stored[1] * k)]);
        }
        if (!z.mHasConn)
            return;
        cur.Seek(z.mConnOffset);
        if (z.IsPoly()) {
            auto ints = [&](std::size_t N) {
                std::vector<std::int64_t> out(N);
                for (std::int64_t& v : out)
                    v = cur.I32();
                return out;
            };
            std::vector<std::int64_t> counts;
            if (z.IsPolyhedron()) {
                const std::vector<std::int64_t> offsets = ints(z.mNumFaces + 1);
                if (offsets[0] != 0)
                    throw ReadError("Tecplot .plt: zone " + std::to_string(ZoneIdx + 1) +
                                    " face node offsets do not start at 0");
                counts.resize(z.mNumFaces);
                for (std::size_t f = 0; f < z.mNumFaces; ++f)
                    counts[f] = offsets[f + 1] - offsets[f];
            }
            std::vector<std::int64_t> nodes = ints(z.mTotalFaceNodes);
            std::vector<std::int64_t> left = ints(z.mNumFaces);
            std::vector<std::int64_t> right = ints(z.mNumFaces);
            rFaces = tecplot_face_map(z, ZoneIdx, counts, std::move(nodes), std::move(left),
                                      std::move(right), false);
            return;
        }
        const std::size_t nn = tecplot_nodes_per_cell(tecplot_zone_meshio_type(z));
        rConn = NDArray(DType::Int64, {z.mNumCells, nn});
        std::int64_t* cp = rConn.As<std::int64_t>();
        const std::int64_t base = tecplot_plt_v7(z.mVersion) ? 1 : 0;  // Tecplot 7 is 1-based
        for (std::size_t r = 0; r < z.mNumCells * nn; ++r) {
            const std::int64_t id = cur.I32() - base;
            if (id < 0 || id >= static_cast<std::int64_t>(z.mNumNodes))
                throw ReadError("Tecplot .plt: zone " + std::to_string(ZoneIdx + 1) +
                                " connectivity node " + std::to_string(id + base) +
                                " is out of range");
            cp[r] = id;
        }
    }

private:
    const char* mpData;
    std::size_t mSize;
    bool mBigEndian;
    const std::vector<TecplotZone>& mrZones;
};

// --- shared -------------------------------------------------------------------------

// One entry per step, each the zone indices (file order preserved) that make
// up that step's mesh. A non-transient file (the first zone carries no
// SOLUTIONTIME) is a single "step" listing every zone -- the several-static-
// parts case. A transient file's steps are its distinct SOLUTIONTIME values,
// ascending, each grouping every zone at that time sharing zones[0]'s strand
// when both carry one; a zone with no SOLUTIONTIME in an otherwise transient
// file belongs to no step and is dropped.
std::vector<std::vector<std::size_t>> tecplot_timeline(const std::vector<TecplotZone>& rZones) {
    if (!rZones[0].mHasSolutionTime) {
        std::vector<std::size_t> all(rZones.size());
        for (std::size_t k = 0; k < rZones.size(); ++k)
            all[k] = k;
        return {std::move(all)};
    }
    std::map<double, std::vector<std::size_t>> by_time;
    for (std::size_t k = 0; k < rZones.size(); ++k) {
        if (!rZones[k].mHasSolutionTime)
            continue;
        if (rZones[0].mHasStrandId && rZones[k].mHasStrandId &&
            rZones[k].mStrandId != rZones[0].mStrandId)
            continue;
        by_time[rZones[k].mSolutionTime].push_back(k);
    }
    std::vector<std::vector<std::size_t>> steps;
    steps.reserve(by_time.size());
    for (auto& [time, idxs] : by_time)  // std::map is sorted by key (time)
        steps.push_back(std::move(idxs));
    return steps;
}

/// One cell block of a zone. A cell-based or ordered zone is one piece over
/// all its cells; a face-based zone is one ragged `polygon` piece, or one
/// `polyhedron<N>` piece per distinct node count (the naming every other
/// polyhedral reader uses), each listing which of the zone's cells it holds.
struct TecplotPiece {
    std::string mType;
    NDArray mConn;  // rectangular pieces
    // Ragged pieces as the CSR triple the mesh backends store; mFaceOffsets is
    // empty for a polygon piece.
    std::vector<std::int64_t> mFlat;
    std::vector<std::int64_t> mRowOffsets{0};
    std::vector<std::int64_t> mFaceOffsets;
    std::vector<std::size_t> mCells;  // the zone's cells, in order; empty = all of them

    std::size_t NumCells(std::size_t ZoneCells) const {
        return mCells.empty() ? ZoneCells : mCells.size();
    }
    std::size_t Cell(std::size_t Row) const { return mCells.empty() ? Row : mCells[Row]; }
};

/// The ring of a polygonal element from its edges, directed so the element
/// lies on their left (Tecplot's convention: walking a face from its first
/// node to its second, the left element is on the left). The ring starts at
/// the first edge and follows it; when most edges disagree with that
/// direction (an inconsistently wound file) it is reversed. Empty when the
/// edges do not close one loop.
/// Scratch of `tecplot_polygon_ring`, reused across the elements of a zone.
struct TecplotRingScratch {
    struct Link {
        std::int64_t mNode;
        std::int64_t mNeighbour;
        std::size_t mSeq;  // entry order, so a node's neighbours keep file order
    };
    std::vector<Link> mLinks;
    std::vector<std::pair<std::int64_t, std::int64_t>> mDirected;
};

/// The ring of a polygonal element from its @p N edges @p pEdges, written into
/// @p rRing (cleared first); false (and an empty ring) when the edges do not
/// close one loop. Same walk, same orientation rule and same refusals as the
/// map-based version it replaced: neighbours keep the order edges list them,
/// and a node must have exactly two.
bool tecplot_polygon_ring(const std::pair<std::int64_t, std::int64_t>* pEdges, std::size_t N,
                          TecplotRingScratch& rS, std::vector<std::int64_t>& rRing) {
    rRing.clear();
    if (N < 3)
        return false;
    rS.mLinks.clear();
    rS.mDirected.clear();
    for (std::size_t i = 0; i < N; ++i) {
        rS.mLinks.push_back({pEdges[i].first, pEdges[i].second, 2 * i});
        rS.mLinks.push_back({pEdges[i].second, pEdges[i].first, 2 * i + 1});
        rS.mDirected.push_back(pEdges[i]);
    }
    std::sort(rS.mLinks.begin(), rS.mLinks.end(),
              [](const TecplotRingScratch::Link& rA, const TecplotRingScratch::Link& rB) {
                  return rA.mNode != rB.mNode ? rA.mNode < rB.mNode : rA.mSeq < rB.mSeq;
              });
    for (std::size_t k = 0; k < rS.mLinks.size();) {
        std::size_t e = k;
        while (e < rS.mLinks.size() && rS.mLinks[e].mNode == rS.mLinks[k].mNode)
            ++e;
        if (e - k != 2)
            return false;
        k = e;
    }
    // The two neighbours of a node, in the order the edges listed them.
    const auto neighbours = [&](std::int64_t Node) {
        const auto it = std::lower_bound(
            rS.mLinks.begin(), rS.mLinks.end(), Node,
            [](const TecplotRingScratch::Link& rL, std::int64_t V) { return rL.mNode < V; });
        return std::pair<std::int64_t, std::int64_t>{it->mNeighbour, (it + 1)->mNeighbour};
    };
    const std::int64_t start = pEdges[0].first;
    rRing.push_back(start);
    rRing.push_back(pEdges[0].second);
    while (rRing.size() < N) {
        const auto nb = neighbours(rRing.back());
        const std::int64_t next = nb.first != rRing[rRing.size() - 2] ? nb.first : nb.second;
        if (next == start) {
            rRing.clear();
            return false;
        }
        rRing.push_back(next);
    }
    const auto last = neighbours(rRing.back());
    if (last.first != start && last.second != start) {
        rRing.clear();
        return false;
    }
    std::sort(rS.mDirected.begin(), rS.mDirected.end());
    std::size_t agree = 0;
    for (std::size_t i = 0; i < rRing.size(); ++i)
        if (std::binary_search(
                rS.mDirected.begin(), rS.mDirected.end(),
                std::pair<std::int64_t, std::int64_t>{rRing[i], rRing[(i + 1) % rRing.size()]}))
            ++agree;
    if (2 * agree < rRing.size())
        std::reverse(rRing.begin() + 1, rRing.end());
    return true;
}

/// A face-based zone's cells from its face map. A polyhedral face is wound
/// with its right-hand normal pointing at the right element, so it is kept
/// as-is for the left element (outward) and reversed for the right one.
std::vector<TecplotPiece> tecplot_face_pieces(const TecplotZone& rZ, std::size_t ZoneIdx,
                                              const TecplotFaceMap& rFm) {
    const std::string where = "Tecplot: zone " + std::to_string(ZoneIdx + 1);
    const std::size_t ncells = rZ.mNumCells;
    std::vector<TecplotPiece> pieces;
    if (!rZ.IsPolyhedron()) {
        // Each cell's directed edges, flat: count, prefix-sum, scatter.
        const std::size_t nf = rFm.mStart.empty() ? 0 : rFm.mStart.size() - 1;
        std::vector<std::size_t> edge_start(ncells + 1, 0);
        for (std::size_t f = 0; f < nf; ++f) {
            if (rFm.mLeft[f] >= 0)
                ++edge_start[static_cast<std::size_t>(rFm.mLeft[f]) + 1];
            if (rFm.mRight[f] >= 0)
                ++edge_start[static_cast<std::size_t>(rFm.mRight[f]) + 1];
        }
        for (std::size_t c = 0; c < ncells; ++c)
            edge_start[c + 1] += edge_start[c];
        std::vector<std::pair<std::int64_t, std::int64_t>> edges(edge_start[ncells]);
        {
            std::vector<std::size_t> fill(edge_start.begin(), edge_start.end() - 1);
            for (std::size_t f = 0; f < nf; ++f) {
                const std::int64_t a = rFm.mNodes[static_cast<std::size_t>(rFm.mStart[f])];
                const std::int64_t b = rFm.mNodes[static_cast<std::size_t>(rFm.mStart[f]) + 1];
                if (rFm.mLeft[f] >= 0)
                    edges[fill[static_cast<std::size_t>(rFm.mLeft[f])]++] = {a, b};
                if (rFm.mRight[f] >= 0)
                    edges[fill[static_cast<std::size_t>(rFm.mRight[f])]++] = {b, a};
            }
        }
        TecplotPiece piece;
        piece.mType = "polygon";
        piece.mRowOffsets.reserve(ncells + 1);
        TecplotRingScratch scratch;
        std::vector<std::int64_t> ring;
        for (std::size_t c = 0; c < ncells; ++c) {
            if (!tecplot_polygon_ring(edges.data() + edge_start[c],
                                      edge_start[c + 1] - edge_start[c], scratch, ring))
                throw ReadError(where + ": element " + std::to_string(c + 1) +
                                " is not one closed polygon");
            piece.mFlat.insert(piece.mFlat.end(), ring.begin(), ring.end());
            piece.mRowOffsets.push_back(static_cast<std::int64_t>(piece.mFlat.size()));
        }
        pieces.push_back(std::move(piece));
        return pieces;
    }
    // Each cell's faces in face order (left-element entries kept as-is, right-
    // element ones reversed), staged as CSR over (face, reversed) references:
    // count, prefix-sum, then scatter.
    const std::size_t nfaces_total = rFm.mStart.empty() ? 0 : rFm.mStart.size() - 1;
    std::vector<std::size_t> cell_start(ncells + 1, 0);
    for (std::size_t f = 0; f < nfaces_total; ++f) {
        if (rFm.mLeft[f] >= 0)
            ++cell_start[static_cast<std::size_t>(rFm.mLeft[f]) + 1];
        if (rFm.mRight[f] >= 0)
            ++cell_start[static_cast<std::size_t>(rFm.mRight[f]) + 1];
    }
    for (std::size_t c = 0; c < ncells; ++c)
        cell_start[c + 1] += cell_start[c];
    struct FaceRef {
        std::size_t mFace;
        bool mReversed;
    };
    std::vector<FaceRef> refs(cell_start[ncells]);
    {
        std::vector<std::size_t> fill(cell_start.begin(), cell_start.end() - 1);
        for (std::size_t f = 0; f < nfaces_total; ++f) {
            if (rFm.mLeft[f] >= 0)
                refs[fill[static_cast<std::size_t>(rFm.mLeft[f])]++] = {f, false};
            if (rFm.mRight[f] >= 0)
                refs[fill[static_cast<std::size_t>(rFm.mRight[f])]++] = {f, true};
        }
    }
    std::map<std::size_t, std::size_t> piece_of;  // node count -> piece
    std::vector<std::int64_t> distinct;
    for (std::size_t c = 0; c < ncells; ++c) {
        const std::size_t nf = cell_start[c + 1] - cell_start[c];
        if (nf < 4)
            throw ReadError(where + ": element " + std::to_string(c + 1) + " has " +
                            std::to_string(nf) + " faces");
        distinct.clear();
        for (std::size_t i = cell_start[c]; i < cell_start[c + 1]; ++i) {
            const std::size_t f = refs[i].mFace;
            distinct.insert(distinct.end(),
                            rFm.mNodes.begin() + static_cast<std::ptrdiff_t>(rFm.mStart[f]),
                            rFm.mNodes.begin() + static_cast<std::ptrdiff_t>(rFm.mStart[f + 1]));
        }
        std::sort(distinct.begin(), distinct.end());
        const std::size_t ndistinct = static_cast<std::size_t>(
            std::unique(distinct.begin(), distinct.end()) - distinct.begin());
        const auto [it, fresh] = piece_of.emplace(ndistinct, pieces.size());
        if (fresh) {
            pieces.emplace_back();
            pieces.back().mType = "polyhedron" + std::to_string(ndistinct);
            pieces.back().mFaceOffsets.assign(1, 0);
        }
        TecplotPiece& piece = pieces[it->second];
        for (std::size_t i = cell_start[c]; i < cell_start[c + 1]; ++i) {
            const std::size_t f = refs[i].mFace;
            const auto b = rFm.mNodes.begin() + static_cast<std::ptrdiff_t>(rFm.mStart[f]);
            const auto e = rFm.mNodes.begin() + static_cast<std::ptrdiff_t>(rFm.mStart[f + 1]);
            if (refs[i].mReversed)
                piece.mFlat.insert(piece.mFlat.end(), std::make_reverse_iterator(e),
                                   std::make_reverse_iterator(b));
            else
                piece.mFlat.insert(piece.mFlat.end(), b, e);
            piece.mRowOffsets.push_back(static_cast<std::int64_t>(piece.mFlat.size()));
        }
        piece.mFaceOffsets.push_back(static_cast<std::int64_t>(piece.mRowOffsets.size() - 1));
        piece.mCells.push_back(c);
    }
    if (pieces.size() == 1)
        pieces[0].mCells.clear();  // every cell, in order
    return pieces;
}

/// One zone's resolved data columns, connectivity and topology -- shared by
/// every step that references it (a zone can be VARSHARELIST'd or
/// CONNECTIVITYSHAREZONE'd from more than one later zone), so it is decoded
/// once and cached.
struct TecplotDecodedZone {
    std::vector<std::vector<double>> mCols;  // per variable; length NumNodes or NumCells
    std::vector<int> mCellCentered;
    std::string mMeshioType;
    NDArray mConn;                      // (NumCells, NodesPerCell) int64, 0-based
    TecplotFaceMap mFaces;              // face-based zones
    std::vector<TecplotPiece> mPieces;  // face-based zones; else one block from mConn
    std::size_t mNumNodes = 0;
    std::size_t mNumCells = 0;
};

class TecplotDecoder {
public:
    TecplotDecoder(const std::vector<TecplotZone>& rZones, std::size_t NumVariables,
                   const TecplotSource& rSource)
        : mrZones(rZones), mNumVariables(NumVariables), mrSource(rSource) {}

    /// Decodes zone `ZoneIdx`, resolving VARSHARELIST/CONNECTIVITYSHAREZONE by
    /// recursively decoding (and caching) whichever zone they name.
    const TecplotDecodedZone& Zone(std::size_t ZoneIdx, std::size_t Depth = 0) {
        const auto found = mCache.find(ZoneIdx);
        if (found != mCache.end())
            return found->second;
        if (Depth > mrZones.size())
            throw ReadError("Tecplot: circular VARSHARELIST/CONNECTIVITYSHAREZONE");
        const TecplotZone& z = mrZones[ZoneIdx];
        TecplotDecodedZone result;
        result.mMeshioType = tecplot_zone_meshio_type(z);
        result.mCols.resize(mNumVariables);
        mrSource.OwnData(ZoneIdx, result.mCols, result.mConn, result.mFaces);
        for (std::size_t k = 0; k < mNumVariables; ++k) {
            const auto share = z.mVarShareZone.find(k);
            if (share != z.mVarShareZone.end()) {
                CheckSource(share->second, ZoneIdx);
                result.mCols[k] = Zone(share->second, Depth + 1).mCols[k];
            } else if (z.mPassiveVars.count(k)) {
                result.mCols[k].assign(z.DataLength(k), std::numeric_limits<double>::quiet_NaN());
            }
        }
        if (z.mOrdered) {
            result.mConn = tecplot_ordered_connectivity(z);
        } else if (z.mConnShareZone >= 0) {
            const auto src = static_cast<std::size_t>(z.mConnShareZone);
            CheckSource(src, ZoneIdx);
            const TecplotDecodedZone& from = Zone(src, Depth + 1);
            if (mrZones[src].mTypeName != z.mTypeName || mrZones[src].mNumCells != z.mNumCells ||
                (z.IsPoly() && mrZones[src].mNumNodes != z.mNumNodes))
                throw ReadError("Tecplot: zone " + std::to_string(ZoneIdx + 1) +
                                " shares the connectivity of a different zone type or size");
            result.mConn = from.mConn;
            result.mFaces = from.mFaces;
        }
        if (z.IsPoly())
            result.mPieces = tecplot_face_pieces(z, ZoneIdx, result.mFaces);
        result.mCellCentered = z.mCellCentered;
        result.mNumNodes = z.mNumNodes;
        result.mNumCells = z.mNumCells;
        const auto [inserted, _] = mCache.emplace(ZoneIdx, std::move(result));
        return inserted->second;
    }

private:
    void CheckSource(std::size_t Src, std::size_t ZoneIdx) const {
        if (Src >= mrZones.size() || Src == ZoneIdx)
            throw ReadError("Tecplot: zone " + std::to_string(ZoneIdx + 1) +
                            " shares from bad zone " + std::to_string(Src + 1));
    }

    const std::vector<TecplotZone>& mrZones;
    std::size_t mNumVariables;
    const TecplotSource& mrSource;
    std::map<std::size_t, TecplotDecodedZone> mCache;
};

/// The zone whose points zone `ZoneIdx` literally reuses: itself, unless every
/// one of its nodal variables (coordinates and fields alike) is shared from
/// one earlier zone, in which case the chain is followed to that zone's own
/// origin. A zone that shares only its coordinates but carries its own nodal
/// values keeps its own copy of the points, so no value is lost. Tecplot
/// itself requires VARSHARELIST partners to agree on NODES, so this only
/// matters for zones that concatenate several element-type zones over one
/// shared point cloud (a common hybrid-mesh export shape), not for the
/// zones-as-a-timeline case, where sharing spans different steps.
std::size_t tecplot_points_origin_zone(std::size_t ZoneIdx, const std::vector<TecplotZone>& rZones,
                                       int Xi) {
    std::set<std::size_t> seen;
    std::size_t cur = ZoneIdx;
    while (seen.insert(cur).second) {
        const TecplotZone& z = rZones[cur];
        const auto it_x = z.mVarShareZone.find(static_cast<std::size_t>(Xi));
        if (it_x == z.mVarShareZone.end())
            return cur;
        for (std::size_t v = 0; v < z.mCellCentered.size(); ++v) {
            if (z.mCellCentered[v])
                continue;
            const auto it = z.mVarShareZone.find(v);
            if (it == z.mVarShareZone.end() || it->second != it_x->second)
                return cur;
        }
        cur = it_x->second;
        if (cur >= rZones.size())
            return ZoneIdx;
    }
    return ZoneIdx;  // cycle guard: fall back to owning its own points
}

/// The 0-based (X, Y, Z) variable indices, Z absent (-1) for a 2D file. The
/// same three variables for every zone in the file: VARIABLES is per-file.
/// An exact name wins; otherwise a name with a unit suffix counts ("X(M)",
/// "X [m]", the way old Tecplot files label their axes).
void tecplot_xyz_indices(const std::vector<std::string>& rVariables, int& rXi, int& rYi, int& rZi) {
    int exact[3] = {-1, -1, -1}, stem[3] = {-1, -1, -1};
    for (std::size_t k = 0; k < rVariables.size(); ++k) {
        const std::string v = tecplot_upper(rVariables[k]);
        std::string s = v.substr(0, v.find_first_of("(["));
        while (!s.empty() && s.back() == ' ')
            s.pop_back();
        for (int a = 0; a < 3; ++a) {
            const std::string axis(1, static_cast<char>('X' + a));
            if (v == axis)
                exact[a] = static_cast<int>(k);
            else if (s == axis && s.size() < v.size() && stem[a] < 0)
                stem[a] = static_cast<int>(k);
        }
    }
    rXi = exact[0] >= 0 ? exact[0] : stem[0];
    rYi = exact[1] >= 0 ? exact[1] : stem[1];
    rZi = exact[2] >= 0 ? exact[2] : stem[2];
}

/// Per zone of a step: its point offset and whether it owns its points (a zone
/// reusing an earlier zone's points of the same step contributes none).
/// Returns the step's point count.
std::size_t tecplot_point_layout(const std::vector<std::size_t>& rZoneIdxs,
                                 const std::vector<TecplotZone>& rZones, int Xi,
                                 std::vector<std::size_t>& rOffset,
                                 std::vector<std::uint8_t>& rOwns) {
    std::map<std::size_t, std::size_t> idx_to_pos;
    for (std::size_t k = 0; k < rZoneIdxs.size(); ++k)
        idx_to_pos.emplace(rZoneIdxs[k], k);
    rOffset.assign(rZoneIdxs.size(), 0);
    rOwns.assign(rZoneIdxs.size(), 1);
    std::size_t total = 0;
    for (std::size_t k = 0; k < rZoneIdxs.size(); ++k) {
        const std::size_t origin =
            Xi < 0 ? rZoneIdxs[k] : tecplot_points_origin_zone(rZoneIdxs[k], rZones, Xi);
        const auto it = idx_to_pos.find(origin);
        if (origin != rZoneIdxs[k] && it != idx_to_pos.end() && it->second < k) {
            rOffset[k] = rOffset[it->second];
            rOwns[k] = 0;
        } else {
            rOffset[k] = total;
            total += rZones[rZoneIdxs[k]].mNumNodes;
        }
    }
    return total;
}

/// Builds one step's Mesh by concatenating every zone in `rZoneIdxs`: one
/// cell block per zone (never merged by type -- each zone is its own named
/// part), points offset per zone (zones are not welded unless one reuses
/// another's points outright), a variable as cell data where a zone stores it
/// cell-centred and as point data where it stores it at the nodes (both, NaN
/// where absent, when zones disagree), `tecplot:zone` naming each cell's
/// zone, and one Cell region per zone (named by its own title when it has
/// one, de-duplicated, else `zone_<i>`).
Mesh tecplot_build_step_mesh(const std::vector<std::size_t>& rZoneIdxs,
                             const std::vector<TecplotZone>& rZones,
                             const std::vector<std::string>& rVariables,
                             const TecplotSource& rSource) {
    int xi = -1, yi = -1, zi = -1;
    tecplot_xyz_indices(rVariables, xi, yi, zi);
    if (xi < 0)
        throw ReadError("Tecplot: variable 'X' not found");
    if (yi < 0)
        throw ReadError("Tecplot: variable 'Y' not found");
    const std::size_t ndim = (zi >= 0) ? 3 : 2;

    TecplotDecoder decoder(rZones, rVariables.size(), rSource);
    std::vector<const TecplotDecodedZone*> decoded;
    decoded.reserve(rZoneIdxs.size());
    for (std::size_t idx : rZoneIdxs) {
        decoded.push_back(&decoder.Zone(idx));
        // A zone parsed before a later VARIABLES line redefined the list has
        // per-variable tables of the old length.
        if (decoded.back()->mCellCentered.size() != rVariables.size())
            throw ReadError("Tecplot: zone " + std::to_string(idx + 1) +
                            " was read against a different variable list");
    }

    std::vector<std::size_t> point_offset;
    std::vector<std::uint8_t> owns_points;
    const std::size_t total_points =
        tecplot_point_layout(rZoneIdxs, rZones, xi, point_offset, owns_points);

    Mesh mesh;
    NDArray pts(DType::Float64, {total_points, ndim});
    double* pp = pts.As<double>();
    for (std::size_t k = 0; k < decoded.size(); ++k) {
        if (!owns_points[k])
            continue;
        const TecplotDecodedZone& d = *decoded[k];
        const std::size_t poff = point_offset[k];
        // A coordinate given cell-centred, or cut short, has fewer values
        // than the zone has nodes.
        for (const int c : {xi, yi, zi})
            if (c >= 0 && d.mCols[static_cast<std::size_t>(c)].size() < d.mNumNodes)
                throw ReadError("Tecplot: zone " + std::to_string(rZoneIdxs[k] + 1) +
                                " has fewer coordinate values than nodes");
        if (poff + d.mNumNodes > total_points)
            throw ReadError("Tecplot: zones hold more nodes than the point layout");
        for (std::size_t r = 0; r < d.mNumNodes; ++r) {
            pp[(poff + r) * ndim + 0] = d.mCols[static_cast<std::size_t>(xi)][r];
            pp[(poff + r) * ndim + 1] = d.mCols[static_cast<std::size_t>(yi)][r];
            if (zi >= 0)
                pp[(poff + r) * ndim + 2] = d.mCols[static_cast<std::size_t>(zi)][r];
        }
    }
    mesh.AssignPoints(std::move(pts));

    // The step's cell blocks: one per zone, or one per piece of a face-based
    // zone, in zone order.
    struct BlockRef {
        std::size_t mZone;            // position in rZoneIdxs
        const TecplotPiece* mpPiece;  // nullptr: the zone's whole mConn
        std::size_t mNumCells;
    };
    std::vector<BlockRef> refs;
    for (std::size_t k = 0; k < decoded.size(); ++k) {
        const TecplotDecodedZone& d = *decoded[k];
        if (d.mPieces.empty()) {
            refs.push_back({k, nullptr, d.mNumCells});
            continue;
        }
        for (const TecplotPiece& piece : d.mPieces)
            refs.push_back({k, &piece, piece.NumCells(d.mNumCells)});
    }
    auto zone_cell = [](const BlockRef& rRef, std::size_t Row) {
        return rRef.mpPiece ? rRef.mpPiece->Cell(Row) : Row;
    };

    for (const BlockRef& ref : refs) {
        const TecplotDecodedZone& d = *decoded[ref.mZone];
        const auto off = static_cast<std::int64_t>(point_offset[ref.mZone]);
        if (!ref.mpPiece) {
            NDArray conn = d.mConn;  // deep copy: offset in place below
            std::int64_t* cp = conn.As<std::int64_t>();
            for (std::size_t j = 0; j < conn.Size(); ++j)
                cp[j] += off;
            mesh.AddCellBlock(d.mMeshioType, std::move(conn));
        } else {
            const TecplotPiece& piece = *ref.mpPiece;
            std::vector<std::int64_t> flat = piece.mFlat;  // copy: offset in place below
            for (std::int64_t& v : flat)
                v += off;
            if (piece.mFaceOffsets.empty())
                mesh.AddPolygonBlock(piece.mType, std::move(flat), piece.mRowOffsets);
            else
                mesh.AddPolyhedronBlock(piece.mType, std::move(flat), piece.mRowOffsets,
                                        piece.mFaceOffsets);
        }
    }

    const double nan = std::numeric_limits<double>::quiet_NaN();
    for (std::size_t k = 0; k < rVariables.size(); ++k) {
        if (static_cast<int>(k) == xi || static_cast<int>(k) == yi || static_cast<int>(k) == zi)
            continue;
        bool any_cc = false, all_cc = true;
        for (const TecplotDecodedZone* d : decoded) {
            any_cc = any_cc || d->mCellCentered[k];
            all_cc = all_cc && d->mCellCentered[k];
        }
        if (any_cc) {
            std::vector<NDArray> blk;
            blk.reserve(refs.size());
            for (const BlockRef& ref : refs) {
                const TecplotDecodedZone& d = *decoded[ref.mZone];
                NDArray arr(DType::Float64, {ref.mNumCells});
                double* ap = arr.As<double>();
                if (d.mCellCentered[k])
                    for (std::size_t r = 0; r < ref.mNumCells; ++r) {
                        const std::size_t at = zone_cell(ref, r);
                        ap[r] = at < d.mCols[k].size() ? d.mCols[k][at] : nan;
                    }
                else
                    std::fill(ap, ap + ref.mNumCells, nan);
                blk.push_back(std::move(arr));
            }
            mesh.AddCellData(rVariables[k], std::move(blk));
        }
        if (!all_cc) {
            NDArray arr(DType::Float64, {total_points});
            double* ap = arr.As<double>();
            std::fill(ap, ap + total_points, nan);
            for (std::size_t z = 0; z < decoded.size(); ++z)
                if (owns_points[z] && !decoded[z]->mCellCentered[k]) {
                    // A column shorter than the zone (cut short, or absent)
                    // leaves the rest NaN rather than reading past it.
                    const auto& col = decoded[z]->mCols[k];
                    std::copy_n(col.begin(), std::min(col.size(), decoded[z]->mNumNodes),
                                ap + point_offset[z]);
                }
            mesh.AddPointData(rVariables[k], std::move(arr));
        }
    }

    std::vector<NDArray> zone_ids;
    zone_ids.reserve(refs.size());
    for (const BlockRef& ref : refs) {
        NDArray zn(DType::Int64, {ref.mNumCells});
        std::int64_t* zp = zn.As<std::int64_t>();
        std::fill(zp, zp + ref.mNumCells, static_cast<std::int64_t>(rZoneIdxs[ref.mZone]));
        zone_ids.push_back(std::move(zn));
    }
    mesh.AddCellData("tecplot:zone", std::move(zone_ids));

    const std::vector<std::int64_t> bases = detail::block_bases(mesh);
    std::vector<std::string> used_names;
    for (std::size_t k = 0; k < rZoneIdxs.size(); ++k) {
        std::string name = rZones[rZoneIdxs[k]].mTitle;
        if (name.empty())
            name = "zone_" + std::to_string(k);
        std::string unique = name;
        for (int suffix = 2;
             std::find(used_names.begin(), used_names.end(), unique) != used_names.end(); ++suffix)
            unique = name + "_" + std::to_string(suffix);
        used_names.push_back(unique);

        NDArray entries(DType::Int64, {decoded[k]->mNumCells});
        std::int64_t* ep = entries.As<std::int64_t>();
        std::size_t n = 0;
        for (std::size_t b = 0; b < refs.size(); ++b)
            if (refs[b].mZone == k)
                for (std::size_t r = 0; r < refs[b].mNumCells; ++r)
                    ep[n++] = detail::block_row_to_global(bases, b, static_cast<std::int64_t>(r));
        mesh.AddRegion(Region(unique, RegionKind::Cell, -1, static_cast<std::int64_t>(rZoneIdxs[k]),
                              std::move(entries)));
    }
    return mesh;
}

/// A parsed file: its variables, zones and data source, ASCII or binary.
struct TecplotFile {
    std::vector<std::string> mVariables;
    std::vector<TecplotZone> mZones;
    std::unique_ptr<detail::FileSource> mText;  // ASCII: the file, read once
    std::vector<std::string_view> mLines;       // ASCII: its stripped lines
    std::unique_ptr<detail::FileSource> mRaw;   // binary
    std::unique_ptr<TecplotSource> mSource;
};

/// Every count a zone header declares must fit in the file. A valid zone holds
/// at least one byte of its file per node, cell or face it names (a value, a
/// connection or a face list), so a larger count is a corrupt header and is
/// refused before anything is sized from it.
void tecplot_check_declared_counts(const std::vector<TecplotZone>& rZones, std::size_t FileBytes) {
    for (std::size_t i = 0; i < rZones.size(); ++i) {
        const TecplotZone& z = rZones[i];
        if (z.mNumNodes > FileBytes || z.mNumCells > FileBytes || z.mNumFaces > FileBytes)
            throw ReadError("Tecplot: zone " + std::to_string(i + 1) +
                            " declares more nodes, cells or faces than the file holds");
    }
}

void tecplot_open(const std::string& rPath, const ReadOptions& rOptions, TecplotFile& rFile) {
    bool binary = false;
    {
        auto probe = detail::make_classic_ifstream(rPath, std::ios::binary);
        if (!probe)
            throw ReadError("Could not open file: " + rPath);
        char head[5] = {0, 0, 0, 0, 0};
        probe.read(head, 5);
        binary = tecplot_is_plt(head, static_cast<std::size_t>(probe.gcount()));
    }
    if (!binary) {
        // The file read once; its stripped lines are views into it
        // (detail/text_cursor.hpp).
        rFile.mText = std::make_unique<detail::FileSource>(
            detail::open_source(rPath, "Could not open file: " + rPath));
        const auto strip = [](std::string_view Text, std::vector<std::string_view>& rLines) {
            for (std::string_view l : detail::split_lines(Text)) {
                const std::size_t b = l.find_first_not_of(" \t\r\n");
                if (b == std::string_view::npos)
                    continue;
                const std::size_t e = l.find_last_not_of(" \t\r\n");
                const std::string_view st = l.substr(b, e - b + 1);
                if (st[0] == '#')
                    continue;
                rLines.push_back(st);
            }
        };
        const std::string_view text = rFile.mText->View();
        if (text.size() >= detail::chunked_lines_min_bytes && detail::parallel_workers() > 1) {
            const std::vector<std::size_t> cuts = detail::chunk_lines(text, 0, text.size());
            std::vector<std::vector<std::string_view>> chunk(cuts.size() - 1);
            parallel_for(
                chunk.size(),
                [&](std::size_t c) {
                    strip(text.substr(cuts[c], cuts[c + 1] - cuts[c]), chunk[c]);
                },
                1);
            std::size_t lines = 0;
            for (const auto& r_chunk : chunk)
                lines += r_chunk.size();
            rFile.mLines.reserve(lines);
            for (const auto& r_chunk : chunk)
                rFile.mLines.insert(rFile.mLines.end(), r_chunk.begin(), r_chunk.end());
        } else {
            strip(text, rFile.mLines);
        }
        rFile.mZones = tecplot_scan_zones(rFile.mLines, rFile.mVariables);
        tecplot_check_declared_counts(rFile.mZones, rFile.mText->View().size());
        rFile.mSource = std::make_unique<TecplotAsciiSource>(rFile.mLines, rFile.mZones,
                                                             rFile.mVariables.size());
        return;
    }
    rFile.mRaw = std::make_unique<detail::FileSource>(rPath, rOptions.mMmap);
    const char* data = rFile.mRaw->Data();
    const std::size_t size = rFile.mRaw->Size();
    const int version = tecplot_plt_version(data, size);
    // The int32 1 after the magic fixes the byte order.
    bool big_endian = false;
    {
        detail::ByteCursor little(data, size, false, "Tecplot .plt");
        little.Seek(8);
        if (little.I32() != 1) {
            detail::ByteCursor big(data, size, true, "Tecplot .plt");
            big.Seek(8);
            if (big.I32() != 1)
                throw ReadError("Tecplot .plt: bad byte-order word");
            big_endian = true;
        }
    }
    detail::ByteCursor cur(data, size, big_endian, "Tecplot .plt");
    cur.Seek(12);
    rFile.mZones = tecplot_plt_header(cur, version, rFile.mVariables);
    tecplot_check_declared_counts(rFile.mZones, size);
    tecplot_plt_scan_data(cur, version, rFile.mVariables, rFile.mZones);
    rFile.mSource = std::make_unique<TecplotPltSource>(data, size, big_endian, rFile.mZones);
}

#ifdef MESHIOPLUSPLUS_HAS_TECIO
// --- SZL (.szplt), through a user-installed TecIO ---------------------------------

// TecIO calls return 0 on success.
void tecplot_szl_check(std::int32_t Status, const char* pWhat) {
    if (Status != 0)
        throw ReadError(std::string("Tecplot .szplt: TecIO failed in ") + pWhat);
}

std::string tecplot_szl_string(char* pText) {
    std::string out = pText ? pText : "";
    if (pText)
        tecStringFree(&pText);
    return out;
}

/// Owns a TecIO reader handle.
class TecplotSzlHandle {
public:
    explicit TecplotSzlHandle(const std::string& rPath) {
        if (tecFileReaderOpen(rPath.c_str(), &mpHandle) != 0 || !mpHandle)
            throw ReadError("Tecplot .szplt: TecIO cannot open '" + rPath + "'");
    }
    ~TecplotSzlHandle() {
        if (mpHandle)
            tecFileReaderClose(&mpHandle);
    }
    TecplotSzlHandle(const TecplotSzlHandle&) = delete;
    TecplotSzlHandle& operator=(const TecplotSzlHandle&) = delete;
    void* Get() const { return mpHandle; }

private:
    void* mpHandle = nullptr;
};

class TecplotSzlSource final : public TecplotSource {
public:
    TecplotSzlSource(std::shared_ptr<TecplotSzlHandle> pHandle,
                     const std::vector<TecplotZone>& rZones)
        : mpHandle(std::move(pHandle)), mrZones(rZones) {}

    void OwnData(std::size_t ZoneIdx, std::vector<std::vector<double>>& rCols, NDArray& rConn,
                 TecplotFaceMap& /*rFaces*/) const override {
        const TecplotZone& z = mrZones[ZoneIdx];
        void* h = mpHandle->Get();
        const auto zone = static_cast<std::int32_t>(ZoneIdx + 1);
        for (std::size_t v = 0; v < rCols.size(); ++v) {
            if (!z.Owns(v))
                continue;
            const auto var = static_cast<std::int32_t>(v + 1);
            std::int64_t n = 0;
            tecplot_szl_check(tecZoneVarGetNumValues(h, zone, var, &n), "tecZoneVarGetNumValues");
            std::vector<double> raw(static_cast<std::size_t>(n));
            std::int32_t type = 0;
            tecplot_szl_check(tecZoneVarGetType(h, zone, var, &type), "tecZoneVarGetType");
            if (n > 0) {
                switch (type) {
                    case 1: {  // float
                        std::vector<float> f(raw.size());
                        tecplot_szl_check(tecZoneVarGetFloatValues(h, zone, var, 1, n, f.data()),
                                          "tecZoneVarGetFloatValues");
                        std::copy(f.begin(), f.end(), raw.begin());
                        break;
                    }
                    case 2:
                        tecplot_szl_check(tecZoneVarGetDoubleValues(h, zone, var, 1, n, raw.data()),
                                          "tecZoneVarGetDoubleValues");
                        break;
                    case 3: {
                        std::vector<std::int32_t> f(raw.size());
                        tecplot_szl_check(tecZoneVarGetInt32Values(h, zone, var, 1, n, f.data()),
                                          "tecZoneVarGetInt32Values");
                        std::copy(f.begin(), f.end(), raw.begin());
                        break;
                    }
                    case 4: {
                        std::vector<std::int16_t> f(raw.size());
                        tecplot_szl_check(tecZoneVarGetInt16Values(h, zone, var, 1, n, f.data()),
                                          "tecZoneVarGetInt16Values");
                        std::copy(f.begin(), f.end(), raw.begin());
                        break;
                    }
                    case 5: {
                        std::vector<std::uint8_t> f(raw.size());
                        tecplot_szl_check(tecZoneVarGetUInt8Values(h, zone, var, 1, n, f.data()),
                                          "tecZoneVarGetUInt8Values");
                        std::copy(f.begin(), f.end(), raw.begin());
                        break;
                    }
                    default:
                        throw ReadError("Tecplot .szplt: variable " + std::to_string(var) +
                                        " has the unknown data type " + std::to_string(type));
                }
            }
            if (raw.size() == z.DataLength(v)) {
                rCols[v] = std::move(raw);
                continue;
            }
            // An ordered zone's cell-centred values over the full I x J x K
            // index space, as a .plt stores them: keep i < I-1, j < J-1, k < K-1.
            if (!(z.mOrdered && z.mCellCentered[v] && raw.size() == z.mI * z.mJ * z.mK))
                throw ReadError("Tecplot .szplt: zone " + std::to_string(zone) + " variable " +
                                std::to_string(var) + " holds " + std::to_string(raw.size()) +
                                " values");
            const std::size_t keep_i = z.mI > 1 ? z.mI - 1 : 1;
            const std::size_t keep_j = z.mJ > 1 ? z.mJ - 1 : 1;
            const std::size_t keep_k = z.mK > 1 ? z.mK - 1 : 1;
            std::vector<double>& col = rCols[v];
            col.clear();
            col.reserve(z.mNumCells);
            for (std::size_t k = 0; k < keep_k; ++k)
                for (std::size_t j = 0; j < keep_j; ++j)
                    for (std::size_t i = 0; i < keep_i; ++i)
                        col.push_back(raw[i + z.mI * (j + z.mJ * k)]);
        }
        if (!z.mHasConn)
            return;
        const std::size_t nn = tecplot_nodes_per_cell(tecplot_zone_meshio_type(z));
        std::int64_t count = 0;
        tecplot_szl_check(
            tecZoneNodeMapGetNumValues(h, zone, static_cast<std::int64_t>(z.mNumCells), &count),
            "tecZoneNodeMapGetNumValues");
        if (static_cast<std::size_t>(count) != z.mNumCells * nn)
            throw ReadError("Tecplot .szplt: zone " + std::to_string(zone) + " node map holds " +
                            std::to_string(count) + " values, not " +
                            std::to_string(z.mNumCells * nn));
        rConn = NDArray(DType::Int64, {z.mNumCells, nn});
        std::int64_t* cp = rConn.As<std::int64_t>();
        std::int32_t is64 = 0;
        tecplot_szl_check(tecZoneNodeMapIs64Bit(h, zone, &is64), "tecZoneNodeMapIs64Bit");
        const auto cells = static_cast<std::int64_t>(z.mNumCells);
        if (is64) {
            tecplot_szl_check(tecZoneNodeMapGet64(h, zone, 1, cells, cp), "tecZoneNodeMapGet64");
        } else {
            std::vector<std::int32_t> map(static_cast<std::size_t>(count));
            tecplot_szl_check(tecZoneNodeMapGet(h, zone, 1, cells, map.data()),
                              "tecZoneNodeMapGet");
            std::copy(map.begin(), map.end(), cp);
        }
        // TecIO hands the node map back 1-based.
        for (std::size_t r = 0; r < z.mNumCells * nn; ++r)
            cp[r] -= 1;
    }

private:
    std::shared_ptr<TecplotSzlHandle> mpHandle;
    const std::vector<TecplotZone>& mrZones;
};

// The SZL file's header, through TecIO's reader, into the shared zone model.
void tecplot_szl_open(const std::string& rPath, TecplotFile& rFile) {
    auto handle = std::make_shared<TecplotSzlHandle>(rPath);
    void* h = handle->Get();
    std::int32_t nvar = 0;
    std::int32_t nzone = 0;
    tecplot_szl_check(tecDataSetGetNumVars(h, &nvar), "tecDataSetGetNumVars");
    tecplot_szl_check(tecDataSetGetNumZones(h, &nzone), "tecDataSetGetNumZones");
    for (std::int32_t v = 1; v <= nvar; ++v) {
        char* name = nullptr;
        tecplot_szl_check(tecVarGetName(h, v, &name), "tecVarGetName");
        rFile.mVariables.push_back(tecplot_szl_string(name));
    }
    if (nzone < 1)
        throw ReadError("Tecplot .szplt: no zone");
    static const char* const kTypes[] = {"ORDERED",         "FELINESEG",     "FETRIANGLE",
                                         "FEQUADRILATERAL", "FETETRAHEDRON", "FEBRICK",
                                         "FEPOLYGON",       "FEPOLYHEDRON"};
    for (std::int32_t zi = 1; zi <= nzone; ++zi) {
        TecplotZone z;
        std::int32_t type = 0;
        tecplot_szl_check(tecZoneGetType(h, zi, &type), "tecZoneGetType");
        if (type < 0 || type > 7)
            throw ReadError("Tecplot .szplt: zone " + std::to_string(zi) + " has type " +
                            std::to_string(type));
        z.mTypeName = kTypes[type];
        if (z.IsPoly())
            throw ReadError("Tecplot .szplt: " + z.mTypeName +
                            " zones are not read; save the file as .plt in Tecplot");
        z.mOrdered = type == 0;
        char* title = nullptr;
        tecplot_szl_check(tecZoneGetTitle(h, zi, &title), "tecZoneGetTitle");
        z.mTitle = tecplot_szl_string(title);
        std::int64_t i = 0, j = 0, k = 0;
        tecplot_szl_check(tecZoneGetIJK(h, zi, &i, &j, &k), "tecZoneGetIJK");
        if (z.mOrdered) {
            z.mI = static_cast<std::size_t>(std::max<std::int64_t>(i, 1));
            z.mJ = static_cast<std::size_t>(std::max<std::int64_t>(j, 1));
            z.mK = static_cast<std::size_t>(std::max<std::int64_t>(k, 1));
            z.FinishOrdered();
        } else {
            // An FE zone's I is its node count, J its cell count.
            z.mNumNodes = static_cast<std::size_t>(i);
            z.mNumCells = static_cast<std::size_t>(j);
        }
        z.mCellCentered.assign(static_cast<std::size_t>(nvar), 0);
        for (std::int32_t v = 1; v <= nvar; ++v) {
            const std::size_t vi = static_cast<std::size_t>(v - 1);
            std::int32_t location = 1;
            std::int32_t passive = 0;
            std::int32_t shared = 0;
            tecplot_szl_check(tecZoneVarGetValueLocation(h, zi, v, &location),
                              "tecZoneVarGetValueLocation");
            tecplot_szl_check(tecZoneVarIsPassive(h, zi, v, &passive), "tecZoneVarIsPassive");
            tecplot_szl_check(tecZoneVarGetSharedZone(h, zi, v, &shared),
                              "tecZoneVarGetSharedZone");
            z.mCellCentered[vi] = location == 0 ? 1 : 0;  // 0 cell-centred, 1 nodal
            if (passive)
                z.mPassiveVars.insert(vi);
            else if (shared > 0)
                z.mVarShareZone[vi] = static_cast<std::size_t>(shared - 1);
        }
        std::int32_t conn_share = 0;
        tecplot_szl_check(tecZoneConnectivityGetSharedZone(h, zi, &conn_share),
                          "tecZoneConnectivityGetSharedZone");
        z.mConnShareZone = conn_share > 0 ? conn_share - 1 : -1;
        z.mHasConn = !z.mOrdered && z.mConnShareZone < 0;
        double time = 0.0;
        std::int32_t strand = 0;
        tecplot_szl_check(tecZoneGetSolutionTime(h, zi, &time), "tecZoneGetSolutionTime");
        tecplot_szl_check(tecZoneGetStrandID(h, zi, &strand), "tecZoneGetStrandID");
        // TecIO's strands are 1-based (0 static), like the ASCII STRANDID.
        z.mHasSolutionTime = strand != 0 || time != 0.0;
        z.mSolutionTime = time;
        z.mHasStrandId = strand > 0;
        z.mStrandId = strand;
        rFile.mZones.push_back(std::move(z));
    }
    rFile.mSource = std::make_unique<TecplotSzlSource>(handle, rFile.mZones);
}
#endif  // MESHIOPLUSPLUS_HAS_TECIO

}  // namespace

MeshMetadata read_tecplot_metadata(const std::string& rPath, const ReadOptions& rOptions) {
    TecplotFile file;
    tecplot_open(rPath, rOptions, file);
    const std::vector<std::vector<std::size_t>> timeline = tecplot_timeline(file.mZones);

    MeshMetadata meta;
    meta.mFormat = "tecplot";
    const std::vector<std::size_t>& first_step = timeline[0];
    int xi = -1, yi = -1, zi = -1;
    tecplot_xyz_indices(file.mVariables, xi, yi, zi);
    std::vector<std::size_t> offset;
    std::vector<std::uint8_t> owns;
    meta.mNumPoints = tecplot_point_layout(first_step, file.mZones, xi, offset, owns);
    TecplotDecoder decoder(file.mZones, file.mVariables.size(), *file.mSource);
    for (std::size_t idx : first_step) {
        const TecplotZone& z = file.mZones[idx];
        if (z.IsPolyhedron()) {  // its blocks depend on its cells' node counts
            const TecplotDecodedZone& d = decoder.Zone(idx);
            for (const TecplotPiece& piece : d.mPieces) {
                CellBlockInfo block;
                block.mType = piece.mType;
                block.mNumCells = piece.NumCells(d.mNumCells);
                meta.mCellBlocks.push_back(std::move(block));
            }
            continue;
        }
        CellBlockInfo block;
        block.mType = tecplot_zone_meshio_type(z);
        block.mNumCells = z.mNumCells;
        meta.mCellBlocks.push_back(std::move(block));
    }
    meta.mPointDim = 0;  // not knowable without decoding X/Y/Z columns
    if (file.mZones[0].mHasSolutionTime)
        for (const std::vector<std::size_t>& step : timeline)
            meta.mTimeValues.push_back(file.mZones[step[0]].mSolutionTime);
    return meta;
}

Mesh read_tecplot(const std::string& rPath, const ReadOptions& rOptions) {
    TecplotFile file;
    tecplot_open(rPath, rOptions, file);
    const std::vector<std::vector<std::size_t>> timeline = tecplot_timeline(file.mZones);
    const std::size_t step = rOptions.ResolveTimeStep(timeline.size());
    return tecplot_build_step_mesh(timeline[step], file.mZones, file.mVariables, *file.mSource);
}

Mesh read_tecplot(const std::string& rPath) {
    return read_tecplot(rPath, ReadOptions{});
}

#ifdef MESHIOPLUSPLUS_HAS_TECIO
Mesh read_szplt(const std::string& rPath, const ReadOptions& rOptions) {
    detail::LibraryLock lock;
    TecplotFile file;
    tecplot_szl_open(rPath, file);
    const std::vector<std::vector<std::size_t>> timeline = tecplot_timeline(file.mZones);
    const std::size_t step = rOptions.ResolveTimeStep(timeline.size());
    return tecplot_build_step_mesh(timeline[step], file.mZones, file.mVariables, *file.mSource);
}

std::vector<double> szplt_time_values(const std::string& rPath) {
    detail::LibraryLock lock;
    TecplotFile file;
    tecplot_szl_open(rPath, file);
    std::vector<double> out;
    if (file.mZones[0].mHasSolutionTime)
        for (const std::vector<std::size_t>& step : tecplot_timeline(file.mZones))
            out.push_back(file.mZones[step[0]].mSolutionTime);
    return out;
}

MeshMetadata read_szplt_metadata(const std::string& rPath, const ReadOptions& rOptions) {
    detail::LibraryLock lock;
    ReadOptions options = rOptions;
    options.mPointsOnly = true;
    options.mTimeStep = 0;
    MeshMetadata meta = metadata_from_mesh(read_szplt(rPath, options));
    meta.mFellBackToFullRead = true;
    meta.mFormat = "szplt";
    meta.mTimeValues = szplt_time_values(rPath);
    return meta;
}
#endif  // MESHIOPLUSPLUS_HAS_TECIO

namespace {

/// The face map of a polygon or polyhedron block for a face-based zone:
/// faces in first-seen order (cells in order, each cell's faces in order),
/// a face shared by two cells written once. A cell's face is outward, so
/// that cell is its left element (right-hand normal towards the right one);
/// the second cell to use it becomes the right element. Elements 1-based,
/// 0 = none. Twin of `_tecplot._face_map`.
struct TecplotWriteFaces {
    std::vector<std::vector<std::int64_t>> mFaces;
    std::vector<std::int64_t> mLeft;
    std::vector<std::int64_t> mRight;
};

template <class TCellView>
TecplotWriteFaces tecplot_write_faces(const TCellView& rCb) {
    TecplotWriteFaces out;
    std::map<std::vector<std::int64_t>, std::size_t> seen;
    auto add = [&](std::vector<std::int64_t> Face, std::int64_t Cell) {
        std::vector<std::int64_t> key = Face;
        std::sort(key.begin(), key.end());
        const auto it = seen.find(key);
        if (it != seen.end() && out.mRight[it->second] == 0) {
            out.mRight[it->second] = Cell;
            return;
        }
        seen[key] = out.mFaces.size();
        out.mFaces.push_back(std::move(Face));
        out.mLeft.push_back(Cell);
        out.mRight.push_back(0);
    };
    const std::size_t n = rCb.NumCells();
    if (rCb.IsPolyhedron()) {
        for (std::size_t c = 0; c < n; ++c)
            for (std::size_t f = 0; f < rCb.NumFaces(c); ++f) {
                const auto [ptr, size] = rCb.Face(c, f);
                add(std::vector<std::int64_t>(ptr, ptr + size), static_cast<std::int64_t>(c + 1));
            }
        return out;
    }
    std::optional<detail::Int64View> conn_values;
    if (!rCb.IsRagged())
        conn_values.emplace(rCb.Conn());
    const std::size_t k = rCb.IsRagged() ? 0 : rCb.NodesPerCell();
    for (std::size_t c = 0; c < n; ++c) {
        std::vector<std::int64_t> row;
        if (conn_values) {
            for (std::size_t j = 0; j < k; ++j)
                row.push_back((*conn_values)[c * k + j]);
        } else {
            row.assign(rCb.Row(c), rCb.Row(c) + rCb.RowSize(c));
        }
        for (std::size_t j = 0; j < row.size(); ++j)
            add({row[j], row[(j + 1) % row.size()]}, static_cast<std::int64_t>(c + 1));
    }
    return out;
}

}  // namespace

namespace {

/// The zones and variables every Tecplot writer lays out (twin of
/// `_tecplot.write_plan`): the supported cell blocks, X, Y, (Z) then the point
/// data as the shared variables, then the component-expanded cell data.
struct TecplotWritePlan {
    struct CellVarComp {
        std::string mKey;
        std::size_t mComp;
        std::size_t mNumComp;
    };
    std::vector<std::size_t> mBlocks;
    std::vector<std::string> mVariables;
    std::vector<std::vector<double>> mShared;
    std::size_t mNumShared = 0;
    std::vector<CellVarComp> mCellVars;
    std::vector<std::int64_t> mBases;
    /// Per variable, TecIO's data type for it: the narrowest of float (1), double (2), int32
    /// (3), int16 (4) and byte (5) that holds the array's dtype exactly. Only SZL files keep it.
    std::vector<std::int32_t> mVarTypes;
};

/// TecIO's variable type for a dtype: single precision stays single, small integers stay
/// small, and what no TecIO type holds exactly (64-bit integers, unsigned 32- and 64-bit)
/// is a double, as before.
std::int32_t tecplot_szl_type(DType Type) {
    switch (Type) {
        case DType::Float32:
            return 1;
        case DType::Int32:
        case DType::UInt16:
            return 3;
        case DType::Int16:
        case DType::Int8:
            return 4;
        case DType::UInt8:
            return 5;
        default:
            return 2;
    }
}

TecplotWritePlan tecplot_write_plan(const Mesh& rMesh) {
    TecplotWritePlan plan;
    std::vector<std::size_t>& blocks = plan.mBlocks;
    for (std::size_t i = 0; i < rMesh.NumCellBlocks(); ++i) {
        const auto cb = rMesh.Cells(i);
        if (!meshio_to_tecplot(cb.Type()).empty())
            blocks.push_back(i);
        else
            log::warn("tecplot: skipping unsupported cell type '{}'", cb.Type());
    }
    if (blocks.empty())
        throw WriteError("Tecplot writer found no supported cell blocks");

    const std::size_t dim = rMesh.PointDim();
    const std::size_t num_nodes = rMesh.NumPoints();
    const NDArray& points = rMesh.Points();
    const detail::DoubleView point_values(points);

    // Shared (nodal) variables: X, Y, (Z), then every point-data variable.
    std::vector<std::string>& variables = plan.mVariables;
    variables = {"X", "Y"};
    if (dim == 3)
        variables.emplace_back("Z");
    std::vector<std::vector<double>>& shared_data = plan.mShared;
    auto push_point_col = [&](std::size_t comp) {
        std::vector<double> col(num_nodes);
        for (std::size_t r = 0; r < num_nodes; ++r)
            col[r] = point_values[r * dim + comp];
        shared_data.push_back(std::move(col));
        plan.mVarTypes.push_back(tecplot_szl_type(points.Dtype()));
    };
    push_point_col(0);
    push_point_col(1);
    if (dim == 3)
        push_point_col(2);
    for (const auto& k : rMesh.PointDataNames()) {
        std::string ku = tecplot_upper(k);
        if (ku == "X" || ku == "Y" || ku == "Z")
            continue;
        const NDArray& v = rMesh.PointData(k);
        std::size_t ncomp = v.Shape().size() >= 2 ? v.Shape()[1] : 1;
        const detail::DoubleView v_values(v);
        for (std::size_t c = 0; c < ncomp; ++c) {
            variables.push_back(ncomp == 1 ? k : k + "_" + std::to_string(c));
            std::vector<double> col(num_nodes);
            for (std::size_t r = 0; r < num_nodes; ++r)
                col[r] = v_values[r * ncomp + c];
            shared_data.push_back(std::move(col));
            plan.mVarTypes.push_back(tecplot_szl_type(v.Dtype()));
        }
    }
    plan.mNumShared = variables.size();

    // Cell-centred variables (component-expanded); `mKey`/`mComp`/`mNumComp`
    // let each zone look its own values up (or find them absent) later.
    std::vector<TecplotWritePlan::CellVarComp>& cell_vars = plan.mCellVars;
    for (const auto& k : rMesh.CellDataNames()) {
        std::string ku = tecplot_upper(k);
        if (ku == "X" || ku == "Y" || ku == "Z")
            continue;
        if (rMesh.CellDataNumBlocks(k) == 0)
            continue;
        std::size_t ncomp = 1;
        std::int32_t type = 0;  // the blocks' common type, a double when they disagree
        bool first = true;
        for (std::size_t b : plan.mBlocks) {
            if (b < rMesh.CellDataNumBlocks(k)) {
                const NDArray& vv = rMesh.CellData(k, b);
                if (first)
                    ncomp = vv.Shape().size() >= 2 ? vv.Shape()[1] : 1;
                const std::int32_t t = tecplot_szl_type(vv.Dtype());
                type = first || type == t ? t : 2;
                first = false;
            }
        }
        for (std::size_t c = 0; c < ncomp; ++c) {
            variables.push_back(ncomp == 1 ? k : k + "_" + std::to_string(c));
            cell_vars.push_back({k, c, ncomp});
            plan.mVarTypes.push_back(type == 0 ? 2 : type);
        }
    }

    plan.mBases = detail::block_bases(rMesh);
    return plan;
}

/// Zone title: an exactly-matching Cell region's name, else block_<i>.
std::string tecplot_zone_title(const Mesh& rMesh, const std::vector<std::int64_t>& rBases,
                               std::size_t Block) {
    for (std::size_t ri = 0; ri < rMesh.NumRegions(); ++ri) {
        const meshioplusplus::Region& reg = rMesh.Region(ri);
        if (reg.mKind != RegionKind::Cell || reg.NumEntries() == 0)
            continue;
        if (reg.NumEntries() != static_cast<std::size_t>(rBases[Block + 1] - rBases[Block]))
            continue;
        const std::int64_t* e = reg.Entries();
        if (e[0] == rBases[Block] && e[reg.NumEntries() - 1] == rBases[Block + 1] - 1)
            return reg.mName;
    }
    return "block_" + std::to_string(Block);
}

}  // namespace

// Writes one Tecplot ZONE per cell block (no single-type restriction). Zone
// 1 carries the coordinates and every nodal field; later zones reuse them
// through VARSHARELIST rather than duplicating the (unwelded, shared) point
// array. Cell-centred variables are per-block: a zone that owns no values
// for a given variable declares it PASSIVEVARLIST instead of writing zeros.
void write_tecplot(const std::string& rPath, const Mesh& rMesh) {
    const TecplotWritePlan plan = tecplot_write_plan(rMesh);
    const std::vector<std::size_t>& blocks = plan.mBlocks;
    // A `.plt` name writes the binary #!TDV112 file; anything else the ASCII one.
    std::string lower_path = rPath;
    std::transform(lower_path.begin(), lower_path.end(), lower_path.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    const bool plt =
        lower_path.size() >= 4 && lower_path.compare(lower_path.size() - 4, 4, ".plt") == 0;

    auto os = plt ? detail::make_classic_ofstream(rPath, std::ios::binary)
                  : detail::make_classic_ofstream(rPath);
    if (!os)
        throw WriteError("Could not open file for writing: " + rPath);

    const std::size_t num_nodes = rMesh.NumPoints();
    const std::vector<std::string>& variables = plan.mVariables;
    const std::vector<std::vector<double>>& shared_data = plan.mShared;
    const std::size_t num_shared = plan.mNumShared;
    using CellVarComp = TecplotWritePlan::CellVarComp;
    const std::vector<CellVarComp>& cell_vars = plan.mCellVars;
    const std::vector<std::int64_t>& bases = plan.mBases;
    auto zone_title = [&](std::size_t block) { return tecplot_zone_title(rMesh, bases, block); };

    if (plt) {
        // Binary #!TDV112 (Data Format Guide, appendix A), the twin of
        // `_tecplot._write_plt`: the zones of the ASCII file, doubles throughout,
        // 0-based connectivity, zone 1 owning the nodal variables.
        std::vector<char> out;
        auto raw = [&](const void* pData, std::size_t Size) {
            const char* p = static_cast<const char*>(pData);
            out.insert(out.end(), p, p + Size);
        };
        auto i32 = [&](std::int64_t V) {
            const std::int32_t v = static_cast<std::int32_t>(V);
            raw(&v, 4);
        };
        auto f32 = [&](float V) { raw(&V, 4); };
        auto f64 = [&](double V) { raw(&V, 8); };
        auto str = [&](const std::string& rS) {
            for (const char c : rS)
                i32(static_cast<unsigned char>(c));
            i32(0);
        };
        static const std::map<std::string, int> zone_codes = {
            {"FELINESEG", 1}, {"FETRIANGLE", 2}, {"FEQUADRILATERAL", 3}, {"FETETRAHEDRON", 4},
            {"FEBRICK", 5},   {"FEPOLYGON", 6},  {"FEPOLYHEDRON", 7}};
        const std::size_t nvar = variables.size();

        raw("#!TDV112", 8);
        i32(1);
        i32(0);
        str(detail::provenance_lines(detail::SlotTier::SingleLine)[0]);
        i32(static_cast<std::int64_t>(nvar));
        for (const std::string& name : variables)
            str(name);

        struct PltZone {
            std::size_t mBlock;
            std::string mType;
            TecplotWriteFaces mFaces;
            std::vector<std::size_t> mPresent;
        };
        std::vector<PltZone> zones;
        for (const std::size_t block : blocks) {
            const auto cb = rMesh.Cells(block);
            PltZone z{block, meshio_to_tecplot(cb.Type()), {}, {}};
            const bool face_based = z.mType == "FEPOLYGON" || z.mType == "FEPOLYHEDRON";
            if (face_based)
                z.mFaces = tecplot_write_faces(cb);
            for (std::size_t j = 0; j < cell_vars.size(); ++j)
                if (block < rMesh.CellDataNumBlocks(cell_vars[j].mKey))
                    z.mPresent.push_back(j);
            f32(299.0f);
            str(zone_title(block));
            i32(-1);
            i32(-1);
            f64(0.0);
            i32(-1);
            i32(zone_codes.at(z.mType));
            if (!cell_vars.empty()) {
                i32(1);
                for (std::size_t v = 0; v < nvar; ++v)
                    i32(v >= num_shared ? 1 : 0);
            } else {
                i32(0);
            }
            i32(0);
            i32(0);
            i32(static_cast<std::int64_t>(num_nodes));
            if (face_based) {
                std::size_t total = 0;
                for (const auto& f : z.mFaces.mFaces)
                    total += f.size();
                i32(static_cast<std::int64_t>(z.mFaces.mFaces.size()));
                i32(static_cast<std::int64_t>(total));
                i32(0);
                i32(0);
            }
            i32(static_cast<std::int64_t>(cb.NumCells()));
            i32(0);
            i32(0);
            i32(0);
            i32(0);
            zones.push_back(std::move(z));
        }
        f32(357.0f);

        for (std::size_t bi = 0; bi < zones.size(); ++bi) {
            const PltZone& z = zones[bi];
            const auto cb = rMesh.Cells(z.mBlock);
            f32(299.0f);
            for (std::size_t v = 0; v < nvar; ++v)
                i32(2);
            const bool any_passive = z.mPresent.size() != cell_vars.size();
            if (any_passive) {
                i32(1);
                std::vector<char> flag(nvar, 0);
                std::size_t next = 0;
                for (std::size_t j = 0; j < cell_vars.size(); ++j) {
                    if (next < z.mPresent.size() && z.mPresent[next] == j)
                        ++next;
                    else
                        flag[num_shared + j] = 1;
                }
                for (std::size_t v = 0; v < nvar; ++v)
                    i32(flag[v]);
            } else {
                i32(0);
            }
            if (bi > 0) {
                i32(1);
                for (std::size_t v = 0; v < nvar; ++v)
                    i32(v < num_shared ? 0 : -1);
            } else {
                i32(0);
            }
            i32(-1);

            std::vector<std::vector<double>> owned;
            if (bi == 0)
                owned = shared_data;
            for (const std::size_t j : z.mPresent) {
                const CellVarComp& cv = cell_vars[j];
                const NDArray& vv = rMesh.CellData(cv.mKey, z.mBlock);
                std::vector<double> col(vv.Shape()[0]);
                const detail::DoubleView vv_values(vv);
                for (std::size_t r = 0; r < vv.Shape()[0]; ++r)
                    col[r] = vv_values[r * cv.mNumComp + cv.mComp];
                owned.push_back(std::move(col));
            }
            for (const auto& col : owned) {
                double lo = 0.0, hi = 0.0;
                bool seen = false;
                for (const double v : col) {
                    if (std::isnan(v))
                        continue;
                    lo = seen ? std::min(lo, v) : v;
                    hi = seen ? std::max(hi, v) : v;
                    seen = true;
                }
                f64(lo);
                f64(hi);
            }
            for (const auto& col : owned)
                raw(col.data(), col.size() * sizeof(double));

            if (z.mType == "FEPOLYGON" || z.mType == "FEPOLYHEDRON") {
                if (z.mType == "FEPOLYHEDRON") {
                    std::int64_t offset = 0;
                    i32(0);
                    for (const auto& f : z.mFaces.mFaces) {
                        offset += static_cast<std::int64_t>(f.size());
                        i32(offset);
                    }
                }
                for (const auto& f : z.mFaces.mFaces)
                    for (const std::int64_t v : f)
                        i32(v);
                for (const std::int64_t v : z.mFaces.mLeft)
                    i32(v - 1);
                for (const std::int64_t v : z.mFaces.mRight)
                    i32(v - 1);
                continue;
            }
            const std::vector<int>& order = tecplot_order(cb.Type());
            const NDArray& conn_array = cb.Conn();
            const std::size_t k = conn_array.Shape().size() >= 2 ? conn_array.Shape()[1] : 1;
            const detail::Int64View conn(conn_array);
            for (std::size_t r = 0; r < cb.NumCells(); ++r)
                for (const int at : order) {
                    std::size_t src = static_cast<std::size_t>(at);
                    if (src >= k)
                        src = k - 1;
                    i32(conn[r * k + src]);
                }
        }
        os.write(out.data(), static_cast<std::streamsize>(out.size()));
        if (!os)
            throw WriteError("Tecplot: could not write " + rPath);
        return;
    }

    os << "TITLE = \"" << detail::provenance_lines(detail::SlotTier::SingleLine)[0] << "\"\n";
    os << "VARIABLES = ";
    for (std::size_t k = 0; k < variables.size(); ++k)
        os << (k ? ", " : "") << "\"" << variables[k] << "\"";
    os << "\n";

    // Twenty values per line, formatted in parallel chunks (row_writer.hpp);
    // each separator depends on the value's own index, not the chunk's.
    const detail::CNumber num;
    auto write_column = [&](const std::vector<double>& col) {
        detail::write_row_chunks(
            os, col.size(), [&](std::size_t First, std::size_t Last, std::string& rBuf) {
                for (std::size_t i = First; i < Last; ++i) {
                    num.Append(rBuf, "%.17g", col[i]);
                    rBuf += (i + 1) % 20 == 0 || i + 1 == col.size() ? '\n' : ' ';
                }
            });
        if (col.empty())
            os << "\n";
    };

    for (std::size_t bi = 0; bi < blocks.size(); ++bi) {
        const std::size_t block = blocks[bi];
        const auto cb = rMesh.Cells(block);
        const std::string ztype = meshio_to_tecplot(cb.Type());
        const std::vector<int>& order = tecplot_order(cb.Type());
        const std::size_t num_cells = cb.NumCells();

        const std::string title = zone_title(block);

        // Which cell variables this zone owns vs. leaves passive.
        std::vector<std::size_t> present, passive;
        for (std::size_t j = 0; j < cell_vars.size(); ++j) {
            if (block < rMesh.CellDataNumBlocks(cell_vars[j].mKey))
                present.push_back(j);
            else
                passive.push_back(j);
        }

        const bool face_based = ztype == "FEPOLYGON" || ztype == "FEPOLYHEDRON";
        TecplotWriteFaces faces;
        std::size_t total_face_nodes = 0;
        if (face_based) {
            faces = tecplot_write_faces(cb);
            for (const auto& f : faces.mFaces)
                total_face_nodes += f.size();
        }
        os << "ZONE T = \"" << title << "\", NODES = " << num_nodes << ", ELEMENTS = " << num_cells
           << ",\n";
        if (face_based)
            os << "FACES = " << faces.mFaces.size() << ", TOTALNUMFACENODES = " << total_face_nodes
               << ",\nNUMCONNECTEDBOUNDARYFACES = 0, TOTALNUMBOUNDARYCONNECTIONS = 0,\n";
        os << "DATAPACKING = BLOCK, ZONETYPE = " << ztype;
        if (tecplot_series_time != nullptr) {
            char time_buf[40];
            detail::snprintf_c(time_buf, sizeof(time_buf), "%.17g", *tecplot_series_time);
            os << ",\nSTRANDID = 1, SOLUTIONTIME = " << time_buf;
        }
        if (bi > 0)
            os << ",\nVARSHARELIST = ([1-" << num_shared << "] = 1)";
        if (!present.empty()) {
            os << ",\nVARLOCATION = ([";
            for (std::size_t i = 0; i < present.size(); ++i)
                os << (i ? "," : "") << (num_shared + present[i] + 1);
            os << "] = CELLCENTERED)";
        }
        if (!passive.empty()) {
            os << ",\nPASSIVEVARLIST = ([";
            for (std::size_t i = 0; i < passive.size(); ++i)
                os << (i ? "," : "") << (num_shared + passive[i] + 1);
            os << "])";
        }
        os << "\n";

        if (bi == 0)
            for (const auto& col : shared_data)
                write_column(col);
        for (std::size_t j : present) {
            const CellVarComp& cv = cell_vars[j];
            const NDArray& vv = rMesh.CellData(cv.mKey, block);
            std::vector<double> col(vv.Shape()[0]);
            const detail::DoubleView vv_values(vv);
            for (std::size_t r = 0; r < vv.Shape()[0]; ++r)
                col[r] = vv_values[r * cv.mNumComp + cv.mComp];
            write_column(col);
        }

        if (face_based) {
            auto write_ints = [&](const std::vector<std::int64_t>& rInts) {
                for (std::size_t i = 0; i < rInts.size(); ++i)
                    os << rInts[i] << ((i + 1) % 20 == 0 || i + 1 == rInts.size() ? '\n' : ' ');
                if (rInts.empty())
                    os << "\n";
            };
            if (ztype == "FEPOLYHEDRON") {
                std::vector<std::int64_t> counts;
                counts.reserve(faces.mFaces.size());
                for (const auto& f : faces.mFaces)
                    counts.push_back(static_cast<std::int64_t>(f.size()));
                write_ints(counts);
            }
            for (const auto& f : faces.mFaces)
                for (std::size_t j = 0; j < f.size(); ++j)
                    os << (f[j] + 1) << (j + 1 == f.size() ? '\n' : ' ');
            write_ints(faces.mLeft);
            write_ints(faces.mRight);
            continue;
        }
        const NDArray& conn_array = cb.Conn();
        const std::size_t k = conn_array.Shape().size() >= 2 ? conn_array.Shape()[1] : 1;
        const detail::Int64View conn(conn_array);
        for (std::size_t r = 0; r < num_cells; ++r) {
            for (std::size_t j = 0; j < order.size(); ++j) {
                std::size_t src = static_cast<std::size_t>(order[j]);
                if (src >= k)
                    src = k - 1;
                os << (conn[r * k + src] + 1) << (j + 1 == order.size() ? '\n' : ' ');
            }
        }
    }
}

#ifdef MESHIOPLUSPLUS_HAS_TECIO
// --- SZL (.szplt) writer, through a user-installed TecIO ---------------------------
// The twin of `szplt/_write.py`: the zones of the ASCII and `.plt` writers (one per
// cell block, cell-centred variables passive where a block has none), each variable in
// the TecIO type that holds its array's dtype (single precision stays single, 16-bit and
// byte integers stay small, the rest is double). A static file's tetrahedron and brick
// zones whose cells carry `partition:part` values of several parts are written as
// partitioned zones, one partition per part (TecIO takes partitions of 3D FE zones only,
// and a zone sharing its connectivity from a partitioned one needs the partitions
// again, so a series is written whole).
// TecIO shares a variable between zones only together with their connectivity, so a
// mesh of one block is one zone with every point and a mesh of several gives each zone
// the points its cells use. A series is a strand of zones per step; the later steps
// share the first step's coordinates and connectivity.
namespace {

[[noreturn]] void szw_fail(const std::string& rMessage) {
    throw WriteError("Tecplot .szplt: " + rMessage);
}

void szw_check(int Status, const char* pWhat) {
    if (Status != 0)
        szw_fail(std::string("TecIO failed in ") + pWhat);
}

int szw_zone_code(const std::string& rType) {
    if (rType == "FELINESEG")
        return 1;
    if (rType == "FETRIANGLE")
        return 2;
    if (rType == "FEQUADRILATERAL")
        return 3;
    if (rType == "FETETRAHEDRON")
        return 4;
    if (rType == "FEBRICK")
        return 5;
    return 0;
}

/// One variable's values written in TecIO's type for it, to a zone's partition (0: the
/// whole zone).
void szw_write_values(void* pHandle, std::int32_t Zone, std::int32_t Var, std::int32_t Partition,
                      std::int32_t Type, const std::vector<double>& rValues) {
    if (rValues.empty())
        return;
    const auto n = static_cast<int64_t>(rValues.size());
    switch (Type) {
        case 1: {
            const std::vector<float> v(rValues.begin(), rValues.end());
            return szw_check(tecZoneVarWriteFloatValues(pHandle, Zone, Var, Partition, n, v.data()),
                             "tecZoneVarWriteFloatValues");
        }
        case 3: {
            const std::vector<std::int32_t> v(rValues.begin(), rValues.end());
            return szw_check(tecZoneVarWriteInt32Values(pHandle, Zone, Var, Partition, n, v.data()),
                             "tecZoneVarWriteInt32Values");
        }
        case 4: {
            const std::vector<std::int16_t> v(rValues.begin(), rValues.end());
            return szw_check(tecZoneVarWriteInt16Values(pHandle, Zone, Var, Partition, n, v.data()),
                             "tecZoneVarWriteInt16Values");
        }
        case 5: {
            const std::vector<std::uint8_t> v(rValues.begin(), rValues.end());
            return szw_check(tecZoneVarWriteUInt8Values(pHandle, Zone, Var, Partition, n, v.data()),
                             "tecZoneVarWriteUInt8Values");
        }
        default:
            return szw_check(
                tecZoneVarWriteDoubleValues(pHandle, Zone, Var, Partition, n, rValues.data()),
                "tecZoneVarWriteDoubleValues");
    }
}

/// The parts of a block's cells (`partition:part`, an integer value per cell), or empty.
std::vector<std::int64_t> szw_parts(const Mesh& rMesh, std::size_t Block) {
    if (!rMesh.HasCellData(detail::kPartitionPart) ||
        Block >= rMesh.CellDataNumBlocks(detail::kPartitionPart))
        return {};
    const NDArray& a = rMesh.CellData(detail::kPartitionPart, Block);
    if (detail::is_float_dtype(a.Dtype()) || a.Shape().size() != 1 ||
        a.Size() != rMesh.Cells(Block).NumCells())
        return {};
    const detail::Int64View view(a);
    return std::vector<std::int64_t>(view.Data(), view.Data() + a.Size());
}

/// How a 3D FE zone splits into one partition per part. A node belongs to the lowest
/// partition that uses it (so a ghost node always names an earlier partition), a node no cell
/// uses to the first. A partition lists the nodes it owns, then its ghost nodes, each in node
/// order. TecIO refuses a partition that owns no node: such a zone is not partitioned.
struct SzPartitions {
    std::vector<std::vector<std::size_t>> mCells;   // per partition, the block's cell rows
    std::vector<std::vector<std::int64_t>> mNodes;  // per partition, its zone-local nodes, sorted
    std::vector<std::vector<std::int64_t>> mOwn;    // the nodes it owns
    std::vector<std::vector<std::int64_t>> mGhost;  // and the ones it holds as ghosts
    std::vector<std::int32_t> mOwner;               // per zone-local node, its partition from 1

    /// The 1-based number of a node in a partition's list.
    std::int64_t Locate(std::size_t Partition, std::int64_t Node) const {
        const auto& own = mOwn[Partition];
        if (mOwner[static_cast<std::size_t>(Node)] == static_cast<std::int32_t>(Partition + 1))
            return static_cast<std::int64_t>(std::lower_bound(own.begin(), own.end(), Node) -
                                             own.begin()) +
                   1;
        const auto& ghost = mGhost[Partition];
        return static_cast<std::int64_t>(
                   own.size() +
                   static_cast<std::size_t>(std::lower_bound(ghost.begin(), ghost.end(), Node) -
                                            ghost.begin())) +
               1;
    }
};

/// The split of a zone's cells by `rParts`/`rLabels` (the sorted distinct parts), or nothing
/// when TecIO could not take it. `rLocal` is the zone-local node of each cell's `Width` slots.
bool szw_partition_plan(const std::vector<std::int64_t>& rParts,
                        const std::vector<std::int64_t>& rLabels, std::size_t NumNodes,
                        const std::vector<std::int64_t>& rLocal, std::size_t Width,
                        SzPartitions& rPlan) {
    const std::size_t count = rLabels.size();
    rPlan = SzPartitions();
    rPlan.mCells.resize(count);
    rPlan.mNodes.resize(count);
    rPlan.mOwn.resize(count);
    rPlan.mGhost.resize(count);
    for (std::size_t r = 0; r < rParts.size(); ++r)
        rPlan
            .mCells[static_cast<std::size_t>(
                std::lower_bound(rLabels.begin(), rLabels.end(), rParts[r]) - rLabels.begin())]
            .push_back(r);
    rPlan.mOwner.assign(NumNodes, 0);
    for (std::size_t p = 0; p < count; ++p) {
        for (const std::size_t r : rPlan.mCells[p])
            for (std::size_t j = 0; j < Width; ++j)
                rPlan.mNodes[p].push_back(rLocal[r * Width + j]);
        std::sort(rPlan.mNodes[p].begin(), rPlan.mNodes[p].end());
        rPlan.mNodes[p].erase(std::unique(rPlan.mNodes[p].begin(), rPlan.mNodes[p].end()),
                              rPlan.mNodes[p].end());
    }
    for (std::size_t p = count; p-- > 0;)
        for (const std::int64_t n : rPlan.mNodes[p])
            rPlan.mOwner[static_cast<std::size_t>(n)] = static_cast<std::int32_t>(p + 1);
    for (std::size_t n = 0; n < NumNodes; ++n)
        if (rPlan.mOwner[n] == 0) {
            rPlan.mOwner[n] = 1;
            rPlan.mNodes[0].push_back(static_cast<std::int64_t>(n));
        }
    std::sort(rPlan.mNodes[0].begin(), rPlan.mNodes[0].end());
    for (std::size_t p = 0; p < count; ++p) {
        for (const std::int64_t n : rPlan.mNodes[p])
            (rPlan.mOwner[static_cast<std::size_t>(n)] == static_cast<std::int32_t>(p + 1)
                 ? rPlan.mOwn[p]
                 : rPlan.mGhost[p])
                .push_back(n);
        if (rPlan.mOwn[p].empty())
            return false;
    }
    return true;
}

class SzWriter {
public:
    explicit SzWriter(std::string Path) : mPath(std::move(Path)) {}
    ~SzWriter() { Close(); }
    SzWriter(const SzWriter&) = delete;
    SzWriter& operator=(const SzWriter&) = delete;

    void AddStep(const Mesh& rMesh, bool Unsteady, double Time) {
        const TecplotWritePlan plan = tecplot_write_plan(rMesh);
        std::vector<std::size_t> usable;
        for (const std::size_t block : plan.mBlocks) {
            if (szw_zone_code(meshio_to_tecplot(rMesh.Cells(block).Type())) != 0)
                usable.push_back(block);
            else
                log::warn(
                    "Tecplot .szplt: skipping '{}' cells (TecIO 2018.3 refuses polygon and "
                    "polyhedral zones in SZL files)",
                    rMesh.Cells(block).Type());
        }
        if (usable.empty())
            szw_fail("no cell type SZL can hold in the mesh");
        std::string signature = std::to_string(rMesh.NumPoints()) + "|";
        for (const std::string& v : plan.mVariables)
            signature += v + ",";
        std::vector<std::vector<std::int64_t>> conns;
        for (const std::size_t block : usable) {
            const auto cb = rMesh.Cells(block);
            signature += "|" + cb.Type() + ":" + std::to_string(cb.NumCells());
            const detail::Int64View conn(cb.Conn());
            conns.emplace_back(conn.Data(), conn.Data() + cb.NumCells() * cb.NodesPerCell());
        }
        // The first plan column of each coordinate is the step's point array.
        const std::size_t ncoord = rMesh.PointDim() == 3 ? 3 : 2;
        std::vector<std::vector<double>> coords(
            plan.mShared.begin(), plan.mShared.begin() + static_cast<std::ptrdiff_t>(ncoord));
        if (!mOpen) {
            mSignature = signature;
            mFirstCoords = coords;
            mFirstConns = conns;
            Open(plan.mVariables);
        } else if (signature != mSignature) {
            szw_fail("series: step " + std::to_string(mSteps) +
                     "'s points, cells or variables differ from the first step's; write one "
                     "file per step");
        } else if (mSteps > 0 && (coords != mFirstCoords || conns != mFirstConns)) {
            szw_fail("series: step " + std::to_string(mSteps) +
                     "'s coordinates or connectivity differ from the first step's, which the "
                     "later steps share; write one file per step");
        }
        const std::size_t nvar = plan.mVariables.size();
        const std::size_t num_shared = plan.mNumShared;
        const std::size_t num_points = rMesh.NumPoints();
        const bool compact = usable.size() > 1;
        for (std::size_t bi = 0; bi < usable.size(); ++bi) {
            const std::size_t block = usable[bi];
            const auto cb = rMesh.Cells(block);
            const int ztype = szw_zone_code(meshio_to_tecplot(cb.Type()));
            const std::size_t k = cb.NodesPerCell();
            // The points this zone holds: all of them for a lone block, else the ones its
            // cells use (TecIO shares variables only together with the connectivity).
            std::vector<std::int64_t> used;
            std::vector<std::int64_t> local = conns[bi];
            if (compact) {
                used = conns[bi];
                std::sort(used.begin(), used.end());
                used.erase(std::unique(used.begin(), used.end()), used.end());
                for (std::int64_t& n : local)
                    n = std::lower_bound(used.begin(), used.end(), n) - used.begin();
            } else {
                used.resize(num_points);
                for (std::size_t i = 0; i < num_points; ++i)
                    used[i] = static_cast<std::int64_t>(i);
            }
            std::vector<std::size_t> present;
            for (std::size_t j = 0; j < plan.mCellVars.size(); ++j)
                if (block < rMesh.CellDataNumBlocks(plan.mCellVars[j].mKey))
                    present.push_back(j);
            std::vector<std::int32_t> share(nvar, 0), location(nvar, 0), passive(nvar, 0),
                types(plan.mVarTypes.begin(), plan.mVarTypes.end());
            for (std::size_t v = 0; v < num_shared; ++v)
                location[v] = 1;
            for (std::size_t j = 0; j < plan.mCellVars.size(); ++j)
                if (std::find(present.begin(), present.end(), j) == present.end())
                    passive[num_shared + j] = 1;
            SzPartitions partitions;
            bool partitioned = false;
            if (!Unsteady && (ztype == 4 || ztype == 5)) {
                std::vector<std::int64_t> labels = szw_parts(rMesh, block);
                std::sort(labels.begin(), labels.end());
                labels.erase(std::unique(labels.begin(), labels.end()), labels.end());
                if (labels.size() > 1) {
                    partitioned = szw_partition_plan(szw_parts(rMesh, block), labels, used.size(),
                                                     local, k, partitions);
                    if (!partitioned)
                        log::warn(
                            "Tecplot .szplt: a part owns no node of its own, which TecIO "
                            "cannot partition; the zone is written whole");
                }
            }
            const std::int32_t conn_share =
                mSteps > 0 && mFirstStepZone.count(bi) ? mFirstStepZone.at(bi) : 0;
            if (conn_share != 0)
                for (std::size_t v = 0; v < ncoord; ++v)
                    share[v] = conn_share;
            std::int32_t zone = 0;
            szw_check(
                tecZoneCreateFE(mHandle, tecplot_zone_title(rMesh, plan.mBases, block).c_str(),
                                ztype, static_cast<int64_t>(used.size()),
                                static_cast<int64_t>(cb.NumCells()), types.data(), share.data(),
                                location.data(), passive.data(), conn_share, 0, 0, &zone),
                "tecZoneCreateFE");
            if (mSteps == 0)
                mFirstStepZone[bi] = zone;
            if (Unsteady)
                szw_check(tecZoneSetUnsteadyOptions(mHandle, zone, Time, 1),
                          "tecZoneSetUnsteadyOptions");
            auto write_values = [&](std::size_t Var, const std::vector<double>& rValues,
                                    std::int32_t Partition = 0) {
                szw_write_values(mHandle, zone, static_cast<std::int32_t>(Var + 1), Partition,
                                 types[Var], rValues);
            };
            // The block's cell-centred columns, and its cells' nodes in TecIO's order.
            std::vector<std::pair<std::size_t, std::vector<double>>> cell_columns;
            for (const std::size_t j : present) {
                const auto& cv = plan.mCellVars[j];
                const NDArray& vv = rMesh.CellData(cv.mKey, block);
                const detail::DoubleView values(vv);
                std::vector<double> col(vv.Shape()[0]);
                for (std::size_t r = 0; r < col.size(); ++r)
                    col[r] = values[r * cv.mNumComp + cv.mComp];
                cell_columns.emplace_back(num_shared + j, std::move(col));
            }
            const std::vector<int>& order = tecplot_order(cb.Type());
            auto cell_nodes = [&](std::size_t Row, std::size_t Slot) {
                std::size_t src = static_cast<std::size_t>(order[Slot]);
                if (src >= k)
                    src = k - 1;
                return local[Row * k + src];
            };

            if (partitioned) {
                WritePartitions(zone, partitions, num_shared, plan.mShared, used, types,
                                cell_columns, order.size(), cell_nodes);
                continue;
            }

            for (std::size_t v = 0; v < num_shared; ++v) {
                if (share[v] != 0)
                    continue;
                std::vector<double> col(used.size());
                for (std::size_t i = 0; i < used.size(); ++i)
                    col[i] = plan.mShared[v][static_cast<std::size_t>(used[i])];
                write_values(v, col);
            }
            for (const auto& [var, col] : cell_columns)
                write_values(var, col);
            if (conn_share == 0) {
                std::vector<std::int32_t> nodes;
                for (std::size_t r = 0; r < cb.NumCells(); ++r)
                    for (std::size_t slot = 0; slot < order.size(); ++slot)
                        nodes.push_back(static_cast<std::int32_t>(cell_nodes(r, slot) + 1));
                szw_check(tecZoneNodeMapWrite32(mHandle, zone, 0, 1,
                                                static_cast<int64_t>(nodes.size()), nodes.data()),
                          "tecZoneNodeMapWrite32");
            }
        }
        ++mSteps;
    }

    /// A 3D FE zone written as one partition per part (see `SzPartitions`).
    template <class TCellNodes>
    void WritePartitions(
        std::int32_t Zone, const SzPartitions& rPlan, std::size_t NumShared,
        const std::vector<std::vector<double>>& rShared, const std::vector<std::int64_t>& rUsed,
        const std::vector<std::int32_t>& rTypes,
        const std::vector<std::pair<std::size_t, std::vector<double>>>& rCellColumns,
        std::size_t Slots, const TCellNodes& rCellNodes) {
        const std::size_t count = rPlan.mCells.size();
        for (std::size_t p = 0; p < count; ++p) {
            std::vector<std::int64_t> ghost_local, neighbor_node;
            std::vector<std::int32_t> neighbor;
            for (std::size_t g = 0; g < rPlan.mGhost[p].size(); ++g) {
                const std::int64_t node = rPlan.mGhost[p][g];
                const std::int32_t o = rPlan.mOwner[static_cast<std::size_t>(node)];
                ghost_local.push_back(static_cast<std::int64_t>(rPlan.mOwn[p].size() + g + 1));
                neighbor.push_back(o);
                neighbor_node.push_back(rPlan.Locate(static_cast<std::size_t>(o - 1), node));
            }
            szw_check(tecFEPartitionCreate64(mHandle, Zone, static_cast<std::int32_t>(p + 1),
                                             static_cast<int64_t>(rPlan.mNodes[p].size()),
                                             static_cast<int64_t>(rPlan.mCells[p].size()),
                                             static_cast<int64_t>(ghost_local.size()),
                                             ghost_local.empty() ? nullptr : ghost_local.data(),
                                             neighbor.empty() ? nullptr : neighbor.data(),
                                             neighbor_node.empty() ? nullptr : neighbor_node.data(),
                                             0, nullptr),
                      "tecFEPartitionCreate64");
        }
        for (std::size_t p = 0; p < count; ++p) {
            const auto partition = static_cast<std::int32_t>(p + 1);
            std::vector<std::int64_t> listed = rPlan.mOwn[p];
            listed.insert(listed.end(), rPlan.mGhost[p].begin(), rPlan.mGhost[p].end());
            for (std::size_t v = 0; v < NumShared; ++v) {
                std::vector<double> col(listed.size());
                for (std::size_t i = 0; i < col.size(); ++i)
                    col[i] = rShared[v][static_cast<std::size_t>(
                        rUsed[static_cast<std::size_t>(listed[i])])];
                szw_write_values(mHandle, Zone, static_cast<std::int32_t>(v + 1), partition,
                                 rTypes[v], col);
            }
            for (const auto& [var, column] : rCellColumns) {
                std::vector<double> col;
                col.reserve(rPlan.mCells[p].size());
                for (const std::size_t r : rPlan.mCells[p])
                    col.push_back(column[r]);
                szw_write_values(mHandle, Zone, static_cast<std::int32_t>(var + 1), partition,
                                 rTypes[var], col);
            }
            std::vector<std::int32_t> map;
            for (const std::size_t r : rPlan.mCells[p])
                for (std::size_t slot = 0; slot < Slots; ++slot)
                    map.push_back(static_cast<std::int32_t>(rPlan.Locate(p, rCellNodes(r, slot))));
            szw_check(tecZoneNodeMapWrite32(mHandle, Zone, partition, 1,
                                            static_cast<int64_t>(map.size()), map.data()),
                      "tecZoneNodeMapWrite32");
        }
    }

    std::size_t NumSteps() const { return mSteps; }

    void Close() {
        if (mHandle != nullptr) {
            void* h = mHandle;
            mHandle = nullptr;
            tecFileWriterClose(&h);
        }
    }

private:
    void Open(const std::vector<std::string>& rVariables) {
        std::string names;
        for (std::size_t v = 0; v < rVariables.size(); ++v) {
            std::string name = rVariables[v];
            std::replace(name.begin(), name.end(), ',', '_');
            names += (v ? "," : "") + name;
        }
        szw_check(
            tecFileWriterOpen(mPath.c_str(), "meshio++", names.c_str(), 1, 0, 2, nullptr, &mHandle),
            "tecFileWriterOpen");
        mOpen = true;
    }

    std::string mPath;
    void* mHandle = nullptr;
    bool mOpen = false;
    std::string mSignature;
    std::vector<std::vector<double>> mFirstCoords;
    std::vector<std::vector<std::int64_t>> mFirstConns;
    std::size_t mSteps = 0;
    std::map<std::size_t, std::int32_t> mFirstStepZone;
};

}  // namespace

void write_szplt(const std::string& rPath, const Mesh& rMesh) {
    detail::LibraryLock lock;
    SzWriter writer(rPath);
    writer.AddStep(rMesh, false, 0.0);
    writer.Close();
}

struct SzpltSeriesWriter::Impl {
    std::unique_ptr<SzWriter> mWriter;
};

SzpltSeriesWriter::SzpltSeriesWriter(const std::string& rPath) : mpImpl(std::make_unique<Impl>()) {
    mpImpl->mWriter = std::make_unique<SzWriter>(rPath);
}

SzpltSeriesWriter::~SzpltSeriesWriter() {
    if (mpImpl) {
        detail::LibraryLock lock;
        mpImpl.reset();
    }
}

SzpltSeriesWriter::SzpltSeriesWriter(SzpltSeriesWriter&&) noexcept = default;
SzpltSeriesWriter& SzpltSeriesWriter::operator=(SzpltSeriesWriter&&) noexcept = default;

void SzpltSeriesWriter::Write(double Time, const Mesh& rMesh) {
    if (!mpImpl)
        szw_fail("series: the writer was moved from");
    detail::LibraryLock lock;
    mpImpl->mWriter->AddStep(rMesh, true, Time);
}

std::size_t SzpltSeriesWriter::NumSteps() const noexcept {
    return mpImpl ? mpImpl->mWriter->NumSteps() : 0;
}

void SzpltSeriesWriter::Finalize() {
    if (!mpImpl)
        return;
    detail::LibraryLock lock;
    mpImpl->mWriter->Close();
}
#endif  // MESHIOPLUSPLUS_HAS_TECIO

struct TecplotSeriesWriter::Impl {
    std::string mPath;
    std::size_t mSteps = 0;
    std::size_t mZones = 0;
    std::string mVariables;  ///< the first step's `VARIABLES = ...` line
    bool mClosed = false;
};

TecplotSeriesWriter::TecplotSeriesWriter(const std::string& rPath)
    : mpImpl(std::make_unique<Impl>()) {
    std::string lower = rPath;
    std::transform(lower.begin(), lower.end(), lower.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    if (lower.size() >= 4 && lower.compare(lower.size() - 4, 4, ".plt") == 0)
        throw WriteError("Tecplot series: only the ASCII layout is written (not a .plt path)");
    mpImpl->mPath = rPath;
    auto f = detail::make_classic_ofstream(rPath, std::ios::binary);
    if (!f)
        throw WriteError("Could not open file for writing: " + rPath);
}

TecplotSeriesWriter::~TecplotSeriesWriter() = default;
TecplotSeriesWriter::TecplotSeriesWriter(TecplotSeriesWriter&&) noexcept = default;
TecplotSeriesWriter& TecplotSeriesWriter::operator=(TecplotSeriesWriter&&) noexcept = default;

void TecplotSeriesWriter::Write(double Time, const Mesh& rMesh) {
    if (!mpImpl)
        throw WriteError("Tecplot series: the writer was moved from");
    Impl& s = *mpImpl;
    if (s.mClosed)
        throw WriteError("Tecplot series: the writer is finalized");
    struct Scope {
        explicit Scope(const double* pTime) { tecplot_series_time = pTime; }
        ~Scope() { tecplot_series_time = nullptr; }
    } scope(&Time);
    // Every step is written as a file of its own; its zones (each carrying the step's solution
    // time and strand 1) are taken from it and appended to the series file.
    const std::string scratch = s.mPath + ".step.tmp";
    write_tecplot(scratch, rMesh);
    std::string text;
    {
        auto in = detail::make_classic_ifstream(scratch, std::ios::binary);
        text.assign(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
    }
    (void)std::remove(scratch.c_str());
    const std::size_t first_zone = text.find("\nZONE ");
    if (first_zone == std::string::npos)
        throw WriteError("Tecplot series: a step wrote no zone");
    const std::string header = text.substr(0, first_zone + 1);
    std::string zones = text.substr(first_zone + 1);
    const std::size_t var_at = header.find("VARIABLES = ");
    const std::string variables = var_at == std::string::npos
                                      ? std::string()
                                      : header.substr(var_at, header.find('\n', var_at) - var_at);
    if (s.mSteps > 0 && variables != s.mVariables)
        throw WriteError("Tecplot series: step " + std::to_string(s.mSteps) +
                         "'s variables differ from the first step's");
    // A later zone of the step shares its variables with the step's first zone: point that at
    // the first zone's number in the combined file.
    const std::string share = "VARSHARELIST = ([";
    for (std::size_t at = zones.find(share); at != std::string::npos; at = zones.find(share, at)) {
        const std::size_t tail = zones.find("] = 1)", at);
        if (tail == std::string::npos)
            break;
        zones.replace(tail, 6, "] = " + std::to_string(s.mZones + 1) + ")");
        at = tail;
    }
    std::size_t count = 0;
    const std::string probe = "\n" + zones;
    for (std::size_t at = probe.find("\nZONE "); at != std::string::npos;
         at = probe.find("\nZONE ", at + 1))
        ++count;
    auto out = detail::make_classic_ofstream(s.mPath, std::ios::binary | std::ios::app);
    if (!out)
        throw WriteError("Could not open file for writing: " + s.mPath);
    if (s.mSteps == 0)
        out.write(header.data(), static_cast<std::streamsize>(header.size()));
    out.write(zones.data(), static_cast<std::streamsize>(zones.size()));
    if (s.mSteps == 0)
        s.mVariables = variables;
    s.mZones += count;
    ++s.mSteps;
}

std::size_t TecplotSeriesWriter::NumSteps() const noexcept {
    return mpImpl ? mpImpl->mSteps : 0;
}

void TecplotSeriesWriter::Finalize() {
    if (!mpImpl || mpImpl->mClosed)
        return;
    if (mpImpl->mSteps == 0)
        throw WriteError("Tecplot series: no step was written");
    mpImpl->mClosed = true;
}

}  // namespace meshioplusplus
