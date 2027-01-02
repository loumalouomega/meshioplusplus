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
#include <cctype>
#include <cmath>
#include <numbers>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <sstream>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/formats/abaqus.hpp"
#include "abaqus_face.hpp"
#include "meshioplusplus/detail/abaqus_types.hpp"
#include "meshioplusplus/detail/cell_index.hpp"
#include "meshioplusplus/region.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/detail/provenance.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/parallel.hpp"
#include "meshioplusplus/types.hpp"
#include "meshioplusplus/detail/fast_number.hpp"
#include "meshioplusplus/detail/parse_guard.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "../detail/flat_id_map.hpp"
#include "../detail/row_writer.hpp"
#include "../detail/short_number.hpp"
#include "../detail/typed_view.hpp"
#include "../detail/text_cursor.hpp"
#include "../detail/open_source.hpp"
#include "../detail/region_tree.hpp"
#include "../detail/text_utils.hpp"

namespace meshioplusplus {

namespace {

// The most characters Abaqus and CalculiX read of a number on a data line, and the most entries
// they read on one of `*ELEMENT`.
constexpr std::size_t kAbqNumberWidth = 20;
constexpr std::size_t kAbqEntriesPerLine = 16;

std::string abaqus_upper(const std::string& s) {
    return meshioplusplus::detail::TextUtils::Upper(s);
}
std::string_view abaqus_trim_view(std::string_view rS) {
    return meshioplusplus::detail::TextUtils::TrimView(
        rS, meshioplusplus::detail::TextUtils::kClassicSpace);
}
std::string abaqus_trim(std::string_view rS) {
    return std::string(abaqus_trim_view(rS));
}
void split_into(std::string_view rS, char sep, std::vector<std::string_view>& rOut) {
    rOut.clear();
    std::size_t first = 0;
    while (first < rS.size()) {
        const auto last = rS.find(sep, first);
        rOut.push_back(abaqus_trim_view(
            rS.substr(first, last == std::string_view::npos ? last : last - first)));
        if (last == std::string_view::npos)
            break;
        first = last + 1;
    }
}
std::vector<std::string_view> split(std::string_view rS, char sep) {
    std::vector<std::string_view> out;
    split_into(rS, sep, out);
    return out;
}

// --- parameter parsing --------------------------------------------------------

// A name in double quotes, which may then hold blanks, commas and `=`.
std::string_view abq_unquote(std::string_view Name) {
    return Name.size() >= 2 && Name.front() == '"' && Name.back() == '"'
               ? Name.substr(1, Name.size() - 2)
               : Name;
}

// The trimmed words between the commas that stand outside quotes.
void abq_split_quoted(std::string_view Line, std::vector<std::string_view>& rOut) {
    rOut.clear();
    bool quoted = false;
    std::size_t first = 0;
    for (std::size_t k = 0; k <= Line.size(); ++k) {
        if (k < Line.size() && Line[k] == '"')
            quoted = !quoted;
        if (k == Line.size() || (Line[k] == ',' && !quoted)) {
            rOut.push_back(abaqus_trim_view(Line.substr(first, k - first)));
            first = k + 1;
        }
    }
}

// A set's or surface's name as the writer gives it: in quotes when it holds what would end it or
// starts as a number does.
std::string abq_label(const std::string& rName) {
    if (!rName.empty() && !std::isdigit(static_cast<unsigned char>(rName.front())) &&
        rName.find_first_of(" ,=\t") == std::string::npos)
        return rName;
    return '"' + rName + '"';
}

// The comma-separated `KEY` / `KEY=VALUE` parameters on a `*KEYWORD` line, keys
// upper-cased (the Python reference's `get_param_map`). A bare key maps to an
// empty value, which is how `GENERATE` is detected.
//
// The leading `*` on the keyword token is deliberately **kept**, exactly as the
// Python reference does: `*ELSET, ELSET=solid` would otherwise put the bare
// keyword and the real parameter under the same key, and the first one in wins.
std::unordered_map<std::string, std::string> abq_param_map(std::string_view rLine) {
    std::unordered_map<std::string, std::string> out;
    std::vector<std::string_view> words;
    abq_split_quoted(rLine, words);
    for (const auto word : words) {
        const std::size_t eq = word.find('=');
        if (eq == std::string::npos)
            out.insert_or_assign(abaqus_upper(abaqus_trim(word)), std::string());
        else
            out.insert_or_assign(abaqus_upper(abaqus_trim(word.substr(0, eq))),
                                 std::string(abq_unquote(abaqus_trim_view(word.substr(eq + 1)))));
    }
    return out;
}

/// A parameter's value, or an empty string when it is absent or bare.
std::string abq_param(const std::unordered_map<std::string, std::string>& rParams,
                      const std::string& rKey) {
    auto it = rParams.find(rKey);
    return it == rParams.end() ? std::string() : it->second;
}

// --- side-set face identifiers ------------------------------------------------

// --- reader state -------------------------------------------------------------

/// One `*ELEMENT` block being accumulated.
struct AbqBlock {
    std::string mType;  // meshio type
    std::size_t mNodesPerCell = 0;
    std::vector<std::int64_t> mConn;        // row-major, 0-based point indices
    std::vector<std::int64_t> mElementIds;  // the file's element ids, in row order
};

/// An `*NSET`/`*ELSET` as written: its ids and the set names (or, in an assembly,
/// `<instance>.<id or set>`) it references.
struct AbqRawSet {
    std::string mName;
    bool mNode = false;
    std::string mInstance;  ///< The `INSTANCE=` parameter of an assembly-level set.
    std::vector<std::int64_t> mIds;
    std::vector<std::string> mRefs;
    std::string mElset;  ///< `*NSET, ELSET=`: the nodes of that set's elements.
};

// Abaqus resolves duplicate IDs to their last definition.
using AbqIdMap = detail::FlatIdMap<std::int64_t, false>;

/// Everything one `.inp` file (and everything it `*INCLUDE`s) contributes.
struct AbqFile {
    std::vector<std::array<double, 3>> mPoints;
    std::size_t mFirstPointDim = 0;
    AbqIdMap mPointIds;  // file id -> point index
    std::vector<AbqBlock> mBlocks;
    // Sets stay unresolved until everything is known: one may reference another declared
    // later, and a set of an assembly names an instance's nodes, elements or sets.
    std::vector<AbqRawSet> mRawSets;
    // (name, [(element id or elset name, face identifier)])
    std::vector<std::pair<std::string, std::vector<std::pair<std::string, std::string>>>> mSurfaces;
    // The body of a part, instance or assembly (roadmap 8.5).
    bool mScoped = false;
    // Set by the flat read on a `*PART`, `*ASSEMBLY` or `*INSTANCE`: the file is re-read
    // by `abq_read_assembly`.
    bool mHasParts = false;
};

void abq_read_file(const std::string& rPath, AbqFile& rOut, int Depth);

/// The data lines following a keyword, up to the next one; `**` comments may stand between them.
std::vector<std::string_view> abq_data_lines(const std::vector<std::string_view>& rLines,
                                             std::size_t& rI) {
    std::vector<std::string_view> out;
    while (rI < rLines.size() &&
           (rLines[rI].empty() || rLines[rI][0] != '*' || rLines[rI].starts_with("**"))) {
        const auto row = abaqus_trim_view(rLines[rI]);
        ++rI;
        if (!row.empty() && !row.starts_with("**"))
            out.push_back(row);
    }
    return out;
}

/**
 * @brief Read a `*NSET` / `*ELSET` body: numeric ids and/or referenced set names.
 *
 * `GENERATE` turns a `first, last, step` triple into the explicit range, which
 * is what Abaqus means by it.
 */
void abq_read_set(const std::vector<std::string_view>& rRows, bool Generate,
                  std::vector<std::int64_t>& rIds, std::vector<std::string>& rNames) {
    std::vector<std::string_view> words;
    for (const auto row : rRows) {
        abq_split_quoted(row, words);
        for (const auto tok : words) {
            if (tok.empty())
                continue;
            const bool numeric =
                std::isdigit(static_cast<unsigned char>(tok[0])) || tok[0] == '-' || tok[0] == '+';
            if (numeric)
                rIds.push_back(detail::strtoll_token(tok));
            else
                rNames.emplace_back(abq_unquote(tok));
        }
    }
    if (Generate) {
        if (rIds.size() < 3)
            throw ReadError("Abaqus: GENERATE needs first, last, step");
        const std::int64_t first = rIds[0], last = rIds[1];
        const std::int64_t step = rIds[2] == 0 ? 1 : rIds[2];
        // Size the range in unsigned 64-bit arithmetic: `v += step` past
        // INT64_MAX is undefined, and a range of 10^18 ids is a malformed
        // file, not a set to build.
        const auto ufirst = static_cast<std::uint64_t>(first);
        const auto ulast = static_cast<std::uint64_t>(last);
        const std::uint64_t ustep = step > 0 ? static_cast<std::uint64_t>(step)
                                             : static_cast<std::uint64_t>(-(step + 1)) + 1;
        std::uint64_t count = 0;
        if (step > 0 && last >= first)
            count = (ulast - ufirst) / ustep + 1;
        else if (step < 0 && last <= first)
            count = (ufirst - ulast) / ustep + 1;
        if (count > (std::uint64_t{1} << 27))
            throw ReadError("Abaqus: GENERATE range of more than 2^27 ids");
        std::vector<std::int64_t> gen(static_cast<std::size_t>(count));
        for (std::size_t k = 0; k < gen.size(); ++k)  // modular, then two's complement
            gen[k] = static_cast<std::int64_t>(ufirst + static_cast<std::uint64_t>(step) * k);
        rIds = std::move(gen);
    }
}

void abq_read_lines(const std::vector<std::string_view>& rLines, const std::string& rPath,
                    AbqFile& rOut, int Depth) {
    std::size_t i = 0;
    while (i < rLines.size()) {
        const std::string_view line = rLines[i];
        if (line.starts_with("**")) {  // comment
            ++i;
            continue;
        }
        const auto head = split(line, ',');
        if (head.empty()) {  // a line of nothing but separators' whitespace
            ++i;
            continue;
        }
        std::string kw = abaqus_upper(abaqus_trim(head[0]));
        if (!kw.empty() && kw[0] == '*')
            kw = kw.substr(1);
        const std::unordered_map<std::string, std::string> params = abq_param_map(line);
        if (!rOut.mScoped && (kw == "PART" || kw == "ASSEMBLY" || kw == "INSTANCE")) {
            rOut.mHasParts = true;  // re-read part by part (abq_read_assembly)
            return;
        }

        if (kw == "NODE") {
            ++i;
            const std::string system = abaqus_upper(abq_param(params, "SYSTEM"));
            if (!system.empty() && system != "R" && system != "C")
                throw ReadError("Abaqus: *NODE, SYSTEM=" + system + " is not read, only R and C");
            const std::string nset = abq_param(params, "NSET");
            std::vector<std::int64_t> ids;
            std::vector<std::string_view> tok;
            for (const auto row : abq_data_lines(rLines, i)) {
                split_into(row, ',', tok);
                detail::need_tokens(tok, 1, "Abaqus");
                const std::int64_t id = detail::strtoll_token(tok[0]);
                rOut.mPointIds.Push(id, static_cast<std::int64_t>(rOut.mPoints.size()));
                std::array<double, 3> c{0.0, 0.0, 0.0};
                std::size_t dim = 0;
                for (std::size_t k = 1; k < tok.size(); ++k)
                    if (!tok[k].empty()) {
                        const double val = detail::parse_double_prefix(tok[k]);
                        if (dim < 3)
                            c[dim] = val;
                        ++dim;
                    }
                if (system == "C") {  // R, theta in degrees, Z
                    const double radius = c[0], theta = c[1] * std::numbers::pi / 180.0;
                    c[0] = radius * std::cos(theta);
                    c[1] = radius * std::sin(theta);
                }
                if (rOut.mPoints.empty())
                    rOut.mFirstPointDim = dim;
                rOut.mPoints.push_back(c);
                if (!nset.empty())
                    ids.push_back(id);
            }
            if (!nset.empty())
                rOut.mRawSets.push_back({nset, true, {}, std::move(ids), {}, {}});
        } else if (kw == "SYSTEM") {
            ++i;
            if (!abq_data_lines(rLines, i).empty())
                throw ReadError("Abaqus: nodes in the local axes of a *SYSTEM are not read");
        } else if (kw == "ELEMENT") {
            const std::string etype = abq_param(params, "TYPE");
            if (etype.empty())
                throw ReadError("Abaqus ELEMENT without TYPE");
            const std::string mtype = detail::abaqus_named_cell_type(abaqus_upper(etype));
            if (mtype.empty())
                throw ReadError("Abaqus element type not supported: " + etype);
            const int n = num_nodes_per_cell().count(mtype) ? num_nodes_per_cell().at(mtype) : 0;
            if (n == 0)
                throw ReadError("Abaqus: unknown node count for " + mtype);

            ++i;
            std::vector<std::int64_t> vals;
            std::vector<std::string_view> tok;
            for (const auto row : abq_data_lines(rLines, i)) {
                split_into(row, ',', tok);
                for (const auto t : tok)
                    if (!t.empty())
                        vals.push_back(detail::strtoll_token(t));
            }

            const std::size_t stride = static_cast<std::size_t>(n) + 1;
            if (vals.size() % stride != 0)
                throw ReadError("Abaqus: bad element data");
            AbqBlock block;
            block.mType = mtype;
            block.mNodesPerCell = static_cast<std::size_t>(n);
            const std::size_t ncells = vals.size() / stride;
            block.mConn.reserve(ncells * static_cast<std::size_t>(n));
            block.mElementIds.reserve(ncells);
            for (std::size_t r = 0; r < ncells; ++r) {
                block.mElementIds.push_back(vals[r * stride]);
                for (int j = 0; j < n; ++j) {
                    const std::int64_t node = vals[r * stride + 1 + static_cast<std::size_t>(j)];
                    const std::int64_t* pit = rOut.mPointIds.Find(node);
                    if (pit == nullptr)
                        throw ReadError("Abaqus: unknown node id");
                    block.mConn.push_back(*pit);
                }
            }
            // `*ELEMENT, ELSET=name` declares a set covering exactly this block.
            const std::string elset = abq_param(params, "ELSET");
            if (!elset.empty())
                rOut.mRawSets.push_back({elset, false, {}, block.mElementIds, {}, {}});
            rOut.mBlocks.push_back(std::move(block));
        } else if (kw == "NSET" || kw == "ELSET") {
            const bool is_node = (kw == "NSET");
            const std::string name = abq_param(params, is_node ? "NSET" : "ELSET");
            if (name.empty())
                throw ReadError("Abaqus " + kw + " without a name");
            ++i;
            const auto rows = abq_data_lines(rLines, i);
            std::vector<std::int64_t> ids;
            std::vector<std::string> refs;
            abq_read_set(rows, params.count("GENERATE") > 0, ids, refs);
            rOut.mRawSets.push_back({name, is_node, abq_param(params, "INSTANCE"), std::move(ids),
                                     std::move(refs),
                                     is_node ? abq_param(params, "ELSET") : std::string()});
        } else if (kw == "SURFACE") {
            // `*SURFACE, NAME=..., TYPE=ELEMENT`: each data row is
            // `<element id | elset name>, <face identifier>`.
            const std::string name = abq_param(params, "NAME");
            const std::string type = abaqus_upper(abq_param(params, "TYPE"));
            ++i;
            const auto rows = abq_data_lines(rLines, i);
            if (name.empty() || (!type.empty() && type != "ELEMENT"))
                continue;  // node-based surfaces have no facets: skip, don't fail
            std::vector<std::pair<std::string, std::string>> members;
            std::vector<std::string_view> tok;
            for (const auto row : rows) {
                abq_split_quoted(row, tok);
                if (tok.size() < 2 || tok[0].empty() || tok[1].empty())
                    continue;
                members.emplace_back(abq_unquote(tok[0]), abaqus_upper(std::string(tok[1])));
            }
            rOut.mSurfaces.emplace_back(name, std::move(members));
        } else if (kw == "INCLUDE") {
            if (Depth > 8)
                throw ReadError("Abaqus: *INCLUDE nested too deeply");
            const std::size_t eq = line.rfind('=');
            if (eq == std::string::npos)
                throw ReadError("Abaqus: *INCLUDE without INPUT=");
            std::string inc = abaqus_trim(line.substr(eq + 1));
            std::filesystem::path p(inc);
            if (!std::filesystem::exists(p))
                p = std::filesystem::path(rPath).parent_path() / inc;
            abq_read_file(p.string(), rOut, Depth + 1);
            if (rOut.mHasParts)
                return;
            ++i;
        } else {
            // There are far too many Abaqus keywords to enumerate; skip the
            // keyword line and its data lines.
            ++i;
            abq_data_lines(rLines, i);
        }
    }
}

void abq_read_file(const std::string& rPath, AbqFile& rOut, int Depth) {
    const detail::FileSource source = detail::open_source(rPath, "Could not open file: " + rPath);
    auto lines = detail::split_lines(source.View());
    for (auto& l : lines) {
        if (!l.empty() && l.back() == '\r')
            l.remove_suffix(1);
    }
    abq_read_lines(lines, rPath, rOut, Depth);
}

// --- parts, assembly and instances (roadmap 8.5) -------------------------------
//
// A file with `*PART`s is a set of templates placed by the `*INSTANCE`s of its
// `*ASSEMBLY`: each instance copies its part's nodes (moved by the instance's translation,
// then its rotation) and elements. Node, element and set names are local to a part; an
// assembly-level set reaches an instance's through `INSTANCE=` or `<instance>.<id or set>`.
// Regions are `/` paths (detail/region_tree.hpp): `<assembly>/<instance>` holds the
// instance's cells, `<assembly>/<instance>/<set>` a part set, `<assembly>/<set>` an
// assembly set. The Python twin is `abaqus/_abaqus_assembly.py`.

/// Every line of @p rPath with its `*INCLUDE`s spliced in, carriage returns dropped.
void abq_expand_lines(const std::string& rPath, std::vector<std::string>& rOut, int Depth) {
    const detail::FileSource source = detail::open_source(rPath, "Could not open file: " + rPath);
    for (std::string_view l : detail::split_lines(source.View())) {
        if (!l.empty() && l.back() == '\r')
            l.remove_suffix(1);
        if (l.size() > 1 && l[0] == '*' && l[1] != '*') {
            const auto head = split(l, ',');
            if (!head.empty() && abaqus_upper(abaqus_trim(head[0])) == "*INCLUDE") {
                if (Depth > 8)
                    throw ReadError("Abaqus: *INCLUDE nested too deeply");
                const std::size_t eq = l.rfind('=');
                if (eq == std::string::npos)
                    throw ReadError("Abaqus: *INCLUDE without INPUT=");
                const std::string inc = abaqus_trim(l.substr(eq + 1));
                std::filesystem::path p(inc);
                if (!std::filesystem::exists(p))
                    p = std::filesystem::path(rPath).parent_path() / inc;
                abq_expand_lines(p.string(), rOut, Depth + 1);
                continue;
            }
        }
        rOut.emplace_back(l);
    }
}

/// A keyword line's keyword, upper-cased and without its `*` (empty for a data line).
std::string abq_keyword(std::string_view rLine) {
    if (rLine.size() < 2 || rLine[0] != '*' || rLine[1] == '*')
        return {};
    const auto head = split(rLine, ',');
    std::string kw = head.empty() ? std::string() : abaqus_upper(abaqus_trim(head[0]));
    return kw.empty() ? kw : kw.substr(1);
}

struct AbqInstanceDef {
    std::string mName;
    std::string mPart;
    std::string mAssembly;
    std::vector<std::string_view> mHeader;  ///< Data lines before the first keyword.
    std::vector<std::string_view> mBody;    ///< From the first keyword on.
};

/// The instance's placement, `x' = R x + c` (identity unless it has a transform).
struct AbqPlacement {
    std::array<double, 9> mR{1, 0, 0, 0, 1, 0, 0, 0, 1};
    std::array<double, 3> mC{0, 0, 0};
    bool mMoved = false;
};

AbqPlacement abq_placement(const AbqInstanceDef& rInst) {
    AbqPlacement out;
    std::vector<std::vector<double>> rows;
    for (const std::string_view line : rInst.mHeader) {
        std::vector<double> v;
        for (const auto tok : split(line, ','))
            if (!tok.empty())
                v.push_back(detail::parse_double(std::string(tok)));
        if (!v.empty())
            rows.push_back(std::move(v));
    }
    if (rows.empty())
        return out;
    std::array<double, 3> t{0, 0, 0};
    for (std::size_t k = 0; k < 3 && k < rows[0].size(); ++k)
        t[k] = rows[0][k];
    out.mMoved = true;
    if (rows.size() < 2) {
        out.mC = t;
        return out;
    }
    const std::vector<double>& r = rows[1];
    if (r.size() < 7)
        throw ReadError("Abaqus: *INSTANCE '" + rInst.mName +
                        "' rotation needs 7 values (two axis points and an angle)");
    const double dx = r[3] - r[0], dy = r[4] - r[1], dz = r[5] - r[2];
    const double len = std::sqrt(dx * dx + dy * dy + dz * dz);
    if (!(len > 0.0))
        throw ReadError("Abaqus: *INSTANCE '" + rInst.mName + "' rotation axis has no length");
    const double kx = dx / len, ky = dy / len, kz = dz / len;
    const double theta = r[6] * std::numbers::pi / 180.0;  // math.pi in the Python twin
    const double c = std::cos(theta), s = std::sin(theta), one_c = 1.0 - c;
    out.mR = {c + kx * kx * one_c,      kx * ky * one_c - kz * s, kx * kz * one_c + ky * s,
              ky * kx * one_c + kz * s, c + ky * ky * one_c,      ky * kz * one_c - kx * s,
              kz * kx * one_c - ky * s, kz * ky * one_c + kx * s, c + kz * kz * one_c};
    // Translation first, then the rotation about the axis through a: x' = R (x + t - a) + a.
    const std::array<double, 3> a{r[0], r[1], r[2]};
    for (std::size_t i = 0; i < 3; ++i)
        out.mC[i] = out.mR[3 * i] * (t[0] - a[0]) + out.mR[3 * i + 1] * (t[1] - a[1]) +
                    out.mR[3 * i + 2] * (t[2] - a[2]) + a[i];
    return out;
}

/// A set by name in one scope: everything its definitions add up to.
struct AbqNamedSet {
    std::vector<const AbqRawSet*> mDefinitions;
    std::vector<std::int64_t> mMembers;  ///< Global indices, each once, in order.
    enum class State { Open, Resolving, Done } mState = State::Open;
};

/// A part, instance or assembly placed in the mesh, or a whole deck without parts: its file
/// ids to global indices, and its sets.
struct AbqScope {
    const AbqFile* mFile = nullptr;
    std::string mPath;  ///< Empty for a deck without parts.
    AbqIdMap mElem;
    std::vector<std::int64_t> mCells;  ///< Its global cells, in order.
    std::int64_t mPointBase = 0;       ///< Its first point's global index.
    std::unordered_map<std::string, AbqScope*> mInstances;   ///< The assembly's, by key.
    std::unordered_map<std::string, AbqNamedSet> mNodeSets;  ///< By upper-cased name.
    std::unordered_map<std::string, AbqNamedSet> mElemSets;

    void IndexSets() {
        for (const AbqRawSet& set : mFile->mRawSets)
            (set.mNode ? mNodeSets : mElemSets)[abaqus_upper(set.mName)].mDefinitions.push_back(
                &set);
    }
    std::string PathOf(const std::string& rName) const {
        return mPath.empty() ? rName : detail::join_region_path({mPath, rName}, 2);
    }
};

bool abq_is_number(std::string_view rTok) {
    return !rTok.empty() &&
           (std::isdigit(static_cast<unsigned char>(rTok[0])) || rTok[0] == '-' || rTok[0] == '+');
}

AbqScope& abq_instance(AbqScope& rScope, const std::string& rName) {
    const auto it = rScope.mInstances.find(abaqus_upper(rName));
    if (it == rScope.mInstances.end())
        throw ReadError("Abaqus: unknown instance '" + rName + "'");
    return *it->second;
}

/// Resolves the sets of a deck's scopes, once the mesh has its points and cells.
class AbqSetResolver {
public:
    AbqSetResolver(const Mesh& rMesh, const std::vector<std::int64_t>& rBases)
        : mrMesh(rMesh), mrBases(rBases) {}

    static bool Has(const AbqScope& rScope, const std::string& rElset) {
        return rScope.mElemSets.contains(abaqus_upper(rElset));
    }

    static void MapId(const AbqScope& rScope, bool Node, std::int64_t Id,
                      std::vector<std::int64_t>& rOut) {
        const std::int64_t* it = (Node ? rScope.mFile->mPointIds : rScope.mElem).Find(Id);
        if (it != nullptr)
            rOut.push_back(*it + (Node ? rScope.mPointBase : 0));
    }

    /// The members of every set of @p rScope named @p rName (in any case) as global
    /// indices: a later definition adds to an earlier one.
    const std::vector<std::int64_t>& Named(AbqScope& rScope, bool Node, const std::string& rName,
                                           int Depth = 0) {
        auto& sets = Node ? rScope.mNodeSets : rScope.mElemSets;
        const auto it = sets.find(abaqus_upper(rName));
        if (it == sets.end())
            throw ReadError(std::string("Abaqus: unknown ") + (Node ? "NSET" : "ELSET") + " '" +
                            rName + "'");
        AbqNamedSet& set = it->second;
        if (set.mState == AbqNamedSet::State::Done)
            return set.mMembers;
        if (set.mState == AbqNamedSet::State::Resolving || Depth > 32)
            throw ReadError("Abaqus: set '" + rName + "' references nest too deeply (a cycle?)");
        set.mState = AbqNamedSet::State::Resolving;
        for (const AbqRawSet* raw : set.mDefinitions)
            Collect(rScope, *raw, set.mMembers, Depth);
        DropRepeated(set.mMembers);
        set.mState = AbqNamedSet::State::Done;
        return set.mMembers;
    }

private:
    const Mesh& mrMesh;
    const std::vector<std::int64_t>& mrBases;

    static void DropRepeated(std::vector<std::int64_t>& rMembers) {
        if (std::adjacent_find(rMembers.begin(), rMembers.end(), std::greater_equal<>()) ==
            rMembers.end())
            return;  // ascending, as most sets are
        std::unordered_set<std::int64_t> seen;
        seen.reserve(rMembers.size());
        std::erase_if(rMembers, [&](std::int64_t g) { return !seen.insert(g).second; });
    }

    /// One definition's ids, then each set it references, then an element set's nodes.
    void Collect(AbqScope& rScope, const AbqRawSet& rSet, std::vector<std::int64_t>& rOut,
                 int Depth) {
        AbqScope& own = rSet.mInstance.empty() || rScope.mPath.empty()
                            ? rScope
                            : abq_instance(rScope, rSet.mInstance);
        for (const std::int64_t id : rSet.mIds)
            MapId(own, rSet.mNode, id, rOut);
        for (const std::string& ref : rSet.mRefs) {
            const std::size_t dot = ref.find('.');
            AbqScope* from = &own;
            std::string name = ref;
            if (dot != std::string::npos && rSet.mInstance.empty() && !rScope.mInstances.empty()) {
                from = &abq_instance(rScope, ref.substr(0, dot));
                name = ref.substr(dot + 1);
                if (abq_is_number(name)) {
                    MapId(*from, rSet.mNode, detail::strtoll_token(name), rOut);
                    continue;
                }
            }
            if (from == &rScope && abaqus_upper(name) == abaqus_upper(rSet.mName))
                continue;  // adding a set to itself
            const auto& members = Named(*from, rSet.mNode, name, Depth + 1);
            rOut.insert(rOut.end(), members.begin(), members.end());
        }
        if (rSet.mElset.empty())
            return;
        for (const std::int64_t g : Named(own, false, rSet.mElset, Depth + 1)) {
            const auto [b, row] = detail::global_to_block_row(mrBases, g);
            const auto cells = mrMesh.Cells(b);
            const NDArray& conn = cells.Conn();
            const std::size_t k = detail::cols(conn);
            const std::int64_t* nodes = conn.As<std::int64_t>() + static_cast<std::size_t>(row) * k;
            rOut.insert(rOut.end(), nodes, nodes + k);
        }
    }
};

NDArray abq_int_array(const std::vector<std::int64_t>& rValues) {
    NDArray out = NDArray::Uninit(DType::Int64, {rValues.size()});
    std::copy(rValues.begin(), rValues.end(), out.As<std::int64_t>());
    return out;
}

/// The point, cell and side regions of a scope's sets and surfaces, under its path.
void abq_scope_regions(Mesh& rMesh, AbqScope& rScope, const std::vector<std::string>& rBlockTypes,
                       const std::vector<std::int64_t>& rBases) {
    AbqSetResolver sets(rMesh, rBases);
    for (const bool node : {true, false}) {
        for (const AbqRawSet& set : rScope.mFile->mRawSets) {
            if (set.mNode != node)
                continue;
            const auto& named = (node ? rScope.mNodeSets : rScope.mElemSets);
            if (named.at(abaqus_upper(set.mName)).mDefinitions.front() != &set)
                continue;  // part of an earlier one
            rMesh.AddRegion(Region(rScope.PathOf(set.mName),
                                   node ? RegionKind::Point : RegionKind::Cell,
                                   abq_int_array(sets.Named(rScope, node, set.mName))));
        }
    }
    for (const auto& [name, members] : rScope.mFile->mSurfaces) {
        std::vector<std::int64_t> pairs;
        for (const auto& [who, face] : members) {
            AbqScope* from = &rScope;
            std::string rest = who;
            const std::size_t dot = who.find('.');
            if (dot != std::string::npos && !rScope.mInstances.empty()) {
                from = &abq_instance(rScope, who.substr(0, dot));
                rest = who.substr(dot + 1);
            }
            std::vector<std::int64_t> cells;
            if (AbqSetResolver::Has(*from, rest))
                cells = sets.Named(*from, false, rest);
            else if (abq_is_number(rest))
                AbqSetResolver::MapId(*from, false, detail::strtoll_token(rest), cells);
            for (const std::int64_t g : cells) {
                const auto [b, row] = detail::global_to_block_row(rBases, g);
                (void)row;
                if (b == static_cast<std::size_t>(-1))
                    continue;
                const int facet = detail::abaqus_face_index(rBlockTypes[b], face);
                if (facet < 0)
                    continue;  // an identifier this element type has no facet for
                pairs.push_back(g);
                pairs.push_back(facet);
            }
        }
        NDArray entries = NDArray::Uninit(DType::Int64, {pairs.size() / 2, 2});
        std::copy(pairs.begin(), pairs.end(), entries.As<std::int64_t>());
        rMesh.AddRegion(Region(rScope.PathOf(name), RegionKind::Side, std::move(entries)));
    }
}

/// The cells of @p rScope, block by block, after those the mesh has.
void abq_add_cells(Mesh& rMesh, AbqScope& rScope, std::vector<std::string>& rBlockTypes,
                   std::int64_t& rGlobal) {
    const bool wanted = !rScope.mFile->mRawSets.empty() || !rScope.mFile->mSurfaces.empty() ||
                        !rScope.mPath.empty();
    for (const AbqBlock& block : rScope.mFile->mBlocks) {
        const std::size_t ncells = block.mElementIds.size();
        NDArray data(DType::Int64, {ncells, block.mNodesPerCell});
        std::int64_t* dp = data.As<std::int64_t>();
        for (std::size_t k = 0; k < block.mConn.size(); ++k)
            dp[k] = block.mConn[k] + rScope.mPointBase;  // NOSONAR(cpp:S3519)
        rMesh.AddCellBlock(block.mType, std::move(data));
        rBlockTypes.push_back(block.mType);
        for (std::size_t c = 0; wanted && c < ncells; ++c) {
            const std::int64_t g = rGlobal + static_cast<std::int64_t>(c);
            rScope.mElem.Push(block.mElementIds[c], g);
            rScope.mCells.push_back(g);
        }
        rGlobal += static_cast<std::int64_t>(ncells);
    }
}

Mesh abq_read_assembly(const std::string& rPath) {
    std::vector<std::string> lines;
    abq_expand_lines(rPath, lines, 0);

    // Split the file into part, instance and assembly bodies.
    std::vector<std::pair<std::string, std::vector<std::string_view>>> parts;
    std::vector<AbqInstanceDef> instances;
    std::vector<std::pair<std::string, std::vector<std::string_view>>> assemblies;
    enum class State { Top, Part, Assembly, Instance } state = State::Top;
    State before_instance = State::Top;
    for (const std::string& line : lines) {
        if (line.starts_with("**"))
            continue;
        const std::string kw = abq_keyword(line);
        switch (state) {
            case State::Top:
                if (kw == "PART") {
                    const std::string name = abq_param(abq_param_map(line), "NAME");
                    if (name.empty())
                        throw ReadError("Abaqus: *PART without NAME");
                    parts.emplace_back(name, std::vector<std::string_view>{});
                    state = State::Part;
                } else if (kw == "ASSEMBLY") {
                    std::string name = abq_param(abq_param_map(line), "NAME");
                    assemblies.emplace_back(name.empty() ? "Assembly" : name,
                                            std::vector<std::string_view>{});
                    state = State::Assembly;
                } else if (kw == "INSTANCE") {
                    if (assemblies.empty())
                        assemblies.emplace_back("Assembly", std::vector<std::string_view>{});
                    before_instance = State::Top;
                    state = State::Instance;
                }
                break;
            case State::Part:
                if (kw == "END PART")
                    state = State::Top;
                else
                    parts.back().second.push_back(line);
                break;
            case State::Assembly:
                if (kw == "END ASSEMBLY")
                    state = State::Top;
                else if (kw == "INSTANCE") {
                    before_instance = State::Assembly;
                    state = State::Instance;
                } else
                    assemblies.back().second.push_back(line);
                break;
            case State::Instance:
                if (kw == "END INSTANCE")
                    state = before_instance;
                else if (instances.empty() || !instances.back().mBody.empty() || !kw.empty())
                    instances.back().mBody.push_back(line);
                else
                    instances.back().mHeader.push_back(line);
                break;
        }
        if (state == State::Instance && kw == "INSTANCE") {
            const auto params = abq_param_map(line);
            AbqInstanceDef def;
            def.mName = abq_param(params, "NAME");
            def.mPart = abq_param(params, "PART");
            def.mAssembly = assemblies.back().first;
            if (def.mName.empty())
                throw ReadError("Abaqus: *INSTANCE without NAME");
            instances.push_back(std::move(def));
        }
    }
    if (state == State::Part)
        throw ReadError("Abaqus: *PART '" + parts.back().first + "' has no *END PART");
    if (state == State::Instance)
        throw ReadError("Abaqus: *INSTANCE '" + instances.back().mName + "' has no *END INSTANCE");

    auto parse = [&](const std::vector<std::string_view>& rBody) {
        AbqFile file;
        file.mScoped = true;
        abq_read_lines(rBody, rPath, file, 0);
        return file;
    };
    std::vector<AbqFile> part_files;
    std::unordered_map<std::string, std::size_t> part_index;
    for (const auto& [name, body] : parts) {
        part_index.emplace(abaqus_upper(name), part_files.size());
        part_files.push_back(parse(body));
    }

    // What is placed: each instance (its own mesh data, else its part's); without any
    // instance, every part under its own name.
    struct Placed {
        const AbqFile* mFile;
        std::string mPath;
        std::string mPart;
        AbqPlacement mPlacement;
    };
    std::vector<AbqFile> own_files;
    own_files.reserve(instances.size());
    std::vector<Placed> placed;
    placed.reserve(instances.size());
    for (const AbqInstanceDef& inst : instances) {
        const std::string path = detail::join_region_path({inst.mAssembly, inst.mName}, 2);
        bool own_mesh = false;
        for (const std::string_view l : inst.mBody)
            own_mesh = own_mesh || abq_keyword(l) == "NODE";
        if (own_mesh) {
            own_files.push_back(parse(inst.mBody));
            placed.push_back({&own_files.back(), path, inst.mPart, abq_placement(inst)});
            continue;
        }
        const auto it = part_index.find(abaqus_upper(inst.mPart));
        if (it == part_index.end())
            throw ReadError("Abaqus: *INSTANCE '" + inst.mName + "' names unknown part '" +
                            inst.mPart + "'");
        placed.push_back({&part_files[it->second], path, inst.mPart, abq_placement(inst)});
    }
    if (instances.empty()) {
        placed.reserve(parts.size());
        for (std::size_t p = 0; p < parts.size(); ++p)
            placed.push_back({&part_files[p], parts[p].first, parts[p].first, AbqPlacement{}});
    }
    std::vector<AbqFile> assembly_files;
    assembly_files.reserve(assemblies.size());
    for (const auto& [name, body] : assemblies)
        assembly_files.push_back(parse(body));

    // Points, in placement order, then the assemblies' own nodes.
    std::vector<AbqScope> scopes(placed.size() + assemblies.size());
    std::vector<std::array<double, 3>> points;
    std::size_t dim = 0;
    auto place_points = [&](AbqScope& rScope, const AbqFile& rFile, const AbqPlacement& rP) {
        rScope.mPointBase = static_cast<std::int64_t>(points.size());
        for (const std::array<double, 3>& row : rFile.mPoints) {
            std::array<double, 3> x = row;
            dim = std::max(dim, std::min<std::size_t>(rFile.mFirstPointDim, 3));
            if (rP.mMoved) {
                std::array<double, 3> y{};
                for (std::size_t i = 0; i < 3; ++i)
                    y[i] = rP.mR[3 * i] * x[0] + rP.mR[3 * i + 1] * x[1] + rP.mR[3 * i + 2] * x[2] +
                           rP.mC[i];
                x = y;
            }
            points.push_back(x);
        }
    };
    for (std::size_t k = 0; k < placed.size(); ++k) {
        scopes[k].mFile = placed[k].mFile;
        scopes[k].mPath = placed[k].mPath;
        place_points(scopes[k], *placed[k].mFile, placed[k].mPlacement);
    }
    for (std::size_t a = 0; a < assemblies.size(); ++a) {
        AbqScope& scope = scopes[placed.size() + a];
        scope.mFile = &assembly_files[a];
        scope.mPath = assemblies[a].first;
        place_points(scope, assembly_files[a], AbqPlacement{});
        // `placed` mirrors `instances`, except when there are none (parts only).
        for (std::size_t k = 0; k < instances.size(); ++k)
            if (instances[k].mAssembly == assemblies[a].first)
                scope.mInstances.emplace(abaqus_upper(instances[k].mName), &scopes[k]);
    }
    if (dim == 0)
        dim = 3;
    for (const auto& x : points)
        for (std::size_t k = dim; k < 3; ++k)
            if (x[k] != 0.0)
                dim = 3;

    Mesh mesh;
    NDArray pts(DType::Float64, {points.size(), dim});
    double* pp = pts.As<double>();
    for (std::size_t r = 0; r < points.size(); ++r)
        for (std::size_t c = 0; c < dim; ++c)
            pp[r * dim + c] = points[r][c];  // NOSONAR(cpp:S3519)
    mesh.AssignPoints(std::move(pts));

    // Cells, scope by scope and block by block.
    std::vector<std::string> block_types;
    std::int64_t global = 0;
    for (AbqScope& scope : scopes) {
        scope.IndexSets();
        abq_add_cells(mesh, scope, block_types, global);
    }
    const std::vector<std::int64_t> bases = detail::block_bases(mesh);

    // Regions and the instances' placements.
    for (std::size_t k = 0; k < placed.size(); ++k) {
        AbqScope& scope = scopes[k];
        mesh.AddRegion(Region(scope.mPath, RegionKind::Cell, abq_int_array(scope.mCells)));
        abq_scope_regions(mesh, scope, block_types, bases);
        const AbqPlacement& pl = placed[k].mPlacement;
        NDArray transform(DType::Float64, {4, 4});
        double* t = transform.As<double>();
        for (std::size_t i = 0; i < 3; ++i) {
            for (std::size_t j = 0; j < 3; ++j)
                t[4 * i + j] = pl.mR[3 * i + j];
            t[4 * i + 3] = pl.mC[i];
        }
        t[12] = t[13] = t[14] = 0.0;
        t[15] = 1.0;
        mesh.AddFieldData("abaqus:transform:" + scope.mPath, std::move(transform));
        if (!placed[k].mPart.empty()) {
            NDArray part(DType::UInt8, {placed[k].mPart.size()});
            std::copy(placed[k].mPart.begin(), placed[k].mPart.end(), part.As<std::uint8_t>());
            mesh.AddFieldData("abaqus:part:" + scope.mPath, std::move(part));
        }
    }
    for (std::size_t a = 0; a < assemblies.size(); ++a)
        abq_scope_regions(mesh, scopes[placed.size() + a], block_types, bases);
    return mesh;
}

}  // namespace

Mesh read_abaqus(const std::string& rPath) {
    AbqFile file;
    abq_read_file(rPath, file, 0);
    if (file.mHasParts)
        return abq_read_assembly(rPath);

    Mesh mesh;

    // --- points -------------------------------------------------------------
    std::size_t dim = 3;
    if (!file.mPoints.empty()) {
        dim = file.mFirstPointDim;
        if (dim == 0)
            dim = 3;
    }
    NDArray points(DType::Float64, {file.mPoints.size(), dim});
    double* pp = points.As<double>();
    for (std::size_t r = 0; r < file.mPoints.size(); ++r)
        for (std::size_t c = 0; c < dim; ++c) {
            const double v = (c < 3) ? file.mPoints[r][c] : 0.0;
            pp[r * dim + c] = v;  // NOSONAR(cpp:S3519)
        }
    mesh.AssignPoints(std::move(points));

    // --- cells and named groups ----------------------------------------------
    AbqScope scope;
    scope.mFile = &file;
    scope.IndexSets();
    std::vector<std::string> block_types;
    std::int64_t global = 0;
    abq_add_cells(mesh, scope, block_types, global);
    abq_scope_regions(mesh, scope, block_types, detail::block_bases(mesh));
    return mesh;
}

void write_abaqus(const std::string& rPath, const Mesh& rMesh) {
    auto os = detail::make_classic_ofstream(rPath);
    if (!os)
        throw WriteError("Could not open file for writing: " + rPath);

    const std::size_t n = rMesh.NumPoints();
    const NDArray& points = rMesh.Points();
    const std::size_t dim = points.Shape().size() >= 2 ? points.Shape()[1] : 0;

    os << "*HEADING\n";
    os << "Abaqus DataFile Version 6.14\n";
    os << detail::provenance_render_lines(detail::SlotTier::Block, "");
    os << "*NODE\n";
    {
        // Node rows formatted in parallel chunks, streamed in order (row_writer.hpp).
        const detail::DoubleView pv(points);
        detail::write_row_chunks(os, n,
                                 [&](std::size_t First, std::size_t Last, std::string& rBuf) {
                                     for (std::size_t i = First; i < Last; ++i) {
                                         detail::append_int(rBuf, static_cast<std::int64_t>(i + 1));
                                         for (std::size_t c = 0; c < dim; ++c) {
                                             rBuf += ", ";
                                             rBuf += detail::short_number(pv[i * dim + c],
                                                                          kAbqNumberWidth);
                                         }
                                         rBuf += '\n';
                                     }
                                 });
    }

    std::size_t eid = 0;
    for (const auto cb : rMesh.CellRange()) {
        const std::string type = detail::abaqus_written_type(cb.Type(), dim == 2);
        if (type.empty())
            throw WriteError("Abaqus writer: unsupported cell type " + cb.Type());
        const NDArray& conn = cb.Conn();
        std::size_t k = detail::cols(conn);
        os << "*ELEMENT, TYPE=" << type << "\n";
        const detail::Int64View cv(conn);
        const std::size_t first_eid = eid;
        detail::write_row_chunks(
            os, cb.NumCells(), [&](std::size_t First, std::size_t Last, std::string& rBuf) {
                for (std::size_t r = First; r < Last; ++r) {
                    detail::append_int(rBuf, static_cast<std::int64_t>(first_eid + r + 1));
                    for (std::size_t j = 0; j < k; ++j) {
                        rBuf += (j + 1) % kAbqEntriesPerLine == 0 ? ",\n" : ",";
                        detail::append_int(rBuf, cv[r * k + j] + 1);
                    }
                    rBuf += '\n';
                }
            });
        eid += cb.NumCells();
    }

    // --- named groups -------------------------------------------------------
    // Ids are 1-based on the way out, and wrapped at 8 per line, matching the
    // Python reference writer so a set-carrying mesh produces the same file
    // whichever path served it.
    constexpr std::size_t per_line = 8;
    auto write_ids = [&](const std::vector<std::int64_t>& rIds) {
        for (std::size_t k = 0; k < rIds.size(); ++k) {
            os << (rIds[k] + 1);
            const bool last = (k + 1 == rIds.size());
            os << (last ? "\n" : ((k + 1) % per_line == 0 ? ",\n" : ","));
        }
    };

    // An empty group is still declared: the *name* is information, and it is
    // what a round-trip through the Python reference writer has always
    // produced (its per-block emission left the key behind even when nothing
    // landed in it). Same rule as detail/region_remap.hpp's empty-region carry.
    const std::vector<std::int64_t> bases = detail::block_bases(rMesh);
    for (std::size_t i = 0; i < rMesh.NumRegions(); ++i) {
        const Region& r = rMesh.Region(i);
        if (r.mKind != RegionKind::Cell)
            continue;
        os << "*ELSET, ELSET=" << abq_label(r.mName) << "\n";
        write_ids(std::vector<std::int64_t>(r.Entries(), r.Entries() + r.NumEntries()));
    }
    for (std::size_t i = 0; i < rMesh.NumRegions(); ++i) {
        const Region& r = rMesh.Region(i);
        if (r.mKind != RegionKind::Point)
            continue;
        os << "*NSET, NSET=" << abq_label(r.mName) << "\n";
        write_ids(std::vector<std::int64_t>(r.Entries(), r.Entries() + r.NumEntries()));
    }
    for (std::size_t i = 0; i < rMesh.NumRegions(); ++i) {
        const Region& r = rMesh.Region(i);
        if (r.mKind != RegionKind::Side)
            continue;
        os << "*SURFACE, NAME=" << abq_label(r.mName) << ", TYPE=ELEMENT\n";
        const std::int64_t* e = r.Entries();
        for (std::size_t k = 0; k < r.NumEntries(); ++k) {
            const auto [b, row] = detail::global_to_block_row(bases, e[k * 2]);
            (void)row;
            if (b == static_cast<std::size_t>(-1))
                continue;
            const std::string type(rMesh.Cells(b).Type());
            const bool shell =
                dim != 2 && (type.starts_with("triangle") || type.starts_with("quad"));
            const std::string face = detail::abaqus_face_name(type, e[k * 2 + 1], shell);
            if (face.empty())
                continue;  // no Abaqus identifier for this type/facet pair
            os << (e[k * 2] + 1) << ", " << face << "\n";
        }
    }
}

}  // namespace meshioplusplus
