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
#include <atomic>
#include <charconv>
#include <bit>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <deque>
#include <memory>
#include <random>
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

namespace meshioplusplus::detail::openfoam_detail {

/**
 * @brief Whole-file access, mapped where that pays (detail/file_source.hpp).
 *
 * This replaces an `ostringstream` + `.str()` slurp, which paid for **two**
 * extra full-file copies on top of the read -- by far the worst of the
 * whole-file readers, and the reason this one benefits most from mapping.
 * Returns the source itself so the caller controls its lifetime; everything
 * below takes a view into it.
 */
/**
 * @brief A case file's text: mapped from disk, or inflated from its `.gz`.
 *
 * `writeCompression on` makes OpenFOAM write `points.gz`, `faces.gz`, ... and
 * gzipped field files in place of the plain ones (roadmap 2.3.5.1). Callers
 * only ever take `View()`, so the two sources look alike to them.
 */

/// `rPath` itself when it exists, else its gzipped sibling `<rPath>.gz` when
/// that exists, else `rPath` (so an error names the plain file).
fs::path foam_resolve(const fs::path& rPath) {
    std::error_code ec;
    if (fs::exists(rPath, ec))
        return rPath;
    fs::path gz = rPath;
    gz += ".gz";
    if (fs::is_regular_file(gz, ec))
        return gz;
    return rPath;
}

/// Whether a case file exists, plain or gzipped.
bool foam_file_exists(const fs::path& rPath) {
    std::error_code ec;
    return fs::exists(foam_resolve(rPath), ec);
}

/// A directory entry's case-file name: `U.gz` names the field `U`.
std::string foam_strip_gz(std::string Name) {
    if (Name.size() > 3 && Name.compare(Name.size() - 3, 3, ".gz") == 0)
        Name.resize(Name.size() - 3);
    return Name;
}

FoamText read_whole(const std::string& rPath) {
    const fs::path resolved = foam_resolve(rPath);
    try {
        if (resolved.native() == fs::path(rPath).native())
            return FoamText(detail::FileSource(rPath));
        const detail::FileSource gz(resolved.string());
        return FoamText(detail::decompress_bytes(detail::Compression::Gzip, gz.View()));
    } catch (const ReadError& err) {
        if (resolved.native() != fs::path(rPath).native())
            throw ReadError("Could not read gzipped OpenFOAM file " + resolved.string() + ": " +
                            err.what());
        throw ReadError("Could not open OpenFOAM file: " + rPath);
    }
}

std::string openfoam_strip(const std::string& rS) {
    return meshioplusplus::detail::TextUtils::Trim(rS, meshioplusplus::detail::TextUtils::kBlanks);
}

// `openfoam_strip` over a view: the same " \t\r\n" set, no copy.
std::string_view foam_trim(std::string_view S) {
    return meshioplusplus::detail::TextUtils::TrimView(S,
                                                       meshioplusplus::detail::TextUtils::kBlanks);
}

// Parse the FoamFile header for format/arch (label/scalar byte widths) from the
// file's text, which the caller keeps mapped.
FoamFormat detect_format(std::string_view rRaw) {
    FoamFormat fmt;
    detail::TextCursor lines(rRaw);
    while (!lines.AtEnd()) {
        const std::string_view s = foam_trim(lines.Line());
        // format <word>;
        if (s.starts_with("format")) {
            std::string_view rest = foam_trim(s.substr(6));
            if (!rest.empty() && rest.back() == ';')
                rest.remove_suffix(1);
            rest = foam_trim(rest);
            if (rest == "binary")
                fmt.mBinary = true;
            else if (rest == "ascii")
                fmt.mBinary = false;
        }
        if (s.starts_with("arch")) {
            // OpenFOAM's own arch strings are "LSB;label=32;scalar=64" (the
            // "BSB" spelling is what a big-endian host's files would carry).
            // Binary bytes this reader decodes are always little-endian, so a
            // file naming anything else is refused by name rather than
            // silently misread.
            if (s.find("BSB") != std::string_view::npos)
                throw ReadError(
                    "OpenFOAM: big-endian ('BSB') binary files are not supported, only "
                    "little-endian ('LSB')");
            const std::string arch(s);
            std::size_t lp = arch.find("label=");
            if (lp != std::string::npos) {
                int bits = static_cast<int>(std::strtol(arch.c_str() + lp + 6, nullptr, 10));
                if (bits)
                    fmt.mLabelBytes = bits / 8;
            }
            std::size_t sp = arch.find("scalar=");
            if (sp != std::string::npos) {
                int bits = static_cast<int>(std::strtol(arch.c_str() + sp + 7, nullptr, 10));
                if (bits)
                    fmt.mScalarBytes = bits / 8;
            }
            // Only the widths the binary decoders implement: any other value would size a list
            // by a width it is not decoded with (a zero width divides by zero in the extent check).
            if ((fmt.mLabelBytes != 4 && fmt.mLabelBytes != 8) ||
                (fmt.mScalarBytes != 4 && fmt.mScalarBytes != 8))
                throw ReadError(
                    "OpenFOAM: unsupported 'arch' widths (label and scalar must be 32 "
                    "or 64 bits): " +
                    arch);
        }
        if (s == "}")
            break;
    }
    return fmt;
}

/// The `class` word of a file's `FoamFile` header ("" without one).
std::string foam_header_class(std::string_view Raw) {
    detail::TextCursor lines(Raw);
    while (!lines.AtEnd()) {
        const std::string_view s = foam_trim(lines.Line());
        if (s.starts_with("class") && s.size() > 5 && (s[5] == ' ' || s[5] == '\t')) {
            const std::string_view word = foam_trim(s.substr(5));
            return std::string(word.substr(0, word.find_first_of("; \t")));
        }
        if (s == "}")
            break;
    }
    return "";
}

// Strip C-style /* */ and // comments and drop the FoamFile { ... } block.
std::string strip_comments_and_header(std::string_view rText) {
    std::string out;
    out.reserve(rText.size());
    // remove /* */ and //; text between slashes is copied in runs
    for (std::size_t i = 0; i < rText.size();) {
        const std::size_t slash = rText.find('/', i);
        if (slash == std::string_view::npos) {
            out.append(rText.substr(i));
            break;
        }
        out.append(rText.substr(i, slash - i));
        i = slash;
        if (i + 1 < rText.size() && rText[i + 1] == '*') {
            std::size_t e = rText.find("*/", i + 2);
            i = (e == std::string::npos) ? rText.size() : e + 2;
        } else if (i + 1 < rText.size() && rText[i + 1] == '/') {
            std::size_t e = rText.find('\n', i + 2);
            i = (e == std::string::npos) ? rText.size() : e;
        } else {
            out.push_back(rText[i++]);
        }
    }
    // drop FoamFile { ... }
    detail::TextCursor lines(out);
    std::string result;
    result.reserve(out.size() + 1);
    bool in_header = false;
    bool opened = false;  // its `{` is usually on the line after `FoamFile`
    int depth = 0;
    while (!lines.AtEnd()) {
        const std::string_view line = lines.Line();
        if (line.find("FoamFile") != std::string_view::npos)
            in_header = true;
        if (in_header) {
            for (char c : line) {
                if (c == '{') {
                    ++depth;
                    opened = true;
                } else if (c == '}')
                    --depth;
            }
            if (opened && depth <= 0)
                in_header = false;
            continue;
        }
        result.append(line);
        result.push_back('\n');
    }
    return result;
}

// ---- ASCII parsers ----

// The capacity to reserve from a list's count line: the count, capped by what
// the body could hold at `MinBytes` bytes per entry, so a wrong count only
// sizes the reservation and never fails a read that succeeded before.
std::size_t openfoam_count_hint(std::string_view rCount, std::size_t BodySize,
                                std::size_t MinBytes) {
    std::uint64_t n = 0;
    const auto r = std::from_chars(rCount.data(), rCount.data() + rCount.size(), n);
    if (r.ec != std::errc{})
        return 0;
    return static_cast<std::size_t>(std::min<std::uint64_t>(n, BodySize / MinBytes));
}

/// The list a body opens with when its bracket follows the count on the same line, as
/// OpenFOAM writes lists of up to ten entries (`8((0 0 0) (1 0 0) ...)`, `6(1 5 8 9 14 15)`)
/// and lists of one repeated value (`6{0}`). Empty for the one-entry-per-line form.
std::optional<FoamShortList> foam_short_list(std::string_view Body) {
    std::size_t p = Body.find_first_not_of(" \t\r\n");
    if (p == std::string_view::npos)
        return std::nullopt;
    FoamShortList list;
    const auto r = std::from_chars(Body.data() + p, Body.data() + Body.size(), list.mCount);
    if (r.ec != std::errc{} || list.mCount < 0)
        return std::nullopt;
    p = Body.find_first_not_of(" \t", static_cast<std::size_t>(r.ptr - Body.data()));
    if (p == std::string_view::npos || (Body[p] != '(' && Body[p] != '{'))
        return std::nullopt;
    list.mUniform = Body[p] == '{';
    const char open = Body[p];
    const char close = list.mUniform ? '}' : ')';
    int depth = 0;
    for (std::size_t q = p; q < Body.size(); ++q) {
        if (Body[q] == open)
            ++depth;
        else if (Body[q] == close && --depth == 0) {
            list.mInside = Body.substr(p + 1, q - p - 1);
            return list;
        }
    }
    return std::nullopt;
}

/// The numbers of a list's text in order, its brackets ignored.
std::vector<double> foam_list_numbers(std::string_view Inside) {
    std::string t(Inside);
    for (char& c : t)
        if (c == '(' || c == ')')
            c = ' ';
    detail::TextStream numbers{std::string_view(t)};
    std::vector<double> out;
    double v = 0.0;
    while (numbers >> v)
        out.push_back(v);
    return out;
}

/// The labels of a short list. One repeated label is an owner or neighbour list of a mesh of
/// one or two cells, so a long one is a damaged count, refused before it sizes anything.
std::vector<std::int64_t> foam_short_labels(const FoamShortList& rList) {
    std::vector<std::int64_t> out;
    detail::TextStream numbers(rList.mInside);
    std::int64_t v = 0;
    while (numbers >> v)
        out.push_back(v);
    if (rList.mUniform) {
        constexpr std::int64_t k_max_repeat = 1 << 20;
        if (out.size() != 1 || rList.mCount > k_max_repeat)
            throw ReadError("OpenFOAM: malformed list of one repeated label");
        // A copy: `assign` may not be given an element of the vector it fills.
        const std::int64_t value = out.front();
        out.assign(static_cast<std::size_t>(rList.mCount), value);
    }
    return out;
}

std::vector<std::array<double, 3>> parse_points_ascii(std::string_view rBody) {
    std::vector<std::array<double, 3>> pts;
    if (const auto list = foam_short_list(rBody); list && !list->mUniform) {
        const std::vector<double> v = foam_list_numbers(list->mInside);
        if (v.size() % 3 != 0)
            throw ReadError("OpenFOAM: a point does not have three coordinates");
        for (std::size_t i = 0; i + 2 < v.size(); i += 3)
            pts.push_back({v[i], v[i + 1], v[i + 2]});
        return pts;
    }
    detail::TextCursor lines(rBody);
    std::string t;  // one point's text with its parentheses blanked, reused
    bool in_block = false;
    bool have_n = false;
    while (!lines.AtEnd()) {
        const std::string_view s = foam_trim(lines.Line());
        if (s.empty())
            continue;
        if (!have_n && s.find_first_not_of("0123456789") == std::string_view::npos) {
            have_n = true;
            pts.reserve(openfoam_count_hint(s, rBody.size(), 7));
            continue;
        }
        if (s == "(" && have_n) {
            in_block = true;
            continue;
        }
        if (s == ")" && in_block)
            break;
        if (in_block) {
            // extract up to 3 numbers from within parentheses
            t.assign(s);
            for (char& c : t)
                if (c == '(' || c == ')')
                    c = ' ';
            detail::TextStream ns{std::string_view(t)};
            double a = 0.0, b = 0.0, c = 0.0;
            if (ns >> a >> b >> c)
                pts.push_back({a, b, c});
        }
    }
    return pts;
}

FlatFaces parse_faces_ascii(std::string_view rBody) {
    FlatFaces faces;
    detail::TextCursor lines(rBody);
    bool in_block = false, have_n = false;
    while (!lines.AtEnd()) {
        const std::string_view s = foam_trim(lines.Line());
        if (s.empty())
            continue;
        if (!have_n && s.find_first_not_of("0123456789") == std::string_view::npos) {
            have_n = true;
            faces.Reserve(openfoam_count_hint(s, rBody.size(), 8), 4);
            continue;
        }
        if (s == "(" && have_n) {
            in_block = true;
            continue;
        }
        if (s == ")" && in_block)
            break;
        if (in_block) {
            // form: <count>(<ids...>)
            std::size_t lp = s.find('(');
            std::size_t rp = s.find(')', lp);
            if (lp == std::string_view::npos || rp == std::string_view::npos)
                continue;
            detail::TextStream ns(s.substr(lp + 1, rp - lp - 1));
            std::int64_t v = 0;
            while (ns >> v)
                faces.mNodes.push_back(v);
            faces.mOffsets.push_back(faces.mNodes.size());
        }
    }
    return faces;
}

std::vector<std::int64_t> parse_int_list_ascii(std::string_view rBody) {
    if (const auto list = foam_short_list(rBody))
        return foam_short_labels(*list);
    std::vector<std::int64_t> out;
    detail::TextCursor lines(rBody);
    bool in_block = false, have_n = false;
    while (!lines.AtEnd()) {
        const std::string_view s = foam_trim(lines.Line());
        if (s.empty())
            continue;
        if (!have_n && s.find_first_not_of("0123456789") == std::string_view::npos) {
            have_n = true;
            out.reserve(openfoam_count_hint(s, rBody.size(), 2));
            continue;
        }
        if (s == "(") {
            in_block = true;
            continue;
        }
        if (s == ")")
            break;
        if (in_block) {
            detail::TextStream ns(s);
            std::int64_t v = 0;
            while (ns >> v)
                out.push_back(v);
        }
    }
    return out;
}

// Boundary patch descriptor. `mNFaces`/`mStartFace` deliberately mirror
// OpenFOAM's own on-disk `boundary` field names (`nFaces`/`startFace`).

/**
 * @brief Read the value of key @p pKey from a `boundary` sub-dictionary body.
 *
 * `nFaces`/`startFace` are read with `atoll`, but `type` is a word, so it needs
 * real tokenising. The word-boundary guard matters: a bare `find("type")` also
 * matches `physicalType` and `patchType`, both of which are legal entries in the
 * same dictionary and neither of which is the patch's type.
 *
 * @return the value token, or "" when the key is absent.
 */
std::string openfoam_dict_word(const std::string& rBlock, std::string_view Key) {
    const std::size_t klen = Key.size();
    std::size_t p = 0;
    while ((p = rBlock.find(Key, p)) != std::string::npos) {
        const bool left_ok = p == 0 || std::isspace(static_cast<unsigned char>(rBlock[p - 1])) ||
                             rBlock[p - 1] == ';';
        const std::size_t after = p + klen;
        const bool right_ok =
            after < rBlock.size() && std::isspace(static_cast<unsigned char>(rBlock[after]));
        if (!left_ok || !right_ok) {
            p = after;
            continue;
        }
        std::size_t a = after;
        while (a < rBlock.size() && std::isspace(static_cast<unsigned char>(rBlock[a])))
            ++a;
        std::size_t b = a;
        while (b < rBlock.size() && !std::isspace(static_cast<unsigned char>(rBlock[b])) &&
               rBlock[b] != ';')
            ++b;
        return rBlock.substr(a, b - a);
    }
    return "";
}

/**
 * @brief Scan top-level `name { ... }` blocks, matching braces by DEPTH.
 *
 * Shared by `parse_boundary` and the zone-file parsers below: both formats
 * are a flat `N ( name { ... } name { ... } ... )` list of named
 * sub-dictionaries. Depth matching (not "the first `}`") matters here too --
 * a patch's `transform`/`sample` sub-block would otherwise truncate it.
 *
 * @return `(name, block body)` pairs, in file order.
 */
std::vector<std::pair<std::string, std::string>> foam_named_blocks(const std::string& rBody) {
    std::vector<std::pair<std::string, std::string>> blocks;
    std::size_t i = 0, n = rBody.size();
    auto skip_ws = [&](std::size_t& p) {
        while (p < n && std::isspace(static_cast<unsigned char>(rBody[p])))
            ++p;
    };
    while (i < n) {
        skip_ws(i);
        std::size_t start = i;
        while (i < n && !std::isspace(static_cast<unsigned char>(rBody[i])) && rBody[i] != '{' &&
               rBody[i] != '(' && rBody[i] != ')')
            ++i;
        std::string name = rBody.substr(start, i - start);
        skip_ws(i);
        if (i < n && rBody[i] == '{') {
            std::size_t close = std::string::npos;
            int depth = 0;
            for (std::size_t p = i; p < n; ++p) {
                if (rBody[p] == '{') {
                    ++depth;
                } else if (rBody[p] == '}') {
                    if (--depth == 0) {
                        close = p;
                        break;
                    }
                }
            }
            if (close == std::string::npos)
                break;
            if (!name.empty())
                blocks.emplace_back(name, rBody.substr(i + 1, close - i - 1));
            i = close + 1;
        } else if ((i < n && (rBody[i] == '(' || rBody[i] == ')')) || name.empty()) {
            ++i;  // skip list delimiters or unrecognized leading token
        }
    }
    return blocks;
}

std::vector<Patch> parse_boundary(const std::string& rBody) {
    std::vector<Patch> patches;
    for (const auto& [name, block] : foam_named_blocks(rBody)) {
        Patch pt;
        pt.mName = name;
        pt.mType = openfoam_dict_word(block, "type");
        bool has_n = false, has_s = false;
        std::size_t np = block.find("nFaces");
        if (np != std::string::npos) {
            pt.mNFaces = std::strtoll(block.c_str() + np + 6, nullptr, 10);
            has_n = true;
        }
        std::size_t sp = block.find("startFace");
        if (sp != std::string::npos) {
            pt.mStartFace = std::strtoll(block.c_str() + sp + 9, nullptr, 10);
            has_s = true;
        }
        if (has_n && has_s)
            patches.push_back(pt);
    }
    return patches;
}

/// One named `cellZone`/`faceZone`/`pointZone` entry: a name plus its member
/// ids (cell/face/point ids, in the file's own numbering).

/**
 * @brief Read the `List<label>` value of key @p pKey out of a zone block.
 *
 * Zone blocks look like `type cellZone; cellLabels List<label> 3(0 5 9);` --
 */
std::vector<std::int64_t> foam_zone_label_list(const std::string& rBlock, const char* pKey) {
    std::size_t p = rBlock.find(pKey);
    if (p == std::string::npos)
        return {};
    std::size_t lp = rBlock.find_first_of("(;", p);
    if (lp == std::string::npos || rBlock[lp] == ';')
        return {};
    std::size_t rp = lp + 1;
    int depth = 1;
    while (rp < rBlock.size() && depth > 0) {
        if (rBlock[rp] == '(')
            ++depth;
        else if (rBlock[rp] == ')')
            --depth;
        ++rp;
    }
    const std::string inside = rBlock.substr(lp + 1, rp - lp - 2);
    detail::TextStream ss(inside);
    std::vector<std::int64_t> out;
    std::int64_t v = 0;
    while (ss >> v)
        out.push_back(v);
    return out;
}

/// A `faceZone`'s `flipMap List<bool>`, for @p Count faces: `4(0 1 0 0)`, `4{0}`, or with the
/// words OpenFOAM has for a truth value (the Foundation's writes `4{false}`).
std::vector<std::uint8_t> foam_zone_flip_map(const std::string& rBlock, std::size_t Count) {
    const std::size_t key = rBlock.find("flipMap");
    const std::size_t open = key == std::string::npos ? key : rBlock.find_first_of("({;", key);
    if (open == std::string::npos || rBlock[open] == ';')
        return {};
    const std::size_t close = rBlock.find_first_of(")}", open);
    std::vector<std::uint8_t> flips;
    std::string word;
    for (std::size_t i = open + 1; i <= close && i < rBlock.size(); ++i) {
        const char c = rBlock[i];
        if (i < close && std::isspace(static_cast<unsigned char>(c)) == 0) {
            word += c;
        } else if (!word.empty()) {
            flips.push_back(word == "1" || word[0] == 't' || word[0] == 'y' || word == "on" ? 1
                                                                                            : 0);
            word.clear();
        }
    }
    if (rBlock[open] == '{')
        flips.assign(Count, flips.empty() ? 0 : flips.front());
    return flips;
}

/// Parse an **ASCII** `cellZones`/`faceZones`/`pointZones` file body (the
/// comment-and-header-stripped text). `parse_zone_file_binary`, further
/// down, is the binary counterpart -- it cannot reuse this one, since
/// `strip_comments_and_header`'s comment-removal pass is unsafe to run over
/// a binary body.
std::vector<Zone> parse_zone_file(const std::string& rBody, const char* pLabelKey) {
    std::vector<Zone> zones;
    for (const auto& [name, block] : foam_named_blocks(rBody))
        zones.push_back({name, foam_zone_label_list(block, pLabelKey), {}});
    if (std::string_view(pLabelKey) == "faceLabels") {
        std::size_t i = 0;
        for (const auto& [name, block] : foam_named_blocks(rBody)) {
            zones[i].mFlip = foam_zone_flip_map(block, zones[i].mIds.size());
            ++i;
        }
    }
    return zones;
}

// ---- binary parsers ----

/// Just past the `FoamFile` header, whose `meta` block of names has braces of its own
/// (0 without a header).
std::size_t foam_body_start(std::string_view Raw) {
    const std::size_t head = Raw.find("FoamFile");
    std::size_t p = head == std::string_view::npos ? head : Raw.find('{', head);
    if (p == std::string_view::npos)
        return 0;
    int depth = 0;
    for (; p < Raw.size(); ++p) {
        if (Raw[p] == '{')
            ++depth;
        else if (Raw[p] == '}' && --depth == 0)
            return p + 1;
    }
    return Raw.size();
}

/// Whether the next number from @p Pos is the count 0: a binary list with no entries is
/// written as that count alone, without the brackets the readers look for.
bool foam_binary_list_is_empty(std::string_view Raw, std::size_t Pos) {
    const std::size_t digit = Raw.find_first_of("0123456789(", Pos);
    if (digit == std::string_view::npos || Raw[digit] != '0')
        return false;
    return digit + 1 >= Raw.size() || std::isdigit(static_cast<unsigned char>(Raw[digit + 1])) == 0;
}

// Return (N, offset just after the outer '(').
std::pair<std::int64_t, std::size_t> data_start(std::string_view rRaw) {
    std::size_t end = rRaw.find('}');
    if (end == std::string::npos)
        throw ReadError("OpenFOAM: no FoamFile header");
    std::size_t lp = rRaw.find('(', end);
    if (lp == std::string::npos)
        throw ReadError("OpenFOAM: no data list '('");
    // last integer between end and lp
    std::int64_t n = 0;
    bool found = false;
    std::size_t i = end;
    while (i < lp) {
        if (std::isdigit(static_cast<unsigned char>(rRaw[i]))) {
            std::int64_t v = 0;
            while (i < lp && std::isdigit(static_cast<unsigned char>(rRaw[i])))
                v = v * 10 + (rRaw[i++] - '0');
            n = v;
            found = true;
        } else {
            ++i;
        }
    }
    if (!found)
        throw ReadError("OpenFOAM: no element count before '('");
    return {n, lp + 1};
}

/// The width of a binary list's numbers. A header with an `arch` entry names it (@p Declared);
/// the OpenFOAM Foundation's files have none, and then it is the width, @p First or the other of
/// 4 and 8, that puts the list's closing `)` where one is, with a space or `;` after it.
int foam_number_width(std::string_view Raw, std::size_t Start, std::int64_t Count,
                      std::size_t PerEntry, int Declared, int First) {
    if (Count <= 0 || Raw.substr(0, foam_body_start(Raw)).find("arch") != std::string_view::npos)
        return Declared;
    for (const int width : {First, 12 - First}) {
        const std::size_t entry = PerEntry * static_cast<std::size_t>(width);
        if (Start > Raw.size() || static_cast<std::uint64_t>(Count) > (Raw.size() - Start) / entry)
            continue;
        const std::size_t end = Start + static_cast<std::size_t>(Count) * entry;
        if (end < Raw.size() && Raw[end] == ')' &&
            (end + 1 == Raw.size() || Raw[end + 1] == ';' ||
             std::isspace(static_cast<unsigned char>(Raw[end + 1])) != 0))
            return width;
    }
    return Declared;
}

/// A binary list of @p Count entries of @p EntryBytes each, starting at
/// @p Start, must lie inside the file: the count comes from the file's own
/// text, so a truncated or edited file would otherwise be read past its end.
void foam_check_binary_extent(std::string_view rRaw, std::size_t Start, std::int64_t Count,
                              std::size_t EntryBytes, const char* pWhat) {
    if (Count < 0 || Start > rRaw.size() ||
        static_cast<std::uint64_t>(Count) > (rRaw.size() - Start) / EntryBytes)
        throw ReadError(detail::format_compat(
            "OpenFOAM: binary {} list of {} entries runs past the end of the file", pWhat, Count));
}

std::vector<std::array<double, 3>> read_binary_points(std::string_view rRaw, int scalar_bytes) {
    auto [n, start] = data_start(rRaw);
    scalar_bytes = foam_number_width(rRaw, start, n, 3, scalar_bytes, 8);
    foam_check_binary_extent(rRaw, start, n, 3 * static_cast<std::size_t>(scalar_bytes), "points");
    std::vector<std::array<double, 3>> pts(static_cast<std::size_t>(n));
    const char* base = rRaw.data() + start;
    for (std::int64_t i = 0; i < n; ++i) {
        for (int j = 0; j < 3; ++j) {
            std::size_t off = (static_cast<std::size_t>(i) * 3 + static_cast<std::size_t>(j)) *
                              static_cast<std::size_t>(scalar_bytes);
            pts[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] =
                scalar_bytes == 4 ? static_cast<double>(detail::load_le<float>(base + off))
                                  : detail::load_le<double>(base + off);
        }
    }
    return pts;
}

std::vector<std::int64_t> read_binary_labels(std::string_view rRaw, int label_bytes) {
    if (foam_binary_list_is_empty(rRaw, foam_body_start(rRaw)))
        return {};
    auto [n, start] = data_start(rRaw);
    label_bytes = foam_number_width(rRaw, start, n, 1, label_bytes, 4);
    foam_check_binary_extent(rRaw, start, n, static_cast<std::size_t>(label_bytes), "label");
    std::vector<std::int64_t> out(static_cast<std::size_t>(n));
    const char* base = rRaw.data() + start;
    for (std::int64_t i = 0; i < n; ++i) {
        std::size_t off = static_cast<std::size_t>(i) * static_cast<std::size_t>(label_bytes);
        out[static_cast<std::size_t>(i)] =
            label_bytes == 4 ? static_cast<std::int64_t>(detail::load_le<std::int32_t>(base + off))
                             : detail::load_le<std::int64_t>(base + off);
    }
    return out;
}

/// The two label lists of a `faceCompactList`, the form a binary `faces` file has: where each
/// face starts in the second list (one more entry than there are faces), then every face's
/// points back to back.
FlatFaces read_binary_compact_faces(std::string_view rRaw, int label_bytes) {
    const std::vector<std::int64_t> starts = read_binary_labels(rRaw, label_bytes);
    FlatFaces faces;
    if (starts.empty())
        return faces;
    label_bytes = foam_number_width(rRaw, data_start(rRaw).second,
                                    static_cast<std::int64_t>(starts.size()), 1, label_bytes, 4);
    const auto width = static_cast<std::size_t>(label_bytes);
    const std::size_t rest = data_start(rRaw).second + starts.size() * width + 1;
    if (rest >= rRaw.size())
        throw ReadError("OpenFOAM: the compact face list has no point list");
    if (starts.back() != 0) {
        const std::string_view tail = rRaw.substr(rest);
        const std::size_t open = tail.find('(');
        std::int64_t count = 0;
        const std::size_t digit = tail.find_first_not_of(" \t\r\n");
        if (open == std::string_view::npos || digit >= open ||
            std::from_chars(tail.data() + digit, tail.data() + open, count).ec != std::errc{})
            throw ReadError("OpenFOAM: the compact face list has no point list");
        foam_check_binary_extent(tail, open + 1, count, width, "face points");
        faces.mNodes.resize(static_cast<std::size_t>(count));
        const char* base = tail.data() + open + 1;
        for (std::size_t i = 0; i < faces.mNodes.size(); ++i)
            faces.mNodes[i] =
                label_bytes == 4
                    ? static_cast<std::int64_t>(detail::load_le<std::int32_t>(base + i * width))
                    : detail::load_le<std::int64_t>(base + i * width);
    }
    faces.mOffsets.reserve(starts.size());
    for (std::size_t i = 0; i < starts.size(); ++i) {
        if (i == 0 ? starts[i] != 0 : starts[i] < starts[i - 1])
            throw ReadError("OpenFOAM: the compact face list's starts do not ascend from 0");
        if (i > 0)
            faces.mOffsets.push_back(static_cast<std::size_t>(starts[i]));
    }
    if (faces.mOffsets.back() != faces.mNodes.size())
        throw ReadError("OpenFOAM: the compact face list's starts and points disagree");
    return faces;
}

/// Whether every `n(...)` face of a per-face binary list closes where labels of @p Width bytes
/// put its bracket.
bool foam_faces_close(std::string_view Raw, std::size_t Pos, std::int64_t NumFaces,
                      std::size_t Width) {
    for (std::int64_t i = 0; i < NumFaces; ++i) {
        const std::size_t digit = Raw.find_first_not_of(" \t\r\n", Pos);
        std::uint64_t count = 0;
        if (digit == std::string_view::npos)
            return false;
        const auto r = std::from_chars(Raw.data() + digit, Raw.data() + Raw.size(), count);
        const auto open = static_cast<std::size_t>(r.ptr - Raw.data());
        if (r.ec != std::errc{} || open >= Raw.size() || Raw[open] != '(' ||
            count > (Raw.size() - open) / Width)
            return false;
        Pos = open + 1 + static_cast<std::size_t>(count) * Width;
        if (Pos >= Raw.size() || Raw[Pos] != ')')
            return false;
        ++Pos;
    }
    return true;
}

FlatFaces read_binary_faces(std::string_view rRaw, int label_bytes) {
    if (foam_header_class(rRaw) == "faceCompactList")
        return read_binary_compact_faces(rRaw, label_bytes);
    auto [nfaces, pos] = data_start(rRaw);
    if (label_bytes == 8 && !foam_faces_close(rRaw, pos, nfaces, 8) &&
        foam_faces_close(rRaw, pos, nfaces, 4))
        label_bytes = 4;
    foam_check_binary_extent(rRaw, pos, nfaces, 1, "faces");
    FlatFaces faces;
    faces.Reserve(static_cast<std::size_t>(nfaces), 4);
    std::size_t p = pos;
    for (std::int64_t i = 0; i < nfaces; ++i) {
        std::size_t lp = rRaw.find('(', p);
        if (lp == std::string::npos)
            throw ReadError("OpenFOAM: missing '(' in faces");
        std::int64_t count = std::strtoll(std::string(rRaw.substr(p, lp - p)).c_str(), nullptr, 10);
        std::size_t blob = lp + 1;
        foam_check_binary_extent(rRaw, blob, count, static_cast<std::size_t>(label_bytes), "face");
        for (std::int64_t j = 0; j < count; ++j) {
            std::size_t off =
                blob + static_cast<std::size_t>(j) * static_cast<std::size_t>(label_bytes);
            faces.mNodes.push_back(
                label_bytes == 4
                    ? static_cast<std::int64_t>(detail::load_le<std::int32_t>(rRaw.data() + off))
                    : detail::load_le<std::int64_t>(rRaw.data() + off));
        }
        faces.mOffsets.push_back(faces.mNodes.size());
        p = blob + static_cast<std::size_t>(count) * static_cast<std::size_t>(label_bytes) + 1;
    }
    return faces;
}

/**
 * @brief Binary counterpart of `parse_zone_file`.
 *
 * A zone file's *structure* (zone count, names, `{`/`}`, the `type ...;`
 * line, the `List<label>` keyword and its own decimal count) stays plain
 * text even under `format binary;` -- only each zone's id payload is raw
 * bytes. That payload can legitimately contain a byte equal to `{`, `}` or
 * `/` (a small id's low byte routinely does, e.g. `123` as little-endian
 * `int32` starts with `0x7B` == `{`), so this walks the text directly on
 * the **raw, unstripped** file bytes -- never through `strip_comments_and_header`,
 * whose comment-removal pass scans the whole body and would desync on
 * exactly those bytes -- and explicitly skips `count * LabelBytes` bytes as
 * one opaque unit wherever it recognizes @p pLabelKey, instead of ever
 * scanning byte-by-byte across a blob for a delimiter.
 */
std::vector<Zone> parse_zone_file_binary(std::string_view rRaw, const char* pLabelKey,
                                         int LabelBytes) {
    std::vector<Zone> zones;
    auto [nzones, pos] = data_start(rRaw);
    std::size_t p = pos;
    for (std::int64_t z = 0; z < nzones; ++z) {
        while (p < rRaw.size() && std::isspace(static_cast<unsigned char>(rRaw[p])))
            ++p;
        const std::size_t name_start = p;
        while (p < rRaw.size() && !std::isspace(static_cast<unsigned char>(rRaw[p])))
            ++p;
        const std::string name(rRaw.substr(name_start, p - name_start));

        const std::size_t brace = rRaw.find('{', p);
        if (brace == std::string_view::npos)
            throw ReadError("OpenFOAM: zone '" + name + "' has no opening '{'");
        const std::size_t key_pos = rRaw.find(pLabelKey, brace + 1);
        if (key_pos == std::string_view::npos)
            throw ReadError("OpenFOAM: zone '" + name + "' has no '" + pLabelKey + "'");
        const std::size_t lparen = rRaw.find_first_of("(;", key_pos);
        if (lparen == std::string_view::npos)
            throw ReadError("OpenFOAM: zone '" + name + "' has no '(' after '" + pLabelKey + "'");
        if (rRaw[lparen] == ';') {  // `List<label> 0;`: no member, so no brackets
            const std::size_t end = rRaw.find('}', lparen);
            if (end == std::string_view::npos)
                throw ReadError("OpenFOAM: zone '" + name + "' has no closing '}'");
            zones.push_back({name, {}, {}});
            p = end + 1;
            continue;
        }

        std::int64_t count = 0;
        bool found = false;
        for (std::size_t i = key_pos; i < lparen; ++i)
            if (std::isdigit(static_cast<unsigned char>(rRaw[i]))) {
                std::int64_t v = 0;
                while (i < lparen && std::isdigit(static_cast<unsigned char>(rRaw[i])))
                    v = v * 10 + (rRaw[i++] - '0');
                count = v;
                found = true;
            }
        if (!found)
            throw ReadError("OpenFOAM: zone '" + name + "' has no count before '('");

        LabelBytes = foam_number_width(rRaw, lparen + 1, count, 1, LabelBytes, 4);
        foam_check_binary_extent(rRaw, lparen + 1, count, static_cast<std::size_t>(LabelBytes),
                                 "zone");
        std::vector<std::int64_t> ids(static_cast<std::size_t>(count));
        const char* base = rRaw.data() + lparen + 1;
        for (std::int64_t i = 0; i < count; ++i) {
            const std::size_t off =
                static_cast<std::size_t>(i) * static_cast<std::size_t>(LabelBytes);
            ids[static_cast<std::size_t>(i)] =
                LabelBytes == 4
                    ? static_cast<std::int64_t>(detail::load_le<std::int32_t>(base + off))
                    : detail::load_le<std::int64_t>(base + off);
        }
        zones.push_back({name, std::move(ids), {}});

        // Resume the text scan only *after* the raw blob -- everything from
        // here to this zone's own closing '}' (its `);` terminator, the
        // closing brace) is plain text again.
        const std::size_t blob_end =
            lparen + 1 + static_cast<std::size_t>(count) * static_cast<std::size_t>(LabelBytes);
        const std::size_t zone_close = rRaw.find('}', blob_end);
        if (zone_close == std::string_view::npos)
            throw ReadError("OpenFOAM: zone '" + name + "' has no closing '}'");
        // `flipMap List<bool> N (N bytes of 0 or 1);`
        const std::string_view after = rRaw.substr(blob_end, zone_close - blob_end);
        const std::size_t flip_key = after.find("flipMap");
        const std::size_t flips =
            flip_key == std::string_view::npos ? flip_key : after.find('(', flip_key);
        if (count > 0 && flips != std::string_view::npos &&
            after.size() - flips - 1 >= static_cast<std::size_t>(count)) {
            std::vector<std::uint8_t>& r_flip = zones.back().mFlip;
            r_flip.resize(static_cast<std::size_t>(count));
            for (std::size_t i = 0; i < r_flip.size(); ++i)
                r_flip[i] = after[flips + 1 + i] == 0 ? 0 : 1;
        }
        p = zone_close + 1;
    }
    return zones;
}

// ---- dispatch readers ----

/// Whether a binary `cellSet`/`faceSet`/`pointSet` holds text: OpenFOAM writes a hash table's
/// keys as text whatever the file's format, while meshio++ before v24 wrote raw labels.
bool foam_is_text_set(std::string_view Raw) {
    const std::string cls = foam_header_class(Raw);
    if (cls != "cellSet" && cls != "faceSet" && cls != "pointSet")
        return false;
    const std::size_t open = Raw.find_first_of("({", foam_body_start(Raw));
    if (open == std::string_view::npos)
        return true;
    const std::size_t end = Raw.find_first_not_of("0123456789 \t\r\n", open + 1);
    return end != std::string_view::npos && (Raw[end] == ')' || Raw[end] == '}');
}

std::vector<std::array<double, 3>> read_points(const fs::path& rPath) {
    const FoamText source = read_whole(rPath.string());
    const std::string_view raw = source.View();
    const FoamFormat fmt = detect_format(raw);
    if (fmt.mBinary)
        return read_binary_points(raw, fmt.mScalarBytes);
    return parse_points_ascii(strip_comments_and_header(raw));
}

FlatFaces read_faces(const fs::path& rPath) {
    const FoamText source = read_whole(rPath.string());
    const std::string_view raw = source.View();
    const FoamFormat fmt = detect_format(raw);
    if (fmt.mBinary)
        return read_binary_faces(raw, fmt.mLabelBytes);
    return parse_faces_ascii(strip_comments_and_header(raw));
}

std::vector<std::int64_t> read_int_list(const fs::path& rPath) {
    const FoamText source = read_whole(rPath.string());
    const std::string_view raw = source.View();
    const FoamFormat fmt = detect_format(raw);
    if (fmt.mBinary && !foam_is_text_set(raw))
        return read_binary_labels(raw, fmt.mLabelBytes);
    return parse_int_list_ascii(strip_comments_and_header(raw));
}

// ---- geometry ----

// The face-to-cell kernel (triple, match_top, build_*, reconstruct_cell) is
// shared with the Fluent reader: formats/face_cells_common.hpp.
using face_cells::P3;

// ---- decomposed (processorN) cases (v11.4.0, roadmap §1 tier B2) ----

/// A single `polyMesh`'s raw, un-reconstructed file contents -- what
/// `read_openfoam` used to read inline before it could also come from
/// `reconstruct_decomposed`.

/// Refuse a polyMesh whose lists disagree, before anything indexes one list
/// with another's values: a face naming a point that is not there, an owner list of another
/// length than the faces, a neighbour list longer than them, a negative owner, a cell id the lists
/// cannot account for, a patch reaching past the last face. A short points
/// list (one line skipped for having fewer than three numbers, or a list the
/// parser read nothing from) used to leave the cell reconstruction reading past
/// the points.
void foam_check_polymesh(const RawPolyMesh& rRaw) {
    const std::size_t n_points = rRaw.mPoints.size();
    const std::size_t n_faces = rRaw.mFaces.NumFaces();
    for (std::size_t f = 0; f < n_faces; ++f)
        for (const std::int64_t id : rRaw.mFaces.Face(f))
            if (id < 0 || static_cast<std::uint64_t>(id) >= n_points)
                throw ReadError(detail::format_compat(
                    "OpenFOAM: face {} names point {}, but the mesh has {} points", f, id,
                    n_points));
    if (rRaw.mOwner.size() != n_faces)
        throw ReadError(detail::format_compat("OpenFOAM: owner lists {} faces, but the mesh has {}",
                                              rRaw.mOwner.size(), n_faces));
    if (rRaw.mNeighbour.size() > n_faces)
        throw ReadError(
            detail::format_compat("OpenFOAM: neighbour lists {} faces, but the mesh has {}",
                                  rRaw.mNeighbour.size(), n_faces));
    const std::uint64_t n_ids = rRaw.mOwner.size() + rRaw.mNeighbour.size();
    for (std::size_t f = 0; f < rRaw.mOwner.size(); ++f) {
        const std::int64_t id = rRaw.mOwner[f];
        if (id < 0 || static_cast<std::uint64_t>(id) >= n_ids)
            throw ReadError(detail::format_compat("OpenFOAM: face {} has owner {}", f, id));
    }
    for (std::size_t f = 0; f < rRaw.mNeighbour.size(); ++f) {
        const std::int64_t id = rRaw.mNeighbour[f];
        if (id < -1 || (id >= 0 && static_cast<std::uint64_t>(id) >= n_ids))
            throw ReadError(detail::format_compat("OpenFOAM: face {} has neighbour {}", f, id));
    }
    for (const Patch& patch : rRaw.mBoundary)
        if (patch.mStartFace < 0 || patch.mNFaces < 0 ||
            static_cast<std::uint64_t>(patch.mStartFace) +
                    static_cast<std::uint64_t>(patch.mNFaces) >
                n_faces)
            throw ReadError(detail::format_compat(
                "OpenFOAM: patch '{}' covers faces {} to {}, but the mesh has {} faces",
                patch.mName, patch.mStartFace, patch.mStartFace + patch.mNFaces, n_faces));
}

RawPolyMesh read_raw_polymesh(const fs::path& rPoly) {
    RawPolyMesh raw;
    raw.mPoints = read_points(rPoly / "points");
    raw.mFaces = read_faces(rPoly / "faces");
    raw.mOwner = read_int_list(rPoly / "owner");
    if (foam_file_exists(rPoly / "neighbour"))
        raw.mNeighbour = read_int_list(rPoly / "neighbour");
    if (foam_file_exists(rPoly / "boundary"))
        raw.mBoundary = parse_boundary(
            strip_comments_and_header(read_whole((rPoly / "boundary").string()).View()));
    foam_check_polymesh(raw);
    return raw;
}

/// One processor's `polyMesh` plus the addressing lists that map its local
/// ids back onto the undecomposed case's global ones.
struct ProcMesh {
    RawPolyMesh mRaw;
    std::vector<std::int64_t> mPointAddr;     ///< local point -> global point id
    std::vector<std::int64_t> mCellAddr;      ///< local cell -> global cell id
    std::vector<std::int64_t> mFaceAddr;      ///< local face -> signed (global face id + 1)
    std::vector<std::int64_t> mBoundaryAddr;  ///< local patch -> global patch id, -1 if none
};

/// Refuse addressing that does not fit its processor's mesh, before the reconstruction indexes one
/// with the other: one entry per point and face, one for every cell the faces name, no negative
/// point or cell id and no zero face id (they are signed and start at 1).
void foam_check_addressing(const ProcMesh& rProc, std::size_t Proc) {
    const auto refuse = [&](const char* pWhat) {
        throw ReadError(detail::format_compat(
            "OpenFOAM: processor{}: {}ProcAddressing does not fit its mesh", Proc, pWhat));
    };
    const auto negative = [](std::int64_t Id) { return Id < 0; };
    if (rProc.mPointAddr.size() != rProc.mRaw.mPoints.size() ||
        std::any_of(rProc.mPointAddr.begin(), rProc.mPointAddr.end(), negative))
        refuse("point");
    std::int64_t last_cell = -1;
    for (const std::int64_t id : rProc.mRaw.mOwner)
        last_cell = std::max(last_cell, id);
    for (const std::int64_t id : rProc.mRaw.mNeighbour)
        last_cell = std::max(last_cell, id);
    if (last_cell >= static_cast<std::int64_t>(rProc.mCellAddr.size()) ||
        std::any_of(rProc.mCellAddr.begin(), rProc.mCellAddr.end(), negative))
        refuse("cell");
    if (rProc.mFaceAddr.size() != rProc.mRaw.mFaces.NumFaces() ||
        std::any_of(rProc.mFaceAddr.begin(), rProc.mFaceAddr.end(), [](std::int64_t Id) {
            return Id == 0 || Id == std::numeric_limits<std::int64_t>::min();
        }))
        refuse("face");
}

/// Refuse a global id far beyond what the processors hold together, which only damage explains and
/// which would size the global arrays. Not the exact count: a case may lack some processors.
void foam_check_global_id(const char* pWhat, std::int64_t Last, std::size_t Held) {
    if (Last / 1000 > static_cast<std::int64_t>(Held) + 1000)
        throw ReadError(detail::format_compat(
            "OpenFOAM: a processor names global {} {}, but they hold {} between them", pWhat, Last,
            Held));
}

/// The processor-local face (and its orientation) claiming a given global
/// face id -- one entry for a face interior to one processor or an original
/// external boundary face, two for a face split by decomposition.
struct DecompFaceClaim {
    std::int64_t mProc = -1;
    std::int64_t mLocalFace = -1;
    bool mFlipped = false;
};

/// The local patch containing local face @p LocalFace, or `npos`.
std::size_t foam_patch_of_local_face(const std::vector<Patch>& rBoundary, std::int64_t LocalFace) {
    for (std::size_t p = 0; p < rBoundary.size(); ++p)
        if (LocalFace >= rBoundary[p].mStartFace &&
            LocalFace < rBoundary[p].mStartFace + rBoundary[p].mNFaces)
            return p;
    return static_cast<std::size_t>(-1);
}

/// The sorted processor indices of a decomposed case's `<root>/processorN/`
/// directories that carry a `constant/polyMesh` -- not assumed contiguous.
std::vector<std::size_t> foam_processor_ids(const fs::path& rCaseRoot) {
    std::vector<std::size_t> ids;
    std::error_code ec;
    for (const auto& entry : fs::directory_iterator(rCaseRoot, ec)) {
        const std::string name = entry.path().filename().string();
        if (!name.starts_with("processor"))
            continue;
        const std::string digits = name.substr(std::strlen("processor"));
        if (digits.empty() || digits.find_first_not_of("0123456789") != std::string::npos)
            continue;
        if (fs::exists(entry.path() / "constant" / "polyMesh"))
            ids.push_back(static_cast<std::size_t>(std::strtoll(digits.c_str(), nullptr, 10)));
    }
    std::sort(ids.begin(), ids.end());
    return ids;
}

bool foam_collated_dir(const fs::path& rCaseRoot, fs::path& rOutDir, std::size_t& rNProcs) {
    std::error_code ec;
    for (const auto& entry : fs::directory_iterator(rCaseRoot, ec)) {
        if (!entry.is_directory(ec))
            continue;
        const std::string name = entry.path().filename().string();
        if (!name.starts_with("processors"))
            continue;
        const std::string digits = name.substr(std::strlen("processors"));
        if (digits.empty() || digits.find_first_not_of("0123456789") != std::string::npos)
            continue;
        const auto n = static_cast<std::size_t>(std::strtoll(digits.c_str(), nullptr, 10));
        if (n > 0 && fs::exists(entry.path() / "constant" / "polyMesh", ec)) {
            rOutDir = entry.path();
            rNProcs = n;
            return true;
        }
    }
    return false;
}

namespace {

void foam_skip_ws_comments(std::string_view rBuf, std::size_t& rPos) {
    while (rPos < rBuf.size()) {
        const char c = rBuf[rPos];
        if (c == ' ' || c == '\t' || c == '\r' || c == '\n') {
            ++rPos;
        } else if (c == '/' && rPos + 1 < rBuf.size() && rBuf[rPos + 1] == '/') {
            const std::size_t nl = rBuf.find('\n', rPos + 2);
            rPos = nl == std::string_view::npos ? rBuf.size() : nl + 1;
        } else if (c == '/' && rPos + 1 < rBuf.size() && rBuf[rPos + 1] == '*') {
            const std::size_t end = rBuf.find("*/", rPos + 2);
            rPos = end == std::string_view::npos ? rBuf.size() : end + 2;
        } else {
            break;
        }
    }
}

bool foam_read_uint(std::string_view rBuf, std::size_t& rPos, std::size_t& rVal) {
    foam_skip_ws_comments(rBuf, rPos);
    if (rPos >= rBuf.size() || rBuf[rPos] < '0' || rBuf[rPos] > '9')
        return false;
    std::size_t v = 0;
    while (rPos < rBuf.size() && rBuf[rPos] >= '0' && rBuf[rPos] <= '9') {
        v = v * 10 + static_cast<std::size_t>(rBuf[rPos] - '0');
        ++rPos;
    }
    rVal = v;
    return true;
}

/// `len(bytes)` blocks from @p Pos to the end of the text, only comments between them; false
/// when the text is anything else.
bool foam_scan_collated_blocks(std::string_view rBuf, std::size_t Pos,
                               std::vector<std::string_view>& rOut) {
    std::vector<std::string_view> out;
    for (;;) {
        foam_skip_ws_comments(rBuf, Pos);
        if (Pos >= rBuf.size())
            break;
        std::size_t len = 0;
        if (!foam_read_uint(rBuf, Pos, len))
            return false;
        foam_skip_ws_comments(rBuf, Pos);
        if (Pos >= rBuf.size() || rBuf[Pos] != '(')
            return false;
        ++Pos;
        if (len >= rBuf.size() - Pos || rBuf[Pos + len] != ')')
            return false;
        out.push_back(rBuf.substr(Pos, len));
        Pos += len + 1;
    }
    if (out.empty())
        return false;
    rOut = std::move(out);
    return true;
}

void foam_uncollate_file(const fs::path& rSrc, const fs::path& rDstRoot, const fs::path& rRelPath,
                         std::size_t NProcs) {
    const FoamText text = read_whole(rSrc.string());
    const std::string_view view = text.View();
    const std::size_t ff = view.find("FoamFile");
    if (ff == std::string_view::npos)
        return;
    const std::size_t rb = view.find('}', ff);
    if (rb == std::string_view::npos ||
        view.substr(ff, rb - ff).find("decomposedBlockData") == std::string_view::npos)
        return;
    const std::vector<std::string_view> blocks = foam_parse_collated_blocks(view, NProcs);
    // Only the first block has a header: the others are the bare list or dictionary, in the
    // format and of the class the file's own header names under `data.`.
    const std::string_view header = view.substr(ff, foam_body_start(view) - ff);
    const auto entry = [&](std::string_view Key) {
        const std::size_t at = header.find(Key);
        if (at == std::string_view::npos)
            return std::string();
        const std::string_view line = header.substr(at, header.find('\n', at) - at);
        return std::string(foam_trim(line.substr(Key.size(), line.rfind(';') - Key.size())));
    };
    const std::string format = entry("data.format");
    const std::string arch = entry("arch");
    const std::string cls = entry("data.class");
    std::string block_header = "FoamFile\n{\n    format " + (format.empty() ? "ascii" : format) +
                               ";\n    class " + cls + ";\n";
    if (!arch.empty())
        block_header += "    arch " + arch + ";\n";
    block_header += "}\n";
    for (std::size_t k = 0; k < blocks.size(); ++k) {
        const fs::path dst = rDstRoot / ("processor" + std::to_string(k)) / rRelPath;
        std::error_code ec;
        fs::create_directories(dst.parent_path(), ec);
        auto os = detail::make_classic_ofstream(dst.string(), std::ios::binary);
        if (!os)
            throw ReadError("OpenFOAM: could not stage collated block to " + dst.string());
        if (blocks[k].substr(0, 4096).find("FoamFile") == std::string_view::npos)
            os << block_header;
        os.write(blocks[k].data(), static_cast<std::streamsize>(blocks[k].size()));
    }
}

}  // namespace

std::vector<std::string_view> foam_parse_collated_blocks(std::string_view rBuf,
                                                         std::size_t ExpectedN) {
    std::size_t pos = 0;
    const std::size_t ff = rBuf.find("FoamFile");
    if (ff != std::string_view::npos) {
        const std::size_t lb = rBuf.find('{', ff);
        if (lb != std::string_view::npos) {
            int depth = 0;
            pos = lb;
            while (pos < rBuf.size()) {
                const char c = rBuf[pos++];
                depth += c == '{' ? 1 : c == '}' ? -1 : 0;
                if (depth == 0)
                    break;
            }
        }
    }
    // OpenFOAM writes the blocks one after the other to the end of the file.
    std::vector<std::string_view> blocks;
    if (foam_scan_collated_blocks(rBuf, pos, blocks)) {
        if (ExpectedN > 0 && blocks.size() != ExpectedN)
            throw ReadError("OpenFOAM: decomposedBlockData holds " + std::to_string(blocks.size()) +
                            " block(s), expected " + std::to_string(ExpectedN));
        return blocks;
    }
    // Otherwise a list of blocks, `N ( len(...) len(...) )`.
    std::size_t declared = 0;
    foam_read_uint(rBuf, pos, declared);  // optional; the blocks are counted as they come
    foam_skip_ws_comments(rBuf, pos);
    if (pos >= rBuf.size() || rBuf[pos] != '(')
        throw ReadError("OpenFOAM: decomposedBlockData missing opening '('");
    ++pos;
    std::vector<std::string_view> out;
    for (;;) {
        foam_skip_ws_comments(rBuf, pos);
        if (pos >= rBuf.size())
            throw ReadError("OpenFOAM: decomposedBlockData ended before closing ')'");
        if (rBuf[pos] == ')') {
            ++pos;
            break;
        }
        std::size_t len = 0;
        if (!foam_read_uint(rBuf, pos, len))
            throw ReadError("OpenFOAM: decomposedBlockData expected block byte length");
        foam_skip_ws_comments(rBuf, pos);
        if (pos >= rBuf.size() || rBuf[pos] != '(')
            throw ReadError("OpenFOAM: decomposedBlockData block missing opening '('");
        ++pos;
        if (len > rBuf.size() - pos)
            throw ReadError("OpenFOAM: decomposedBlockData block length exceeds file size");
        out.push_back(rBuf.substr(pos, len));
        pos += len;
        if (pos < rBuf.size() && rBuf[pos] == ')') {
            ++pos;
        } else {
            foam_skip_ws_comments(rBuf, pos);
            if (pos >= rBuf.size() || rBuf[pos] != ')')
                throw ReadError("OpenFOAM: decomposedBlockData block missing closing ')'");
            ++pos;
        }
    }
    if (ExpectedN > 0 && out.size() != ExpectedN)
        throw ReadError("OpenFOAM: decomposedBlockData holds " + std::to_string(out.size()) +
                        " block(s), expected " + std::to_string(ExpectedN));
    return out;
}

CollatedCase::CollatedCase(const fs::path& rCollatedDir, std::size_t NProcs) {
    static std::atomic<std::uint64_t> s_seq{0};
    std::error_code ec;
    // create_directory fails on an existing path, so an attacker-planted directory or
    // symlink in the shared temp dir is never reused (or deleted); retry with a new name.
    std::random_device rd;
    for (int attempt = 0; attempt < 64; ++attempt) {
        const std::uint64_t id = ++s_seq;
        const fs::path candidate =
            fs::temp_directory_path() /  // NOSONAR(cpp:S5443): only ever a new directory, above
            ("meshioplusplus_foam_collated_" + std::to_string(id) + "_" + std::to_string(rd()));
        if (fs::create_directory(candidate, ec) && !ec) {
            mRoot = candidate;
            break;
        }
    }
    if (mRoot.empty())
        throw ReadError("OpenFOAM: cannot create a temporary directory");
    const fs::path poly = rCollatedDir / "constant" / "polyMesh";
    for (const auto& entry : fs::directory_iterator(poly, ec)) {
        if (!entry.is_regular_file(ec))
            continue;
        const std::string name = foam_strip_gz(entry.path().filename().string());
        foam_uncollate_file(entry.path(), mRoot, fs::path("constant") / "polyMesh" / name, NProcs);
    }
    for (const std::string& name : foam_field_files(poly / "sets"))
        foam_uncollate_file(poly / "sets" / name, mRoot,
                            fs::path("constant") / "polyMesh" / "sets" / name, NProcs);
    for (const auto& tentry : fs::directory_iterator(rCollatedDir, ec)) {
        if (!tentry.is_directory(ec))
            continue;
        const std::string tname = tentry.path().filename().string();
        double tval = 0.0;
        if (!foam_parse_time_dir_name(tname, tval))
            continue;
        for (const auto& fentry : fs::directory_iterator(tentry.path(), ec)) {
            if (!fentry.is_regular_file(ec))
                continue;
            const std::string fname = foam_strip_gz(fentry.path().filename().string());
            foam_uncollate_file(fentry.path(), mRoot, fs::path(tname) / fname, NProcs);
        }
    }
}

CollatedCase::~CollatedCase() {
    Reset();
}

void CollatedCase::Reset() {
    if (!mRoot.empty()) {
        std::error_code ec;
        fs::remove_all(mRoot, ec);
        mRoot.clear();
    }
}

/**
 * @brief Reassemble a decomposed case's `processorN` directories into one
 * global `RawPolyMesh`, mirroring what `reconstructParMesh` does on disk.
 *
 * Points/cells/faces are placed at the global ids their processor's own
 * `*ProcAddressing` files (plain `labelList`s, read like `owner`) name.
 * A global face claimed by exactly one processor is either an original
 * external boundary face or one interior to that processor alone; claimed by
 * two, it is an internal face `decomposePar` split at a processor boundary --
 * the positive-signed `faceProcAddressing` entry names the true owner side,
 * the negative-signed one the neighbour side (the sign meaning "this local
 * copy is stored reversed relative to the global orientation"). A boundary
 * face's global patch comes from its owning processor's `boundaryProcAddressing`
 * (missing/negative marks a `processor*` inter-rank patch, dropped -- it has no
 * counterpart in the original case).
 */
RawPolyMesh reconstruct_decomposed(const fs::path& rCaseRoot,
                                   const std::vector<std::size_t>& rProcIds) {
    std::vector<ProcMesh> procs(rProcIds.size());
    std::int64_t max_point = -1, max_cell = -1, max_face = -1;
    std::size_t held_points = 0, held_cells = 0, held_faces = 0;
    for (std::size_t k = 0; k < rProcIds.size(); ++k) {
        const fs::path poly =
            rCaseRoot / ("processor" + std::to_string(rProcIds[k])) / "constant" / "polyMesh";
        ProcMesh& pm = procs[k];
        pm.mRaw = read_raw_polymesh(poly);
        pm.mPointAddr = read_int_list(poly / "pointProcAddressing");
        pm.mCellAddr = read_int_list(poly / "cellProcAddressing");
        pm.mFaceAddr = read_int_list(poly / "faceProcAddressing");
        if (foam_file_exists(poly / "boundaryProcAddressing"))
            pm.mBoundaryAddr = read_int_list(poly / "boundaryProcAddressing");
        foam_check_addressing(pm, rProcIds[k]);
        held_points += pm.mPointAddr.size();
        held_cells += pm.mCellAddr.size();
        held_faces += pm.mFaceAddr.size();
        for (std::int64_t v : pm.mPointAddr)
            max_point = std::max(max_point, v);
        for (std::int64_t v : pm.mCellAddr)
            max_cell = std::max(max_cell, v);
        for (std::int64_t v : pm.mFaceAddr)
            max_face = std::max(max_face, std::abs(v) - 1);
    }
    foam_check_global_id("point", max_point, held_points);
    foam_check_global_id("cell", max_cell, held_cells);
    foam_check_global_id("face", max_face, held_faces);
    const std::size_t n_points = static_cast<std::size_t>(max_point + 1);
    const std::size_t n_faces = static_cast<std::size_t>(max_face + 1);

    P3 points(n_points);
    for (const ProcMesh& pm : procs)
        for (std::size_t i = 0; i < pm.mPointAddr.size(); ++i)
            points[static_cast<std::size_t>(pm.mPointAddr[i])] = pm.mRaw.mPoints[i];

    // Every processor-local face that claims a given global id.
    std::vector<std::array<DecompFaceClaim, 2>> claims(n_faces);
    std::vector<std::uint8_t> n_claims(n_faces, 0);
    for (std::size_t k = 0; k < procs.size(); ++k) {
        const auto& fa = procs[k].mFaceAddr;
        for (std::size_t i = 0; i < fa.size(); ++i) {
            const std::size_t g = static_cast<std::size_t>(std::abs(fa[i]) - 1);
            if (n_claims[g] < 2)  // a face has two sides
                claims[g][n_claims[g]++] = {static_cast<std::int64_t>(k),
                                            static_cast<std::int64_t>(i), fa[i] < 0};
        }
    }

    std::vector<Face> internal_faces;
    std::vector<std::int64_t> internal_owner, internal_neighbour, internal_gids;
    std::map<std::int64_t, std::vector<std::int64_t>> patch_gids;
    // Global patch id -> its (name, type) plus the member faces' node rings
    // and owner cells, in the order they are found.
    std::map<std::int64_t, Patch> patch_table;
    std::map<std::int64_t, std::vector<Face>> patch_faces;
    std::map<std::int64_t, std::vector<std::int64_t>> patch_owners;
    std::map<std::int64_t, std::vector<std::pair<std::size_t, std::int64_t>>> patch_sources;
    std::size_t n_dropped_processor_faces = 0, n_dropped_unclaimed = 0;

    for (std::size_t g = 0; g < n_faces; ++g) {
        if (n_claims[g] == 0) {
            ++n_dropped_unclaimed;  // an id `faceProcAddressing` never actually used
            continue;
        }
        const DecompFaceClaim* owner_claim = nullptr;
        const DecompFaceClaim* neigh_claim = nullptr;
        for (std::uint8_t k = 0; k < std::min<std::uint8_t>(n_claims[g], 2); ++k) {
            const DecompFaceClaim& c = claims[g][k];
            (c.mFlipped ? neigh_claim : owner_claim) = &c;
        }
        if (!owner_claim)
            owner_claim = &claims[g][0];  // defensive: both flipped should not happen

        const ProcMesh& op = procs[static_cast<std::size_t>(owner_claim->mProc)];
        const auto lf = op.mRaw.mFaces.Face(static_cast<std::size_t>(owner_claim->mLocalFace));
        Face gf(lf.size());
        for (std::size_t k = 0; k < lf.size(); ++k)
            gf[k] = op.mPointAddr[static_cast<std::size_t>(lf[k])];
        const std::int64_t owner_cell = op.mCellAddr[static_cast<std::size_t>(
            op.mRaw.mOwner[static_cast<std::size_t>(owner_claim->mLocalFace)])];

        if (neigh_claim) {
            const ProcMesh& np = procs[static_cast<std::size_t>(neigh_claim->mProc)];
            const std::int64_t neigh_cell = np.mCellAddr[static_cast<std::size_t>(
                np.mRaw.mOwner[static_cast<std::size_t>(neigh_claim->mLocalFace)])];
            internal_faces.push_back(std::move(gf));
            internal_owner.push_back(owner_cell);
            internal_neighbour.push_back(neigh_cell);
            internal_gids.push_back(static_cast<std::int64_t>(g));
            continue;
        }

        // A face in the owning processor's internal range with no second claim lies inside
        // that processor: both cells are its own.
        if (static_cast<std::size_t>(owner_claim->mLocalFace) < op.mRaw.mNeighbour.size()) {
            const std::int64_t local_neigh =
                op.mRaw.mNeighbour[static_cast<std::size_t>(owner_claim->mLocalFace)];
            if (local_neigh >= 0 && static_cast<std::size_t>(local_neigh) < op.mCellAddr.size()) {
                internal_faces.push_back(std::move(gf));
                internal_owner.push_back(owner_cell);
                internal_neighbour.push_back(op.mCellAddr[static_cast<std::size_t>(local_neigh)]);
                internal_gids.push_back(static_cast<std::int64_t>(g));
                continue;
            }
        }

        // A genuine boundary face: resolve its global patch via the owning
        // processor's own local patch + `boundaryProcAddressing`.
        const std::size_t local_patch =
            foam_patch_of_local_face(op.mRaw.mBoundary, owner_claim->mLocalFace);
        std::int64_t global_patch = -1;
        if (local_patch != static_cast<std::size_t>(-1) && local_patch < op.mBoundaryAddr.size())
            global_patch = op.mBoundaryAddr[local_patch];
        const bool is_processor_patch =
            global_patch < 0 || (local_patch != static_cast<std::size_t>(-1) &&
                                 op.mRaw.mBoundary[local_patch].mType.starts_with("processor"));
        if (is_processor_patch) {
            ++n_dropped_processor_faces;
            continue;
        }
        if (!patch_table.count(global_patch)) {
            Patch p = op.mRaw.mBoundary[local_patch];  // name/type only; counts recomputed below
            p.mNFaces = 0;
            p.mStartFace = 0;
            patch_table[global_patch] = p;
        }
        patch_faces[global_patch].push_back(std::move(gf));
        patch_owners[global_patch].push_back(owner_cell);
        patch_gids[global_patch].push_back(static_cast<std::int64_t>(g));
        patch_sources[global_patch].emplace_back(
            static_cast<std::size_t>(owner_claim->mProc),
            owner_claim->mLocalFace - op.mRaw.mBoundary[local_patch].mStartFace);
    }
    if (n_dropped_processor_faces > 0)
        log::info("OpenFOAM: reconstructed case drops {} inter-processor patch face(s)",
                  n_dropped_processor_faces);
    if (n_dropped_unclaimed > 0)
        log::warn("OpenFOAM: {} face id(s) in *ProcAddressing were never claimed",
                  n_dropped_unclaimed);

    RawPolyMesh out;
    out.mPoints = std::move(points);
    for (const Face& f : internal_faces)
        out.mFaces.Push(f);
    out.mOwner = internal_owner;
    out.mNeighbour = std::move(internal_neighbour);
    out.mFaceOfGlobal.assign(n_faces, -1);
    for (std::size_t i = 0; i < internal_gids.size(); ++i)
        out.mFaceOfGlobal[static_cast<std::size_t>(internal_gids[i])] =
            static_cast<std::int64_t>(i);
    for (auto& kv : patch_table) {
        kv.second.mStartFace = static_cast<std::int64_t>(out.mFaces.NumFaces());
        for (std::size_t j = 0; j < patch_gids[kv.first].size(); ++j)
            out.mFaceOfGlobal[static_cast<std::size_t>(patch_gids[kv.first][j])] =
                kv.second.mStartFace + static_cast<std::int64_t>(j);
        for (const Face& f : patch_faces[kv.first])
            out.mFaces.Push(f);
        for (std::int64_t c : patch_owners[kv.first])
            out.mOwner.push_back(c);
        kv.second.mNFaces = static_cast<std::int64_t>(out.mFaces.NumFaces()) - kv.second.mStartFace;
        out.mBoundary.push_back(kv.second);
        out.mBoundarySource.push_back(std::move(patch_sources[kv.first]));
    }
    return out;
}

/// One `cellZones`/`faceZones`/`pointZones` file; empty when the file is absent.
/// The zones of @p pFile (`cellZones`, `faceZones` or `pointZones`) of one polyMesh directory,
/// then the topoSets of the same kind (`sets/<name>`) as zones named `set:<name>`.
std::vector<Zone> foam_read_zones(const fs::path& rPoly, const char* pFile, const char* pKey) {
    std::vector<Zone> zones;
    if (foam_file_exists(rPoly / pFile)) {
        const FoamText source = read_whole((rPoly / pFile).string());
        const FoamFormat fmt = detect_format(source.View());
        // strip_comments_and_header's comment-removal pass scans the whole body and is unsafe
        // over raw id bytes -- see parse_zone_file_binary's own doc comment.
        zones = fmt.mBinary ? parse_zone_file_binary(source.View(), pKey, fmt.mLabelBytes)
                            : parse_zone_file(strip_comments_and_header(source.View()), pKey);
    }
    const std::string file = pFile;
    const std::string cls = file == "cellZones"    ? "cellSet"
                            : file == "pointZones" ? "pointSet"
                                                   : "faceSet";
    for (const std::string& name : foam_field_files(rPoly / "sets"))
        if (foam_header_class(read_whole((rPoly / "sets" / name).string()).View()) == cls)
            zones.push_back({"set:" + name, read_int_list(rPoly / "sets" / name), {}});
    return zones;
}

/// A decomposed case's zones of one kind, back in the global numbering: each processor's
/// `<file>` ids go through that processor's `<kind>ProcAddressing` (a face's, through the signed
/// `faceProcAddressing` and then @p pFaceOfGlobal), and a zone's members from every processor are
/// merged, sorted and made unique -- a face on a processor boundary is listed by both. Zones keep
/// the order they first appear in. An id no addressing entry covers is dropped, as is a face that
/// the reconstruction did not keep (a `processor` patch face).
std::vector<Zone> foam_read_decomposed_zones(const fs::path& rCaseRoot,
                                             const std::vector<std::size_t>& rProcIds,
                                             const char* pFile, const char* pKey,
                                             const char* pAddressing,
                                             const std::vector<std::int64_t>* pFaceOfGlobal) {
    std::vector<std::string> order;
    std::map<std::string, std::map<std::int64_t, bool>> merged;  // id -> flipped
    for (const std::size_t proc : rProcIds) {
        const fs::path poly =
            rCaseRoot / ("processor" + std::to_string(proc)) / "constant" / "polyMesh";
        const std::vector<Zone> zones = foam_read_zones(poly, pFile, pKey);
        if (zones.empty())
            continue;
        const std::vector<std::int64_t> addr = read_int_list(poly / pAddressing);
        for (const Zone& z : zones) {
            if (!merged.count(z.mName))
                order.push_back(z.mName);
            std::map<std::int64_t, bool>& out = merged[z.mName];
            for (std::size_t k = 0; k < z.mIds.size(); ++k) {
                const std::int64_t local = z.mIds[k];
                bool flipped = k < z.mFlip.size() && z.mFlip[k] != 0;
                if (local < 0 || static_cast<std::size_t>(local) >= addr.size())
                    continue;
                std::int64_t id = addr[static_cast<std::size_t>(local)];
                if (pFaceOfGlobal) {
                    const std::int64_t g = std::abs(id) - 1;
                    flipped = flipped != (id < 0);  // this processor holds the face turned
                    if (g < 0 || static_cast<std::size_t>(g) >= pFaceOfGlobal->size())
                        continue;
                    id = (*pFaceOfGlobal)[static_cast<std::size_t>(g)];
                    if (id < 0)
                        continue;
                }
                out.emplace(id, flipped);
            }
        }
    }
    std::vector<Zone> result;
    result.reserve(order.size());
    for (const std::string& name : order) {
        Zone zone{name, {}, {}};
        for (const auto& [id, flipped] : merged[name]) {
            zone.mIds.push_back(id);
            zone.mFlip.push_back(flipped ? 1 : 0);
        }
        result.push_back(std::move(zone));
    }
    return result;
}

// ---- time-directory fields (v11.4.0, roadmap §1 tier B2) ----

/// One field's shape: number of components, and whether it belongs on
/// points (`pointScalarField`/`pointVectorField`) rather than cells.

FoamFieldClass foam_field_class(const std::string& rClass) {
    // `volScalarField::Internal` holds the cell values alone, under `value`.
    constexpr std::string_view k_internal = "::Internal";
    std::string cls = rClass;
    if (cls.ends_with(k_internal))
        cls.resize(cls.size() - k_internal.size());
    if (cls == "volScalarField")
        return {1, false, true};
    if (cls == "volVectorField")
        return {3, false, true};
    if (cls == "volSymmTensorField")
        return {6, false, true};
    if (cls == "volTensorField")
        return {9, false, true};
    if (cls == "pointScalarField")
        return {1, true, true};
    if (cls == "pointVectorField")
        return {3, true, true};
    return {0, false, false};  // e.g. surfaceScalarField: no cell/point home
}

/// A field value list: `mFlat` holds `mComponents` entries (uniform) or
/// `mCount * mComponents` (nonuniform), read by `foam_read_internal_field`.

/// Parse `uniform <value>` (`rText` starting AT the `uniform` keyword).
std::vector<double> foam_scan_uniform_value(std::string_view rText, int components) {
    std::size_t p = std::strlen("uniform");
    while (p < rText.size() && std::isspace(static_cast<unsigned char>(rText[p])))
        ++p;
    std::vector<double> out;
    if (components == 1) {
        out.push_back(detail::parse_double(std::string(rText.substr(p))));
        return out;
    }
    const std::size_t lp = rText.find('(', p);
    const std::size_t rp = rText.find(')', lp);
    if (lp == std::string::npos || rp == std::string::npos)
        return out;
    detail::TextStream ss(rText.substr(lp + 1, rp - lp - 1));
    double v = 0.0;
    while (ss >> v)
        out.push_back(v);
    return out;
}

/// Parse `nonuniform List<T>\n<N>\n(\n<entries>\n)` (`rText` starting AT the
/// `nonuniform` keyword) -- ASCII only; the binary variant is read directly
/// via `data_start` in `foam_read_internal_field`, which needs the whole raw
/// buffer rather than a text view.
FoamField foam_scan_nonuniform_list(std::string_view rText, int components) {
    FoamField out;
    // `nonuniform List<T> 8((..) ..)` or `8{..}`: up to ten entries share the count's line.
    std::size_t list_at = std::string_view("nonuniform").size();
    if (const std::size_t gt = rText.find('>'); gt < rText.find_first_of("\n(;"))
        list_at = gt + 1;
    if (const auto list = foam_short_list(rText.substr(list_at))) {
        out.mUniform = list->mUniform;
        out.mCount = list->mCount;
        out.mFlat = foam_list_numbers(list->mInside);
        const std::size_t entries = list->mUniform ? 1 : static_cast<std::size_t>(list->mCount);
        if (out.mFlat.size() != entries * static_cast<std::size_t>(components))
            throw ReadError("OpenFOAM: a field's list does not hold the values its count names");
        return out;
    }
    detail::TextCursor lines(rText);
    bool have_n = false;
    std::int64_t n = 0;
    while (!lines.AtEnd()) {
        const std::string_view s = foam_trim(lines.Line());
        if (s.empty())
            continue;
        if (!have_n) {
            if (s.find_first_not_of("0123456789") == std::string_view::npos) {
                n = detail::strtoll_token(s);
                have_n = true;
            }
            continue;
        }
        if (s == "(")
            break;
    }
    out.mCount = n;
    out.mFlat.reserve(std::min<std::size_t>(
        static_cast<std::size_t>(n) * static_cast<std::size_t>(components), rText.size()));
    std::string t;  // one entry's text with its parentheses blanked, reused
    for (std::int64_t i = 0; i < n && !lines.AtEnd();) {
        const std::string_view s = foam_trim(lines.Line());
        if (s.empty())
            continue;
        if (components == 1) {
            out.mFlat.push_back(detail::parse_double_prefix(s));
        } else {
            t.assign(s);
            for (char& c : t)
                if (c == '(' || c == ')')
                    c = ' ';
            detail::TextStream ls{std::string_view(t)};
            double v = 0.0;
            while (ls >> v)
                out.mFlat.push_back(v);
        }
        ++i;
    }
    return out;
}

/**
 * @brief Read a field file's `internalField`.
 *
 * `uniform` is always plain text, in both ASCII and binary field files (a
 * single small value is never worth binary-encoding), so it is scanned the
 * same way regardless of `FoamFormat`. `nonuniform` follows `points`/`faces`/
 * `owner`'s own dispatch: ASCII is line-scanned, binary reuses `data_start` --
 * safe here because nothing between the FoamFile header and `internalField`'s
 * own data list can introduce a stray `(` (`dimensions` uses `[...]`).
 */
FoamField foam_read_internal_field(const fs::path& rPath, int components) {
    const FoamText source = read_whole(rPath.string());
    const std::string_view raw = source.View();
    FoamFormat fmt = detect_format(raw);
    std::string_view key = "internalField";
    std::size_t kp = raw.find(key);
    if (kp == std::string::npos) {  // an `::Internal` field
        key = "\nvalue";
        kp = raw.find(key, foam_body_start(raw));
    }
    if (kp == std::string::npos)
        throw ReadError("OpenFOAM: field file has no internalField: " + rPath.string());
    std::size_t p = kp + key.size();
    while (p < raw.size() && std::isspace(static_cast<unsigned char>(raw[p])))
        ++p;
    if (raw.compare(p, 7, "uniform") == 0) {
        FoamField out;
        out.mUniform = true;
        out.mFlat = foam_scan_uniform_value(raw.substr(p), components);
        return out;
    }
    if (raw.compare(p, 10, "nonuniform") != 0)
        throw ReadError("OpenFOAM: internalField is neither uniform nor nonuniform: " +
                        rPath.string());
    if (!fmt.mBinary)
        return foam_scan_nonuniform_list(raw.substr(p), components);

    if (const std::size_t gt = raw.find('>', p);
        gt != std::string_view::npos && foam_binary_list_is_empty(raw, gt))
        return {};
    auto [n, start] = data_start(raw);
    fmt.mScalarBytes =
        foam_number_width(raw, start, n, static_cast<std::size_t>(components), fmt.mScalarBytes, 8);
    foam_check_binary_extent(
        raw, start, n,
        static_cast<std::size_t>(components) * static_cast<std::size_t>(fmt.mScalarBytes), "field");
    FoamField out;
    out.mCount = n;
    out.mFlat.resize(static_cast<std::size_t>(n) * static_cast<std::size_t>(components));
    const char* base = raw.data() + start;
    for (std::int64_t i = 0; i < n; ++i)
        for (int c = 0; c < components; ++c) {
            const std::size_t off =
                (static_cast<std::size_t>(i) * static_cast<std::size_t>(components) +
                 static_cast<std::size_t>(c)) *
                static_cast<std::size_t>(fmt.mScalarBytes);
            out.mFlat[static_cast<std::size_t>(i) * static_cast<std::size_t>(components) +
                      static_cast<std::size_t>(c)] =
                fmt.mScalarBytes == 4 ? static_cast<double>(detail::load_le<float>(base + off))
                                      : detail::load_le<double>(base + off);
        }
    return out;
}

/// One patch's `value` entry from a field's `boundaryField`: empty (`mFlat`) when the patch has no
/// value of its own (`zeroGradient`, `empty`, `$internalField`, ...).

/**
 * @brief Read the per-patch `value` entries of a field file's `boundaryField`.
 *
 * A small dictionary scanner rather than the line scan `internalField` gets: patch values are
 * short lists OpenFOAM writes inline (`4(1 2 3 4)`), as `N{value}`, or as packed binary, and any
 * other entry of a patch (`inletValue`, `uniformValue`, nested dictionaries) has to be skipped
 * without mistaking its bytes or braces for structure. It never throws: a file it cannot follow
 * ends the scan and the patches read up to there are returned.
 */
class FoamBoundaryScanner {
public:
    FoamBoundaryScanner(std::string_view Raw, const FoamFormat& rFormat, int Components)
        : mRaw(Raw), mFormat(rFormat), mComponents(Components) {}

    std::vector<FoamPatchField> Scan() {
        std::vector<FoamPatchField> out;
        while (!mFailed) {
            SkipSpace();
            if (mPos >= mRaw.size())
                break;
            const std::string key = ReadToken();
            if (key.empty()) {
                mFailed = true;
                break;
            }
            SkipSpace();
            if (mPos < mRaw.size() && mRaw[mPos] == '{') {
                if (key == "boundaryField")
                    ScanPatches(out);
                else
                    ScanBody(1, nullptr);
            } else {
                SkipValue();
            }
        }
        return out;
    }

private:
    static constexpr int kMaxDepth = 32;

    static bool IsSpace(char c) { return std::isspace(static_cast<unsigned char>(c)) != 0; }
    static bool IsStop(char c) {
        return IsSpace(c) || c == ';' || c == '{' || c == '}' || c == '(' || c == ')';
    }

    void SkipSpace() {
        while (mPos < mRaw.size()) {
            if (IsSpace(mRaw[mPos])) {
                ++mPos;
            } else if (mRaw.compare(mPos, 2, "//") == 0) {
                while (mPos < mRaw.size() && mRaw[mPos] != '\n')
                    ++mPos;
            } else if (mRaw.compare(mPos, 2, "/*") == 0) {
                const std::size_t end = mRaw.find("*/", mPos + 2);
                mPos = end == std::string_view::npos ? mRaw.size() : end + 2;
            } else {
                break;
            }
        }
    }

    /// A word or a quoted string (quotes dropped); empty at punctuation or the end.
    std::string ReadToken() {
        SkipSpace();
        std::string tok;
        if (mPos < mRaw.size() && mRaw[mPos] == '"') {
            ++mPos;
            while (mPos < mRaw.size() && mRaw[mPos] != '"') {
                if (mRaw[mPos] == '\\' && mPos + 1 < mRaw.size())
                    ++mPos;
                tok += mRaw[mPos++];
            }
            if (mPos < mRaw.size())
                ++mPos;
            else
                mFailed = true;
            return tok;
        }
        while (mPos < mRaw.size() && !IsStop(mRaw[mPos]))
            tok += mRaw[mPos++];
        return tok;
    }

    /// Past a `( ... )` group (the current character is the `(`), parentheses balanced.
    void SkipParens() {
        int depth = 0;
        while (mPos < mRaw.size()) {
            const char c = mRaw[mPos];
            if (c == '"') {
                ReadToken();
                continue;
            }
            ++mPos;
            if (c == '(') {
                ++depth;
            } else if (c == ')') {
                --depth;
                if (depth == 0)
                    return;
            }
        }
        mFailed = true;
    }

    /// The entries of a dictionary, from its `{` to its `}`; @p pValue receives a `value` entry.
    void ScanBody(int Depth, FoamField* pValue) {
        if (Depth > kMaxDepth) {
            mFailed = true;
            return;
        }
        ++mPos;  // the '{'
        while (!mFailed) {
            SkipSpace();
            if (mPos >= mRaw.size()) {
                mFailed = true;
                return;
            }
            if (mRaw[mPos] == '}') {
                ++mPos;
                return;
            }
            const std::string key = ReadToken();
            if (key.empty()) {
                mFailed = true;
                return;
            }
            SkipSpace();
            if (mPos < mRaw.size() && mRaw[mPos] == '{')
                ScanBody(Depth + 1, nullptr);
            else if (pValue != nullptr && key == "value")
                ReadValue(*pValue);
            else
                SkipValue();
        }
    }

    void ScanPatches(std::vector<FoamPatchField>& rOut) {
        ++mPos;  // the '{'
        while (!mFailed) {
            SkipSpace();
            if (mPos >= mRaw.size()) {
                mFailed = true;
                return;
            }
            if (mRaw[mPos] == '}') {
                ++mPos;
                return;
            }
            FoamPatchField pf;
            pf.mName = ReadToken();
            if (pf.mName.empty()) {
                mFailed = true;
                return;
            }
            SkipSpace();
            if (mPos < mRaw.size() && mRaw[mPos] == '{') {
                ScanBody(2, &pf.mValue);
                if (!mFailed)
                    rOut.push_back(std::move(pf));
            } else {
                SkipValue();
            }
        }
    }

    /// The rest of an entry, through its `;` (or up to a closing `}`).
    void SkipValue() {
        while (!mFailed) {
            SkipSpace();
            if (mPos >= mRaw.size()) {
                mFailed = true;
                return;
            }
            const char c = mRaw[mPos];
            if (c == ';') {
                ++mPos;
                return;
            }
            if (c == '}')
                return;
            if (c == '{') {
                ScanBody(kMaxDepth, nullptr);  // an entry never holds a bare dictionary
                return;
            }
            if (c == '(') {
                SkipParens();
                continue;
            }
            const std::string tok = ReadToken();
            if (tok.empty()) {
                mFailed = true;
                return;
            }
            if (tok == "nonuniform")
                ReadNonuniform(nullptr);
        }
    }

    /// Entries per list element for a `List<T>` type name, -1 for a label, 0 when unknown.
    static int TypeComponents(const std::string& rType) {
        if (rType == "scalar" || rType == "sphericalTensor")
            return 1;
        if (rType == "vector")
            return 3;
        if (rType == "symmTensor")
            return 6;
        if (rType == "tensor")
            return 9;
        if (rType == "label")
            return -1;
        return 0;
    }

    /// Numbers of an ASCII list body, the opening `(` or `{` already consumed, through its
    /// closing @p Close.
    void ReadAsciiNumbers(char Close, std::vector<double>* pOut) {
        int depth = 0;
        while (mPos < mRaw.size()) {
            SkipSpace();
            if (mPos >= mRaw.size())
                break;
            const char c = mRaw[mPos];
            if (c == Close && depth == 0) {
                ++mPos;
                return;
            }
            if (c == '(') {
                ++depth;
                ++mPos;
            } else if (c == ')') {
                if (--depth < 0)
                    break;
                ++mPos;
            } else if (c == ';' || c == '{' || c == '}') {
                break;
            } else {
                const std::size_t start = mPos;
                while (mPos < mRaw.size() && !IsStop(mRaw[mPos]))
                    ++mPos;
                if (pOut != nullptr)
                    pOut->push_back(detail::parse_double_prefix(mRaw.substr(start, mPos - start)));
            }
        }
        mFailed = true;
    }

    /// After the `nonuniform` keyword: past the list; into @p pOut when it holds the field's own
    /// type.
    void ReadNonuniform(FoamField* pOut) {
        std::string tok = ReadToken();
        int comps = mComponents;  // `nonuniform 0()` names no type
        if (tok.starts_with("List<")) {
            const std::size_t gt = tok.find('>');
            comps = TypeComponents(tok.substr(5, gt == std::string::npos ? gt : gt - 5));
            tok = ReadToken();
        }
        if (tok.empty() || tok.find_first_not_of("0123456789") != std::string::npos) {
            mFailed = true;
            return;
        }
        const std::int64_t count = detail::strtoll_token(tok);
        SkipSpace();
        const bool want = pOut != nullptr && comps == mComponents;
        if (mPos < mRaw.size() && mRaw[mPos] == '{') {  // N{value}: one entry repeated
            ++mPos;
            std::vector<double> one;
            ReadAsciiNumbers('}', &one);
            if (!mFailed && want && one.size() == static_cast<std::size_t>(mComponents)) {
                pOut->mUniform = true;
                pOut->mCount = count;
                pOut->mFlat = std::move(one);
            }
            return;
        }
        if (count == 0 && mPos < mRaw.size() && mRaw[mPos] != '(')
            return;  // a binary list without entries has no brackets
        if (mPos >= mRaw.size() || mRaw[mPos] != '(') {
            mFailed = true;
            return;
        }
        ++mPos;
        if (!mFormat.mBinary || count == 0) {
            std::vector<double> flat;
            ReadAsciiNumbers(')', want ? &flat : nullptr);
            if (!mFailed && want) {
                pOut->mUniform = false;
                pOut->mCount = count;
                pOut->mFlat = std::move(flat);
            }
            return;
        }
        if (comps == 0) {  // a binary list of a type this scanner cannot size
            mFailed = true;
            return;
        }
        if (comps < 0)
            mFormat.mLabelBytes = foam_number_width(mRaw, mPos, count, 1, mFormat.mLabelBytes, 4);
        else
            mFormat.mScalarBytes = foam_number_width(
                mRaw, mPos, count, static_cast<std::size_t>(comps), mFormat.mScalarBytes, 8);
        const std::size_t entry = comps < 0 ? static_cast<std::size_t>(mFormat.mLabelBytes)
                                            : static_cast<std::size_t>(comps) *
                                                  static_cast<std::size_t>(mFormat.mScalarBytes);
        if (static_cast<std::uint64_t>(count) > (mRaw.size() - mPos) / entry) {
            mFailed = true;
            return;
        }
        if (want) {
            pOut->mUniform = false;
            pOut->mCount = count;
            pOut->mFlat.resize(static_cast<std::size_t>(count) * static_cast<std::size_t>(comps));
            const char* base = mRaw.data() + mPos;
            for (std::size_t i = 0; i < pOut->mFlat.size(); ++i)
                pOut->mFlat[i] = mFormat.mScalarBytes == 4
                                     ? static_cast<double>(detail::load_le<float>(base + i * 4))
                                     : detail::load_le<double>(base + i * 8);
        }
        mPos += static_cast<std::size_t>(count) * entry;
        if (mPos < mRaw.size() && mRaw[mPos] == ')')
            ++mPos;
        else
            mFailed = true;
    }

    /// A patch's `value` entry, through its `;`.
    void ReadValue(FoamField& rOut) {
        const std::string tok = ReadToken();
        if (tok == "uniform") {
            SkipSpace();
            std::vector<double> flat;
            if (mComponents == 1) {
                flat.push_back(detail::parse_double_prefix(ReadToken()));
            } else if (mPos < mRaw.size() && mRaw[mPos] == '(') {
                ++mPos;
                ReadAsciiNumbers(')', &flat);
            }
            if (!mFailed && flat.size() == static_cast<std::size_t>(mComponents)) {
                rOut.mUniform = true;
                rOut.mFlat = std::move(flat);
            }
        } else if (tok == "nonuniform") {
            ReadNonuniform(&rOut);
        }
        SkipValue();
    }

    std::string_view mRaw;
    FoamFormat mFormat;
    int mComponents;
    std::size_t mPos = 0;
    bool mFailed = false;
};

/// The per-patch values of a field file's `boundaryField` (see `FoamBoundaryScanner`).
std::vector<FoamPatchField> foam_read_boundary_field(const fs::path& rPath, int Components) {
    const FoamText source = read_whole(rPath.string());
    const std::string_view raw = source.View();
    return FoamBoundaryScanner(raw, detect_format(raw), Components).Scan();
}

/// Parse a time directory's name as an OpenFOAM time value, requiring the
/// WHOLE name to be consumed (so `"0.1_backup"` is correctly not a time dir).
bool foam_parse_time_dir_name(const std::string& rName, double& rValue) {
    if (rName.empty())
        return false;
    const char* end = nullptr;
    const double v = detail::parse_double(rName.c_str(), end);
    if (end != rName.c_str() + rName.size())
        return false;
    rValue = v;
    return true;
}

/// One `<case_root>/<numeric>/` time directory: its parsed value and its
/// own (exact, on-disk) name -- kept together because a value re-formatted
/// back to text ("0.1" vs "0.100000") is not reliably the same string.

/// Time directories holding at least one regular file (a field), sorted
/// ascending by value. `0` is included only when it holds fields -- the
/// historical (field-free) `read_openfoam` never depended on a `0/`
/// directory existing at all.
std::vector<FoamTimeDir> foam_time_dirs(const fs::path& rCaseRoot, const std::string& rRegion) {
    std::vector<FoamTimeDir> dirs;
    std::error_code ec;
    for (const auto& entry : fs::directory_iterator(rCaseRoot, ec)) {
        if (!entry.is_directory())
            continue;
        const std::string name = entry.path().filename().string();
        double t = 0.0;
        if (!foam_parse_time_dir_name(name, t))
            continue;
        std::error_code ec2;
        bool has_field = false;
        // a region's fields live in `<time>/<region>/`
        const fs::path fields_dir = rRegion.empty() ? entry.path() : entry.path() / rRegion;
        for (const auto& f : fs::directory_iterator(fields_dir, ec2)) {
            if (f.is_regular_file()) {
                has_field = true;
                break;
            }
        }
        if (has_field)
            dirs.push_back({t, name});
    }
    std::sort(dirs.begin(), dirs.end(),
              [](const FoamTimeDir& a, const FoamTimeDir& b) { return a.mValue < b.mValue; });
    return dirs;
}

/// Field file names directly inside a time directory (regular files only,
/// non-recursive -- `uniform/`, `polyMesh/` and other sub-directories a
/// moving-mesh case may carry there are not field files).
std::vector<std::string> foam_field_files(const fs::path& rTimeDir) {
    std::vector<std::string> names;
    std::error_code ec;
    for (const auto& entry : fs::directory_iterator(rTimeDir, ec))
        if (entry.is_regular_file())
            names.push_back(foam_strip_gz(entry.path().filename().string()));
    // `U` and `U.gz` side by side name one field (the plain one is read).
    std::sort(names.begin(), names.end());
    names.erase(std::unique(names.begin(), names.end()), names.end());
    return names;
}

/// One field of a decomposed case: each processor's `internalField` scattered to the global cell
/// (or point) numbering its `*ProcAddressing` names; NaN where no processor has a value.
FoamField foam_read_decomposed_field(const fs::path& rCaseRoot,
                                     const std::vector<std::size_t>& rProcs,
                                     const std::string& rTime, const std::string& rName,
                                     int Components, bool IsPoint, std::int64_t NumGlobal) {
    FoamField out;
    out.mCount = NumGlobal;
    const auto ncomp = static_cast<std::size_t>(Components);
    out.mFlat.assign(static_cast<std::size_t>(NumGlobal) * ncomp,
                     std::numeric_limits<double>::quiet_NaN());
    for (const std::size_t proc : rProcs) {
        const fs::path pdir = rCaseRoot / ("processor" + std::to_string(proc));
        const fs::path file = pdir / rTime / rName;
        if (!foam_file_exists(file))
            continue;
        const FoamField local = foam_read_internal_field(file, Components);
        const std::vector<std::int64_t> addr =
            read_int_list(pdir / "constant" / "polyMesh" /
                          (IsPoint ? "pointProcAddressing" : "cellProcAddressing"));
        if (!local.mUniform && static_cast<std::size_t>(local.mCount) != addr.size())
            continue;
        for (std::size_t i = 0; i < addr.size(); ++i) {
            if (addr[i] < 0 || addr[i] >= NumGlobal)
                continue;
            for (std::size_t c = 0; c < ncomp; ++c)
                out.mFlat[static_cast<std::size_t>(addr[i]) * ncomp + c] =
                    local.mUniform ? local.mFlat[c] : local.mFlat[i * ncomp + c];
        }
    }
    return out;
}

/// The `class` entry of a field file's `FoamFile` header (`volScalarField`,
/// …), read the same cheap line-scan way `detect_format` reads `format`/
/// `arch` -- no full parse needed just to classify the field.
std::string foam_field_class_from(std::istream& rIn);

std::string foam_field_file_class(const fs::path& rPath) {
    if (foam_resolve(rPath) != rPath) {
        // Gzipped: the header is at the top of the inflated text.
        if (!foam_file_exists(rPath))
            return {};
        const FoamText text = read_whole(rPath.string());
        auto in = detail::make_classic_istringstream(std::string(text.View().substr(0, 4096)));
        return foam_field_class_from(in);
    }
    auto f = detail::make_classic_ifstream(rPath, std::ios::binary);
    if (!f)
        return {};
    return foam_field_class_from(f);
}

std::string foam_field_class_from(std::istream& rIn) {
    std::string line;
    while (std::getline(rIn, line)) {
        const std::string s = openfoam_strip(line);
        if (s.starts_with("class")) {
            std::string rest = openfoam_strip(s.substr(std::strlen("class")));
            if (!rest.empty() && rest.back() == ';')
                rest.pop_back();
            return openfoam_strip(rest);
        }
        if (s == "}")
            break;
    }
    return {};
}

}  // namespace meshioplusplus::detail::openfoam_detail
