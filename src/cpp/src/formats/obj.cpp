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
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <exception>
#include <filesystem>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_set>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/detail/provenance.hpp"
#include "meshioplusplus/detail/subset.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/obj_off.hpp"
#include "meshioplusplus/parallel.hpp"
#include "meshioplusplus/region.hpp"
#include "meshioplusplus/detail/fast_number.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "../detail/chunked_parse.hpp"
#include "../detail/open_source.hpp"
#include "../detail/row_writer.hpp"
#include "../detail/text_cursor.hpp"
#include "../detail/typed_view.hpp"

namespace meshioplusplus {

namespace {

struct FaceBlock {
    std::size_t mSize = 0;
    std::vector<std::int64_t> mIdx;  // flat, 0-based
    std::vector<std::int64_t> mVt;   // per corner, the 0-based `vt` index (-1 none)
    std::vector<std::int64_t> mVn;   // per corner, the 0-based `vn` index (-1 none)
    std::vector<std::int64_t> mGids;
    std::vector<std::int64_t> mMats;  // per face, the `usemtl` index (-1 none)
    std::size_t mCount = 0;
};

// The `vn` or `vt` rows of a file, flat. Rows may differ in width while
// reading; one that does is refused when the array is made.
struct AttributeRows {
    std::vector<double> mValues;
    std::size_t mRows = 0;
    std::size_t mWidth = 0;
    bool mUniform = true;

    void AddRow(const double* pValues, std::size_t Count) {
        if (mRows == 0)
            mWidth = Count;
        else if (Count != mWidth)
            mUniform = false;
        mValues.insert(mValues.end(), pValues, pValues + Count);
        ++mRows;
    }

    /// The rows of the lines that follow, as AddRow of each would leave them.
    void Append(AttributeRows&& rNext) {
        if (mRows == 0) {
            *this = std::move(rNext);
            return;
        }
        if (rNext.mRows == 0)
            return;
        mUniform = mUniform && rNext.mUniform && rNext.mWidth == mWidth;
        mValues.insert(mValues.end(), rNext.mValues.begin(), rNext.mValues.end());
        mRows += rNext.mRows;
    }
};

std::string cell_type_for(std::size_t n) {
    if (n == 3)
        return "triangle";
    if (n == 4)
        return "quad";
    return "polygon";
}

NDArray make_point_data(const AttributeRows& rRows) {
    if (!rRows.mUniform)
        throw ReadError("OBJ: rows of one attribute with different lengths");
    NDArray a(DType::Float64, {rRows.mRows, rRows.mWidth});
    if (!rRows.mValues.empty())
        std::memcpy(a.As<double>(), rRows.mValues.data(), rRows.mValues.size() * sizeof(double));
    return a;
}

// `std::stoll(std::string(Token), nullptr, 10)` over a token that holds no
// blank: the leading integer, an optional sign included, with whatever follows
// ignored. Like `stoll`, a token with no digit throws `std::invalid_argument`
// and a value outside `int64` throws `std::out_of_range`.
std::int64_t obj_stoll(std::string_view Token) {
    std::size_t i = 0;
    bool negative = false;
    if (i < Token.size() && (Token[i] == '+' || Token[i] == '-')) {
        negative = Token[i] == '-';
        ++i;
    }
    if (i >= Token.size() || Token[i] < '0' || Token[i] > '9')
        throw std::invalid_argument("stoll");
    std::uint64_t magnitude = 0;
    const auto parsed = std::from_chars(Token.data() + i, Token.data() + Token.size(), magnitude);
    constexpr auto maximum = static_cast<std::uint64_t>(std::numeric_limits<std::int64_t>::max());
    if (parsed.ec == std::errc::result_out_of_range || magnitude > maximum + (negative ? 1u : 0u))
        throw std::out_of_range("stoll");
    return negative ? static_cast<std::int64_t>(0 - magnitude)
                    : static_cast<std::int64_t>(magnitude);
}

// `v`, `vn` and `vt` carry numbers until the first token that is not one.
void obj_read_numbers(std::string_view Rest, std::vector<double>& rOut) {
    detail::TextStream iss(Rest);
    double x = NAN;
    while (iss >> x)
        rOut.push_back(x);
}

/// The `.mtl` libraries beside @p rObjPath: each material's `Kd` as
/// `field_data["obj:material:<name>:Kd"]`, and the first `map_Kd` image's bytes as
/// `texture:png` (`texture:jpeg` for a JPEG). A missing library or image is skipped.
void obj_read_materials(Mesh& rMesh, const std::string& rObjPath,
                        const std::vector<std::string>& rLibraries) {
    const std::filesystem::path dir = std::filesystem::path(rObjPath).parent_path();
    bool have_texture = false;
    for (const std::string& lib : rLibraries) {
        std::error_code ec;
        const std::filesystem::path path = dir / lib;
        if (!std::filesystem::is_regular_file(path, ec))
            continue;
        const detail::FileSource source = detail::open_source(path.string(), "");
        detail::TextCursor cursor(source.View());
        std::string current;
        while (!cursor.AtEnd()) {
            std::string_view line = cursor.Line();
            std::size_t b = 0, e = line.size();
            while (b < e && detail::text_is_blank(line[b]))
                ++b;
            while (e > b && detail::text_is_blank(line[e - 1]))
                --e;
            line = line.substr(b, e - b);
            std::size_t t = 0;
            while (t < line.size() && !detail::text_is_blank(line[t]))
                ++t;
            const std::string_view tag = line.substr(0, t);
            std::string_view rest = line.substr(t);
            while (!rest.empty() && detail::text_is_blank(rest.front()))
                rest.remove_prefix(1);
            if (tag == "newmtl") {
                current = std::string(rest);
            } else if (tag == "Kd" && !current.empty()) {
                std::vector<double> kd;
                obj_read_numbers(rest, kd);
                if (kd.size() >= 3) {
                    NDArray a(DType::Float64, {3});
                    std::copy_n(kd.begin(), 3, a.As<double>());
                    rMesh.AddFieldData("obj:material:" + current + ":Kd", std::move(a));
                }
            } else if (tag == "map_Kd" && !have_texture && !rest.empty()) {
                // The file name is the last token (options such as -s come first).
                std::size_t s = rest.size();
                while (s > 0 && !detail::text_is_blank(rest[s - 1]))
                    --s;
                const std::filesystem::path image = dir / std::string(rest.substr(s));
                if (!std::filesystem::is_regular_file(image, ec))
                    continue;
                const detail::FileSource img = detail::open_source(image.string(), "");
                const std::string_view bytes = img.View();
                const bool jpeg = bytes.size() >= 2 &&
                                  static_cast<unsigned char>(bytes[0]) == 0xFF &&
                                  static_cast<unsigned char>(bytes[1]) == 0xD8;
                NDArray a(DType::UInt8, {bytes.size()});
                if (!bytes.empty())
                    std::memcpy(a.Data(), bytes.data(), bytes.size());
                rMesh.AddFieldData(jpeg ? "texture:jpeg" : "texture:png", std::move(a));
                have_texture = true;
            }
        }
    }
}

/// What the lines of a chunk say, in order: a run of faces with one corner
/// count, a run of `l` segments or `p` points, or a `g`, `usemtl` or `mtllib` line.
struct ObjEvent {
    enum class Kind : std::uint8_t { Faces, Lines, Points, Group, Material, Library };
    Kind mKind;
    std::size_t mSize;   // corners per cell
    std::size_t mCount;  // cells
    std::string_view mName;
};

/// The numbers and events of a range of whole lines.
struct ObjChunk {
    std::vector<double> mPoints;  // flat x, y, z
    AttributeRows mVn, mVt;
    std::vector<std::int64_t> mIdx, mCornerVt, mCornerVn;  // per corner
    std::vector<std::int64_t> mLines, mVertices;           // the nodes of `l` and `p`
    std::vector<ObjEvent> mEvents;
    bool mKnown = false, mUnknown = false;  // whether it has lines of OBJ, and others
    bool mRelative = false;                 // whether an index is negative
};

/// A negative index counts back from the last row read so far, which a chunk of the file
/// does not know: it holds `kObjRelative` plus the row's place counted from the chunk's start.
constexpr std::int64_t kObjRelative = -(std::int64_t{1} << 60);

/// The 0-based row an index of the file names, @p Rows of its chunk read before it.
/// Sets @p rRelative when that depends on the chunks before.
std::int64_t obj_row(std::int64_t Index, std::size_t Rows, bool& rRelative) {
    if (Index >= 0 || Index <= kObjRelative / 2)
        return Index - 1;
    rRelative = true;
    return kObjRelative + static_cast<std::int64_t>(Rows) + Index;
}

/// Turn the rows counted from a chunk's start into rows of the file.
void obj_resolve_rows(std::vector<std::int64_t>& rRows, std::size_t Before) {
    for (std::int64_t& r_row : rRows)
        if (r_row < kObjRelative / 2)
            r_row = std::max<std::int64_t>(r_row - kObjRelative + static_cast<std::int64_t>(Before),
                                           -1);
}

/// @p Text with each line that ends in a backslash joined to the next, in @p rOut; false,
/// with nothing written, when there is none. A comment is never continued.
bool obj_join_lines(std::string_view Text, std::string& rOut) {
    const auto last_mark = [](std::string_view Line) {
        std::size_t e = Line.size();
        while (e > 0 && detail::text_is_blank(Line[e - 1]))
            --e;
        return e;
    };
    bool any = false;
    for (std::size_t at = Text.find('\\'); at != std::string_view::npos && !any;
         at = Text.find('\\', at + 1)) {
        std::size_t k = at + 1;
        while (k < Text.size() && Text[k] != '\n' && detail::text_is_blank(Text[k]))
            ++k;
        any = k >= Text.size() || Text[k] == '\n';
    }
    if (!any)
        return false;
    rOut.reserve(Text.size() + 1);
    detail::TextCursor cursor(Text);
    while (!cursor.AtEnd()) {
        const std::string_view line = cursor.Line();
        const std::size_t end = last_mark(line);
        const std::size_t first = line.find_first_not_of(" \t");
        if (end > 0 && line[end - 1] == '\\' && line[first] != '#') {
            rOut.append(line.substr(0, end - 1));
            rOut.push_back(' ');
        } else {
            rOut.append(line);
            rOut.push_back('\n');
        }
    }
    return true;
}

/// The nodes of an `l` or `p` element: a line of n nodes is n - 1 segments.
void obj_parse_element(std::string_view Rest, bool Line, ObjChunk& rOut) {
    std::vector<std::int64_t>& r_to = Line ? rOut.mLines : rOut.mVertices;
    const std::size_t before = r_to.size();
    std::size_t nodes = 0;
    for (std::size_t i = 0; i < Rest.size();) {
        if (detail::text_is_blank(Rest[i])) {
            ++i;
            continue;
        }
        const std::size_t first = i;
        while (i < Rest.size() && !detail::text_is_blank(Rest[i]))
            ++i;
        const std::string_view item = Rest.substr(first, i - first);
        const std::int64_t node = obj_row(obj_stoll(item.substr(0, item.find('/'))),
                                          rOut.mPoints.size() / 3, rOut.mRelative);
        if (Line && ++nodes > 2)
            r_to.push_back(r_to.back());
        r_to.push_back(node);
    }
    if (Line && nodes == 1)  // no segment
        r_to.pop_back();
    const ObjEvent::Kind kind = Line ? ObjEvent::Kind::Lines : ObjEvent::Kind::Points;
    const std::size_t size = Line ? 2 : 1;
    if (r_to.size() == before)
        return;
    if (rOut.mEvents.empty() || rOut.mEvents.back().mKind != kind)
        rOut.mEvents.push_back({kind, size, 0, {}});
    rOut.mEvents.back().mCount += (r_to.size() - before) / size;
}

void obj_parse_lines(std::string_view Text, ObjChunk& rOut) {
    detail::TextCursor cursor(Text);
    std::vector<double> row;
    while (!cursor.AtEnd()) {
        std::string_view line = cursor.Line();
        std::size_t b = 0, e = line.size();
        while (b < e && detail::text_is_blank(line[b]))
            ++b;
        while (e > b && detail::text_is_blank(line[e - 1]))
            --e;
        if (b == e || line[b] == '#')
            continue;
        line = line.substr(b, e - b);

        // The tag is the first blank-separated token; the rest is its payload.
        std::size_t t = 0;
        while (t < line.size() && !detail::text_is_blank(line[t]))
            ++t;
        const std::string_view tag = line.substr(0, t);
        const std::string_view rest = line.substr(t);
        if (tag == "v") {
            // A vertex short of three numbers keeps zeros for the rest, and a
            // value that does not parse ends the line, as a stream would.
            std::array<double, 3> p{0, 0, 0};
            detail::TextStream iss(rest);
            iss >> p[0] >> p[1] >> p[2];
            rOut.mPoints.insert(rOut.mPoints.end(), p.begin(), p.end());
        } else if (tag == "vn" || tag == "vt") {
            row.clear();
            obj_read_numbers(rest, row);
            (tag == "vn" ? rOut.mVn : rOut.mVt).AddRow(row.data(), row.size());
        } else if (tag == "f") {
            const std::size_t first_corner = rOut.mIdx.size();
            std::size_t i = 0;
            while (true) {
                while (i < rest.size() && detail::text_is_blank(rest[i]))
                    ++i;
                if (i >= rest.size())
                    break;
                const std::size_t first = i;
                std::size_t slash = std::string_view::npos;
                while (i < rest.size() && !detail::text_is_blank(rest[i])) {
                    if (rest[i] == '/' && slash == std::string_view::npos)
                        slash = i;
                    ++i;
                }
                const std::size_t last = slash == std::string_view::npos ? i : slash;
                rOut.mIdx.push_back(obj_row(obj_stoll(rest.substr(first, last - first)),
                                            rOut.mPoints.size() / 3, rOut.mRelative));
                // `v/vt`, `v/vt/vn`: the texture index; `v` and `v//vn` have none.
                // `v/vt/vn` and `v//vn`: the normal index.
                const auto corner_index = [&](std::size_t From, std::size_t Rows) {
                    if (From >= i || rest[From] == '/')
                        return std::int64_t(-1);
                    std::size_t end = From;
                    while (end < i && rest[end] != '/')
                        ++end;
                    try {
                        return obj_row(obj_stoll(rest.substr(From, end - From)), Rows,
                                       rOut.mRelative);
                    } catch (const std::exception&) {
                        return std::int64_t(-1);
                    }
                };
                std::int64_t vt_index = -1;
                std::int64_t vn_index = -1;
                if (slash != std::string_view::npos) {
                    vt_index = corner_index(slash + 1, rOut.mVt.mRows);
                    std::size_t slash2 = slash + 1;
                    while (slash2 < i && rest[slash2] != '/')
                        ++slash2;
                    if (slash2 < i)
                        vn_index = corner_index(slash2 + 1, rOut.mVn.mRows);
                }
                rOut.mCornerVt.push_back(vt_index);
                rOut.mCornerVn.push_back(vn_index);
            }
            const std::size_t size = rOut.mIdx.size() - first_corner;
            if (rOut.mEvents.empty() || rOut.mEvents.back().mKind != ObjEvent::Kind::Faces ||
                rOut.mEvents.back().mSize != size)
                rOut.mEvents.push_back({ObjEvent::Kind::Faces, size, 0, {}});
            ++rOut.mEvents.back().mCount;
        } else if (tag == "l" || tag == "p") {
            obj_parse_element(rest, tag == "l", rOut);
        } else if (tag == "usemtl" || tag == "mtllib") {
            std::size_t a = 0;
            while (a < rest.size() && detail::text_is_blank(rest[a]))
                ++a;
            rOut.mEvents.push_back(
                {tag == "mtllib" ? ObjEvent::Kind::Library : ObjEvent::Kind::Material, 0, 0,
                 rest.substr(a)});
        } else if (tag == "g") {
            rOut.mEvents.push_back({ObjEvent::Kind::Group, 0, 0, {}});
        }
        // 's' and others: ignored.
        static const std::unordered_set<std::string_view> keywords = {
            "v",      "vn",     "vt",    "vp",     "f",      "l",    "p",      "g",
            "o",      "s",      "mg",    "usemtl", "mtllib", "deg",  "cstype", "curv",
            "curv2",  "surf",   "parm",  "trim",   "hole",   "scrv", "sp",     "end",
            "usemap", "maplib", "bevel", "lod",    "con",    "call", "csh"};
        (rOut.mKnown || keywords.contains(tag) ? rOut.mKnown : rOut.mUnknown) = true;
    }
}

}  // namespace

Mesh read_obj(const std::string& rPath) {
    const detail::FileSource source = detail::open_source(rPath, "Could not open file: " + rPath);
    std::string joined;
    const std::string_view text = obj_join_lines(source.View(), joined) ? joined : source.View();
    std::vector<std::size_t> cuts{0, text.size()};
    if (text.size() >= detail::chunked_lines_min_bytes && detail::parallel_workers() > 1)
        cuts = detail::chunk_lines(text, 0, text.size());
    std::vector<ObjChunk> chunks(cuts.size() - 1);
    std::vector<std::exception_ptr> errors(chunks.size());
    parallel_for(
        chunks.size(),
        [&](std::size_t c) {
            try {
                obj_parse_lines(text.substr(cuts[c], cuts[c + 1] - cuts[c]), chunks[c]);
            } catch (...) {
                errors[c] = std::current_exception();
            }
        },
        1);
    for (const std::exception_ptr& r_error : errors)
        if (r_error)
            std::rethrow_exception(r_error);  // the first in the file

    if (std::any_of(chunks.begin(), chunks.end(), [](const auto& c) { return c.mUnknown; }) &&
        std::none_of(chunks.begin(), chunks.end(), [](const auto& c) { return c.mKnown; }))
        throw ReadError("OBJ: no line of the file is one of an OBJ file");

    std::vector<double> points;  // flat x, y, z
    AttributeRows vn, vt;
    std::vector<FaceBlock> blocks;
    FaceBlock lines, vertices;  // after the faces, one block each
    lines.mSize = 2;
    vertices.mSize = 1;
    std::int64_t group_id = -1;
    std::int64_t material = -1;
    std::vector<std::string> materials, mtllibs;
    std::size_t num_values = 0;
    for (const ObjChunk& r_chunk : chunks)
        num_values += r_chunk.mPoints.size();
    for (ObjChunk& r_chunk : chunks) {
        if (r_chunk.mRelative) {
            obj_resolve_rows(r_chunk.mIdx, points.size() / 3);
            obj_resolve_rows(r_chunk.mCornerVt, vt.mRows);
            obj_resolve_rows(r_chunk.mCornerVn, vn.mRows);
            obj_resolve_rows(r_chunk.mLines, points.size() / 3);
            obj_resolve_rows(r_chunk.mVertices, points.size() / 3);
        }
        if (points.empty() && chunks.size() == 1) {
            points = std::move(r_chunk.mPoints);
        } else {
            points.reserve(num_values);
            points.insert(points.end(), r_chunk.mPoints.begin(), r_chunk.mPoints.end());
        }
        vn.Append(std::move(r_chunk.mVn));
        vt.Append(std::move(r_chunk.mVt));
        lines.mIdx.insert(lines.mIdx.end(), r_chunk.mLines.begin(), r_chunk.mLines.end());
        vertices.mIdx.insert(vertices.mIdx.end(), r_chunk.mVertices.begin(),
                             r_chunk.mVertices.end());
        std::size_t at = 0;  // the event's first corner
        for (const ObjEvent& r_event : r_chunk.mEvents) {
            if (r_event.mKind == ObjEvent::Kind::Faces) {
                if (blocks.empty() ||
                    (blocks.back().mCount > 0 && blocks.back().mSize != r_event.mSize))
                    blocks.emplace_back();
                FaceBlock& cur = blocks.back();
                cur.mSize = r_event.mSize;
                const std::size_t corners = r_event.mSize * r_event.mCount;
                const auto take = [&](std::vector<std::int64_t>& rTo,
                                      std::vector<std::int64_t>& rFrom) {
                    if (rTo.empty() && corners == rFrom.size())
                        rTo = std::move(rFrom);
                    else
                        rTo.insert(rTo.end(), rFrom.begin() + static_cast<std::ptrdiff_t>(at),
                                   rFrom.begin() + static_cast<std::ptrdiff_t>(at + corners));
                };
                take(cur.mIdx, r_chunk.mIdx);
                take(cur.mVt, r_chunk.mCornerVt);
                take(cur.mVn, r_chunk.mCornerVn);
                at += corners;
                cur.mGids.insert(cur.mGids.end(), r_event.mCount, group_id);
                cur.mMats.insert(cur.mMats.end(), r_event.mCount, material);
                cur.mCount += r_event.mCount;
            } else if (r_event.mKind == ObjEvent::Kind::Lines ||
                       r_event.mKind == ObjEvent::Kind::Points) {
                FaceBlock& cur = r_event.mKind == ObjEvent::Kind::Lines ? lines : vertices;
                cur.mGids.insert(cur.mGids.end(), r_event.mCount, group_id);
                cur.mMats.insert(cur.mMats.end(), r_event.mCount, material);
                cur.mCount += r_event.mCount;
            } else if (r_event.mKind == ObjEvent::Kind::Group) {
                blocks.emplace_back();
                ++group_id;
            } else if (r_event.mKind == ObjEvent::Kind::Library) {
                mtllibs.emplace_back(r_event.mName);
            } else {
                const auto it = std::find(materials.begin(), materials.end(), r_event.mName);
                material = static_cast<std::int64_t>(it - materials.begin());
                if (it == materials.end())
                    materials.emplace_back(r_event.mName);
            }
        }
        r_chunk = {};
    }

    // Drop empty blocks (e.g. from trailing 'g').
    std::vector<FaceBlock> nonempty;
    for (auto& fb : blocks)
        if (fb.mCount > 0)
            nonempty.push_back(std::move(fb));

    // Texture coordinates and normals by corner (`f v/vt/vn`): when every
    // corner names a `vt` each point gets one `uv`, and when every corner names
    // a `vn` one normal; a point whose corners name different ones (a seam, a
    // hard edge) is split, the first copy keeping its index and the others
    // appended in the order met, with `obj:parent_point` naming the point each
    // copies.
    const std::size_t np_in = points.size() / 3;
    std::vector<double> uv, corner_vn;
    std::vector<std::int64_t> parent;
    bool has_uv = vt.mRows > 0 && vt.mUniform && vt.mWidth >= 2 && !nonempty.empty();
    bool has_vn = vn.mRows > 0 && vn.mUniform && vn.mWidth >= 1 && !nonempty.empty();
    bool ids_ok = !nonempty.empty();
    for (const auto& fb : nonempty)
        for (std::size_t k = 0; k < fb.mVt.size(); ++k) {
            ids_ok = ids_ok && fb.mIdx[k] >= 0 && static_cast<std::size_t>(fb.mIdx[k]) < np_in;
            has_uv = has_uv && fb.mVt[k] >= 0 && static_cast<std::size_t>(fb.mVt[k]) < vt.mRows;
            has_vn = has_vn && fb.mVn[k] >= 0 && static_cast<std::size_t>(fb.mVn[k]) < vn.mRows;
        }
    if (!ids_ok)
        has_uv = has_vn = false;
    if (has_uv || has_vn) {
        std::vector<std::vector<std::pair<std::pair<std::int64_t, std::int64_t>, std::int64_t>>>
            copies(np_in);
        parent.resize(np_in);
        for (std::size_t p = 0; p < np_in; ++p)
            parent[p] = static_cast<std::int64_t>(p);
        const std::size_t wn = has_vn ? vn.mWidth : 0;
        if (has_uv)
            uv.assign(2 * np_in, std::nan(""));
        if (has_vn)
            corner_vn.assign(wn * np_in, std::nan(""));
        for (auto& fb : nonempty)
            for (std::size_t k = 0; k < fb.mIdx.size(); ++k) {
                const std::int64_t p = fb.mIdx[k];
                const std::pair<std::int64_t, std::int64_t> key = {has_uv ? fb.mVt[k] : -1,
                                                                   has_vn ? fb.mVn[k] : -1};
                auto& list = copies[static_cast<std::size_t>(p)];
                std::int64_t id = -1;
                for (const auto& [at, out] : list)
                    if (at == key)
                        id = out;
                if (id < 0) {
                    id = list.empty() ? p : static_cast<std::int64_t>(parent.size());
                    if (!list.empty()) {
                        parent.push_back(p);
                        const std::size_t at = 3 * static_cast<std::size_t>(p);
                        const std::array<double, 3> xyz = {points[at], points[at + 1],
                                                           points[at + 2]};
                        points.insert(points.end(), xyz.begin(), xyz.end());
                        if (has_uv)
                            uv.insert(uv.end(), {0.0, 0.0});
                        if (has_vn)
                            corner_vn.insert(corner_vn.end(), wn, 0.0);
                    }
                    list.emplace_back(key, id);
                    if (has_uv) {
                        uv[2 * static_cast<std::size_t>(id)] =
                            vt.mValues[static_cast<std::size_t>(key.first) * vt.mWidth];
                        uv[2 * static_cast<std::size_t>(id) + 1] =
                            vt.mValues[static_cast<std::size_t>(key.first) * vt.mWidth + 1];
                    }
                    if (has_vn)
                        for (std::size_t c = 0; c < wn; ++c)
                            corner_vn[wn * static_cast<std::size_t>(id) + c] =
                                vn.mValues[static_cast<std::size_t>(key.second) * wn + c];
                }
                fb.mIdx[k] = id;
            }
    }

    for (auto& fb : nonempty) {  // the corners' indices are in `mIdx` and `parent` now
        fb.mVt = {};
        fb.mVn = {};
    }
    const std::size_t num_faces = nonempty.size();
    for (FaceBlock* p_block : {&lines, &vertices})  // a split point's first copy kept its index
        if (p_block->mCount > 0)
            nonempty.push_back(std::move(*p_block));

    Mesh mesh;
    std::size_t np = points.size() / 3;
    NDArray pts(DType::Float64, {np, 3});
    if (!points.empty())
        std::memcpy(pts.As<double>(), points.data(), points.size() * sizeof(double));
    points = {};
    mesh.AssignPoints(std::move(pts));

    // The raw rows; one per input point is carried to the seam copies. Once
    // `uv` holds the texture coordinates, `vt` rows that are not one per point
    // (a seamed file's) say nothing more and are left out.
    auto raw_rows = [&](const AttributeRows& rRows) {
        NDArray a = make_point_data(rRows);
        if (np == np_in || rRows.mRows != np_in)
            return a;
        return detail::subset_gather_rows(a, parent);
    };
    if (vt.mRows > 0) {
        NDArray rows = raw_rows(vt);
        if (!has_uv || vt.mRows == np_in)
            mesh.AddPointData("obj:vt", std::move(rows));
    }
    if (has_vn) {
        NDArray vn_array(DType::Float64, {np, vn.mWidth});
        if (!corner_vn.empty())  // an empty array has a null buffer; memcpy needs both non-null
            std::memcpy(vn_array.As<double>(), corner_vn.data(), corner_vn.size() * sizeof(double));
        mesh.AddPointData("obj:vn", std::move(vn_array));
    } else if (vn.mRows > 0) {
        mesh.AddPointData("obj:vn", raw_rows(vn));
    }
    if (has_uv) {
        NDArray uv_array(DType::Float64, {np, 2});
        if (!uv.empty())
            std::memcpy(uv_array.As<double>(), uv.data(), uv.size() * sizeof(double));
        mesh.AddPointData("uv", std::move(uv_array));
    }
    if ((has_uv || has_vn) && np > np_in) {
        NDArray parents(DType::Int64, {np});
        std::memcpy(parents.As<std::int64_t>(), parent.data(), np * sizeof(std::int64_t));
        mesh.AddPointData("obj:parent_point", std::move(parents));
    }

    if (!nonempty.empty()) {
        std::vector<NDArray> gid_blocks;
        for (std::size_t b = 0; b < nonempty.size(); ++b) {
            FaceBlock& fb = nonempty[b];
            NDArray data(DType::Int64, {fb.mCount, fb.mSize});
            if (!fb.mIdx.empty())
                std::memcpy(data.As<std::int64_t>(), fb.mIdx.data(),
                            fb.mIdx.size() * sizeof(std::int64_t));
            fb.mIdx = {};
            const char* element = fb.mSize == 2 ? "line" : "vertex";
            mesh.AddCellBlock(b < num_faces ? cell_type_for(fb.mSize) : element, std::move(data));

            NDArray g(DType::Int64, {fb.mCount});
            std::memcpy(g.As<std::int64_t>(), fb.mGids.data(), fb.mCount * sizeof(std::int64_t));
            gid_blocks.push_back(std::move(g));
        }
        mesh.AddCellData("obj:group_ids", std::move(gid_blocks));
    }
    // `usemtl` groups as cell regions; the `.mtl` libraries' Kd and first map_Kd.
    std::vector<std::vector<std::int64_t>> members(materials.size());
    std::int64_t cell = 0;
    for (const auto& fb : nonempty)
        for (std::size_t k = 0; k < fb.mCount; ++k, ++cell)
            if (fb.mMats[k] >= 0)
                members[static_cast<std::size_t>(fb.mMats[k])].push_back(cell);
    for (std::size_t m = 0; m < materials.size(); ++m) {
        NDArray ids(DType::Int64, {members[m].size()});
        std::copy(members[m].begin(), members[m].end(), ids.As<std::int64_t>());
        mesh.AddRegion(Region(materials[m], RegionKind::Cell, std::move(ids)));
    }
    obj_read_materials(mesh, rPath, mtllibs);
    return mesh;
}

void write_obj(const std::string& rPath, const Mesh& rMesh) {
    for (const auto cb : rMesh.CellRange())
        if (cb.Type() != "triangle" && cb.Type() != "quad" && cb.Type() != "polygon" &&
            cb.Type() != "line" && cb.Type() != "vertex")
            throw WriteError(
                "Wavefront .obj files can only contain triangle, quad, polygon, line "
                "or vertex cells.");

    auto os = detail::make_classic_ofstream(rPath, std::ios::binary);
    if (!os)
        throw WriteError("Could not open file for writing: " + rPath);

    const NDArray& points = rMesh.Points();
    const std::size_t num_points = rMesh.NumPoints();
    const std::size_t dim = rMesh.PointDim();

    os << detail::provenance_render_lines(detail::SlotTier::Block, "# ");
    // Materials: each face's first cell region is its `usemtl`, and a texture
    // (`field_data["texture:png"]`) is every material's `map_Kd`, in a `.mtl` and
    // a `.png` beside the file.
    const std::size_t total_cells = [&] {
        std::size_t n = 0;
        for (const auto cb : rMesh.CellRange())
            n += cb.NumCells();
        return n;
    }();
    std::vector<int> face_material(total_cells, -1);
    std::vector<std::string> material_names;
    for (std::size_t i = 0; i < rMesh.NumRegions(); ++i) {
        const Region& r = rMesh.Region(i);
        if (r.mKind != RegionKind::Cell)
            continue;
        bool used = false;
        for (std::size_t k = 0; k < r.mEntries.Size(); ++k) {
            const std::int64_t c = detail::read_int(r.mEntries, k);
            if (c >= 0 && static_cast<std::size_t>(c) < total_cells &&
                face_material[static_cast<std::size_t>(c)] < 0) {
                face_material[static_cast<std::size_t>(c)] =
                    static_cast<int>(material_names.size());
                used = true;
            }
        }
        if (used)
            material_names.push_back(r.mName);
    }
    const bool textured =
        rMesh.HasFieldData("texture:png") && rMesh.FieldData("texture:png").Size() > 0;
    // A face in no region would inherit the previous `usemtl`: give those faces one
    // more material.
    if ((textured || !material_names.empty()) &&
        std::find(face_material.begin(), face_material.end(), -1) != face_material.end()) {
        for (int& m : face_material)
            if (m < 0)
                m = static_cast<int>(material_names.size());
        material_names.emplace_back("material0");
    }
    const bool with_materials = !material_names.empty();
    if (with_materials) {
        const std::filesystem::path path(rPath);
        const std::string stem = path.stem().string();
        const std::filesystem::path dir = path.parent_path();
        std::string mtl = "# meshio++\n";
        for (const std::string& name : material_names) {
            mtl += "newmtl " + name + "\nKd";
            const std::string key = "obj:material:" + name + ":Kd";
            for (std::size_t c = 0; c < 3; ++c) {
                const double v = rMesh.HasFieldData(key) && rMesh.FieldData(key).Size() == 3
                                     ? detail::read_double(rMesh.FieldData(key), c)
                                     : 1.0;
                char buf[40];
                detail::snprintf_c(buf, sizeof buf, " %.17g", v);
                mtl += buf;
            }
            mtl += "\n";
            if (textured)
                mtl += "map_Kd " + stem + ".png\n";
        }
        auto ms = detail::make_classic_ofstream((dir / (stem + ".mtl")).string(), std::ios::binary);
        if (!ms)
            throw WriteError("Could not open file for writing: " +
                             (dir / (stem + ".mtl")).string());
        ms << mtl;
        if (textured) {
            const NDArray& png = rMesh.FieldData("texture:png");
            auto ps =
                detail::make_classic_ofstream((dir / (stem + ".png")).string(), std::ios::binary);
            if (!ps)
                throw WriteError("Could not open file for writing: " +
                                 (dir / (stem + ".png")).string());
            ps.write(reinterpret_cast<const char*>(png.Data()),
                     static_cast<std::streamsize>(png.Size()));
        }
        os << "mtllib " << stem << ".mtl\n";
    }
    // One `CNumber::Append` per value (row_writer.hpp: `to_chars` for the
    // plain precisions, roadmap 5.7.1) into a line, written whole; every value
    // is formatted in the C convention, whatever the process locale.
    const detail::CNumber number;
    std::string line;
    const detail::DoubleView point_values(points);
    for (std::size_t r = 0; r < num_points; ++r) {
        double x = (0 < dim) ? point_values[r * dim + 0] : 0.0;
        double y = (1 < dim) ? point_values[r * dim + 1] : 0.0;
        double z = (2 < dim) ? point_values[r * dim + 2] : 0.0;
        line.assign("v ");
        number.Append(line, "%.17g", x);
        line.push_back(' ');
        number.Append(line, "%.17g", y);
        line.push_back(' ');
        number.Append(line, "%.17g", z);
        line.push_back('\n');
        os << line;
    }

    auto write_pd = [&](const char* pKey, const char* pTag) {
        if (!rMesh.HasPointData(pKey))
            return;
        const NDArray& d = rMesh.PointData(pKey);
        std::size_t nc = detail::cols(d);
        const detail::DoubleView values(d);
        for (std::size_t r = 0; r < (d.Shape().empty() ? 0 : d.Shape()[0]); ++r) {
            line.assign(pTag);
            for (std::size_t c = 0; c < nc; ++c)
                number.Append(line, " %.17g", values[r * nc + c]);
            line.push_back('\n');
            os << line;
        }
    };
    write_pd("obj:vn", "vn");
    // `uv` (one pair per point) becomes one `vt` per point, which every face
    // corner names (`f v/vt`); it replaces the raw `obj:vt` rows.
    bool with_uv = false;
    if (rMesh.HasPointData("uv")) {
        const NDArray& d = rMesh.PointData("uv");
        with_uv = d.Shape().size() == 2 && d.Shape()[0] == num_points && d.Shape()[1] >= 2;
    }
    if (with_uv) {
        const NDArray& d = rMesh.PointData("uv");
        const std::size_t nc = d.Shape()[1];
        const detail::DoubleView values(d);
        for (std::size_t r = 0; r < num_points; ++r) {
            double u = values[r * nc], v = values[r * nc + 1];
            if (!std::isfinite(u) || !std::isfinite(v))
                u = v = 0.0;  // a point no face uses
            line.assign("vt ");
            number.Append(line, "%.17g", u);
            line.push_back(' ');
            number.Append(line, "%.17g", v);
            line.push_back('\n');
            os << line;
        }
    } else {
        write_pd("obj:vt", "vt");
    }

    std::size_t face = 0;
    int current_material = -1;
    for (const auto cb : rMesh.CellRange()) {
        const NDArray& conn_array = cb.Conn();
        std::size_t k = detail::cols(conn_array);
        const detail::Int64View conn(conn_array);
        char tag = 'f';
        if (cb.Type() == "line")
            tag = 'l';
        else if (cb.Type() == "vertex")
            tag = 'p';
        const bool corner_uv = with_uv && tag == 'f';
        for (std::size_t r = 0; r < cb.NumCells(); ++r, ++face) {
            if (with_materials && face_material[face] >= 0 &&
                face_material[face] != current_material) {
                current_material = face_material[face];
                os << "usemtl " << material_names[static_cast<std::size_t>(current_material)]
                   << '\n';
            }
            os << tag;
            for (std::size_t j = 0; j < k; ++j) {
                os << ' ' << (conn[r * k + j] + 1);
                if (corner_uv)
                    os << '/' << (conn[r * k + j] + 1);
            }
            os << '\n';
        }
    }
}

}  // namespace meshioplusplus
