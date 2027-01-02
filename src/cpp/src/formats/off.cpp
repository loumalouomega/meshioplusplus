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
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <limits>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/detail/provenance.hpp"
#include "meshioplusplus/detail/parse_guard.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/obj_off.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/detail/fast_number.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "../detail/open_source.hpp"
#include "../detail/row_writer.hpp"
#include "../detail/text_cursor.hpp"
#include "../detail/typed_view.hpp"
#include "../detail/text_utils.hpp"

namespace meshioplusplus {

namespace {

std::string off_cell_type_from_count(std::size_t n) {
    switch (n) {
        case 1:
            return "vertex";
        case 2:
            return "line";
        case 3:
            return "triangle";
        case 4:
            return "quad";
        default:
            return "polygon";
    }
}

/// `[ST][C][N]OFF`: what each vertex row holds after its coordinates.
struct OffHeader {
    bool mTexture = false;
    bool mColor = false;
    bool mNormal = false;

    /// Values of a row without its color.
    std::size_t Base() const { return 3U + (mNormal ? 3U : 0U) + (mTexture ? 2U : 0U); }
};

/// A row of up to four color values; those the file leaves out are NaN.
using OffColor = std::array<double, 4>;
constexpr double kOffNaN = std::numeric_limits<double>::quiet_NaN();
constexpr OffColor kOffNoColor{kOffNaN, kOffNaN, kOffNaN, kOffNaN};

bool off_color_width(std::size_t n) {
    return n == 1 || n == 3 || n == 4;
}

/// What the rows of an OFF file hold.
struct OffFile {
    OffHeader mHeader;
    std::size_t mNumVertices = 0;
    std::size_t mNumFaces = 0;
    std::vector<double> mPoints;
    std::vector<double> mNormals;
    std::vector<double> mTexture;
    std::vector<OffColor> mVertexColors;  ///< Empty, or one per vertex.
    std::size_t mVertexColorWidth = 0;
    std::vector<std::size_t> mFaceSizes;
    std::vector<std::int64_t> mConn;
    std::vector<OffColor> mFaceColors;  ///< Empty, or one per face.
    std::size_t mFaceColorWidth = 0;

    void ClearRows() {
        mPoints.clear();
        mNormals.clear();
        mTexture.clear();
        mVertexColors.clear();
        mFaceSizes.clear();
        mConn.clear();
        mFaceColors.clear();
        mVertexColorWidth = mFaceColorWidth = 0;
    }

    /// One vertex row: coordinates, normal, color, texture coordinates.
    void AddVertex(const std::vector<double>& rRow, std::size_t ColorWidth) {
        auto it = rRow.begin();
        mPoints.insert(mPoints.end(), it, it + 3);
        it += 3;
        if (mHeader.mNormal) {
            mNormals.insert(mNormals.end(), it, it + 3);
            it += 3;
        }
        if (ColorWidth > 0) {
            OffColor color = kOffNoColor;
            std::copy(it, it + static_cast<std::ptrdiff_t>(ColorWidth), color.begin());
            mVertexColors.push_back(color);
            mVertexColorWidth = ColorWidth;
            it += static_cast<std::ptrdiff_t>(ColorWidth);
        }
        if (mHeader.mTexture)
            mTexture.insert(mTexture.end(), it, it + 2);
    }

    void AddIndex(std::int64_t Index) {
        if (Index < 0 || static_cast<std::size_t>(Index) >= mNumVertices)
            throw ReadError("OFF: face vertex index " + std::to_string(Index) +
                            " is not one of the " + std::to_string(mNumVertices) + " vertices");
        mConn.push_back(Index);
    }
};

/// The text of a line before its comment.
std::string_view off_content(std::string_view Line) {
    return detail::TextUtils::TrimView(Line.substr(0, Line.find('#')),
                                       detail::TextUtils::kClassicSpace);
}

double off_number(std::string_view Token) {
    double value = 0.0;
    if (!detail::parse_double_token(Token, value))
        throw ReadError("OFF: '" + std::string(Token) + "' is not a number");
    return value;
}

std::int64_t off_integer(std::string_view Token) {
    std::int64_t value = 0;
    if (!detail::parse_int_token(Token, value))
        throw ReadError("OFF: '" + std::string(Token) + "' is not an integer");
    return value;
}

std::size_t off_face_size(std::string_view Token) {
    const std::int64_t n = off_integer(Token);
    if (n < 1)
        throw ReadError("OFF: a face of " + std::to_string(n) + " vertices");
    return static_cast<std::size_t>(n);
}

/// The header keyword and the counts, which may share its line. Returns the counts' text,
/// empty if they are on the next line.
std::string_view off_parse_header(std::string_view Line, OffHeader& rHeader) {
    std::string_view rest = Line;
    if (!Line.empty() && Line[0] >= '0' && Line[0] <= '9' && Line.find("OFF") == Line.npos)
        return Line;  // the keyword may be left out
    const auto take = [&](std::string_view Prefix) {
        const bool found = rest.starts_with(Prefix);
        if (found)
            rest.remove_prefix(Prefix.size());
        return found;
    };
    rHeader.mTexture = take("ST");
    rHeader.mColor = take("C");
    rHeader.mNormal = take("N");
    if (rest.starts_with("4OFF") || rest.starts_with("nOFF") || rest.starts_with("4nOFF"))
        throw ReadError("OFF: only files of three dimensions are read, not '" + std::string(Line) +
                        "'");
    if (!take("OFF"))
        throw ReadError("Expected the first line to be 'OFF'");
    rest = detail::TextUtils::TrimView(rest, detail::TextUtils::kClassicSpace);
    if (rest.starts_with("BINARY"))
        throw ReadError("OFF: binary files are not read");
    return rest;
}

/// Every vertex and every face on a line of its own, as files have them, each perhaps with a
/// color after it. False when a line is too short for that.
bool off_read_rows(const std::vector<std::string_view>& rLines, OffFile& rFile) {
    if (rLines.size() < rFile.mNumVertices + rFile.mNumFaces)
        return false;
    const std::size_t base = rFile.mHeader.Base();
    std::vector<std::string_view> tok;
    std::vector<double> row;
    std::size_t color_width = 0;
    rFile.mPoints.reserve(3 * rFile.mNumVertices);
    for (std::size_t v = 0; v < rFile.mNumVertices; ++v) {
        detail::split_blanks(rLines[v], tok);
        if (v == 0 && tok.size() > base) {
            if (off_color_width(tok.size() - base))
                color_width = tok.size() - base;
            else
                log::warn("OFF: {} values after the first vertex are not a color; ignored.",
                          tok.size() - base);
        }
        if (tok.size() < base + color_width)
            return false;
        row.clear();
        for (std::size_t k = 0; k < base + color_width; ++k)
            row.push_back(off_number(tok[k]));
        rFile.AddVertex(row, color_width);
    }
    rFile.mFaceSizes.reserve(rFile.mNumFaces);
    for (std::size_t f = 0; f < rFile.mNumFaces; ++f) {
        detail::split_blanks(rLines[rFile.mNumVertices + f], tok);
        const std::size_t n = off_face_size(tok[0]);
        if (tok.size() - 1 < n)
            return false;
        rFile.mFaceSizes.push_back(n);
        for (std::size_t k = 1; k <= n; ++k)
            rFile.AddIndex(off_integer(tok[k]));
        const std::size_t extra = tok.size() - 1 - n;
        if (off_color_width(extra)) {
            rFile.mFaceColors.resize(f + 1, kOffNoColor);
            for (std::size_t k = 0; k < extra; ++k)
                rFile.mFaceColors[f][k] = off_number(tok[1 + n + k]);
            rFile.mFaceColorWidth = std::max(rFile.mFaceColorWidth, extra);
        }
    }
    return true;
}

/// Values wherever the lines break, as the format allows; then no face has a color.
void off_read_stream(const std::vector<std::string_view>& rLines, OffFile& rFile) {
    std::vector<std::string_view> tok;
    std::size_t line = 0, at = 0;
    const auto next = [&](const char* pWhat) {
        while (at == tok.size()) {
            if (line == rLines.size())
                throw ReadError(std::string("OFF: not enough ") + pWhat);
            detail::split_blanks(rLines[line++], tok);
            at = 0;
        }
        return tok[at++];
    };
    const std::size_t color_width = rFile.mHeader.mColor ? 4 : 0;
    std::vector<double> row(rFile.mHeader.Base() + color_width);
    for (std::size_t v = 0; v < rFile.mNumVertices; ++v) {
        for (double& value : row)
            value = off_number(next("vertex coordinates"));
        rFile.AddVertex(row, color_width);
    }
    for (std::size_t f = 0; f < rFile.mNumFaces; ++f) {
        const std::size_t n = off_face_size(next("faces"));
        rFile.mFaceSizes.push_back(n);
        for (std::size_t k = 0; k < n; ++k)
            rFile.AddIndex(off_integer(next("face vertex indices")));
    }
}

NDArray off_values(const std::vector<double>& rValues, std::size_t Columns) {
    NDArray out = NDArray::Uninit(DType::Float64, {rValues.size() / Columns, Columns});
    std::copy(rValues.begin(), rValues.end(), out.As<double>());
    return out;
}

NDArray off_colors(const std::vector<OffColor>& rColors, std::size_t First, std::size_t Last,
                   std::size_t Width) {
    NDArray out =
        NDArray::Uninit(DType::Float64, Width == 1 ? std::vector<std::size_t>{Last - First}
                                                   : std::vector<std::size_t>{Last - First, Width});
    double* p = out.As<double>();
    for (std::size_t r = First; r < Last; ++r)
        p = std::copy_n(rColors[r].begin(), Width, p);
    return out;
}

/// Whether @p rData has one row of @p Columns values per vertex.
bool off_has_rows(const Mesh& rMesh, const char* pName, std::size_t Columns) {
    if (!rMesh.HasPointData(pName))
        return false;
    const NDArray& data = rMesh.PointData(pName);
    return data.Shape().size() == 2 && data.Shape()[0] == rMesh.NumPoints() &&
           data.Shape()[1] == Columns;
}

/// Color values as text. Integers are 0 to 255 and reals 0 to 1, so reals keep a decimal
/// point; a row that starts with NaN has no color.
class OffColorText {
public:
    explicit OffColorText(const NDArray& rData) : mValues(rData), mWidth(detail::cols(rData)) {
        const std::size_t n = rData.Shape().empty() ? 0 : rData.Shape()[0] * mWidth;
        mIntegers = mWidth == 1;
        for (std::size_t i = 0; i < n && !mIntegers; ++i)
            mIntegers = mValues[i] > 1.0;
    }

    static bool Fits(const NDArray& rData, std::size_t Rows) {
        const auto& shape = rData.Shape();
        return (shape.size() == 1 || (shape.size() == 2 && off_color_width(shape[1]))) &&
               shape[0] == Rows;
    }

    /// @p Always writes zeros where there is no color.
    void Append(std::string& rOut, std::size_t Row, bool Always) const {
        const bool none = std::isnan(mValues[Row * mWidth]);
        if (none && !Always)
            return;
        for (std::size_t c = 0; c < mWidth; ++c) {
            const double value = mValues[Row * mWidth + c];
            if (std::isnan(value) && !Always)
                return;
            const std::size_t at = rOut.size();
            mNumber.Append(rOut, " %.17g", std::isnan(value) ? 0.0 : value);
            if (!mIntegers && rOut.find_first_of(".e", at) == std::string::npos)
                rOut += ".0";
        }
    }

private:
    detail::DoubleView mValues;
    std::size_t mWidth;
    bool mIntegers = false;
    detail::CNumber mNumber;
};

}  // namespace

Mesh read_off(const std::string& rPath) {
    const detail::FileSource source = detail::open_source(rPath, "Could not open file: " + rPath);
    detail::TextCursor cursor(source.View());

    // The header, then every line that holds something.
    OffFile file;
    std::string_view counts;
    bool header = false;
    std::vector<std::string_view> lines;
    while (!cursor.AtEnd()) {
        const std::string_view line = off_content(cursor.Line());
        if (line.empty())
            continue;
        if (!header) {
            counts = off_parse_header(line, file.mHeader);
            header = true;
        } else if (counts.empty()) {
            counts = line;
        } else {
            lines.push_back(line);
        }
    }
    if (!header)
        throw ReadError("Expected the first line to be 'OFF'");
    const std::vector<std::string_view> tok = detail::split_blanks(counts);
    detail::need_tokens(tok, 2, "OFF");
    // Three coordinates and a face row each take at least a byte apiece.
    const std::size_t bytes = source.View().size();
    file.mNumVertices = detail::checked_count(off_integer(tok[0]), bytes / 3, "OFF", "vertex");
    file.mNumFaces = detail::checked_count(off_integer(tok[1]), bytes, "OFF", "face");

    if (!off_read_rows(lines, file)) {
        file.ClearRows();
        off_read_stream(lines, file);
    }

    Mesh mesh;
    mesh.AssignPoints(off_values(file.mPoints, 3));
    if (file.mHeader.mNormal)
        mesh.AddPointData("off:normal", off_values(file.mNormals, 3));
    if (!file.mVertexColors.empty())
        mesh.AddPointData("off:color", off_colors(file.mVertexColors, 0, file.mNumVertices,
                                                  file.mVertexColorWidth));
    if (file.mHeader.mTexture)
        mesh.AddPointData("off:texture", off_values(file.mTexture, 2));

    // Faces are grouped into blocks by vertex count: a run of same-count faces is one block,
    // as the OBJ reader has it.
    if (file.mFaceColorWidth > 0)
        file.mFaceColors.resize(file.mNumFaces, kOffNoColor);
    std::vector<NDArray> colors;
    const std::int64_t* conn = file.mConn.data();
    for (std::size_t first = 0; first < file.mNumFaces;) {
        const std::size_t n = file.mFaceSizes[first];
        std::size_t last = first;
        while (last < file.mNumFaces && file.mFaceSizes[last] == n)
            ++last;
        NDArray data = NDArray::Uninit(DType::Int64, {last - first, n});
        std::copy_n(conn, (last - first) * n, data.As<std::int64_t>());
        conn += (last - first) * n;
        mesh.AddCellBlock(off_cell_type_from_count(n), std::move(data));
        if (file.mFaceColorWidth > 0)
            colors.push_back(off_colors(file.mFaceColors, first, last, file.mFaceColorWidth));
        first = last;
    }
    if (!colors.empty())
        mesh.AddCellData("off:color", std::move(colors));
    return mesh;
}

void write_off(const std::string& rPath, const Mesh& rMesh) {
    auto os = detail::make_classic_ofstream(rPath, std::ios::binary);
    if (!os)
        throw WriteError("Could not open file for writing: " + rPath);

    const NDArray& points = rMesh.Points();
    const std::size_t num_points = rMesh.NumPoints();
    const std::size_t dim = rMesh.PointDim();

    // OFF represents faces of any number of vertices; anything else is skipped with a
    // warning, matching the Python reference writer.
    const auto writable = [](const std::string& rType) {
        return rType == "triangle" || rType == "quad" || rType == "polygon" || rType == "line" ||
               rType == "vertex";
    };
    std::size_t num_faces = 0;
    std::vector<std::string> skipped_types;
    for (const auto cb : rMesh.CellRange()) {
        const std::string& t = cb.Type();
        if (!writable(t)) {
            log::warn(
                "OFF: '{}' cells are not representable (only triangle/quad/polygon "
                "faces, lines and vertices); skipping.",
                t);
            skipped_types.push_back(t);
            continue;
        }
        num_faces += cb.NumCells();
    }
    if (!skipped_types.empty()) {
        std::string joined;
        for (std::size_t i = 0; i < skipped_types.size(); ++i) {
            if (i)
                joined += ", ";
            joined += skipped_types[i];
        }
        detail::provenance_note("cells-dropped",
                                "cell block(s) of type " + joined + " have no OFF equivalent");
    }

    // The `off:` data a file had goes back into it.
    const bool normals = off_has_rows(rMesh, "off:normal", 3);
    const bool texture = off_has_rows(rMesh, "off:texture", 2);
    std::optional<OffColorText> vertex_colors;
    if (rMesh.HasPointData("off:color") &&
        OffColorText::Fits(rMesh.PointData("off:color"), num_points))
        vertex_colors.emplace(rMesh.PointData("off:color"));
    const detail::DoubleView normal_values(normals ? rMesh.PointData("off:normal") : points);
    const detail::DoubleView texture_values(texture ? rMesh.PointData("off:texture") : points);

    os << (texture ? "ST" : "") << (vertex_colors ? "C" : "") << (normals ? "N" : "") << "OFF\n"
       << detail::provenance_render_lines(detail::SlotTier::Block, "# ") << "\n";
    os << num_points << ' ' << num_faces << " 0\n\n";

    // "x y z" per point, formatted in parallel chunks, one number at a time
    // (`CNumber`: `to_chars` for `%.17g`, roadmap 5.7.1).
    const detail::DoubleView point_values(points);
    const detail::CNumber number;
    detail::write_row_chunks(
        os, num_points, [&](std::size_t First, std::size_t Last, std::string& rBuf) {
            for (std::size_t r = First; r < Last; ++r) {
                for (std::size_t c = 0; c < 3; ++c) {
                    if (c)
                        rBuf.push_back(' ');
                    number.Append(rBuf, "%.17g", c < dim ? point_values[r * dim + c] : 0.0);
                }
                for (std::size_t c = 0; normals && c < 3; ++c)
                    number.Append(rBuf, " %.17g", normal_values[r * 3 + c]);
                if (vertex_colors)
                    vertex_colors->Append(rBuf, r, true);
                for (std::size_t c = 0; texture && c < 2; ++c)
                    number.Append(rBuf, " %.17g", texture_values[r * 2 + c]);
                rBuf.push_back('\n');
            }
        });
    const bool has_face_colors = rMesh.HasCellData("off:color");
    std::size_t block = 0;
    std::string row;
    for (const auto cb : rMesh.CellRange()) {
        const std::size_t b = block++;
        if (!writable(cb.Type()))
            continue;
        const NDArray& conn = cb.Conn();
        const std::size_t k = detail::cols(conn);
        const detail::Int64View indices(conn);
        std::optional<OffColorText> colors;
        if (has_face_colors && OffColorText::Fits(rMesh.CellData("off:color", b), cb.NumCells()))
            colors.emplace(rMesh.CellData("off:color", b));
        for (std::size_t r = 0; r < cb.NumCells(); ++r) {
            row.clear();
            detail::append_int(row, static_cast<std::int64_t>(k));
            for (std::size_t j = 0; j < k; ++j) {
                row += ' ';
                detail::append_int(row, indices[r * k + j]);
            }
            if (colors)
                colors->Append(row, r, false);
            row += '\n';
            os << row;
        }
    }
}

}  // namespace meshioplusplus
