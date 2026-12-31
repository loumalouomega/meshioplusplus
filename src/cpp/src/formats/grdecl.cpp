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
#include <filesystem>
#include <ios>
#include <limits>
#include <optional>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/formats/eclipse.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "meshioplusplus/detail/fast_number.hpp"
#include "meshioplusplus/detail/provenance.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "../detail/corner_point.hpp"
#include "../detail/fortran_number.hpp"
#include "../detail/open_source.hpp"
#include "../detail/read_limits.hpp"
#include "../detail/text_cursor.hpp"

namespace meshioplusplus {

namespace {

constexpr int kGrdMaxDepth = 32;        ///< nested INCLUDEs
constexpr int kGrdMaxIncludes = 10000;  ///< INCLUDEs in all: they can fan out

/// Keywords that edit arrays other keywords gave: reading past them silently would
/// return values the deck does not mean.
constexpr std::array<std::string_view, 15> kGrdEdits = {
    "ADD",      "ADDREG",   "ADDZCORN", "COPY",    "COPYREG",  "EQUALREG", "EQUALS",  "MAXVALUE",
    "MINVALUE", "MULTIPLY", "MULTIREG", "OPERATE", "OPERATER", "EQLZCORN", "MULTREGP"};

/// Keywords of several records, closed by an empty one.
constexpr std::array<std::string_view, 12> kGrdLists = {
    "AQUANCON", "AQUCT",    "AQUNUM", "EDITNNC", "FAULTS",  "MULTFLT",
    "MULTREGT", "PINCHREG", "THPRES", "CARFIN",  "RPTISOL", "AQUCON"};

template <std::size_t N>
bool grd_any_of(const std::array<std::string_view, N>& rNames, std::string_view Name) {
    return std::find(rNames.begin(), rNames.end(), Name) != rNames.end();
}

[[noreturn]] void grd_error(const std::string& rWhat) {
    throw ReadError("meshio++: grdecl: " + rWhat);
}

struct GrdToken {
    std::string_view mText;
    bool mQuoted = false;
    bool mEnd = false;  ///< the `/` that ends a record
};

/// The tokens of one deck: `--` comments are skipped, and so is what follows a `/`.
class GrdScanner {
public:
    explicit GrdScanner(std::string_view Text) : mText(Text) {}

    bool Next(GrdToken& rToken) {
        while (true) {
            while (mPos < mText.size() && detail::text_is_blank(mText[mPos]))
                ++mPos;
            if (mPos >= mText.size())
                return false;
            if (mText[mPos] != '-' || mPos + 1 >= mText.size() || mText[mPos + 1] != '-')
                break;
            SkipLine();
        }
        rToken = {};
        const char c = mText[mPos];
        if (c == '/') {
            rToken.mEnd = true;
            SkipLine();
            return true;
        }
        if (c == '\'' || c == '"') {
            const std::size_t close = mText.find_first_of(std::string{c, '\n'}, mPos + 1);
            if (close == std::string_view::npos || mText[close] == '\n')
                grd_error("a quoted name is not closed on its line");
            rToken.mText = mText.substr(mPos + 1, close - mPos - 1);
            rToken.mQuoted = true;
            mPos = close + 1;
            return true;
        }
        const std::size_t first = mPos;
        while (mPos < mText.size() && !detail::text_is_blank(mText[mPos]) && mText[mPos] != '/')
            ++mPos;
        rToken.mText = mText.substr(first, mPos - first);
        return true;
    }

    /// The name after `INCLUDE`, whose slashes are its own unless it is quoted.
    std::string Path() {
        GrdToken token;
        const std::size_t start = mPos;
        if (!Next(token))
            grd_error("INCLUDE names no file");
        if (token.mQuoted)
            return std::string(token.mText);
        // From the first character on: an absolute path begins with a slash.
        mPos = start;
        while (mPos < mText.size() && detail::text_is_blank(mText[mPos]))
            ++mPos;
        const std::size_t first = mPos;
        while (mPos < mText.size() && !detail::text_is_blank(mText[mPos]))
            ++mPos;
        return std::string(mText.substr(first, mPos - first));
    }

    std::size_t Pos() const { return mPos; }
    void Seek(std::size_t Pos) { mPos = Pos; }
    void SkipLine() {
        const std::size_t end = mText.find('\n', mPos);
        mPos = end == std::string_view::npos ? mText.size() : end + 1;
    }

private:
    std::string_view mText;
    std::size_t mPos = 0;
};

bool grd_number(std::string_view Token, double& rValue) {
    // Digits only: INF and NAN are names here.
    if (Token.find_first_not_of("0123456789+-.eEdD") != std::string_view::npos)
        return false;
    if (detail::parse_double_token(Token, rValue))
        return true;
    std::string text(Token);
    detail::fortran_exponent_to_e(text);
    return detail::parse_double_token(text, rValue);
}

struct GrdBox {
    std::array<std::int64_t, 3> mFirst{};
    std::array<std::int64_t, 3> mLast{};  ///< inclusive
};

/// A keyword whose data are numbers.
struct GrdArray {
    std::string mName;
    std::vector<double> mValues;  ///< NaN where the deck says `n*`
    std::optional<GrdBox> mBox;
};

struct GrdDeck {
    std::array<std::int64_t, 3> mDims{};
    std::vector<GrdArray> mArrays;
    std::vector<std::array<double, 7>> mNnc;
    std::optional<GrdBox> mBox;
    bool mMapCoordinates = false;
    bool mEnded = false;  ///< by END, in whichever file
    std::vector<std::string> mEdits;
    std::vector<std::string> mSkipped;
    std::filesystem::path mFolder;  ///< of the deck being read
    int mIncludes = 0;
    std::uint64_t mStored = 0;
    std::uint64_t mExpanded = 0;
};

void grd_note(std::vector<std::string>& rNames, std::string_view Name) {
    if (std::find(rNames.begin(), rNames.end(), Name) == rNames.end())
        rNames.emplace_back(Name);
}

/// One token of numbers onto @p rOut: `v`, `n*v` or `n*`. False when it is neither.
bool grd_append(std::string_view Token, GrdDeck& rDeck, std::vector<double>& rOut) {
    double value = 0.0;
    const std::size_t star = Token.find('*');
    if (star == std::string_view::npos) {
        if (!grd_number(Token, value))
            return false;
        rOut.push_back(value);
        return true;
    }
    std::int64_t count = 0;
    if (!detail::parse_int_token(Token.substr(0, star), count) || count < 0)
        return false;
    value = std::numeric_limits<double>::quiet_NaN();
    if (star + 1 < Token.size() && !grd_number(Token.substr(star + 1), value))
        return false;
    const std::uint64_t bytes = rDeck.mExpanded / 8 + static_cast<std::uint64_t>(count);
    detail::check_expansion(bytes > (std::uint64_t{1} << 60) ? ~std::uint64_t{0} : 8 * bytes,
                            rDeck.mStored, "a grdecl deck's repeat counts");
    rDeck.mExpanded = 8 * bytes;
    rOut.insert(rOut.end(), static_cast<std::size_t>(count), value);
    return true;
}

/// The numbers up to the next `/`; false, and the scanner back where it was, when what
/// follows is not a record of numbers.
bool grd_numbers(GrdScanner& rIn, GrdDeck& rDeck, std::vector<double>& rOut) {
    const std::size_t start = rIn.Pos();
    GrdToken token;
    while (rIn.Next(token)) {
        if (token.mEnd)
            return true;
        if (token.mQuoted || !grd_append(token.mText, rDeck, rOut)) {
            rIn.Seek(start);
            rOut.clear();
            return false;
        }
    }
    rIn.Seek(start);
    return rOut.empty();
}

std::vector<double> grd_need(GrdScanner& rIn, GrdDeck& rDeck, std::string_view Keyword,
                             std::size_t Count) {
    std::vector<double> out;
    if (!grd_numbers(rIn, rDeck, out) || out.size() < Count)
        grd_error(std::string(Keyword) + " needs " + std::to_string(Count) + " numbers and a '/'");
    return out;
}

std::int64_t grd_integer(double Value, std::string_view Keyword) {
    if (!(std::abs(Value) < 9.0e15) || Value != std::floor(Value))
        grd_error(std::string(Keyword) + " has a value that is not an integer");
    return static_cast<std::int64_t>(Value);
}

/// Past the records of a keyword that ends with an empty one.
void grd_skip_list(GrdScanner& rIn) {
    GrdToken token;
    bool empty = true;
    while (rIn.Next(token)) {
        if (!token.mEnd) {
            empty = false;
            continue;
        }
        if (empty)
            return;
        empty = true;
    }
}

/// Past the data of a keyword of unknown layout, if it has any: to its `/`, unless a
/// keyword comes first.
void grd_skip_unknown(GrdScanner& rIn) {
    const std::size_t start = rIn.Pos();
    GrdToken token;
    if (!rIn.Next(token))
        return;
    const char first = token.mText.empty() ? '0' : token.mText[0];
    if (!token.mEnd && !token.mQuoted && first >= 'A' && first <= 'Z') {
        rIn.Seek(start);
        return;
    }
    while (!token.mEnd && rIn.Next(token)) {
    }
}

void grd_read_dims(GrdScanner& rIn, GrdDeck& rDeck, std::string_view Keyword) {
    GrdToken token;
    std::vector<double> values;
    bool radial = false;
    while (rIn.Next(token) && !token.mEnd) {
        if (token.mText == "T" || token.mText == "t")
            radial = true;
        else if (!grd_append(token.mText, rDeck, values) && token.mText != "F" &&
                 token.mText != "f")
            grd_error(std::string(Keyword) + " has '" + std::string(token.mText) +
                      "' where a number belongs");
    }
    if (values.size() < 3)
        grd_error(std::string(Keyword) + " needs the cells along each axis");
    if (radial)
        grd_error("the grid is in cylindrical coordinates, which is not supported");
    if (values.size() > 3 && values[3] > 1.0)
        grd_error(
            "the grid has more than one coordinate line set (NUMRES), which is not "
            "supported");
    for (std::size_t d = 0; d < 3; ++d)
        rDeck.mDims[d] = grd_integer(values[d], Keyword);
    detail::corner_point_check_dims(rDeck.mDims, "grdecl");
}

GrdBox grd_read_box(GrdScanner& rIn, GrdDeck& rDeck) {
    const std::vector<double> v = grd_need(rIn, rDeck, "BOX", 6);
    GrdBox box;
    for (std::size_t d = 0; d < 3; ++d) {
        box.mFirst[d] = grd_integer(v[2 * d], "BOX") - 1;
        box.mLast[d] = grd_integer(v[2 * d + 1], "BOX") - 1;
        if (box.mFirst[d] < 0 || box.mLast[d] < box.mFirst[d] ||
            box.mLast[d] >= std::max<std::int64_t>(rDeck.mDims[d], 0))
            grd_error("a BOX lies outside the grid");
    }
    return box;
}

void grd_read_nnc(GrdScanner& rIn, GrdDeck& rDeck) {
    while (true) {
        const std::vector<double> v = grd_need(rIn, rDeck, "NNC", 0);
        if (v.empty())
            return;
        if (v.size() < 6)
            grd_error("an NNC record needs the i, j and k of two cells");
        std::array<double, 7> record{};
        std::copy_n(v.begin(), std::min<std::size_t>(v.size(), 7), record.begin());
        if (std::isnan(record[6]))
            record[6] = 0.0;
        rDeck.mNnc.push_back(record);
    }
}

void grd_read_grid_unit(GrdScanner& rIn, GrdDeck& rDeck) {
    GrdToken token;
    while (rIn.Next(token) && !token.mEnd)
        if (token.mText == "MAP")
            rDeck.mMapCoordinates = true;
}

void grd_parse(const std::string& rPath, GrdDeck& rDeck, int Depth);

void grd_include(GrdScanner& rIn, const std::string& rPath, GrdDeck& rDeck, int Depth) {
    const std::string name = rIn.Path();
    GrdToken token;
    const std::size_t after = rIn.Pos();
    if (!rIn.Next(token) || !token.mEnd)
        rIn.Seek(after);
    // Relative to the deck being read, as Eclipse has it, else to the including file.
    std::error_code ec;
    std::filesystem::path target = rDeck.mFolder / name;
    if (!std::filesystem::is_regular_file(target, ec))
        target = std::filesystem::path(rPath).parent_path() / name;
    if (!std::filesystem::is_regular_file(target, ec))
        grd_error("the included file '" + name + "' does not exist");
    if (Depth >= kGrdMaxDepth || ++rDeck.mIncludes > kGrdMaxIncludes)
        grd_error("too many INCLUDEs, or files that include each other");
    grd_parse(target.string(), rDeck, Depth + 1);
}

/// What a keyword does to the deck. False ends the file.
bool grd_keyword(std::string_view Keyword, GrdScanner& rIn, const std::string& rPath,
                 GrdDeck& rDeck, int Depth) {
    if (Keyword == "END" || Keyword == "ENDINC") {
        rDeck.mEnded = Keyword == "END";
        return false;
    }
    if (Keyword == "INCLUDE") {
        grd_include(rIn, rPath, rDeck, Depth);
        return !rDeck.mEnded;
    }
    if (Keyword == "SPECGRID" || Keyword == "DIMENS") {
        grd_read_dims(rIn, rDeck, Keyword);
    } else if (Keyword == "BOX") {
        rDeck.mBox = grd_read_box(rIn, rDeck);
    } else if (Keyword == "ENDBOX") {
        rDeck.mBox.reset();
    } else if (Keyword == "NNC") {
        grd_read_nnc(rIn, rDeck);
    } else if (Keyword == "GRIDUNIT") {
        grd_read_grid_unit(rIn, rDeck);
    } else if (Keyword == "TITLE") {
        rIn.SkipLine();
        rIn.SkipLine();
    } else if (grd_any_of(kGrdEdits, Keyword)) {
        grd_note(rDeck.mEdits, Keyword);
        grd_skip_list(rIn);
    } else if (grd_any_of(kGrdLists, Keyword)) {
        grd_note(rDeck.mSkipped, Keyword);
        grd_skip_list(rIn);
    } else {
        GrdArray array{std::string(Keyword), {}, rDeck.mBox};
        if (grd_numbers(rIn, rDeck, array.mValues) && !array.mValues.empty())
            rDeck.mArrays.push_back(std::move(array));
        else
            grd_skip_unknown(rIn);
    }
    return true;
}

void grd_parse(const std::string& rPath, GrdDeck& rDeck, int Depth) {
    const detail::FileSource source =
        detail::open_source(rPath, "meshio++: grdecl: could not open file: " + rPath);
    rDeck.mStored += source.View().size();
    GrdScanner in(source.View());
    GrdToken token;
    while (in.Next(token)) {
        if (token.mEnd || token.mQuoted)
            continue;
        const char first = token.mText[0];
        if (first < 'A' || first > 'Z')
            grd_error("'" + std::string(token.mText.substr(0, 40)) +
                      "' where a keyword belongs, in " + rPath);
        if (!grd_keyword(token.mText, in, rPath, rDeck, Depth))
            return;
    }
}

/// The values of one keyword over the whole grid: a later one overwrites the box it names,
/// @p rFound says whether any had one value per cell.
std::vector<double> grd_merge(const GrdDeck& rDeck, std::string_view Name, std::size_t Cells,
                              bool& rFound) {
    std::vector<double> out;
    rFound = false;
    for (const GrdArray& r_array : rDeck.mArrays) {
        if (r_array.mName != Name)
            continue;
        if (!r_array.mBox) {
            if (r_array.mValues.size() != Cells)
                continue;
            out = r_array.mValues;
            rFound = true;
            continue;
        }
        const GrdBox& box = *r_array.mBox;
        const auto extent = [&](std::size_t D) {
            return static_cast<std::size_t>(box.mLast[D] - box.mFirst[D] + 1);
        };
        if (r_array.mValues.size() != extent(0) * extent(1) * extent(2))
            continue;
        out.resize(Cells, std::numeric_limits<double>::quiet_NaN());
        rFound = true;
        std::size_t at = 0;
        for (std::int64_t k = box.mFirst[2]; k <= box.mLast[2]; ++k)
            for (std::int64_t j = box.mFirst[1]; j <= box.mLast[1]; ++j)
                for (std::int64_t i = box.mFirst[0]; i <= box.mLast[0]; ++i, ++at)
                    // A default (`n*`) keeps what an earlier keyword gave.
                    if (!std::isnan(r_array.mValues[at]))
                        out[static_cast<std::size_t>((k * rDeck.mDims[1] + j) * rDeck.mDims[0] +
                                                     i)] = r_array.mValues[at];
    }
    return out;
}

/// The last array of a keyword with this many values, or an empty one.
std::vector<double> grd_take(GrdDeck& rDeck, std::string_view Name, std::size_t Count) {
    std::vector<double> out;
    for (GrdArray& r_array : rDeck.mArrays) {
        if (r_array.mName != Name)
            continue;
        if (r_array.mValues.size() != Count)
            grd_error(std::string(Name) + " has " + std::to_string(r_array.mValues.size()) +
                      " values but the grid needs " + std::to_string(Count));
        out = std::move(r_array.mValues);
        r_array.mValues.clear();
        r_array.mName.clear();
    }
    return out;
}

NDArray grd_property(const std::string& rName, const std::vector<double>& rValues) {
    if (!detail::corner_point_is_integer(rName)) {
        NDArray out(DType::Float64, {rValues.size()});
        std::copy(rValues.begin(), rValues.end(), out.As<double>());
        return out;
    }
    NDArray out(DType::Int32, {rValues.size()});
    for (std::size_t c = 0; c < rValues.size(); ++c) {
        const std::int64_t v = std::isnan(rValues[c]) ? 0 : grd_integer(rValues[c], rName);
        if (v < std::numeric_limits<std::int32_t>::min() ||
            v > std::numeric_limits<std::int32_t>::max())
            grd_error(rName + " has a value outside the 32-bit range");
        out.As<std::int32_t>()[c] = static_cast<std::int32_t>(v);
    }
    return out;
}

std::string grd_join(const std::vector<std::string>& rNames) {
    std::string out;
    for (const std::string& name : rNames)
        out += (out.empty() ? "" : ", ") + name;
    return out;
}

/// The connections as 0-based cells; one outside the grid is an error.
void grd_add_nnc(const GrdDeck& rDeck, detail::CornerPointGrid& rGrid) {
    for (const auto& r_record : rDeck.mNnc) {
        for (std::size_t e = 0; e < 2; ++e) {
            std::array<std::int64_t, 3> ijk{};
            for (std::size_t d = 0; d < 3; ++d) {
                ijk[d] = grd_integer(r_record[3 * e + d], "NNC") - 1;
                if (ijk[d] < 0 || ijk[d] >= rGrid.mDims[d])
                    grd_error("an NNC names a cell outside the grid");
            }
            rGrid.mNnc.push_back((ijk[2] * rGrid.mDims[1] + ijk[1]) * rGrid.mDims[0] + ijk[0]);
        }
        rGrid.mNncTrans.push_back(r_record[6]);
    }
}

bool grd_same(double A, double B) {
    return A == B || (std::isnan(A) && std::isnan(B));
}

/// The numbers four to a line, runs as `n*v` and NaN as the default, `n*`.
void grd_put_numbers(std::string& rOut, const double* pValues, std::size_t Count) {
    std::array<char, 40> text{};
    std::size_t column = 0;
    for (std::size_t i = 0; i < Count;) {
        std::size_t run = 1;
        while (i + run < Count && grd_same(pValues[i + run], pValues[i]))
            ++run;
        const bool missing = std::isnan(pValues[i]);
        if (missing || run > 1)
            rOut += std::to_string(run) + "*";
        if (!missing) {
            const auto print = [&](const char* pFormat) {
                return std::string_view(text.data(),
                                        static_cast<std::size_t>(detail::snprintf_c(
                                            text.data(), text.size(), pFormat, pValues[i])));
            };
            std::string_view shown = print("%.15g");
            double back = 0.0;
            if (!detail::parse_double_token(shown, back) || back != pValues[i])
                shown = print("%.17g");
            rOut += shown;
        }
        i += run;
        rOut += i == Count || ++column % 4 == 0 ? "\n" : " ";
    }
}

void grd_put_keyword(std::string& rOut, std::string_view Name, const std::vector<double>& rValues) {
    rOut += Name;
    rOut += "\n";
    grd_put_numbers(rOut, rValues.data(), rValues.size());
    rOut += "/\n\n";
}

std::vector<double> grd_doubles(const NDArray& rArray) {
    std::vector<double> out(rArray.Size());
    for (std::size_t i = 0; i < out.size(); ++i)
        out[i] = detail::read_double(rArray, i);
    return out;
}

std::string grd_ijk(std::int64_t Cell, const std::array<std::int64_t, 3>& rDims) {
    return std::to_string(Cell % rDims[0] + 1) + " " +
           std::to_string(Cell / rDims[0] % rDims[1] + 1) + " " +
           std::to_string(Cell / rDims[0] / rDims[1] + 1) + " ";
}

}  // namespace

Mesh read_grdecl(const std::string& rPath, const EclipseReadOptions& rOptions) {
    rOptions.mRead.ResolveTimeStep(0);  // a deck has no steps: another than the first throws
    GrdDeck deck;
    deck.mFolder = std::filesystem::path(rPath).parent_path();
    grd_parse(rPath, deck, 0);
    if (deck.mDims[0] == 0)
        grd_error("the deck has no SPECGRID or DIMENS: " + rPath);
    detail::CornerPointGrid grid;
    grid.mDims = deck.mDims;
    const std::size_t cells = grid.NumCells();
    grid.mCoord = grd_take(deck, "COORD", 6 * grid.NumPillars());
    grid.mZcorn = grd_take(deck, "ZCORN", 8 * cells);
    if (grid.mCoord.empty() || grid.mZcorn.empty())
        grd_error(
            "the deck has no COORD and ZCORN: only corner-point grids are read, not "
            "DX/DY/DZ/TOPS ones");
    grid.mMapAxes = grd_take(deck, "MAPAXES", 6);
    if (deck.mMapCoordinates)
        grid.mMapAxes.clear();
    grd_add_nnc(deck, grid);

    std::vector<std::string> done;
    for (const GrdArray& r_array : deck.mArrays) {
        const std::string& name = r_array.mName;
        if (name.empty() || std::find(done.begin(), done.end(), name) != done.end())
            continue;
        done.push_back(name);
        bool found = false;
        const std::vector<double> values = grd_merge(deck, name, cells, found);
        if (!found) {
            grd_note(deck.mSkipped, name);
            continue;
        }
        if (name == "ACTNUM") {
            // A cell the deck does not mention is active.
            grid.mActnum.resize(cells);
            for (std::size_t c = 0; c < cells; ++c)
                grid.mActnum[c] = std::isnan(values[c])
                                      ? 1
                                      : static_cast<std::int32_t>(std::clamp<std::int64_t>(
                                            grd_integer(values[c], name), 0,
                                            std::numeric_limits<std::int32_t>::max()));
        } else {
            grid.mProperties.emplace_back(name, grd_property(name, values));
        }
    }
    if (!deck.mEdits.empty())
        log::warn(
            "grdecl: {} not applied: the arrays are those the deck lists, before these "
            "keywords edit them",
            grd_join(deck.mEdits));
    if (!deck.mSkipped.empty())
        log::info("grdecl: skipped {}, which do not have one value per cell",
                  grd_join(deck.mSkipped));
    return detail::corner_point_mesh(std::move(grid), rOptions, "grdecl");
}

Mesh read_grdecl(const std::string& rPath, const ReadOptions& rOptions) {
    EclipseReadOptions o;
    o.mRead = rOptions;
    return read_grdecl(rPath, o);
}

void write_grdecl(const std::string& rPath, const Mesh& rMesh,
                  const std::optional<std::array<std::int64_t, 3>>& rDims) {
    const detail::CornerPointGrid grid = detail::corner_point_grid(rMesh, rDims, "grdecl");
    std::string out;
    for (const std::string& line : detail::provenance_lines(detail::SlotTier::Block))
        out += "-- " + line + "\n";
    out += "\nSPECGRID\n" + std::to_string(grid.mDims[0]) + " " + std::to_string(grid.mDims[1]) +
           " " + std::to_string(grid.mDims[2]) + " 1 F /\n\n";
    if (!grid.mMapAxes.empty())
        grd_put_keyword(out, "MAPAXES", grid.mMapAxes);
    grd_put_keyword(out, "COORD", grid.mCoord);
    grd_put_keyword(out, "ZCORN", grid.mZcorn);
    if (!grid.mActnum.empty())
        grd_put_keyword(out, "ACTNUM",
                        std::vector<double>(grid.mActnum.begin(), grid.mActnum.end()));
    for (const auto& [r_name, r_values] : grid.mProperties)
        grd_put_keyword(out, r_name, grd_doubles(r_values));
    if (!grid.mNnc.empty()) {
        out += "NNC\n";
        for (std::size_t n = 0; 2 * n < grid.mNnc.size(); ++n) {
            out +=
                grd_ijk(grid.mNnc[2 * n], grid.mDims) + grd_ijk(grid.mNnc[2 * n + 1], grid.mDims);
            const double t = grid.mNncTrans.empty() ? 0.0 : grid.mNncTrans[n];
            grd_put_numbers(out, &t, 1);
            out.back() = ' ';
            out += "/\n";
        }
        out += "/\n";
    }
    auto os = detail::make_classic_ofstream(rPath, std::ios::binary);
    if (!os)
        throw WriteError("meshio++: grdecl: could not open file for writing: " + rPath);
    os << out;
    if (!os)
        throw WriteError("meshio++: grdecl: failed writing " + rPath);
}

}  // namespace meshioplusplus
