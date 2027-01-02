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
#include <bit>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <optional>
#include <sstream>
#include <string>
#include <string_view>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/formats/ensight.hpp"
#include "meshioplusplus/detail/byteswap.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/detail/provenance.hpp"
#include "meshioplusplus/detail/file_source.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/parallel.hpp"
#include "meshioplusplus/detail/fast_number.hpp"
#include "meshioplusplus/detail/fortran_records.hpp"
#include "../detail/keyword_card_view.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "../detail/chunked_parse.hpp"
#include "../detail/lattice_cells.hpp"
#include "../detail/polyhedron_groups.hpp"
#include "../detail/text_cursor.hpp"
#include "../detail/typed_view.hpp"
#include "../detail/complex_pairs.hpp"
#include "../detail/structured_grid.hpp"

namespace meshioplusplus {

namespace {

// ---------------------------------------------------------------------------
// Shared tables
// ---------------------------------------------------------------------------

// EnSight Gold element keyword <-> meshio cell type (fixed-node types only;
// nsided/nfaced are handled separately as ragged blocks).
struct EnsightTypeEntry {
    const char* mKeyword;
    const char* mMeshioType;
    int mNumNodes;
};

const std::vector<EnsightTypeEntry>& ensight_type_table() {
    static const std::vector<EnsightTypeEntry> table = {
        {"point", "vertex", 1},         {"bar2", "line", 2},
        {"bar3", "line3", 3},           {"tria3", "triangle", 3},
        {"tria6", "triangle6", 6},      {"quad4", "quad", 4},
        {"quad8", "quad8", 8},          {"tetra4", "tetra", 4},
        {"tetra10", "tetra10", 10},     {"pyramid5", "pyramid", 5},
        {"pyramid13", "pyramid13", 13}, {"penta6", "wedge", 6},
        {"penta15", "wedge15", 15},     {"hexa8", "hexahedron", 8},
        {"hexa20", "hexahedron20", 20}};
    return table;
}

const EnsightTypeEntry* ensight_entry_from_keyword(const std::string& rKeyword) {
    static const std::unordered_map<std::string, const EnsightTypeEntry*> map = [] {
        std::unordered_map<std::string, const EnsightTypeEntry*> m;
        for (const auto& e : ensight_type_table())
            m.emplace(e.mKeyword, &e);
        return m;
    }();
    auto it = map.find(rKeyword);
    return it == map.end() ? nullptr : it->second;
}

const EnsightTypeEntry* ensight_entry_from_meshio(const std::string& rType) {
    static const std::unordered_map<std::string, const EnsightTypeEntry*> map = [] {
        std::unordered_map<std::string, const EnsightTypeEntry*> m;
        for (const auto& e : ensight_type_table())
            m.emplace(e.mMeshioType, &e);
        return m;
    }();
    auto it = map.find(rType);
    return it == map.end() ? nullptr : it->second;
}

// meshio <-> EnSight node-order permutation. meshio ordering is VTK ordering
// for every supported type; the only difference is the prism triangle
// winding of penta15 vs wedge15 — the same involution VTK's EnSight readers
// apply, so one table serves both directions (result[j] = source index for
// position j). Kratos's penta15/hexa20 group swaps fix Kratos-specific
// ordering and must NOT be ported here.
const std::vector<int>* ensight_permutation(const std::string& rMeshioType) {
    static const std::vector<int> wedge15 = {0, 2, 1, 3, 5, 4, 8, 7, 6, 11, 10, 9, 12, 14, 13};
    if (rMeshioType == "wedge15")
        return &wedge15;
    return nullptr;
}

// ---------------------------------------------------------------------------
// Small string / path helpers
// ---------------------------------------------------------------------------

bool ensight_has_suffix(const std::string& rPath, const std::string& rSuffix) {
    if (rPath.size() < rSuffix.size())
        return false;
    return rPath.compare(rPath.size() - rSuffix.size(), rSuffix.size(), rSuffix) == 0;
}

std::string ensight_trim(const std::string& rLine) {
    std::size_t b = 0, e = rLine.size();
    while (b < e && (std::isspace(static_cast<unsigned char>(rLine[b])) || rLine[b] == '\0'))
        ++b;
    while (e > b &&
           (std::isspace(static_cast<unsigned char>(rLine[e - 1])) || rLine[e - 1] == '\0'))
        --e;
    return rLine.substr(b, e - b);
}

bool ensight_starts_with(std::string_view str, const char* pPrefix) {
    return str.starts_with(pPrefix);
}

std::string ensight_dirname(const std::string& rPath) {
    std::size_t slash = rPath.find_last_of("/\\");
    return slash == std::string::npos ? std::string() : rPath.substr(0, slash + 1);
}

std::string ensight_basename(const std::string& rPath) {
    std::size_t slash = rPath.find_last_of("/\\");
    return slash == std::string::npos ? rPath : rPath.substr(slash + 1);
}

// "<stem>.case" or "<stem>.geo" -> {case path, geo path}.
std::pair<std::string, std::string> ensight_case_geo_paths(const std::string& rPath, bool& rOk) {
    rOk = true;
    if (ensight_has_suffix(rPath, ".case"))
        return {rPath, rPath.substr(0, rPath.size() - 5) + ".geo"};
    if (ensight_has_suffix(rPath, ".encas"))
        return {rPath, rPath.substr(0, rPath.size() - 6) + ".geo"};
    if (ensight_has_suffix(rPath, ".geo"))
        return {rPath.substr(0, rPath.size() - 4) + ".case", rPath};
    rOk = false;
    return {"", ""};
}

/**
 * @brief Whole-file access, mapped where that pays (detail/file_source.hpp).
 *
 * Returns the source itself rather than a string so the caller controls its
 * lifetime: the cursors below hold a view into it, so it must outlive them.
 */
detail::FileSource ensight_read_whole_file(const std::string& rPath, const char* pWhat) {
    try {
        return detail::FileSource(rPath);
    } catch (const ReadError&) {
        throw ReadError(std::string("EnSight: could not open ") + pWhat + ": " + rPath);
    }
}

// ---------------------------------------------------------------------------
// Geometry cursors: one record/number stream over ASCII or C-binary data
// ---------------------------------------------------------------------------

class EnsightCursor {
public:
    virtual ~EnsightCursor() = default;
    /// True once only trailing whitespace/padding remains.
    virtual bool AtEnd() = 0;
    /// Consume and return the next string record (trimmed line / 80-char record).
    virtual std::string NextRecord() = 0;
    /// Return the next string record without consuming it ("" at end).
    virtual std::string PeekRecord() = 0;
    virtual std::int64_t NextInt() = 0;
    virtual void ReadInts(std::size_t n, std::int64_t* pDst) = 0;
    virtual void ReadFloats(std::size_t n, double* pDst) = 0;
    virtual void SkipInts(std::size_t n) = 0;
    /// Binary-only hook: peek the next int32 and enable byte-swapping when it
    /// is implausible as-is but plausible swapped. With PreferSmaller (used at
    /// the tiny part-number record, where e.g. bswap(1) = 16777216 is still
    /// "plausible"), the smaller of two plausible interpretations wins.
    /// No-op for ASCII.
    virtual void CheckSwap(std::int64_t Max, bool PreferSmaller) {
        (void)Max;
        (void)PreferSmaller;
    }
    /// EnSight 6's count of points, whose records follow it: keeps the byte
    /// order in which `NumbersPerRow` numbers per point lead to a `part` record
    /// or to the end of the file. A count alone may be plausible in both.
    virtual void CheckSwapOfRows(std::size_t NumbersPerRow) { (void)NumbersPerRow; }
    /// At most how many numbers the rest of the file can hold.
    virtual std::size_t MostNumbers() const = 0;
    /// Whether the numbers are in the other byte order (binary only).
    virtual bool Swapped() const { return false; }
    virtual bool Binary() const = 0;
    /// EnSight 6: n points as `x y z` rows, each after its id when pIds is set
    /// (binary: every id, then every row).
    virtual void ReadPointRows(std::size_t n, std::int64_t* pIds, double* pXyz) = 0;
    /// EnSight 6: n elements as rows of node numbers, each after the element's
    /// id when HasIds (binary: every id, then every row).
    virtual void ReadElementRows(std::size_t n, std::size_t NodesPerCell, bool HasIds,
                                 std::int64_t* pDst) = 0;
};

// The columns of EnSight's ASCII files: `12.5e` numbers, and EnSight 6's `i8`
// ids. A number that fills its columns leaves no blank before the next one.
constexpr std::size_t kEnsightFloatWidth = 12;
constexpr std::size_t kEnsightIdWidth = 8;

class EnsightAsciiCursor final : public EnsightCursor, private detail::TextCursor {
public:
    explicit EnsightAsciiCursor(std::string_view text) : detail::TextCursor(text) {}

    bool AtEnd() override {
        std::size_t p = mPos;
        while (p < mBuf.size() &&
               (std::isspace(static_cast<unsigned char>(mBuf[p])) || mBuf[p] == '\0'))
            ++p;
        return p >= mBuf.size();
    }

    std::string NextRecord() override {
        while (mPos < mBuf.size()) {
            std::string line = ensight_trim(std::string(Line()));
            if (!line.empty())
                return line;
        }
        throw ReadError("EnSight: unexpected end of geometry file");
    }

    std::string PeekRecord() override {
        if (AtEnd())
            return "";
        const std::size_t saved = mPos;
        std::string rec = NextRecord();
        mPos = saved;
        return rec;
    }

    std::int64_t NextInt() override {
        std::int64_t v = 0;
        if (!IntPrefix(v))
            throw ReadError("EnSight: expected an integer in geometry file");
        return v;
    }

    void ReadInts(std::size_t n, std::int64_t* pDst) override {
        if (ParallelTokens(n, [&](std::string_view Token, std::size_t I) {
                return detail::parse_int_token(Token, pDst[I]);
            }))
            return;
        for (std::size_t i = 0; i < n; ++i)
            if (!PlainInt(pDst[i]))
                pDst[i] = NextInt();
    }

    void ReadFloats(std::size_t n, double* pDst) override {
        if (ParallelTokens(n, [&](std::string_view Token, std::size_t I) {
                return detail::parse_double_token(Token, pDst[I]);
            }))
            return;
        std::size_t i = 0;
        while (i < n) {
            const std::size_t start = mPos;
            if (DoublePrefix(pDst[i]) &&
                (mPos >= mBuf.size() || detail::text_is_blank(mBuf[mPos]))) {
                ++i;
                continue;
            }
            mPos = start;
            const std::string_view token = NextToken();
            if (detail::parse_double_token(token, pDst[i])) {
                ++i;
                continue;
            }
            // Full columns run together: cut them from the end, the first being
            // the one that may be shorter.
            const std::size_t fields = (token.size() + kEnsightFloatWidth - 1) / kEnsightFloatWidth;
            if (fields > n - i)
                throw ReadError("EnSight: expected a number, got: " + std::string(token));
            std::size_t at = 0;
            std::size_t end = token.size() - (fields - 1) * kEnsightFloatWidth;
            for (std::size_t f = 0; f < fields; ++f, at = end, end += kEnsightFloatWidth)
                pDst[i++] = detail::card_to_real_view(token.substr(at, end - at), "", "EnSight");
        }
    }

    bool Binary() const override { return false; }

    std::size_t MostNumbers() const override { return (mBuf.size() - mPos) / 2 + 1; }

    void ReadPointRows(std::size_t n, std::int64_t* pIds, double* pXyz) override {
        if (pIds == nullptr) {
            ReadFloats(3 * n, pXyz);
            return;
        }
        for (std::size_t i = 0; i < n; ++i) {
            std::string_view line;
            while (ensight_trim(std::string(line)).empty()) {
                if (TextCursor::AtEnd())
                    throw ReadError("EnSight: unexpected end of geometry file");
                line = Line(/*StripCr=*/true);
            }
            PointRow(line, pIds[i], pXyz + 3 * i);
        }
    }

    void ReadElementRows(std::size_t n, std::size_t NodesPerCell, bool HasIds,
                         std::int64_t* pDst) override {
        if (!HasIds) {
            ReadInts(n * NodesPerCell, pDst);
            return;
        }
        for (std::size_t i = 0; i < n; ++i) {
            NextInt();
            for (std::size_t j = 0; j < NodesPerCell; ++j)
                pDst[i * NodesPerCell + j] = NextInt();
        }
    }

    void SkipInts(std::size_t n) override {
        if (ParallelTokens(n, [](std::string_view Token, std::size_t) {
                std::int64_t v = 0;
                return detail::parse_int_token(Token, v);
            }))
            return;
        for (std::size_t i = 0; i < n; ++i)
            NextInt();
    }

private:
    // The next token when it is a few digits, which connectivity nearly always
    // is. False, with the position unchanged, for anything else.
    bool PlainInt(std::int64_t& rValue) {
        const char* p = mBuf.data() + mPos;
        const char* const p_end = mBuf.data() + mBuf.size();
        while (p != p_end && (*p == ' ' || *p == '\n'))
            ++p;
        const char* const p_first = p;
        std::int64_t value = 0;
        while (p != p_end && *p >= '0' && *p <= '9' && p - p_first < 18)
            value = 10 * value + (*p++ - '0');
        if (p == p_first || (p != p_end && !detail::text_is_blank(*p)))
            return false;
        rValue = value;
        mPos = static_cast<std::size_t>(p - mBuf.data());
        return true;
    }

    // The next blank-separated token.
    std::string_view NextToken() {
        while (mPos < mBuf.size() && detail::text_is_blank(mBuf[mPos]))
            ++mPos;
        const std::size_t first = mPos;
        while (mPos < mBuf.size() && !detail::text_is_blank(mBuf[mPos]))
            ++mPos;
        if (first == mPos)
            throw ReadError("EnSight: unexpected end of file");
        return mBuf.substr(first, mPos - first);
    }

    // `id x y z`, free form, or in columns (`i8,3e12.5`) when fields run together.
    static void PointRow(std::string_view Row, std::int64_t& rId, double* pXyz) {
        std::array<std::string_view, 4> fields;
        std::size_t count = 0;
        for (std::size_t at = 0; at < Row.size();) {
            if (detail::text_is_blank(Row[at])) {
                ++at;
                continue;
            }
            std::size_t end = at;
            while (end < Row.size() && !detail::text_is_blank(Row[end]))
                ++end;
            if (count < fields.size())
                fields[count] = Row.substr(at, end - at);
            ++count;
            at = end;
        }
        if (count != fields.size()) {
            if (Row.size() <= kEnsightIdWidth + 2 * kEnsightFloatWidth)
                throw ReadError("EnSight: malformed coordinate row: " + std::string(Row));
            const auto column = [&](std::size_t First, std::size_t Width) {
                std::string_view f = Row.substr(First, Width);
                while (!f.empty() && detail::text_is_blank(f.front()))
                    f.remove_prefix(1);
                while (!f.empty() && detail::text_is_blank(f.back()))
                    f.remove_suffix(1);
                return f;
            };
            fields[0] = column(0, kEnsightIdWidth);
            for (std::size_t c = 0; c < 3; ++c)
                fields[c + 1] =
                    column(kEnsightIdWidth + c * kEnsightFloatWidth, kEnsightFloatWidth);
        }
        if (!detail::parse_int_token(fields[0], rId))
            throw ReadError("EnSight: malformed coordinate row: " + std::string(Row));
        for (std::size_t c = 0; c < 3; ++c)
            pXyz[c] = detail::card_to_real_view(fields[c + 1], "", "EnSight");
    }

    // The next n numbers in parallel (detail/chunked_parse.hpp). False, with the
    // position unchanged, when it does not pay or a token is not one number (two
    // fixed-width fields run together): the serial loop then reads them.
    template <class TStore>
    bool ParallelTokens(std::size_t n, TStore&& rStore) {
        if (!detail::chunked_parse_worthwhile(n))
            return false;
        const std::size_t end = detail::parse_tokens(mBuf, mPos, n, rStore);
        if (end == std::string_view::npos)
            return false;
        mPos = end;
        return true;
    }
};

class EnsightBinaryCursor final : public EnsightCursor {
public:
    // Data is the whole file; a geometry cursor starts after the leading
    // "C Binary" 80-char record, a variable cursor at its description.
    // `Swap` seeds the byte order when the file says it (Fortran markers).
    explicit EnsightBinaryCursor(std::string_view data, std::size_t Start = 80, bool Swap = false)
        : mData(data), mPos(Start), mSwap(Swap) {}

    bool AtEnd() override { return mPos >= mData.size(); }

    std::string NextRecord() override {
        if (mPos + 80 > mData.size())
            throw ReadError("EnSight: truncated binary geometry file");
        std::string rec(mData.data() + mPos, 80);
        mPos += 80;
        const std::size_t nul = rec.find('\0');
        if (nul != std::string::npos)
            rec.resize(nul);
        return ensight_trim(rec);
    }

    std::string PeekRecord() override {
        if (mPos + 80 > mData.size())
            return "";
        const std::size_t saved = mPos;
        std::string rec = NextRecord();
        mPos = saved;
        return rec;
    }

    std::int64_t NextInt() override {
        std::int32_t v = 0;
        Require(4);
        std::memcpy(&v, mData.data() + mPos, 4);
        mPos += 4;
        if (mSwap)
            detail::bswap_inplace(reinterpret_cast<char*>(&v), 4);
        return v;
    }

    void ReadInts(std::size_t n, std::int64_t* pDst) override {
        Require(4 * n);
        const char* src = mData.data() + mPos;
        for (std::size_t i = 0; i < n; ++i) {
            std::int32_t v = 0;
            std::memcpy(&v, src + 4 * i, 4);
            if (mSwap)
                detail::bswap_inplace(reinterpret_cast<char*>(&v), 4);
            pDst[i] = v;
        }
        mPos += 4 * n;
    }

    void ReadFloats(std::size_t n, double* pDst) override {
        Require(4 * n);
        const char* src = mData.data() + mPos;
        for (std::size_t i = 0; i < n; ++i) {
            float v = NAN;
            std::memcpy(&v, src + 4 * i, 4);
            if (mSwap)
                detail::bswap_inplace(reinterpret_cast<char*>(&v), 4);
            pDst[i] = v;
        }
        mPos += 4 * n;
    }

    void SkipInts(std::size_t n) override {
        Require(4 * n);
        mPos += 4 * n;
    }

    void CheckSwap(std::int64_t Max, bool PreferSmaller) override {
        if (mPos + 4 > mData.size())
            return;
        std::int32_t v = 0;
        std::memcpy(&v, mData.data() + mPos, 4);
        if (mSwap)
            detail::bswap_inplace(reinterpret_cast<char*>(&v), 4);
        std::int32_t s = v;
        detail::bswap_inplace(reinterpret_cast<char*>(&s), 4);
        const bool v_ok = v >= 0 && v <= Max;
        const bool s_ok = s >= 0 && s <= Max;
        if ((!v_ok && s_ok) || (PreferSmaller && v_ok && s_ok && s < v))
            mSwap = !mSwap;
    }

    bool Binary() const override { return true; }

    std::size_t MostNumbers() const override { return (mData.size() - mPos) / 4; }

    bool Swapped() const override { return mSwap; }

    void ReadPointRows(std::size_t n, std::int64_t* pIds, double* pXyz) override {
        if (pIds != nullptr)
            ReadInts(n, pIds);
        ReadFloats(3 * n, pXyz);
    }

    void ReadElementRows(std::size_t n, std::size_t NodesPerCell, bool HasIds,
                         std::int64_t* pDst) override {
        if (HasIds)
            SkipInts(n);
        ReadInts(n * NodesPerCell, pDst);
    }

    void CheckSwapOfRows(std::size_t NumbersPerRow) override {
        for (int order = 0; order < 2; ++order) {
            const std::size_t at = mPos;
            const std::int64_t n = mPos + 4 <= mData.size() ? NextInt() : -1;
            const std::size_t first = mPos;
            mPos = at;
            if (n >= 0 &&
                static_cast<std::size_t>(n) <= (mData.size() - first) / 4 / NumbersPerRow) {
                const std::string_view rest =
                    mData.substr(first + 4 * NumbersPerRow * static_cast<std::size_t>(n));
                if (rest.empty() || rest.substr(0, 4) == "part")
                    return;
            }
            mSwap = !mSwap;
        }
    }

private:
    void Require(std::size_t n) {
        if (mPos + n > mData.size())
            throw ReadError("EnSight: truncated binary geometry file");
    }

    std::string_view mData;
    std::size_t mPos;
    bool mSwap;
};

// ---------------------------------------------------------------------------
// Fortran binary: the C-binary stream with every WRITE framed as a Fortran
// sequential unformatted record (its byte length before and after it, 4 or 8
// bytes, in the writer's byte order). Joining the payloads gives the C-binary
// stream back, whatever the producer's record boundaries were.
// ---------------------------------------------------------------------------

enum class EnsightEncoding { Ascii, CBinary, Fortran };

/// How a file's numbers are stored. A variable file of EnSight 6 holds no
/// integer to tell its byte order from, so it takes the geometry file's.
struct EnsightNumbers {
    EnsightEncoding mEncoding = EnsightEncoding::Ascii;
    bool mSwap = false;
};

/// Whether `Data` starts with the record of a C-binary file ("C Binary", which
/// some producers write "C binary").
bool ensight_is_c_binary(std::string_view Data) {
    return Data.size() >= 80 &&
           (ensight_starts_with(Data, "C Binary") || ensight_starts_with(Data, "C binary"));
}

constexpr std::string_view kEnsightBeginStep = "BEGIN TIME STEP";
constexpr std::string_view kEnsightEndStep = "END TIME STEP";

/// One step of a file that holds several (a case file's `FILE` section): what
/// lies between its `BEGIN TIME STEP` and `END TIME STEP` records. `Data` starts
/// at the first record; without that record it is returned whole, and a file
/// with one step serves every `Step`.
std::string_view ensight_step_of(std::string_view Data, std::size_t Step, bool Binary,
                                 const std::string& rPath) {
    std::size_t lead = 0;
    while (!Binary && lead < Data.size() && detail::text_is_blank(Data[lead]))
        ++lead;
    if (Data.substr(lead, kEnsightBeginStep.size()) != kEnsightBeginStep)
        return Data;
    std::size_t begin = lead;
    std::size_t count = 1;
    for (std::size_t next = Data.find(kEnsightBeginStep, begin + 1);
         next != std::string_view::npos && count <= Step;
         next = Data.find(kEnsightBeginStep, next + 1)) {
        begin = next;
        ++count;
    }
    if (count > 1 && count <= Step)
        throw ReadError("EnSight: '" + rPath + "' holds " + std::to_string(count) +
                        " time step(s), fewer than the case file gives");
    std::size_t first = Data.size();
    if (Binary)
        first = std::min(Data.size(), begin + 80);
    else if (const std::size_t eol = Data.find('\n', begin); eol != std::string_view::npos)
        first = eol + 1;
    const std::size_t last = Data.find(kEnsightEndStep, first);
    return Data.substr(first, last == std::string_view::npos ? last : last - first);
}

struct EnsightUnframed {
    std::string mBytes;
    bool mSwap = false;  ///< the markers (so the values) are in the other byte order
};

/// The joined payloads of a Fortran-framed `Data`, or nothing when it is not
/// framed. `rWhat` names the file in errors.
std::optional<EnsightUnframed> ensight_unframe_fortran(std::string_view Data,
                                                       const std::string& rWhat) {
    const auto layout = detail::sniff_fortran_records(Data.data(), Data.size());
    if (!layout)
        return std::nullopt;
    const std::vector<detail::FortranRecord> records =
        detail::fortran_records(Data.data(), Data.size(), *layout, "EnSight " + rWhat);
    EnsightUnframed out;
    std::size_t total = 0;
    for (const detail::FortranRecord& r : records)
        total += r.mSize;
    out.mBytes.reserve(total);
    for (const detail::FortranRecord& r : records)
        out.mBytes.append(Data.data() + r.mOffset, r.mSize);
    out.mSwap = layout->mBigEndian != (std::endian::native == std::endian::big);
    return out;
}

/// Whether `Data` is a Fortran-binary geometry file: its first record is the
/// 80-byte "Fortran Binary" string.
bool ensight_is_fortran_geometry(std::string_view Data) {
    const auto layout = detail::sniff_fortran_records(Data.data(), Data.size());
    if (!layout)
        return false;
    const std::size_t m = static_cast<std::size_t>(layout->mMarkerBytes);
    return Data.size() >= m + 80 && ensight_starts_with(Data.substr(m), "Fortran Binary");
}

// ---------------------------------------------------------------------------
// .case parsing
// ---------------------------------------------------------------------------

/// One `VARIABLE` section entry: `scalar`, `vector`, `tensor symm` and `tensor
/// asym`, each `per node:` or `per element:`, are the kinds this reader
/// understands; anything else (complex variables, `per measured node`) is
/// recorded but never read. Constants are read from their own lines.
struct EnsightVariableEntry {
    std::string mKind;
    std::string mName;
    std::string mFilePattern;  // relative to the case file's directory; may contain '*'
    int mTimeSet = -1;         // declared [ts] id, or -1 when omitted
};

struct EnsightTimeSet {
    std::vector<double> mTimeValues;
    std::vector<long> mFileNumbers;  // `filename numbers:`, in place of start and increment
    long mFileNameStart = 0;
    long mFileNameIncrement = 1;
    long mNumSteps = -1;
};

/// A `.case` file's GEOMETRY/TIME/VARIABLE sections, resolved against
/// `rCasePath`'s directory. `mTimeSets` holds every declared `time set: <id>`;
/// `mMainTimeSet` is the one a requested step counts in (the first with the most
/// steps), which an entry without an id follows, and
/// `mTimeValues` mirrors its times.
struct EnsightCaseInfo {
    std::string mGeoPattern;  // the `model:` file name, wildcard run unresolved
    int mGeoTimeSet = -1;
    bool mChangeCoordsOnly = false;
    std::string mMeasuredPattern;  // the `measured:` file name, wildcard run unresolved
    int mMeasuredTimeSet = -1;
    std::vector<double> mTimeValues;
    int mMainTimeSet = -1;
    std::map<int, EnsightTimeSet> mTimeSets;
    std::vector<EnsightVariableEntry> mVariables;
    std::vector<std::pair<std::string, double>> mConstants;  // "constant per case:" entries
};

/// Splits a whitespace-separated record, returning its first leading integer
/// (the optional `ts` id, or -1 when absent) and the tokens after all leading
/// pure integers (`[ts] [fs]`).
std::pair<int, std::vector<std::string>> ensight_leading_ints_and_tokens(
    const std::string& rValue) {
    detail::TextStream toks(rValue);
    std::vector<std::string> tokens;
    std::string tok;
    while (toks >> tok)
        tokens.push_back(tok);
    std::size_t first = 0;
    int ts_id = -1;
    while (first < tokens.size()) {
        char* end = nullptr;
        const long long val = std::strtoll(tokens[first].c_str(), &end, 10);
        if (end == tokens[first].c_str() || *end != '\0')
            break;
        if (first == 0)
            ts_id = static_cast<int>(val);
        ++first;
    }
    tokens.erase(tokens.begin(), tokens.begin() + static_cast<std::ptrdiff_t>(first));
    return {ts_id, std::move(tokens)};
}

/// Splits a whitespace-separated record and drops its leading run of pure
/// integer tokens (a `[ts] [fs]` prefix) -- the same rule `model:`/variable
/// lines both use to make the leading timeset/fileset optional.
std::vector<std::string> ensight_tokens_after_leading_ints(const std::string& rValue) {
    return ensight_leading_ints_and_tokens(rValue).second;
}

/// Appends the numbers a text starts with to `rOut`.
template <class T>
void ensight_append_numbers(const std::string& rText, std::vector<T>& rOut) {
    detail::TextStream iss(rText);
    T v{};
    while (iss >> v)
        rOut.push_back(v);
}

/// Parse the .case file: FORMAT/GEOMETRY (as before), plus TIME and
/// VARIABLE, needed for `ReadOptions::mTimeStep` and variable-file reading.
EnsightCaseInfo ensight_parse_case(const std::string& rCasePath) {
    const detail::FileSource source = ensight_read_whole_file(rCasePath, "case file");

    std::string section;
    std::string format_type;
    std::string model_value;
    std::string measured_value;
    EnsightCaseInfo info;
    bool in_time_values = false;
    bool in_file_numbers = false;
    int cur_ts_id = -1;
    std::vector<int> time_set_order;
    detail::TextStream stream(source.View());
    std::string raw;
    while (getline(stream, raw)) {
        std::string line = ensight_trim(raw);
        if (line.empty() || line[0] == '#') {
            in_time_values = false;
            in_file_numbers = false;
            continue;
        }
        if (line == "FORMAT" || line == "GEOMETRY" || line == "VARIABLE" || line == "TIME" ||
            line == "FILE" || line == "MATERIAL" || line == "SCRIPTS") {
            section = line;
            in_time_values = false;
            in_file_numbers = false;
            continue;
        }
        if (section == "FORMAT" && ensight_starts_with(line, "type:")) {
            format_type = ensight_trim(line.substr(5));
        } else if (section == "GEOMETRY" && ensight_starts_with(line, "model:")) {
            model_value = ensight_trim(line.substr(6));
        } else if (section == "GEOMETRY" && ensight_starts_with(line, "measured:")) {
            measured_value = ensight_trim(line.substr(9));
        } else if (section == "VARIABLE" && ensight_starts_with(line, "constant per case:")) {
            // Inline, not a file reference: `[ts] [fs] <name> <value>`.
            const std::vector<std::string> toks =
                ensight_tokens_after_leading_ints(line.substr(std::strlen("constant per case:")));
            if (toks.size() < 2)
                throw ReadError("EnSight: malformed 'constant per case' line: " + line);
            std::string joined;
            for (std::size_t i = 0; i + 1 < toks.size(); ++i)
                joined += (i ? " " : "") + toks[i];
            info.mConstants.emplace_back(joined, detail::parse_double(toks.back()));
        } else if (section == "VARIABLE") {
            static constexpr std::string_view kinds[] = {"scalar per node:",
                                                         "vector per node:",
                                                         "tensor symm per node:",
                                                         "tensor asym per node:",
                                                         "scalar per element:",
                                                         "vector per element:",
                                                         "tensor symm per element:",
                                                         "tensor asym per element:",
                                                         "scalar per measured node:",
                                                         "vector per measured node:",
                                                         "tensor symm per measured node:",
                                                         "tensor asym per measured node:"};
            const bool is_complex = ensight_starts_with(line, "complex ");
            const std::string_view rest_line =
                is_complex ? std::string_view(line).substr(8) : std::string_view(line);
            for (const std::string_view kind : kinds) {
                if (rest_line.compare(0, kind.size(), kind) != 0)
                    continue;
                const std::string kind_str(kind.substr(0, kind.size() - 1));  // drop trailing ':'
                auto [ts_id, toks] =
                    ensight_leading_ints_and_tokens(std::string(rest_line.substr(kind.size())));
                if (is_complex) {
                    // EnSight Gold syntax: `[ts] [fs] <name> <real_file> <imag_file> [frequency]`.
                    if (toks.size() >= 4) {
                        try {
                            (void)detail::parse_double(toks.back());
                            toks.pop_back();
                        } catch (const std::exception&) {
                            // Ignored: no trailing frequency token; keep all tokens.
                        }
                    }
                    if (toks.size() < 3)
                        throw ReadError("EnSight: malformed 'complex " + kind_str +
                                        "' line: " + line);
                    const std::string imag_pat = toks.back();
                    toks.pop_back();
                    const std::string real_pat = toks.back();
                    toks.pop_back();
                    std::string joined;
                    for (std::size_t i = 0; i < toks.size(); ++i)
                        joined += (i ? " " : "") + toks[i];
                    info.mVariables.push_back({kind_str, joined + "_real", real_pat, ts_id});
                    info.mVariables.push_back({kind_str, joined + "_imag", imag_pat, ts_id});
                } else {
                    if (toks.size() < 2)
                        throw ReadError("EnSight: malformed '" + kind_str + "' line: " + line);
                    EnsightVariableEntry entry;
                    entry.mFilePattern = toks.back();
                    std::string joined;
                    for (std::size_t i = 0; i + 1 < toks.size(); ++i)
                        joined += (i ? " " : "") + toks[i];
                    entry.mName = joined;
                    entry.mKind = kind_str;
                    entry.mTimeSet = ts_id;
                    info.mVariables.push_back(std::move(entry));
                }
                break;
            }
        } else if (section == "TIME") {
            if (ensight_starts_with(line, "time set:")) {
                const char* rest = line.c_str() + std::strlen("time set:");
                char* end = nullptr;
                const long parsed = std::strtol(rest, &end, 10);
                cur_ts_id = (end != rest) ? static_cast<int>(parsed)
                                          : static_cast<int>(info.mTimeSets.size() + 1);
                info.mTimeSets[cur_ts_id] = EnsightTimeSet{};
                time_set_order.push_back(cur_ts_id);
                in_time_values = false;
                in_file_numbers = false;
            } else if (cur_ts_id >= 0) {
                EnsightTimeSet& ts = info.mTimeSets[cur_ts_id];
                if (ensight_starts_with(line, "number of steps:")) {
                    ts.mNumSteps =
                        std::strtol(line.c_str() + std::strlen("number of steps:"), nullptr, 10);
                } else if (ensight_starts_with(line, "filename start number:")) {
                    ts.mFileNameStart = std::strtol(
                        line.c_str() + std::strlen("filename start number:"), nullptr, 10);
                } else if (ensight_starts_with(line, "filename increment:")) {
                    ts.mFileNameIncrement =
                        std::strtol(line.c_str() + std::strlen("filename increment:"), nullptr, 10);
                } else if (ensight_starts_with(line, "filename numbers:")) {
                    in_file_numbers = true;
                    in_time_values = false;
                    ensight_append_numbers(line.substr(std::strlen("filename numbers:")),
                                           ts.mFileNumbers);
                } else if (ensight_starts_with(line, "time values:")) {
                    in_time_values = true;
                    in_file_numbers = false;
                    ensight_append_numbers(line.substr(std::strlen("time values:")),
                                           ts.mTimeValues);
                } else if (in_file_numbers) {
                    ensight_append_numbers(line, ts.mFileNumbers);
                } else if (in_time_values) {
                    ensight_append_numbers(line, ts.mTimeValues);
                    if (ts.mNumSteps >= 0 &&
                        ts.mTimeValues.size() >= static_cast<std::size_t>(ts.mNumSteps))
                        in_time_values = false;
                }
            }
        }
    }

    for (const int id : time_set_order) {
        const EnsightTimeSet& ts = info.mTimeSets.at(id);
        if (info.mMainTimeSet < 0 || ts.mTimeValues.size() > info.mTimeValues.size()) {
            info.mMainTimeSet = id;
            info.mTimeValues = ts.mTimeValues;
        }
    }

    // "ensight gold", or "ensight" for EnSight 6; the geometry file shows which.
    if (!ensight_starts_with(format_type, "ensight"))
        throw ReadError("EnSight: case file is not 'type: ensight gold' or 'type: ensight' (got '" +
                        format_type + "')");
    if (model_value.empty() && measured_value.empty())
        throw ReadError("EnSight: case file has no GEOMETRY 'model:' or 'measured:' entry");

    if (!model_value.empty()) {
        const auto [geo_ts, tokens] = ensight_leading_ints_and_tokens(model_value);
        if (tokens.empty())
            throw ReadError("EnSight: malformed 'model:' line in case file");
        const std::string& filename = tokens.front();
        info.mGeoTimeSet = geo_ts;
        info.mGeoPattern = filename;
        info.mChangeCoordsOnly =
            std::find(tokens.begin() + 1, tokens.end(), "change_coords_only") != tokens.end();
    }
    if (!measured_value.empty()) {
        const auto [meas_ts, mtoks] = ensight_leading_ints_and_tokens(measured_value);
        if (mtoks.empty())
            throw ReadError("EnSight: malformed 'measured:' line in case file");
        const std::string& mfile = mtoks.front();
        info.mMeasuredTimeSet = meas_ts;
        info.mMeasuredPattern = mfile;
    }

    return info;
}

/// Replaces `filename`'s run of `*` characters with `Number`, zero-padded to
/// the run's own width -- the EnSight Gold filename-templating convention
/// TIME's `filename start number:`/`filename increment:` resolve into.
std::string ensight_resolve_wildcard(const std::string& rPattern, long Number) {
    const std::size_t star = rPattern.find('*');
    if (star == std::string::npos)
        return rPattern;
    std::size_t width = 0;
    while (star + width < rPattern.size() && rPattern[star + width] == '*')
        ++width;
    auto num = detail::make_classic_ostringstream();
    num << std::setfill('0') << std::setw(static_cast<int>(width)) << Number;
    std::string digits = num.str();
    if (digits.size() > width)
        digits = digits.substr(digits.size() - width);  // Number overflowed the field width
    return rPattern.substr(0, star) + digits + rPattern.substr(star + width);
}

// ---------------------------------------------------------------------------
// Geometry reading
// ---------------------------------------------------------------------------

// A staged cell block (added to the mesh only after AssignPoints).
struct EnsightBlock {
    std::string mType;
    NDArray mConn{DType::Int64, {}};  // rectangular
    // nsided / nfaced, as the CSR triple the mesh backends store.
    std::vector<std::int64_t> mFlat;
    std::vector<std::int64_t> mRowOffsets;
    std::vector<std::int64_t> mFaceOffsets;
    int mKind = 0;  // 0 rectangular, 1 polygon, 2 polyhedron
    std::int64_t mPartId = 0;
    std::size_t mNumCells = 0;
    std::optional<std::array<std::int64_t, 3>> mStructuredDims;
};

// One part's node range (for per-node variables) and its blocks' cell ranges
// (for per-element variables, which are per-BLOCK in meshio++ but per-PART
// per-element-type in EnSight). A variable file's own "part"/id sections and
// "coordinates"/"block"/<element type> sections are structured like the
// geometry file's, which is what lets a variable file be read against this
// layout; a part or an element type it leaves out has no values there.
struct EnsightSlice {
    std::size_t mBlock = 0;          // the cell block
    std::vector<std::size_t> mRows;  // which of the section's cells it holds; empty: all
};

// An element-type section: one cell block, except an `nfaced` one, which is
// split by node count.
struct EnsightSection {
    std::string mKeyword;
    std::size_t mNumCells = 0;
    std::vector<EnsightSlice> mSlices;
};

struct EnsightPartLayout {
    std::int64_t mPartId = 0;
    std::size_t mPointOffset = 0, mNumPoints = 0;
    bool mStructured = false;
    std::vector<EnsightSection> mSections;  // in file order
};

struct EnsightLayout {
    bool mVersion6 = false;
    std::size_t mSharedPoints = 0;  // EnSight 6: the `coordinates` every part indexes
    std::vector<EnsightPartLayout> mParts;
};

// "given" and "ignore" both put id arrays in the file; only the presence
// matters — Gold connectivity is positional, so ids are always skipped.
bool ensight_ids_in_file(const std::string& rRecord, const char* pWhat) {
    // rRecord is e.g. "node id assign"; the mode is the last token.
    detail::TextStream iss(rRecord);
    std::string tok, mode;
    while (iss >> tok)
        mode = tok;
    if (mode == "given" || mode == "ignore")
        return true;
    if (mode == "off" || mode == "assign")
        return false;
    throw ReadError(std::string("EnSight: malformed '") + pWhat + " id' record: " + rRecord);
}

bool ensight_is_part_record(const std::string& rRecord) {
    return ensight_starts_with(rRecord, "part");
}

/// The number in an EnSight 6 part record (`part 1`).
bool ensight_v6_part_number(const std::string& rRecord, std::int64_t& rNumber) {
    return ensight_is_part_record(rRecord) &&
           detail::parse_int_token(ensight_trim(rRecord.substr(std::strlen("part"))), rNumber);
}

/// A geometry file as it is read: its points, its cell blocks, and the layout
/// its variable files are read against.
class EnsightGeometry {
public:
    std::vector<double> mCoords;  // xyz-interleaved, every part's after the other
    EnsightLayout mLayout;

    std::size_t NumPoints() const { return mCoords.size() / 3; }

    EnsightPartLayout& AddPart(std::int64_t PartId, std::size_t PointOffset,
                               std::size_t NumPoints) {
        EnsightPartLayout part;
        part.mPartId = PartId;
        part.mPointOffset = PointOffset;
        part.mNumPoints = NumPoints;
        mLayout.mParts.push_back(std::move(part));
        return mLayout.mParts.back();
    }

    void AddSection(const std::string& rKeyword, std::size_t NumCells) {
        mLayout.mParts.back().mSections.push_back({rKeyword, NumCells, {}});
    }

    /// Adds a block holding the cells `Rows` of the section last added.
    void AddBlock(EnsightBlock Block, std::vector<std::size_t> Rows = {}) {
        EnsightPartLayout& part = mLayout.mParts.back();
        Block.mPartId = part.mPartId;
        part.mSections.back().mSlices.push_back({mBlocks.size(), std::move(Rows)});
        mBlocks.push_back(std::move(Block));
    }

    void AddRectangular(const EnsightTypeEntry& rEntry, NDArray Conn) {
        const std::size_t npc = static_cast<std::size_t>(rEntry.mNumNodes);
        EnsightBlock b;
        b.mType = rEntry.mMeshioType;
        b.mNumCells = Conn.Shape()[0];
        if (const std::vector<int>* perm = ensight_permutation(rEntry.mMeshioType)) {
            std::vector<std::int64_t> tmp(npc);
            std::int64_t* row = Conn.As<std::int64_t>();
            for (std::size_t r = 0; r < b.mNumCells; ++r, row += npc) {
                for (std::size_t j = 0; j < npc; ++j)
                    tmp[j] = row[(*perm)[j]];
                std::copy(tmp.begin(), tmp.end(), row);
            }
        }
        b.mConn = std::move(Conn);
        AddBlock(std::move(b));
    }

    /// The lattice of cells of a structured part, whose points are at Offset.
    void AddLattice(const std::array<std::int64_t, 3>& rDims, std::size_t Offset) {
        std::string type;
        std::vector<std::int64_t> lattice;
        std::size_t npc = 0;
        detail::lattice_cells(rDims[0], rDims[1], rDims[2], type, lattice, npc);
        for (std::int64_t& v : lattice)
            v += static_cast<std::int64_t>(Offset);
        NDArray conn = NDArray::Uninit(DType::Int64, {lattice.size() / npc, npc});
        std::copy(lattice.begin(), lattice.end(), conn.As<std::int64_t>());
        EnsightBlock b;
        b.mType = type;
        b.mNumCells = lattice.size() / npc;
        b.mConn = std::move(conn);
        b.mStructuredDims = rDims;
        AddSection("block", b.mNumCells);
        AddBlock(std::move(b));
    }

    void AddIblank(std::size_t Offset, std::vector<std::int64_t> Values) {
        mIblank.emplace_back(Offset, std::move(Values));
    }

    Mesh Finish();

private:
    std::vector<EnsightBlock> mBlocks;
    // The per-node iblank arrays of the block parts, with their point offsets.
    std::vector<std::pair<std::size_t, std::vector<std::int64_t>>> mIblank;
};

Mesh EnsightGeometry::Finish() {
    Mesh mesh;
    const std::size_t npoints = NumPoints();
    NDArray pts = NDArray::Uninit(DType::Float64, {npoints, 3});
    if (npoints > 0)
        std::memcpy(pts.Data(), mCoords.data(), npoints * 3 * sizeof(double));
    mesh.AssignPoints(std::move(pts));

    for (auto& b : mBlocks) {
        if (b.mKind == 0)
            mesh.AddCellBlock(b.mType, std::move(b.mConn));
        else if (b.mKind == 1)
            mesh.AddPolygonBlock(b.mType, std::move(b.mFlat), std::move(b.mRowOffsets));
        else
            mesh.AddPolyhedronBlock(b.mType, std::move(b.mFlat), std::move(b.mRowOffsets),
                                    std::move(b.mFaceOffsets));
    }

    if (!mIblank.empty()) {
        // Per node: 0 blanked, 1 visible, others kept as they are.
        NDArray mask(DType::UInt8, {npoints});
        std::uint8_t* mp = mask.As<std::uint8_t>();
        std::fill(mp, mp + npoints, std::uint8_t{1});
        for (const auto& [offset, ib] : mIblank)
            for (std::size_t i = 0; i < ib.size() && offset + i < npoints; ++i)
                mp[offset + i] = static_cast<std::uint8_t>(ib[i]);
        mesh.AddPointData("ensight:iblank", std::move(mask));
    }

    if (mLayout.mParts.size() >= 2) {
        std::vector<NDArray> tags;
        tags.reserve(mBlocks.size());
        for (const auto& b : mBlocks) {
            NDArray a = NDArray::Uninit(DType::Int64, {b.mNumCells});
            std::fill_n(a.As<std::int64_t>(), b.mNumCells, b.mPartId);
            tags.push_back(std::move(a));
        }
        mesh.AddCellData("ensight:part", std::move(tags));
    }

    for (std::size_t i = 0; i < mBlocks.size(); ++i) {
        if (mBlocks[i].mStructuredDims) {
            const auto& d = *mBlocks[i].mStructuredDims;
            detail::set_structured_dims(mesh, i, d[0], d[1], d[2]);
        }
    }
    return mesh;
}

constexpr std::int64_t kEnsightPlausibleMax = 100000000;  // generous id/count bound

/// A count that a geometry file gives, checked before it sizes anything.
std::size_t ensight_read_count(EnsightCursor& rCur, const char* pWhat) {
    rCur.CheckSwap(kEnsightPlausibleMax, /*PreferSmaller=*/false);
    const std::int64_t n = rCur.NextInt();
    if (n < 0)
        throw ReadError(std::string("EnSight: negative ") + pWhat + " count");
    if (static_cast<std::size_t>(n) > rCur.MostNumbers())
        throw ReadError(std::string("EnSight: the file is too short for its ") + pWhat + " count");
    return static_cast<std::size_t>(n);
}

/// The i, j and k of a structured part.
std::array<std::int64_t, 3> ensight_read_block_dims(EnsightCursor& rCur) {
    rCur.CheckSwap(kEnsightPlausibleMax, /*PreferSmaller=*/false);
    std::array<std::int64_t, 3> dims{};
    rCur.ReadInts(3, dims.data());
    if (dims[0] < 1 || dims[1] < 1 || dims[2] < 1)
        throw ReadError("EnSight: a block needs at least one node in each direction");
    if (dims[0] > kEnsightPlausibleMax / dims[1] / dims[2])
        throw ReadError("EnSight: implausible block size");
    return dims;
}

/// Three arrays of n coordinates, x after y after z, appended to rCoords.
void ensight_read_planar_points(EnsightCursor& rCur, std::size_t n, std::vector<double>& rCoords) {
    std::vector<double> x(n), y(n), z(n);
    rCur.ReadFloats(n, x.data());
    rCur.ReadFloats(n, y.data());
    rCur.ReadFloats(n, z.data());
    const std::size_t offset = rCoords.size();
    rCoords.resize(offset + n * 3);
    double* p_xyz = rCoords.data() + offset;
    parallel_for_bw(n, [&](std::size_t i) {
        p_xyz[3 * i] = x[i];
        p_xyz[3 * i + 1] = y[i];
        p_xyz[3 * i + 2] = z[i];
    });
}

/// The points of a `block uniform` or `block rectilinear` part, `i` fastest.
void ensight_read_grid_points(EnsightCursor& rCur, const std::array<std::int64_t, 3>& rDims,
                              bool Uniform, std::vector<double>& rCoords) {
    std::array<std::vector<double>, 3> axes;
    if (Uniform) {
        double org[3], delta[3];
        rCur.ReadFloats(3, org);
        rCur.ReadFloats(3, delta);
        for (std::size_t d = 0; d < 3; ++d)
            for (std::int64_t i = 0; i < rDims[d]; ++i)
                axes[d].push_back(org[d] + delta[d] * static_cast<double>(i));
    } else {
        for (std::size_t d = 0; d < 3; ++d) {
            axes[d].resize(static_cast<std::size_t>(rDims[d]));
            rCur.ReadFloats(axes[d].size(), axes[d].data());
        }
    }
    rCoords.reserve(rCoords.size() + axes[0].size() * axes[1].size() * axes[2].size() * 3);
    for (const double z : axes[2])
        for (const double y : axes[1])
            for (const double x : axes[0]) {
                rCoords.push_back(x);
                rCoords.push_back(y);
                rCoords.push_back(z);
            }
}

/// A structured part: `block [uniform|rectilinear] [iblanked] [with_ghost]`,
/// expanded to points (`i` fastest) and a lattice of cells; see the Python
/// `_read_block`. Of EnSight 6, only the curvilinear form exists.
void ensight_read_block(EnsightCursor& rCur, const std::string& rRecord, std::int64_t PartId,
                        bool NodeIds, bool ElementIds, EnsightGeometry& rGeo) {
    const auto has = [&](const char* pWord) { return rRecord.find(pWord) != std::string::npos; };
    if (has("range"))
        throw ReadError("EnSight: a block given as a 'range' of a larger one is not supported");
    const std::array<std::int64_t, 3> dims = ensight_read_block_dims(rCur);
    const auto n = static_cast<std::size_t>(dims[0] * dims[1] * dims[2]);
    const std::size_t offset = rGeo.NumPoints();
    rGeo.AddPart(PartId, offset, n).mStructured = true;
    if (has("uniform") || has("rectilinear"))
        ensight_read_grid_points(rCur, dims, has("uniform"), rGeo.mCoords);
    else
        ensight_read_planar_points(rCur, n, rGeo.mCoords);
    if (has("iblanked")) {
        std::vector<std::int64_t> ib(n);
        rCur.ReadInts(n, ib.data());
        rGeo.AddIblank(offset, std::move(ib));
    }
    rGeo.AddLattice(dims, offset);
    const std::size_t cells = rGeo.mLayout.mParts.back().mSections.back().mNumCells;
    if (has("with_ghost"))
        rCur.SkipInts(cells);
    // The header may announce ids that the block does not carry (EnSight 7.3
    // writes such files): they are there when no part follows.
    if (!rGeo.mLayout.mVersion6 && (NodeIds || ElementIds) && !rCur.AtEnd() &&
        !ensight_is_part_record(rCur.PeekRecord())) {
        rCur.SkipInts(NodeIds ? n : 0);
        rCur.SkipInts(ElementIds ? cells : 0);
    }
}

/// Turns 1-based positions in a part's nodes into global point indices.
void ensight_resolve_nodes(std::int64_t* pIds, std::size_t Count, std::size_t NumNodes,
                           std::size_t Offset) {
    const std::size_t bad = parallel_reduce(
        Count, std::size_t{1} << 16, std::size_t{0},
        [&](std::size_t b, std::size_t e) {
            std::size_t out = 0;
            for (std::size_t k = b; k < e; ++k)
                out += static_cast<std::uint64_t>(pIds[k]) - 1 >= NumNodes ? 1 : 0;
            return out;
        },
        [](std::size_t a, std::size_t p) { return a + p; });
    if (bad != 0)
        throw ReadError("EnSight: connectivity index out of range");
    const std::int64_t shift = static_cast<std::int64_t>(Offset) - 1;
    parallel_for_bw(Count, [&](std::size_t k) { pIds[k] += shift; });
}

/// `n` sizes, as the offsets of the rows they give.
std::vector<std::int64_t> ensight_read_offsets(EnsightCursor& rCur, std::size_t n,
                                               const char* pWhat) {
    std::vector<std::int64_t> sizes(n);
    rCur.ReadInts(n, sizes.data());
    const auto most = static_cast<std::int64_t>(rCur.MostNumbers());
    std::vector<std::int64_t> offsets(n + 1, 0);
    for (std::size_t i = 0; i < n; ++i) {
        if (sizes[i] < 0)
            throw ReadError(std::string("EnSight: negative ") + pWhat + " count");
        offsets[i + 1] = offsets[i] + sizes[i];
        if (offsets[i + 1] > most)
            throw ReadError(std::string("EnSight: the file is too short for its ") + pWhat +
                            " counts");
    }
    return offsets;
}

void ensight_read_nsided(EnsightCursor& rCur, std::size_t NumCells, EnsightGeometry& rGeo) {
    const EnsightPartLayout& part = rGeo.mLayout.mParts.back();
    EnsightBlock b;
    b.mType = "polygon";
    b.mKind = 1;
    b.mNumCells = NumCells;
    b.mRowOffsets = ensight_read_offsets(rCur, NumCells, "nsided node");
    b.mFlat.resize(static_cast<std::size_t>(b.mRowOffsets.back()));
    rCur.ReadInts(b.mFlat.size(), b.mFlat.data());
    ensight_resolve_nodes(b.mFlat.data(), b.mFlat.size(), part.mNumPoints, part.mPointOffset);
    rGeo.AddBlock(std::move(b));
}

void ensight_read_nfaced(EnsightCursor& rCur, std::size_t NumCells, EnsightGeometry& rGeo) {
    const EnsightPartLayout& part = rGeo.mLayout.mParts.back();
    std::vector<std::int64_t> faces = ensight_read_offsets(rCur, NumCells, "nfaced face");
    std::vector<std::int64_t> rows =
        ensight_read_offsets(rCur, static_cast<std::size_t>(faces.back()), "nfaced face node");
    std::vector<std::int64_t> flat(static_cast<std::size_t>(rows.back()));
    rCur.ReadInts(flat.size(), flat.data());
    ensight_resolve_nodes(flat.data(), flat.size(), part.mNumPoints, part.mPointOffset);

    // Group by unique node count into "polyhedron<N>" blocks (the openfoam
    // convention), preserving first-seen order.
    for (auto& g : detail::group_polyhedra_by_node_count(std::move(flat), std::move(rows),
                                                         std::move(faces))) {
        EnsightBlock b;
        b.mType = "polyhedron" + std::to_string(g.mNodeCount);
        b.mKind = 2;
        b.mNumCells = g.mCells.size();
        b.mFlat = std::move(g.mFlat);
        b.mRowOffsets = std::move(g.mRowOffsets);
        b.mFaceOffsets = std::move(g.mFaceOffsets);
        rGeo.AddBlock(std::move(b), std::move(g.mCells));
    }
}

/// The element type of a section's keyword; ghost cells (`g_tria3`) are read as
/// their base type.
const EnsightTypeEntry& ensight_section_type(const std::string& rKeyword) {
    const EnsightTypeEntry* entry = ensight_entry_from_keyword(
        ensight_starts_with(rKeyword, "g_") ? rKeyword.substr(2) : rKeyword);
    if (entry == nullptr)
        throw ReadError("EnSight: unsupported element keyword: " + rKeyword);
    return *entry;
}

/// The parts of an EnSight Gold geometry file: each with its own coordinates,
/// one component after the other, and connectivity by position in them.
void ensight_parse_gold_parts(EnsightCursor& rCur, bool NodeIds, bool ElementIds,
                              EnsightGeometry& rGeo) {
    while (!rCur.AtEnd()) {
        std::string rec = rCur.NextRecord();
        if (!ensight_is_part_record(rec))
            throw ReadError("EnSight: expected 'part' record, got: " + rec);
        rCur.CheckSwap(kEnsightPlausibleMax, /*PreferSmaller=*/true);
        const std::int64_t part_id = rCur.NextInt();
        rCur.NextRecord();  // part description

        rec = rCur.NextRecord();
        if (ensight_starts_with(rec, "block")) {
            ensight_read_block(rCur, rec, part_id, NodeIds, ElementIds, rGeo);
            continue;
        }
        if (!ensight_starts_with(rec, "coordinates"))
            throw ReadError("EnSight: expected 'coordinates' record, got: " + rec);
        const std::size_t nn = ensight_read_count(rCur, "node");
        const std::size_t offset = rGeo.NumPoints();
        rGeo.AddPart(part_id, offset, nn);
        rCur.SkipInts(NodeIds ? nn : 0);
        ensight_read_planar_points(rCur, nn, rGeo.mCoords);

        // Element sections until the next part / EOF.
        while (!rCur.AtEnd()) {
            const std::string kw = rCur.PeekRecord();
            if (kw.empty() || ensight_is_part_record(kw))
                break;
            rCur.NextRecord();
            const std::size_t ne = ensight_read_count(rCur, "element");
            rCur.SkipInts(ElementIds ? ne : 0);
            rGeo.AddSection(kw, ne);
            if (kw == "nsided" || kw == "g_nsided") {
                ensight_read_nsided(rCur, ne, rGeo);
            } else if (kw == "nfaced" || kw == "g_nfaced") {
                ensight_read_nfaced(rCur, ne, rGeo);
            } else {
                const EnsightTypeEntry& entry = ensight_section_type(kw);
                const std::size_t npc = static_cast<std::size_t>(entry.mNumNodes);
                NDArray conn = NDArray::Uninit(DType::Int64, {ne, npc});
                rCur.ReadInts(ne * npc, conn.As<std::int64_t>());
                ensight_resolve_nodes(conn.As<std::int64_t>(), ne * npc, nn, offset);
                rGeo.AddRectangular(entry, std::move(conn));
            }
        }
    }
}

/// An EnSight 6 geometry file from its `coordinates` record on: one list of
/// points that every unstructured part indexes, then the parts, whose records
/// hold their number (`part 1`). Connectivity names nodes by their ids when the
/// file says `node id given` (`NamedNodes`), and by position otherwise.
void ensight_parse_v6_parts(EnsightCursor& rCur, bool NodeIds, bool NamedNodes, bool ElementIds,
                            EnsightGeometry& rGeo) {
    rGeo.mLayout.mVersion6 = true;
    rCur.NextRecord();  // coordinates
    rCur.CheckSwapOfRows(NodeIds ? 4 : 3);
    const std::size_t nn = ensight_read_count(rCur, "node");
    std::vector<std::int64_t> ids(NodeIds ? nn : 0);
    if (nn > rCur.MostNumbers() / 3)
        throw ReadError("EnSight: the file is too short for its node count");
    rGeo.mCoords.resize(nn * 3);
    rCur.ReadPointRows(nn, NodeIds ? ids.data() : nullptr, rGeo.mCoords.data());
    rGeo.mLayout.mSharedPoints = nn;
    std::unordered_map<std::int64_t, std::int64_t> position;  // node id -> 1-based position
    if (NamedNodes) {
        position.reserve(nn);
        for (std::size_t i = 0; i < nn; ++i)
            position.emplace(ids[i], static_cast<std::int64_t>(i) + 1);
    }

    while (!rCur.AtEnd()) {
        std::string rec = rCur.NextRecord();
        std::int64_t part_id = 0;
        if (!ensight_v6_part_number(rec, part_id))
            throw ReadError("EnSight: expected 'part <number>' record, got: " + rec);
        rCur.NextRecord();  // part description
        if (rCur.AtEnd())
            break;
        rec = rCur.PeekRecord();
        if (ensight_starts_with(rec, "block")) {
            rCur.NextRecord();
            ensight_read_block(rCur, rec, part_id, false, false, rGeo);
            continue;
        }
        rGeo.AddPart(part_id, 0, nn);
        while (!rCur.AtEnd()) {
            const std::string kw = rCur.PeekRecord();
            if (kw.empty() || ensight_is_part_record(kw))
                break;
            rCur.NextRecord();
            const EnsightTypeEntry& entry = ensight_section_type(kw);
            const std::size_t ne = ensight_read_count(rCur, "element");
            const std::size_t npc = static_cast<std::size_t>(entry.mNumNodes);
            NDArray conn = NDArray::Uninit(DType::Int64, {ne, npc});
            std::int64_t* cp = conn.As<std::int64_t>();
            rCur.ReadElementRows(ne, npc, ElementIds, cp);
            if (NamedNodes)
                for (std::size_t k = 0; k < ne * npc; ++k) {
                    const auto it = position.find(cp[k]);
                    if (it == position.end())
                        throw ReadError("EnSight: an element names a node the file does not have");
                    cp[k] = it->second;
                }
            ensight_resolve_nodes(cp, ne * npc, nn, 0);
            rGeo.AddSection(kw, ne);
            rGeo.AddRectangular(entry, std::move(conn));
        }
    }
}

Mesh ensight_parse_geo(EnsightCursor& rCur, EnsightLayout* pLayout = nullptr) {
    rCur.NextRecord();  // description line 1
    rCur.NextRecord();  // description line 2
    const std::string node_id_rec = rCur.NextRecord();
    if (!ensight_starts_with(node_id_rec, "node id"))
        throw ReadError("EnSight: expected 'node id' record, got: " + node_id_rec);
    const std::string elem_id_rec = rCur.NextRecord();
    if (!ensight_starts_with(elem_id_rec, "element id"))
        throw ReadError("EnSight: expected 'element id' record, got: " + elem_id_rec);
    const bool node_ids = ensight_ids_in_file(node_id_rec, "node");
    const bool elem_ids = ensight_ids_in_file(elem_id_rec, "element");

    if (ensight_starts_with(rCur.PeekRecord(), "extents")) {
        rCur.NextRecord();
        double extents[6];
        rCur.ReadFloats(6, extents);
    }

    EnsightGeometry geo;
    if (ensight_starts_with(rCur.PeekRecord(), "coordinates"))
        ensight_parse_v6_parts(rCur, node_ids, node_id_rec.ends_with("given"), elem_ids, geo);
    else
        ensight_parse_gold_parts(rCur, node_ids, elem_ids, geo);
    Mesh mesh = geo.Finish();
    if (pLayout != nullptr)
        *pLayout = std::move(geo.mLayout);
    return mesh;
}

// ---------------------------------------------------------------------------
// Variable (point_data/cell_data) reading
// ---------------------------------------------------------------------------

enum class EnsightValues { All, Undef, Partial };

/// What follows a variable section's keyword: `undef` (a value that stands for
/// "none" comes first) or `partial` (only some entries have values).
EnsightValues ensight_section_values(const std::string& rRecord) {
    detail::TextStream words(rRecord);
    std::string word;
    while (words >> word) {
        if (word == "undef")
            return EnsightValues::Undef;
        if (word == "partial")
            return EnsightValues::Partial;
    }
    return EnsightValues::All;
}

/// Whether a section's vectors and tensors are written one after the other. In
/// EnSight 6 they are, except in the structured parts of ASCII files; that the
/// structured parts of binary files have them so is how VTK reads and writes
/// them.
bool ensight_rows_are_whole(const EnsightCursor& rCur, const EnsightLayout& rLayout,
                            const EnsightPartLayout& rPart) {
    return rLayout.mVersion6 && (rCur.Binary() || !rPart.mStructured);
}

/// The values of one variable section, `n` rows of `NumComponents`, NaN where
/// the file gives none. Every component follows the one before it, unless the
/// rows are whole (`Rows`, see `ensight_rows_are_whole`).
std::vector<double> ensight_read_values(EnsightCursor& rCur, EnsightValues Kind, std::size_t n,
                                        std::size_t NumComponents, bool Rows) {
    std::vector<double> out(n * NumComponents, std::numeric_limits<double>::quiet_NaN());
    if (Rows) {
        rCur.ReadFloats(out.size(), out.data());
        return out;
    }
    double undef = 0.0;
    std::vector<std::int64_t> entries;
    if (Kind == EnsightValues::Undef) {
        rCur.ReadFloats(1, &undef);
    } else if (Kind == EnsightValues::Partial) {
        const std::size_t count = ensight_read_count(rCur, "value");
        if (count > n)
            throw ReadError("EnSight: a partial variable gives more values than there are entries");
        entries.resize(count);
        rCur.ReadInts(count, entries.data());
        ensight_resolve_nodes(entries.data(), count, n, 0);
    }
    std::vector<double> comp(Kind == EnsightValues::Partial ? entries.size() : n);
    for (std::size_t c = 0; c < NumComponents; ++c) {
        rCur.ReadFloats(comp.size(), comp.data());
        for (std::size_t i = 0; i < comp.size(); ++i) {
            const std::size_t row =
                Kind == EnsightValues::Partial ? static_cast<std::size_t>(entries[i]) : i;
            if (Kind != EnsightValues::Undef || comp[i] != undef)
                out[row * NumComponents + c] = comp[i];
        }
    }
    return out;
}

/// The section of `rPart` that a variable file's keyword names: the first not
/// read yet, by the same keyword or, for ghost cells, by the same base type.
const EnsightSection& ensight_find_section(const EnsightPartLayout& rPart,
                                           const std::string& rKeyword, std::vector<char>& rRead) {
    const auto base = [](const std::string& rWord) {
        return ensight_starts_with(rWord, "g_") ? rWord.substr(2) : rWord;
    };
    for (const bool exact : {true, false})
        for (std::size_t i = 0; i < rPart.mSections.size(); ++i) {
            const std::string& kw = rPart.mSections[i].mKeyword;
            if (rRead[i] == 0 && (exact ? kw == rKeyword : base(kw) == base(rKeyword))) {
                rRead[i] = 1;
                return rPart.mSections[i];
            }
        }
    throw ReadError("EnSight: a variable file has values for '" + rKeyword +
                    "' elements that part " + std::to_string(rPart.mPartId) + " does not have");
}

/// An array of `n` rows of NaN.
NDArray ensight_nan_array(std::size_t n, std::size_t NumComponents) {
    NDArray out = NDArray::Uninit(DType::Float64, NumComponents == 1
                                                      ? std::vector<std::size_t>{n}
                                                      : std::vector<std::size_t>{n, NumComponents});
    std::fill_n(out.As<double>(), n * NumComponents, std::numeric_limits<double>::quiet_NaN());
    return out;
}

/// One part's sections of a per-element variable file, into the blocks' arrays.
void ensight_read_part_cells(EnsightCursor& rCur, const EnsightPartLayout& rPart, bool Rows,
                             std::size_t NumComponents, std::vector<NDArray>& rCellOut) {
    std::vector<char> read(rPart.mSections.size(), 0);
    while (!rCur.AtEnd()) {
        const std::string rec = rCur.PeekRecord();
        if (rec.empty() || ensight_is_part_record(rec))
            break;
        rCur.NextRecord();
        const EnsightSection& section =
            ensight_find_section(rPart, rec.substr(0, rec.find_first_of(" \t")), read);
        const std::vector<double> values = ensight_read_values(
            rCur, ensight_section_values(rec), section.mNumCells, NumComponents, Rows);
        for (const EnsightSlice& slice : section.mSlices) {
            double* dst = rCellOut[slice.mBlock].As<double>();
            if (slice.mRows.empty()) {
                std::copy(values.begin(), values.end(), dst);
                continue;
            }
            for (const std::size_t row : slice.mRows)
                for (std::size_t c = 0; c < NumComponents; ++c)
                    *dst++ = values[row * NumComponents + c];
        }
    }
}

/**
 * @brief Reads one variable file against the layout of its geometry file.
 *
 * After the description, an EnSight Gold file has one `part` after the other,
 * each with a `coordinates` or `block` section (per node) or one section per
 * element type (per element), and no counts of its own. An EnSight 6 file
 * starts with the values of the shared `coordinates`. A part, or an element
 * type of a part, that the file leaves out has no values: NaN.
 *
 * @param rCur cursor over the variable file
 * @param PerNode point sections when true, element-type sections when false
 * @param NumComponents 1 scalar, 3 vector, 6 tensor symm, 9 tensor asym
 * @param rLayout the geometry's own layout
 * @param TotalPoints total point count (only used when `PerNode`)
 * @param pPointOut filled when `PerNode`; otherwise untouched
 * @param pCellOut filled, one entry per cell block, when `!PerNode`. Must
 *        already have as many entries as the mesh has cell blocks.
 * @throws ReadError if the file has a part or an element type that the
 *         geometry does not.
 */
void ensight_read_variable_file(EnsightCursor& rCur, bool PerNode, std::size_t NumComponents,
                                const EnsightLayout& rLayout, std::size_t TotalPoints,
                                NDArray* pPointOut, std::vector<NDArray>* pCellOut) {
    rCur.NextRecord();  // description line

    NDArray point_out;
    double* pp = nullptr;
    if (PerNode) {
        point_out = ensight_nan_array(TotalPoints, NumComponents);
        pp = point_out.As<double>();
        if (rLayout.mVersion6)
            rCur.ReadFloats(rLayout.mSharedPoints * NumComponents, pp);
    } else {
        for (const EnsightPartLayout& part : rLayout.mParts)
            for (const EnsightSection& section : part.mSections)
                for (const EnsightSlice& slice : section.mSlices)
                    (*pCellOut)[slice.mBlock] = ensight_nan_array(
                        slice.mRows.empty() ? section.mNumCells : slice.mRows.size(),
                        NumComponents);
    }

    std::vector<char> read(rLayout.mParts.size(), 0);
    while (!rCur.AtEnd()) {
        std::string rec = rCur.NextRecord();
        std::int64_t pid = 0;
        if (!ensight_is_part_record(rec))
            throw ReadError("EnSight: expected 'part' record in variable file, got: " + rec);
        if (rLayout.mVersion6) {
            if (!ensight_v6_part_number(rec, pid))
                throw ReadError("EnSight: expected 'part <number>' in variable file, got: " + rec);
        } else {
            rCur.CheckSwap(kEnsightPlausibleMax, /*PreferSmaller=*/true);
            pid = rCur.NextInt();
        }
        std::size_t index = 0;
        while (index < read.size() && (read[index] != 0 || rLayout.mParts[index].mPartId != pid))
            ++index;
        if (index == read.size())
            throw ReadError("EnSight: a variable file has values for part " + std::to_string(pid) +
                            ", which the geometry does not have");
        read[index] = 1;
        const EnsightPartLayout& part = rLayout.mParts[index];
        if (!PerNode) {
            ensight_read_part_cells(rCur, part, ensight_rows_are_whole(rCur, rLayout, part),
                                    NumComponents, *pCellOut);
            continue;
        }
        // A part without nodes may have no section at all.
        if (rCur.AtEnd() || ensight_is_part_record(rCur.PeekRecord()))
            continue;
        rec = rCur.NextRecord();
        if (!ensight_starts_with(rec, "coordinates") && !ensight_starts_with(rec, "block"))
            throw ReadError("EnSight: expected 'coordinates' record in variable file, got: " + rec);
        const std::vector<double> values =
            ensight_read_values(rCur, ensight_section_values(rec), part.mNumPoints, NumComponents,
                                ensight_rows_are_whole(rCur, rLayout, part));
        std::copy(values.begin(), values.end(), pp + part.mPointOffset * NumComponents);
    }

    if (PerNode)
        *pPointOut = std::move(point_out);
}

/// A binary variable file starts with its description record; files meshio++
/// wrote before v16.17.0 put a "C Binary" record before it, which no other
/// reader expects. Where the binary cursor starts in `Data`.
std::size_t ensight_variable_start(std::string_view Data) {
    const bool standard = Data.size() >= 160 && ensight_starts_with(Data.substr(80), "part");
    return !standard && ensight_starts_with(Data, "C Binary") ? 80 : 0;
}

/// Whether a variable file is plain text: no NUL in its first KiB and its
/// description line ends within 80 characters. A binary variable file's
/// description is an 80-byte record, so its second record starts at byte 80.
bool ensight_variable_looks_ascii(std::string_view Data) {
    const std::string_view head = Data.substr(0, std::min<std::size_t>(Data.size(), 1024));
    if (head.find('\0') != std::string_view::npos)
        return false;
    const std::size_t eol = head.find('\n');
    return eol < 81;
}

/// Reads a variable file in the encoding of its geometry file, as EnSight
/// defines it (a variable file carries no format record of its own). A text
/// variable file next to a binary geometry file, which hand-made cases hold
/// and meshio++ read before v16.17.0, is still read as text. `Step` chooses
/// among the steps of a file that holds several.
void ensight_read_variable_file_auto(const std::string& rPath, EnsightNumbers Numbers,
                                     std::size_t Step, bool PerNode, std::size_t NumComponents,
                                     const EnsightLayout& rLayout, std::size_t TotalPoints,
                                     NDArray* pPointOut, std::vector<NDArray>* pCellOut) {
    const detail::FileSource source = ensight_read_whole_file(rPath, "variable file");
    const std::string_view data = source.View();
    const auto read = [&](EnsightCursor& rCur) {
        ensight_read_variable_file(rCur, PerNode, NumComponents, rLayout, TotalPoints, pPointOut,
                                   pCellOut);
    };
    const bool binary_layout =
        (data.size() >= 160 && ensight_starts_with(data.substr(80), "part") &&
         data.substr(0, 80).find('\n') == std::string_view::npos) ||
        ensight_starts_with(data, "C Binary");
    if (Numbers.mEncoding != EnsightEncoding::Ascii && !binary_layout &&
        ensight_variable_looks_ascii(data))
        Numbers.mEncoding = EnsightEncoding::Ascii;
    if (Numbers.mEncoding == EnsightEncoding::Fortran) {
        const auto unframed = ensight_unframe_fortran(data, "variable file");
        if (!unframed)
            throw ReadError("EnSight: variable file '" + rPath +
                            "' is not Fortran binary like its geometry file");
        EnsightBinaryCursor cur(ensight_step_of(unframed->mBytes, Step, true, rPath), 0,
                                unframed->mSwap);
        read(cur);
        return;
    }
    if (Numbers.mEncoding == EnsightEncoding::CBinary) {
        EnsightBinaryCursor cur(
            ensight_step_of(data.substr(ensight_variable_start(data)), Step, true, rPath), 0,
            Numbers.mSwap);
        read(cur);
        return;
    }
    EnsightAsciiCursor cur(ensight_step_of(data, Step, false, rPath));
    read(cur);
}

/// Component count for a `.case` `VARIABLE` kind: 1 scalar, 3 vector, 6
/// tensor symm, 9 tensor asym.
std::size_t ensight_variable_ncomp(const std::string& rKind) {
    if (ensight_starts_with(rKind, "vector"))
        return 3;
    if (ensight_starts_with(rKind, "tensor symm"))
        return 6;
    if (ensight_starts_with(rKind, "tensor asym"))
        return 9;
    return 1;
}

/**
 * @brief Reorders a `tensor symm` array's last two components in place.
 *
 * EnSight Gold's own file order for `tensor symm` is `11 22 33 12 13 23`
 * (xx, yy, zz, xy, xz, yz); meshio++'s six-component symmetric-tensor
 * convention (see `doc/mesh_data_model.md`) is `xx yy zz xy yz zx` -- the
 * same six values, with the last two swapped (`zx` and `xz` are the same
 * component of a symmetric tensor). Verified empirically against
 * ParaView's own EnSight Gold reader (see `doc/formats/ensight.md`); VTK's
 * internal tensor6 order is `xx yy zz xy yz xz`, so `vtkEnSightGoldReader`
 * performs the identical swap on its own read. The swap is its own
 * inverse, so this one function serves both read and write.
 * @param pData Row-major `(Rows, 6)` buffer, reordered in place.
 * @param Rows Number of tensor entries (points or cells).
 */
void ensight_swap_tensor_symm_last_two(double* pData, std::size_t Rows) {
    for (std::size_t r = 0; r < Rows; ++r)
        std::swap(pData[r * 6 + 4], pData[r * 6 + 5]);
}

/// Read an EnSight Gold measured geometry (`particle coordinates`) file
/// (ASCII, C Binary, or Fortran Binary) into flat `(x, y, z)` coordinates.
std::vector<double> ensight_read_measured_geo(const std::string& rPath, std::size_t Step,
                                              EnsightNumbers& rNumbers) {
    const detail::FileSource source = ensight_read_whole_file(rPath, "measured geometry file");
    const std::string_view data = source.View();

    auto parse_binary = [&](EnsightBinaryCursor& rCur) {
        (void)rCur.NextRecord();  // description line
        const std::string hdr = rCur.NextRecord();
        if (hdr.find("particle coordinates") == std::string::npos)
            throw ReadError(
                "EnSight: measured geometry file missing 'particle coordinates' header");
        const std::size_t n = ensight_read_count(rCur, "measured particle");
        rCur.SkipInts(n);
        std::vector<double> pts(n * 3);
        rCur.ReadFloats(n * 3, pts.data());
        rNumbers.mSwap = rCur.Swapped();
        return pts;
    };

    if (ensight_is_fortran_geometry(data)) {
        rNumbers.mEncoding = EnsightEncoding::Fortran;
        const auto unframed = ensight_unframe_fortran(data, "measured geometry file");
        if (!unframed)
            throw ReadError("EnSight: measured geometry file is not Fortran-framed");
        EnsightBinaryCursor cur(
            ensight_step_of(std::string_view(unframed->mBytes).substr(80), Step, true, rPath), 0,
            unframed->mSwap);
        return parse_binary(cur);
    }
    if (ensight_is_c_binary(data)) {
        rNumbers.mEncoding = EnsightEncoding::CBinary;
        EnsightBinaryCursor cur(ensight_step_of(data.substr(80), Step, true, rPath), 0);
        return parse_binary(cur);
    }

    rNumbers.mEncoding = EnsightEncoding::Ascii;
    detail::TextStream stream(ensight_step_of(data, Step, false, rPath));
    std::string line;
    if (!getline(stream, line))
        throw ReadError("EnSight: empty measured geometry file");
    if (!getline(stream, line) ||
        ensight_trim(line).find("particle coordinates") == std::string::npos)
        throw ReadError("EnSight: measured geometry file missing 'particle coordinates' header");
    if (!getline(stream, line))
        throw ReadError("EnSight: missing particle count in measured geometry file");
    long long raw_n = 0;
    {
        detail::TextStream cnt(line);
        if (!(cnt >> raw_n) || raw_n < 0 || raw_n > 100000000LL)
            throw ReadError("EnSight: invalid particle count in measured geometry file");
    }
    const std::size_t n = static_cast<std::size_t>(raw_n);
    std::vector<double> pts(n * 3);
    for (std::size_t i = 0; i < n; ++i) {
        long long pid = 0;
        double x = 0.0, y = 0.0, z = 0.0;
        if (!(stream >> pid >> x >> y >> z))
            throw ReadError("EnSight: truncated ASCII measured particle coordinates");
        pts[i * 3 + 0] = x;
        pts[i * 3 + 1] = y;
        pts[i * 3 + 2] = z;
    }
    return pts;
}

/// Read an EnSight Gold `per measured node` variable file (ASCII, C Binary,
/// or Fortran Binary) into `rOut` of length `NumMeasured * NumComp`.
void ensight_read_measured_variable(const std::string& rPath, EnsightNumbers Preferred,
                                    std::size_t Step, std::size_t NumMeasured, std::size_t NumComp,
                                    std::vector<double>& rOut) {
    const detail::FileSource source = ensight_read_whole_file(rPath, "measured variable file");
    const std::string_view data = ensight_step_of(
        source.View(), Step, Preferred.mEncoding == EnsightEncoding::CBinary, rPath);
    const std::size_t total = NumMeasured * NumComp;
    rOut.assign(total, 0.0);

    auto read_binary = [&](std::string_view rPayload, std::size_t Offset, bool Swap) {
        EnsightBinaryCursor cur(rPayload, Offset, Swap);
        cur.ReadFloats(total, rOut.data());
    };

    if (Preferred.mEncoding == EnsightEncoding::Fortran || ensight_is_fortran_geometry(data)) {
        try {
            const auto unframed = ensight_unframe_fortran(data, "measured variable file");
            const std::string_view payload =
                unframed ? ensight_step_of(unframed->mBytes, Step, true, rPath)
                         : std::string_view();
            if (unframed && payload.size() >= 80 + total * 4) {
                read_binary(payload, 80, unframed->mSwap);
                return;
            }
        } catch (const ReadError&) {  // NOLINT(bugprone-empty-catch): a framing miss falls through
            // Fall through to C Binary / ASCII detection.
        }
    }

    const std::size_t head = std::min<std::size_t>(data.size(), 80);
    const bool has_nul = data.substr(0, head).find('\0') != std::string_view::npos;
    const bool has_nl = data.substr(0, head).find('\n') != std::string_view::npos;
    const bool exact_bin = data.size() == 80 + total * 4;
    const bool looks_binary =
        (Preferred.mEncoding == EnsightEncoding::CBinary && (exact_bin || (has_nul && !has_nl))) ||
        (has_nul && !has_nl) || (exact_bin && !has_nl);

    if (looks_binary && data.size() >= 80 + total * 4) {
        read_binary(data, 80, Preferred.mSwap);
        return;
    }

    // ASCII: 1 description line, then NumMeasured * NumComp floats.
    detail::TextStream stream(data);
    std::string desc;
    if (!getline(stream, desc))
        throw ReadError("EnSight: empty measured variable file");
    for (std::size_t i = 0; i < total; ++i) {
        if (!(stream >> rOut[i]))
            throw ReadError("EnSight: truncated ASCII measured variable file");
    }
}

}  // namespace

namespace {

bool ensight_is_case_path(const std::string& rPath) {
    return ensight_has_suffix(rPath, ".case") || ensight_has_suffix(rPath, ".encas");
}

/// A geometry file, whatever its encoding, which `rNumbers` receives.
Mesh ensight_read_geo_file(const std::string& rPath, std::size_t Step, EnsightLayout* pLayout,
                           EnsightNumbers& rNumbers) {
    // The source outlives the cursors, which only hold views into it.
    const detail::FileSource source = ensight_read_whole_file(rPath, "geometry file");
    const std::string_view data = source.View();
    if (ensight_is_fortran_geometry(data)) {
        const auto unframed = ensight_unframe_fortran(data, "geometry file");
        if (!unframed)
            throw ReadError("EnSight: geometry file is not Fortran-framed");
        EnsightBinaryCursor cur(
            ensight_step_of(std::string_view(unframed->mBytes).substr(80), Step, true, rPath), 0,
            unframed->mSwap);
        Mesh mesh = ensight_parse_geo(cur, pLayout);
        rNumbers = {EnsightEncoding::Fortran, cur.Swapped()};
        return mesh;
    }
    if (ensight_is_c_binary(data)) {
        EnsightBinaryCursor cur(ensight_step_of(data.substr(80), Step, true, rPath), 0);
        Mesh mesh = ensight_parse_geo(cur, pLayout);
        rNumbers = {EnsightEncoding::CBinary, cur.Swapped()};
        return mesh;
    }
    rNumbers = {};
    EnsightAsciiCursor cur(ensight_step_of(data, Step, false, rPath));
    return ensight_parse_geo(cur, pLayout);
}

/// The step that a case file's entry has at the requested one: `mStep` among
/// the steps of its time set, `mFileNumber` for its file name.
struct EnsightStep {
    std::size_t mStep = 0;
    long mFileNumber = 0;
};

/// The requested step in time set `TimeSet` (-1: the main one, which the
/// request counts in). A set with other steps gives its last one that is not
/// after the requested time.
EnsightStep ensight_resolve_step(const EnsightCaseInfo& rCase, const ReadOptions& rOptions,
                                 int TimeSet) {
    const std::vector<double>& times = rCase.mTimeValues;
    if (times.empty() && rOptions.mTimeStep != 0)
        // A file with no TIME section has one step: another one is a request
        // this reader cannot honour, refused rather than answered with step 0.
        throw ReadError(
            "EnSight: mTimeStep requested but the case file has no TIME section to resolve it "
            "against");
    EnsightStep out;
    if (!times.empty())
        out.mStep = rOptions.ResolveTimeStep(times.size());
    auto it = rCase.mTimeSets.find(TimeSet);
    if (it == rCase.mTimeSets.end())
        it = rCase.mTimeSets.find(rCase.mMainTimeSet);
    if (it == rCase.mTimeSets.end())
        return out;
    const EnsightTimeSet& ts = it->second;
    if (ts.mTimeValues.size() != times.size()) {
        const double now = times.empty() ? 0.0 : times[out.mStep];
        const double slack = 1e-6 * std::abs(now);
        out.mStep = 0;
        while (out.mStep + 1 < ts.mTimeValues.size() &&
               ts.mTimeValues[out.mStep + 1] <= now + slack)
            ++out.mStep;
    }
    if (ts.mFileNumbers.empty())
        out.mFileNumber = ts.mFileNameStart + static_cast<long>(out.mStep) * ts.mFileNameIncrement;
    else if (out.mStep < ts.mFileNumbers.size())
        out.mFileNumber = ts.mFileNumbers[out.mStep];
    else
        throw ReadError("EnSight: the case file has fewer 'filename numbers:' than steps");
    return out;
}

/// The path of a case file's entry at a step, and which of the steps in that
/// file to read: a name with `*` is one file per step.
std::pair<std::string, std::size_t> ensight_step_file(const std::string& rDir,
                                                      const std::string& rPattern,
                                                      const EnsightStep& rStep) {
    if (rPattern.find('*') == std::string::npos)
        return {rDir + rPattern, rStep.mStep};
    return {rDir + ensight_resolve_wildcard(rPattern, rStep.mFileNumber), 0};
}

/// The geometry of a case file at a step.
Mesh ensight_read_case_geo(const EnsightCaseInfo& rCase, const ReadOptions& rOptions,
                           const std::string& rDir, EnsightLayout& rLayout,
                           EnsightNumbers& rNumbers) {
    const EnsightStep step = ensight_resolve_step(rCase, rOptions, rCase.mGeoTimeSet);
    const auto [path, in_file] = ensight_step_file(rDir, rCase.mGeoPattern, step);
    if (!rCase.mChangeCoordsOnly)
        return ensight_read_geo_file(path, in_file, &rLayout, rNumbers);
    // Connectivity from the first step, coordinates from the requested one.
    ReadOptions first_options;
    const auto [first, first_in_file] = ensight_step_file(
        rDir, rCase.mGeoPattern, ensight_resolve_step(rCase, first_options, rCase.mGeoTimeSet));
    Mesh mesh = ensight_read_geo_file(first, first_in_file, &rLayout, rNumbers);
    if (path != first || in_file != first_in_file) {
        EnsightNumbers moved_numbers;
        const Mesh moved = ensight_read_geo_file(path, in_file, nullptr, moved_numbers);
        if (moved.NumPoints() != mesh.NumPoints() || moved.PointDim() != mesh.PointDim())
            throw ReadError(
                "EnSight: a change_coords_only geometry file holds a different number of points "
                "than the first");
        mesh.AssignPoints(moved.Points());
    }
    return mesh;
}

}  // namespace

Mesh read_ensight(const std::string& rPath) {
    return read_ensight(rPath, ReadOptions{});
}

Mesh read_ensight(const std::string& rPath, const ReadOptions& rOptions) {
    EnsightLayout layout;
    EnsightNumbers numbers;
    if (!ensight_is_case_path(rPath))
        return ensight_read_geo_file(
            rPath, rOptions.mTimeStep > 0 ? static_cast<std::size_t>(rOptions.mTimeStep) : 0,
            nullptr, numbers);

    const EnsightCaseInfo case_info = ensight_parse_case(rPath);
    const std::string dir = ensight_dirname(rPath);
    Mesh mesh;
    if (!case_info.mGeoPattern.empty())
        mesh = ensight_read_case_geo(case_info, rOptions, dir, layout, numbers);

    const std::size_t model_npts = mesh.NumPoints();
    const std::size_t model_nblocks = mesh.NumCellBlocks();
    std::size_t measured_npts = 0;
    EnsightNumbers measured_numbers = numbers;
    if (!case_info.mMeasuredPattern.empty()) {
        const auto [meas_path, in_file] = ensight_step_file(
            dir, case_info.mMeasuredPattern,
            ensight_resolve_step(case_info, rOptions, case_info.mMeasuredTimeSet));
        const std::vector<double> meas_pts =
            ensight_read_measured_geo(meas_path, in_file, measured_numbers);
        measured_npts = meas_pts.size() / 3;
        if (measured_npts > 0) {
            NDArray all_pts(DType::Float64, {model_npts + measured_npts, std::size_t{3}});
            auto* dst = all_pts.As<double>();
            if (model_npts > 0) {
                const detail::DoubleView mv(mesh.Points());
                const std::size_t dim = mesh.PointDim();
                for (std::size_t i = 0; i < model_npts; ++i) {
                    dst[i * 3 + 0] = dim > 0 ? mv[i * dim + 0] : 0.0;
                    dst[i * 3 + 1] = dim > 1 ? mv[i * dim + 1] : 0.0;
                    dst[i * 3 + 2] = dim > 2 ? mv[i * dim + 2] : 0.0;
                }
            }
            std::copy(meas_pts.begin(), meas_pts.end(), dst + model_npts * 3);
            mesh.AssignPoints(std::move(all_pts));

            NDArray vconn(DType::Int64, {measured_npts, std::size_t{1}});
            auto* vc = vconn.As<std::int64_t>();
            for (std::size_t i = 0; i < measured_npts; ++i)
                vc[i] = static_cast<std::int64_t>(model_npts + i);
            mesh.AddCellBlock("vertex", std::move(vconn));

            if (mesh.HasCellData("ensight:part")) {
                std::vector<NDArray> parts;
                parts.reserve(model_nblocks + 1);
                for (std::size_t bi = 0; bi < model_nblocks; ++bi)
                    parts.push_back(mesh.CellData("ensight:part", bi));
                NDArray vpart(DType::Int64, {measured_npts});
                std::fill_n(vpart.As<std::int64_t>(), measured_npts, std::int64_t{0});
                parts.push_back(std::move(vpart));
                mesh.AddCellData("ensight:part", std::move(parts));
            }
        }
    }

    if (!rOptions.WantsAnyData())
        return mesh;

    for (const auto& [name, value] : case_info.mConstants) {
        if (!rOptions.WantsArray(name))
            continue;
        NDArray arr(DType::Float64, {std::size_t{1}});
        *arr.As<double>() = value;
        mesh.AddFieldData(name, std::move(arr));
    }
    const std::size_t total_npts = model_npts + measured_npts;
    for (const EnsightVariableEntry& var : case_info.mVariables) {
        if (!rOptions.WantsArray(var.mName))
            continue;
        const bool per_measured = var.mKind.find("per measured node") != std::string::npos;
        const bool per_node = !per_measured && var.mKind.find("per node") != std::string::npos;
        const bool per_element = var.mKind.find("per element") != std::string::npos;
        if (!per_node && !per_element && !per_measured)
            continue;
        const std::size_t ncomp = ensight_variable_ncomp(var.mKind);
        const bool tensor_symm = ensight_starts_with(var.mKind, "tensor symm");
        const auto [var_path, in_file] = ensight_step_file(
            dir, var.mFilePattern, ensight_resolve_step(case_info, rOptions, var.mTimeSet));

        if (per_measured) {
            if (measured_npts == 0)
                continue;
            std::vector<double> mvals;
            ensight_read_measured_variable(var_path, measured_numbers, in_file, measured_npts,
                                           ncomp, mvals);
            if (tensor_symm)
                ensight_swap_tensor_symm_last_two(mvals.data(), measured_npts);
            NDArray arr = ncomp == 1 ? NDArray(DType::Float64, {total_npts})
                                     : NDArray(DType::Float64, {total_npts, ncomp});
            double* dst = arr.As<double>();
            std::fill_n(dst, model_npts * ncomp, std::nan(""));
            std::copy(mvals.begin(), mvals.end(), dst + model_npts * ncomp);
            mesh.AddPointData(var.mName, std::move(arr));
        } else if (per_node) {
            NDArray arr;
            ensight_read_variable_file_auto(var_path, numbers, in_file, true, ncomp, layout,
                                            model_npts, &arr, nullptr);
            if (tensor_symm)
                ensight_swap_tensor_symm_last_two(arr.As<double>(), model_npts);
            if (measured_npts > 0) {
                NDArray padded = ncomp == 1 ? NDArray(DType::Float64, {total_npts})
                                            : NDArray(DType::Float64, {total_npts, ncomp});
                double* dst = padded.As<double>();
                std::copy_n(arr.As<double>(), model_npts * ncomp, dst);
                std::fill_n(dst + model_npts * ncomp, measured_npts * ncomp, std::nan(""));
                mesh.AddPointData(var.mName, std::move(padded));
            } else {
                mesh.AddPointData(var.mName, std::move(arr));
            }
        } else {
            std::vector<NDArray> blocks(model_nblocks);
            ensight_read_variable_file_auto(var_path, numbers, in_file, false, ncomp, layout, 0,
                                            nullptr, &blocks);
            if (tensor_symm)
                for (NDArray& blk : blocks)
                    if (blk.Size() > 0)
                        ensight_swap_tensor_symm_last_two(blk.As<double>(), blk.Shape()[0]);
            if (measured_npts > 0) {
                NDArray pad = ncomp == 1 ? NDArray(DType::Float64, {measured_npts})
                                         : NDArray(DType::Float64, {measured_npts, ncomp});
                std::fill_n(pad.As<double>(), measured_npts * ncomp, std::nan(""));
                blocks.push_back(std::move(pad));
            }
            mesh.AddCellData(var.mName, std::move(blocks));
        }
    }

    return mesh;
}

MeshMetadata read_ensight_metadata(const std::string& rPath, const ReadOptions& /*rOptions*/) {
    if (!ensight_is_case_path(rPath))
        throw ReadError("EnSight: metadata needs a .case file (a bare geometry file has no TIME)");
    const EnsightCaseInfo info = ensight_parse_case(rPath);

    // No native header-only shape scan (unlike CGNS/Gmsh 4.1): the same
    // full-read-plus-override shape Exodus's own metadata has.
    MeshMetadata meta = metadata_from_mesh(read_ensight(rPath, ReadOptions{}));
    meta.mFellBackToFullRead = true;
    meta.mFormat = "ensight";
    meta.mTimeValues = info.mTimeValues;
    return meta;
}

namespace {

// ---------------------------------------------------------------------------
// Writing
// ---------------------------------------------------------------------------

/// A binary EnSight file as its records: C binary writes them back to back,
/// Fortran binary frames each one as the WRITE of a Fortran producer (its byte
/// length before and after it, 4 bytes in the native byte order). A record is
/// one string, one count, or one array: the layout vtkEnSightGoldBinaryReader
/// reads Fortran files in (each coordinate component and each variable
/// component is its own record).
class EnsightRecordWriter {
public:
    explicit EnsightRecordWriter(bool Fortran) : mFortran(Fortran) {}

    void Str80(const std::string& rStr) {
        char buf[80] = {};
        rStr.copy(buf, std::min<std::size_t>(rStr.size(), 79));
        Record(buf, 80);
    }

    void Int(std::int64_t Value) {
        const std::int32_t i = static_cast<std::int32_t>(Value);
        Record(reinterpret_cast<const char*>(&i), 4);
    }

    void Ints(const std::vector<std::int32_t>& rValues) {
        Record(reinterpret_cast<const char*>(rValues.data()), rValues.size() * 4);
    }

    void Floats(const float* pValues, std::size_t Count) {
        Record(reinterpret_cast<const char*>(pValues), Count * 4);
    }

    const std::vector<char>& Bytes() const { return mOut; }
    std::vector<char>& Bytes() { return mOut; }

private:
    void Record(const char* pData, std::size_t Size) {
        if (mFortran) {
            if (Size > static_cast<std::size_t>(std::numeric_limits<std::int32_t>::max()))
                throw WriteError("EnSight: a Fortran-binary record over 2 GiB cannot be written");
            Marker(Size);
        }
        mOut.insert(mOut.end(), pData, pData + Size);
        if (mFortran)
            Marker(Size);
    }

    void Marker(std::size_t Size) {
        const std::int32_t n = static_cast<std::int32_t>(Size);
        const char* p = reinterpret_cast<const char*>(&n);
        mOut.insert(mOut.end(), p, p + 4);
    }

    bool mFortran;
    std::vector<char> mOut;
};

// Validate the mesh and return one keyword entry per cell block.
// The two ragged keywords have no fixed node count, so they cannot live in
// ensight_type_table() (which is keyed on a meshio type name and carries one).
// `mNumNodes < 0` is the marker the geo writers branch on.
const EnsightTypeEntry kEnsightNsided = {"nsided", "", -1};
const EnsightTypeEntry kEnsightNfaced = {"nfaced", "", -2};

std::vector<const EnsightTypeEntry*> ensight_writable_blocks(const Mesh& rMesh) {
    std::vector<const EnsightTypeEntry*> entries;
    for (const auto cb : rMesh.CellRange()) {
        // Ragged blocks are EnSight's own `nsided` / `nfaced`, whose wire
        // format is the exact inverse of what the reader already parses: a
        // per-cell count run, then (for nfaced) a per-face size run, then the
        // node ids. No orientation contract, no global face table.
        // A polygon block whose cells all share one node count is a
        // rectangular array (a uniform block from Python, an empty block), so
        // the cell type -- not `IsRagged()` alone -- decides.
        if (cb.IsPolyhedron()) {
            entries.push_back(&kEnsightNfaced);
            continue;
        }
        if (cb.Type().starts_with("polyhedron")) {
            if (cb.NumCells() != 0)
                throw WriteError("EnSight: polyhedron block '" + cb.Type() +
                                 "' has no face lists to write as nfaced");
            entries.push_back(&kEnsightNfaced);
            continue;
        }
        if (cb.IsRagged() || cb.Type().starts_with("polygon")) {
            entries.push_back(&kEnsightNsided);
            continue;
        }
        const EnsightTypeEntry* entry = ensight_entry_from_meshio(cb.Type());
        if (entry == nullptr)
            throw WriteError("EnSight: cell type '" + cb.Type() + "' has no EnSight keyword");
        entries.push_back(entry);
    }
    return entries;
}

// The polygon cells of one `nsided` block, whichever storage the block has: the
// CSR rows of a jagged block, or the rows of a rectangular array.
template <class TView>
class EnsightPolygonRows {
public:
    explicit EnsightPolygonRows(const TView& rCb)
        : mCb(rCb), mCsr(rCb.IsRagged()), mNodesPerCell(rCb.NodesPerCell()) {
        if (!mCsr && rCb.NumCells() > 0)
            mRect.emplace(rCb.Conn());
    }

    std::size_t Size(std::size_t Row) const { return mCsr ? mCb.RowSize(Row) : mNodesPerCell; }

    std::int64_t Node(std::size_t Row, std::size_t K) const {
        // NOLINTNEXTLINE(bugprone-unchecked-optional-access): set unless ragged
        return mCsr ? mCb.Row(Row)[K] : (*mRect)[Row * mNodesPerCell + K];
    }

private:
    TView mCb;
    bool mCsr;
    std::size_t mNodesPerCell;
    std::optional<detail::Int64View> mRect;
};

// One `part` of a geometry file. A mesh whose cell blocks all carry
// `cell_data["ensight:part"]` with two or more distinct values (what the
// reader produces for such a file) is written as one part per value, in
// first-seen order, each holding the points its blocks use; any other mesh is
// the single part "Mesh" holding every point.
struct EnsightPart {
    std::int64_t mId = 1;
    std::string mName = "Mesh";
    std::vector<std::size_t> mBlocks;
    std::vector<std::int64_t> mNodes;   // the mesh's points this part holds (all when mAll)
    std::vector<std::int64_t> mLookup;  // mesh point -> part point (identity when mAll)
    bool mAll = true;

    std::int64_t IdOf(std::int64_t V) const {
        return mAll ? V : mLookup[static_cast<std::size_t>(V)];
    }
    std::size_t NumNodes(std::size_t All) const { return mAll ? All : mNodes.size(); }
    std::int64_t Node(std::size_t I) const {
        return mAll ? static_cast<std::int64_t>(I) : mNodes[I];
    }
};

template <class TView>
void ensight_mark_block_nodes(const TView& rCb, std::vector<char>& rMark) {
    const auto mark = [&](std::int64_t V) {
        if (V >= 0 && static_cast<std::size_t>(V) < rMark.size())
            rMark[static_cast<std::size_t>(V)] = 1;
    };
    if (rCb.IsPolyhedron()) {
        for (std::size_t r = 0; r < rCb.NumCells(); ++r)
            for (std::size_t f = 0; f < rCb.NumFaces(r); ++f) {
                const auto face = rCb.Face(r, f);
                for (std::size_t k = 0; k < face.second; ++k)
                    mark(face.first[k]);
            }
    } else if (rCb.IsRagged()) {
        for (std::size_t r = 0; r < rCb.NumCells(); ++r)
            for (std::size_t k = 0; k < rCb.RowSize(r); ++k)
                mark(rCb.Row(r)[k]);
    } else if (rCb.NumCells() > 0) {
        const detail::Int64View conn(rCb.Conn());
        const std::size_t total = rCb.NumCells() * rCb.NodesPerCell();
        for (std::size_t q = 0; q < total; ++q)
            mark(conn[q]);
    }
}

std::vector<EnsightPart> ensight_plan_parts(const Mesh& rMesh) {
    std::vector<EnsightPart> parts(1);
    for (std::size_t bi = 0; bi < rMesh.NumCellBlocks(); ++bi)
        parts[0].mBlocks.push_back(bi);
    const std::size_t nb = rMesh.NumCellBlocks();
    if (nb == 0 || !rMesh.HasCellData("ensight:part") ||
        rMesh.CellDataNumBlocks("ensight:part") != nb)
        return parts;
    std::vector<std::int64_t> block_part(nb, 0);
    std::vector<char> has(nb, 0);
    std::vector<std::int64_t> order;
    for (std::size_t bi = 0; bi < nb; ++bi) {
        const NDArray& arr = rMesh.CellData("ensight:part", bi);
        if (arr.Size() == 0)
            continue;
        const detail::Int64View ids(arr);
        block_part[bi] = ids[0];
        has[bi] = 1;
        if (std::find(order.begin(), order.end(), ids[0]) == order.end())
            order.push_back(ids[0]);
    }
    if (order.size() < 2)
        return parts;
    parts.clear();
    const std::size_t np = rMesh.NumPoints();
    for (const std::int64_t pid : order) {
        EnsightPart part;
        part.mId = pid;
        part.mName = "Part " + std::to_string(pid);
        part.mAll = false;
        std::vector<char> mark(np, 0);
        for (std::size_t bi = 0; bi < nb; ++bi)
            if (has[bi] && block_part[bi] == pid) {
                part.mBlocks.push_back(bi);
                ensight_mark_block_nodes(rMesh.Cells(bi), mark);
            }
        part.mLookup.assign(np, -1);
        for (std::size_t i = 0; i < np; ++i)
            if (mark[i]) {
                part.mLookup[i] = static_cast<std::int64_t>(part.mNodes.size());
                part.mNodes.push_back(static_cast<std::int64_t>(i));
            }
        parts.push_back(std::move(part));
    }
    return parts;
}

void ensight_write_geo_ascii(std::ostream& rOs, const Mesh& rMesh,
                             const std::vector<const EnsightTypeEntry*>& rEntries,
                             const std::vector<EnsightPart>& rParts) {
    const NDArray& points = rMesh.Points();
    const std::size_t dim = rMesh.PointDim();
    const std::size_t np = rMesh.NumPoints();

    std::string out;
    out.reserve(200 + np * 42);
    out += "EnSight Gold Geometry File\n";
    out += detail::provenance_lines(detail::SlotTier::Bounded)[0] + "\n";
    out += "node id assign\n";
    out += "element id assign\n";

    char buf[64];
    const detail::DoubleView point_values(points);
    for (const EnsightPart& part : rParts) {
        out += "part\n";
        (void)std::snprintf(buf, sizeof(buf), "%10d\n", static_cast<int>(part.mId));
        out += buf;
        out += part.mName + "\n";
        const std::size_t pn = part.NumNodes(np);
        if (part.mBlocks.size() == 1) {
            const auto dims = detail::get_structured_dims(rMesh, part.mBlocks[0]);
            if (dims && static_cast<std::size_t>((*dims)[0] * (*dims)[1] * (*dims)[2]) == pn) {
                const bool has_blank = rMesh.HasPointData("vtkGhostType");
                out += has_blank ? "block iblanked\n" : "block\n";
                (void)std::snprintf(
                    buf, sizeof(buf), "%10lld%10lld%10lld\n", static_cast<long long>((*dims)[0]),
                    static_cast<long long>((*dims)[1]), static_cast<long long>((*dims)[2]));
                out += buf;
                for (std::size_t c = 0; c < 3; ++c) {
                    for (std::size_t i = 0; i < pn; ++i) {
                        const std::size_t src = static_cast<std::size_t>(part.Node(i));
                        const double v = c < dim ? point_values[src * dim + c] : 0.0;
                        detail::snprintf_c(buf, sizeof(buf), "%12.5e\n", v);
                        out += buf;
                    }
                }
                if (has_blank) {
                    const NDArray& ghost = rMesh.PointData("vtkGhostType");
                    for (std::size_t i = 0; i < pn; ++i) {
                        const std::size_t src = static_cast<std::size_t>(part.Node(i));
                        const int ib = detail::read_int(ghost, src) == 0 ? 1 : 0;
                        (void)std::snprintf(buf, sizeof(buf), "%10d\n", ib);
                        out += buf;
                    }
                }
                continue;
            }
        }
        out += "coordinates\n";
        (void)std::snprintf(buf, sizeof(buf), "%10lld\n", static_cast<long long>(pn));
        out += buf;
        for (std::size_t c = 0; c < 3; ++c) {
            for (std::size_t i = 0; i < pn; ++i) {
                const std::size_t src = static_cast<std::size_t>(part.Node(i));
                const double v = c < dim ? point_values[src * dim + c] : 0.0;
                detail::snprintf_c(buf, sizeof(buf), "%12.5e\n", v);
                out += buf;
            }
        }

        for (const std::size_t bi : part.mBlocks) {
            const auto cb = rMesh.Cells(bi);
            const EnsightTypeEntry* entry = rEntries[bi];
            const std::size_t npc = cb.NodesPerCell();
            const std::size_t ne = cb.NumCells();
            const NDArray& conn = cb.Conn();
            const std::vector<int>* perm = ensight_permutation(cb.Type());

            out += entry->mKeyword;
            out += "\n";
            (void)std::snprintf(buf, sizeof(buf), "%10lld\n", static_cast<long long>(ne));
            out += buf;
            if (entry->mNumNodes == -2) {
                // nfaced: faces-per-cell, then nodes-per-face, then the node ids --
                // the three runs read_faces consumes, in the same order.
                for (std::size_t r = 0; r < ne; ++r) {
                    (void)std::snprintf(buf, sizeof(buf), "%10lld\n",
                                        static_cast<long long>(cb.NumFaces(r)));
                    out += buf;
                }
                for (std::size_t r = 0; r < ne; ++r)
                    for (std::size_t f = 0; f < cb.NumFaces(r); ++f) {
                        (void)std::snprintf(buf, sizeof(buf), "%10lld\n",
                                            static_cast<long long>(cb.Face(r, f).second));
                        out += buf;
                    }
                for (std::size_t r = 0; r < ne; ++r)
                    for (std::size_t f = 0; f < cb.NumFaces(r); ++f) {
                        const auto face = cb.Face(r, f);
                        for (std::size_t k = 0; k < face.second; ++k) {
                            (void)std::snprintf(
                                buf, sizeof(buf), "%10lld",
                                static_cast<long long>(part.IdOf(face.first[k])) + 1);
                            out += buf;
                        }
                        out += "\n";
                    }
                continue;
            }
            if (entry->mNumNodes == -1) {
                // nsided: nodes-per-cell, then the node ids.
                const EnsightPolygonRows rows(cb);
                for (std::size_t r = 0; r < ne; ++r) {
                    (void)std::snprintf(buf, sizeof(buf), "%10lld\n",
                                        static_cast<long long>(rows.Size(r)));
                    out += buf;
                }
                for (std::size_t r = 0; r < ne; ++r) {
                    for (std::size_t k = 0; k < rows.Size(r); ++k) {
                        (void)std::snprintf(buf, sizeof(buf), "%10lld",
                                            static_cast<long long>(part.IdOf(rows.Node(r, k))) + 1);
                        out += buf;
                    }
                    out += "\n";
                }
                continue;
            }
            const detail::Int64View conn_values(conn);
            for (std::size_t r = 0; r < ne; ++r) {
                for (std::size_t j = 0; j < npc; ++j) {
                    const std::size_t src =
                        perm != nullptr ? static_cast<std::size_t>((*perm)[j]) : j;
                    const long long v =
                        static_cast<long long>(part.IdOf(conn_values[r * npc + src])) + 1;
                    (void)std::snprintf(buf, sizeof(buf), "%10lld", v);
                    out += buf;
                }
                out += "\n";
            }
        }
    }

    rOs.write(out.data(), static_cast<std::streamsize>(out.size()));
}

void ensight_write_geo_binary(std::ostream& rOs, const Mesh& rMesh,
                              const std::vector<const EnsightTypeEntry*>& rEntries,
                              const std::vector<EnsightPart>& rParts, bool Fortran) {
    const NDArray& points = rMesh.Points();
    const std::size_t dim = rMesh.PointDim();
    const std::size_t np = rMesh.NumPoints();

    constexpr std::size_t i32_max =
        static_cast<std::size_t>(std::numeric_limits<std::int32_t>::max());

    EnsightRecordWriter out(Fortran);
    out.Bytes().reserve(std::size_t{80} * 8 + np * 12 + 64);
    out.Str80(Fortran ? "Fortran Binary" : "C Binary");
    out.Str80("EnSight Gold Geometry File");
    out.Str80(detail::provenance_lines(detail::SlotTier::Bounded)[0]);
    out.Str80("node id assign");
    out.Str80("element id assign");
    for (const EnsightPart& part : rParts) {
        const std::size_t pn = part.NumNodes(np);
        if (pn > i32_max)
            throw WriteError("EnSight: mesh too large for 32-bit binary EnSight output");
        out.Str80("part");
        out.Int(part.mId);
        out.Str80(part.mName);
        if (part.mBlocks.size() == 1) {
            const auto dims = detail::get_structured_dims(rMesh, part.mBlocks[0]);
            if (dims && static_cast<std::size_t>((*dims)[0] * (*dims)[1] * (*dims)[2]) == pn) {
                const bool has_blank = rMesh.HasPointData("vtkGhostType");
                out.Str80(has_blank ? "block iblanked" : "block");
                const std::vector<std::int32_t> ijk = {
                    static_cast<std::int32_t>((*dims)[0]),
                    static_cast<std::int32_t>((*dims)[1]),
                    static_cast<std::int32_t>((*dims)[2]),
                };
                out.Ints(ijk);
                std::vector<float> col(pn * 3);
                const detail::DoubleView point_values(points);
                for (std::size_t c = 0; c < 3; ++c)
                    for (std::size_t i = 0; i < pn; ++i) {
                        const std::size_t src = static_cast<std::size_t>(part.Node(i));
                        col[c * pn + i] =
                            c < dim ? static_cast<float>(point_values[src * dim + c]) : 0.0f;
                    }
                for (std::size_t c = 0; c < 3; ++c)
                    out.Floats(col.data() + c * pn, pn);
                if (has_blank) {
                    const NDArray& ghost = rMesh.PointData("vtkGhostType");
                    std::vector<std::int32_t> ib(pn);
                    for (std::size_t i = 0; i < pn; ++i) {
                        const std::size_t src = static_cast<std::size_t>(part.Node(i));
                        ib[i] = detail::read_int(ghost, src) == 0 ? 1 : 0;
                    }
                    out.Ints(ib);
                }
                continue;
            }
        }
        out.Str80("coordinates");
        out.Int(static_cast<std::int64_t>(pn));
        {
            std::vector<float> col(pn * 3);
            const detail::DoubleView point_values(points);
            for (std::size_t c = 0; c < 3; ++c)
                for (std::size_t i = 0; i < pn; ++i) {
                    const std::size_t src = static_cast<std::size_t>(part.Node(i));
                    col[c * pn + i] =
                        c < dim ? static_cast<float>(point_values[src * dim + c]) : 0.0f;
                }
            for (std::size_t c = 0; c < 3; ++c)
                out.Floats(col.data() + c * pn, pn);
        }

        for (const std::size_t bi : part.mBlocks) {
            const auto cb = rMesh.Cells(bi);
            const EnsightTypeEntry* entry = rEntries[bi];
            const std::size_t npc = cb.NodesPerCell();
            const std::size_t ne = cb.NumCells();
            if (ne > i32_max)
                throw WriteError("EnSight: mesh too large for 32-bit binary EnSight output");
            const NDArray& conn = cb.Conn();
            const std::vector<int>* perm = ensight_permutation(cb.Type());

            out.Str80(entry->mKeyword);
            out.Int(static_cast<std::int64_t>(ne));
            if (entry->mNumNodes < 0) {
                // nsided / nfaced: the same three (or two) runs as the ASCII path,
                // as int32 -- which is exactly what read_binary_faces consumes.
                std::vector<std::int32_t> counts;
                std::vector<std::int32_t> sizes;
                std::vector<std::int32_t> nodes;
                const bool faced = entry->mNumNodes == -2;
                std::optional<EnsightPolygonRows<std::remove_cv_t<decltype(cb)>>> rows;
                if (!faced)
                    rows.emplace(cb);
                for (std::size_t r = 0; r < ne; ++r) {
                    if (faced) {
                        counts.push_back(static_cast<std::int32_t>(cb.NumFaces(r)));
                        for (std::size_t f = 0; f < cb.NumFaces(r); ++f) {
                            const auto face = cb.Face(r, f);
                            sizes.push_back(static_cast<std::int32_t>(face.second));
                            for (std::size_t k = 0; k < face.second; ++k)
                                nodes.push_back(
                                    static_cast<std::int32_t>(part.IdOf(face.first[k])) + 1);
                        }
                    } else {
                        counts.push_back(static_cast<std::int32_t>(rows->Size(r)));
                        for (std::size_t k = 0; k < rows->Size(r); ++k)
                            nodes.push_back(static_cast<std::int32_t>(part.IdOf(rows->Node(r, k))) +
                                            1);
                    }
                }
                auto append = [&out](const std::vector<std::int32_t>& v) {
                    if (!v.empty())
                        out.Ints(v);
                };
                append(counts);
                if (faced)
                    append(sizes);
                append(nodes);
                continue;
            }
            std::vector<std::int32_t> flat(ne * npc);
            const detail::Int64View conn_values(conn);
            for (std::size_t r = 0; r < ne; ++r)
                for (std::size_t j = 0; j < npc; ++j) {
                    const std::size_t src =
                        perm != nullptr ? static_cast<std::size_t>((*perm)[j]) : j;
                    flat[r * npc + j] =
                        static_cast<std::int32_t>(part.IdOf(conn_values[r * npc + src])) + 1;
                }
            out.Ints(flat);
        }
    }

    rOs.write(out.Bytes().data(), static_cast<std::streamsize>(out.Bytes().size()));
}

// ---------------------------------------------------------------------------
// VARIABLE section writing
// ---------------------------------------------------------------------------

// One point_data/cell_data array this write collected. `mNumComponents` is
// the *written* component count (2 pads to 3, matching the geometry writer's
// own 2D-coordinate padding); `mKind` is the exact `VARIABLE` line keyword.
struct EnsightVariableToWrite {
    std::string mName;
    std::string mKind;  // "scalar", "vector", "tensor symm" or "tensor asym"
    std::size_t mNumComponents;
    bool mPerNode;
};

// EnSight's kind word and written component count for a data array's actual
// component count; `false` when the count has no EnSight representation.
bool ensight_kind_for_ncomp(std::size_t NumComponents, std::string& rKind, std::size_t& rWritten) {
    switch (NumComponents) {
        case 1:
            rKind = "scalar";
            rWritten = 1;
            return true;
        case 2:
        case 3:
            rKind = "vector";
            rWritten = 3;
            return true;
        case 6:
            rKind = "tensor symm";
            rWritten = 6;
            return true;
        case 9:
            rKind = "tensor asym";
            rWritten = 9;
            return true;
        default:
            return false;
    }
}

// The variable-file extension this write uses for a kind/location pair --
// arbitrary (the `.case` file's own declared kind is what the reader goes
// by, not the extension), but kept distinct per kind for readability on
// disk.
std::string ensight_variable_extension(const std::string& rKind, bool PerNode) {
    std::string ext = "scl";
    if (rKind == "vector")
        ext = "vec";
    else if (rKind == "tensor symm")
        ext = "tsym";
    else if (rKind == "tensor asym")
        ext = "tasym";
    return PerNode ? ext : ("e" + ext);
}

/**
 * @brief One written component's values, in EnSight file order.
 *
 * `tensor symm`'s last two components are transposed relative to meshio++'s
 * own `xx yy zz xy yz zx` convention -- `ensight_swap_tensor_symm_last_two`
 * documents why, and undoes the same transposition on read; a missing
 * trailing component (the vector-padding case) reads as `0.0`.
 * @param rMesh The mesh being written.
 * @param rVar Which array, kind and location.
 * @param Comp 0-based component index, in EnSight file order.
 * @param BlockIndex Cell block index; ignored when `rVar.mPerNode`.
 * @return One value per point (or per cell of that block).
 */
std::vector<double> ensight_variable_column(const Mesh& rMesh, const EnsightVariableToWrite& rVar,
                                            std::size_t Comp, std::size_t BlockIndex,
                                            const EnsightPart* pPart = nullptr) {
    const std::size_t mio_comp =
        (rVar.mKind == "tensor symm" && (Comp == 4 || Comp == 5)) ? (Comp == 4 ? 5 : 4) : Comp;
    const NDArray& arr =
        rVar.mPerNode ? rMesh.PointData(rVar.mName) : rMesh.CellData(rVar.mName, BlockIndex);
    const std::size_t stored_ncomp = detail::cols(arr);
    const std::size_t n = rVar.mPerNode
                              ? (pPart ? pPart->NumNodes(rMesh.NumPoints()) : rMesh.NumPoints())
                              : rMesh.Cells(BlockIndex).NumCells();
    std::vector<double> col(n);
    const detail::DoubleView arr_values(arr);
    for (std::size_t i = 0; i < n; ++i) {
        const std::size_t src =
            (rVar.mPerNode && pPart) ? static_cast<std::size_t>(pPart->Node(i)) : i;
        col[i] = mio_comp < stored_ncomp ? arr_values[src * stored_ncomp + mio_comp] : 0.0;
    }
    return col;
}

void ensight_write_variable_ascii(std::ostream& rOs, const Mesh& rMesh,
                                  const std::vector<const EnsightTypeEntry*>& rEntries,
                                  const std::vector<EnsightPart>& rParts,
                                  const EnsightVariableToWrite& rVar) {
    std::string out;
    out += "variable\n";  // description line; not re-read
    char buf[64];

    auto write_col = [&](const std::vector<double>& col) {
        for (double v : col) {
            detail::snprintf_c(buf, sizeof(buf), "%12.5e\n", v);
            out += buf;
        }
    };

    for (const EnsightPart& part : rParts) {
        out += "part\n";
        static_cast<void>(std::snprintf(buf, sizeof(buf), "%10d\n", static_cast<int>(part.mId)));
        out += buf;
        if (rVar.mPerNode) {
            out += "coordinates\n";
            for (std::size_t c = 0; c < rVar.mNumComponents; ++c)
                write_col(ensight_variable_column(rMesh, rVar, c, 0, &part));
        } else {
            for (const std::size_t bi : part.mBlocks) {
                out += rEntries[bi]->mKeyword;
                out += "\n";
                for (std::size_t c = 0; c < rVar.mNumComponents; ++c)
                    write_col(ensight_variable_column(rMesh, rVar, c, bi));
            }
        }
    }
    rOs.write(out.data(), static_cast<std::streamsize>(out.size()));
}

// A variable file has no format record: it starts with its description, and
// its encoding is its geometry file's (until v16.17.0 a "C Binary" record came
// first, which kept VTK and ParaView from reading the variables).
void ensight_write_variable_binary(std::ostream& rOs, const Mesh& rMesh,
                                   const std::vector<const EnsightTypeEntry*>& rEntries,
                                   const std::vector<EnsightPart>& rParts,
                                   const EnsightVariableToWrite& rVar, bool Fortran) {
    EnsightRecordWriter out(Fortran);
    out.Str80("variable");

    auto append_col = [&](const std::vector<double>& col) {
        std::vector<float> f(col.size());
        for (std::size_t i = 0; i < col.size(); ++i)
            f[i] = static_cast<float>(col[i]);
        out.Floats(f.data(), f.size());
    };

    for (const EnsightPart& part : rParts) {
        out.Str80("part");
        out.Int(part.mId);
        if (rVar.mPerNode) {
            out.Str80("coordinates");
            for (std::size_t c = 0; c < rVar.mNumComponents; ++c)
                append_col(ensight_variable_column(rMesh, rVar, c, 0, &part));
        } else {
            for (const std::size_t bi : part.mBlocks) {
                out.Str80(rEntries[bi]->mKeyword);
                for (std::size_t c = 0; c < rVar.mNumComponents; ++c)
                    append_col(ensight_variable_column(rMesh, rVar, c, bi));
            }
        }
    }
    rOs.write(out.Bytes().data(), static_cast<std::streamsize>(out.Bytes().size()));
}

/// Scans `rMesh`'s data maps for what this writer can express: `point_data`
/// and `cell_data` arrays of 1, 2, 3, 6 or 9 components (anything else is
/// skipped with a warning; a `cell_data` array missing from any cell block
/// is skipped too, since a variable file must cover every block the
/// geometry file does), and single-scalar `field_data` as `constant per
/// case` entries (anything else skipped with a warning).
void ensight_collect_variables(const Mesh& rMesh, std::vector<EnsightVariableToWrite>& rVars,
                               std::vector<std::pair<std::string, double>>& rConstants) {
    for (const std::string& name : rMesh.PointDataNames()) {
        const NDArray& arr = rMesh.PointData(name);
        const std::size_t ncomp = detail::cols(arr);
        std::string kind;
        std::size_t written = 0;
        if (!ensight_kind_for_ncomp(ncomp, kind, written)) {
            log::warn(
                "EnSight: skipping point data '{}' with {} components (1, 2, 3, 6 or 9 are "
                "supported)",
                name, ncomp);
            continue;
        }
        rVars.push_back({name, kind, written, true});
    }
    for (const std::string& name : rMesh.CellDataNames()) {
        if (rMesh.CellDataNumBlocks(name) != rMesh.NumCellBlocks()) {
            log::warn("EnSight: skipping cell data '{}': not present on every cell block", name);
            continue;
        }
        const NDArray& first = rMesh.CellData(name, 0);
        const std::size_t ncomp = detail::cols(first);
        std::string kind;
        std::size_t written = 0;
        if (!ensight_kind_for_ncomp(ncomp, kind, written)) {
            log::warn(
                "EnSight: skipping cell data '{}' with {} components (1, 2, 3, 6 or 9 are "
                "supported)",
                name, ncomp);
            continue;
        }
        rVars.push_back({name, kind, written, false});
    }
    for (const std::string& name : rMesh.FieldDataNames()) {
        if (name.starts_with("meshio:structured:"))
            continue;  // a `block` part, which the geometry file says
        const NDArray& arr = rMesh.FieldData(name);
        if (arr.Size() != 1) {
            log::warn(
                "EnSight: skipping field data '{}': only a single scalar can become a "
                "'constant per case'",
                name);
            continue;
        }
        rConstants.emplace_back(name, detail::read_double(arr, 0));
    }
}

}  // namespace

void write_ensight(const std::string& rPath, const Mesh& rMesh, bool binary) {
    write_ensight(rPath, rMesh, binary, /*fortran=*/false);
}

void write_ensight(const std::string& rPath, const Mesh& rMesh, bool binary, bool fortran) {
    if (fortran && !binary)
        throw WriteError("EnSight: Fortran binary is a binary encoding (binary=true)");
    bool ok = false;
    auto paths = ensight_case_geo_paths(rPath, ok);
    if (!ok)
        throw WriteError("EnSight: must specify a .case or .geo file");
    const std::string& case_path = paths.first;
    const std::string& geo_path = paths.second;
    const std::string base = ensight_basename(geo_path);
    const std::string dir = ensight_dirname(geo_path);

    if (rMesh.PointDim() > 3)
        throw WriteError("EnSight: points must have at most three components");
    const std::vector<const EnsightTypeEntry*> entries = ensight_writable_blocks(rMesh);
    const std::vector<EnsightPart> parts = ensight_plan_parts(rMesh);

    std::vector<EnsightVariableToWrite> vars;
    std::vector<std::pair<std::string, double>> constants;
    ensight_collect_variables(rMesh, vars, constants);

    {
        auto cf = detail::make_classic_ofstream(case_path, std::ios::binary);
        if (!cf)
            throw WriteError("Could not open file for writing: " + case_path);
        std::string out;
        out += "FORMAT\n";
        out += "type: ensight gold\n";
        out += "\n";
        out += "GEOMETRY\n";
        out += "model: " + base + "\n";
        if (!vars.empty() || !constants.empty()) {
            out += "\n";
            out += "VARIABLE\n";
            std::vector<std::string> pt_var_names;
            std::vector<std::string> cell_var_names;
            std::unordered_map<std::string, std::size_t> pt_var_idx;
            std::unordered_map<std::string, std::size_t> cell_var_idx;
            for (std::size_t i = 0; i < vars.size(); ++i) {
                if (vars[i].mPerNode) {
                    pt_var_names.push_back(vars[i].mName);
                    pt_var_idx[vars[i].mName] = i;
                } else {
                    cell_var_names.push_back(vars[i].mName);
                    cell_var_idx[vars[i].mName] = i;
                }
            }
            const auto pt_pairs = detail::ComplexPairIndex::Build(pt_var_names);
            const auto cell_pairs = detail::ComplexPairIndex::Build(cell_var_names);
            std::vector<std::uint8_t> emitted(vars.size(), 0);
            for (std::size_t i = 0; i < vars.size(); ++i) {
                if (emitted[i])
                    continue;
                const EnsightVariableToWrite& v = vars[i];
                const std::string ext = ensight_variable_extension(v.mKind, v.mPerNode);
                const auto& pairs = v.mPerNode ? pt_pairs : cell_pairs;
                const auto& idx_map = v.mPerNode ? pt_var_idx : cell_var_idx;
                if (const auto* pair = pairs.PairForReal(v.mName)) {
                    auto it = idx_map.find(pair->mImag);
                    if (it != idx_map.end() && vars[it->second].mKind == v.mKind &&
                        vars[it->second].mPerNode == v.mPerNode) {
                        emitted[i] = 1;
                        emitted[it->second] = 1;
                        out += "complex " + v.mKind + " per " + (v.mPerNode ? "node" : "element") +
                               ": " + pair->mBase + " " + pair->mReal + "." + ext + " " +
                               pair->mImag + "." + ext + " 0\n";
                        continue;
                    }
                }
                emitted[i] = 1;
                out += v.mKind + " per " + (v.mPerNode ? "node" : "element") + ": " + v.mName +
                       " " + v.mName + "." + ext + "\n";
            }
            for (const auto& [name, value] : constants) {
                char buf[40];
                detail::snprintf_c(buf, sizeof(buf), "%.17g", value);
                out += "constant per case: " + name + " " + buf + "\n";
            }
        }
        cf.write(out.data(), static_cast<std::streamsize>(out.size()));
    }

    auto gf = detail::make_classic_ofstream(geo_path, std::ios::binary);
    if (!gf)
        throw WriteError("Could not open file for writing: " + geo_path);
    if (binary)
        ensight_write_geo_binary(gf, rMesh, entries, parts, fortran);
    else
        ensight_write_geo_ascii(gf, rMesh, entries, parts);

    for (const EnsightVariableToWrite& v : vars) {
        const std::string ext = ensight_variable_extension(v.mKind, v.mPerNode);
        const std::string var_path = dir + v.mName + "." + ext;
        auto vf = detail::make_classic_ofstream(var_path, std::ios::binary);
        if (!vf)
            throw WriteError("Could not open file for writing: " + var_path);
        if (binary)
            ensight_write_variable_binary(vf, rMesh, entries, parts, v, fortran);
        else
            ensight_write_variable_ascii(vf, rMesh, entries, parts, v);
    }
}

struct EnsightSeriesWriter::Impl {
    std::string mCasePath, mGeoPath, mDir, mBase;
    bool mBinary = false;
    bool mFortran = false;
    std::size_t mSteps = 0;
    std::vector<double> mTimes;
    // The `VARIABLE` lines of the first step (kind, name, file), each file name with its
    // step number to be put in, and the constants.
    struct Variable {
        std::string mKind, mName, mFile;
    };
    std::vector<Variable> mVariables;
    std::vector<std::string> mConstants;
    std::size_t mPoints = 0;
    std::vector<std::size_t> mBlockCells;
    bool mClosed = false;
};

namespace {

/// `name.ext` with its step number put in as `name.NNNN.ext`.
std::string ensight_numbered_file(const std::string& rFile, std::size_t Step) {
    char digits[16];
    static_cast<void>(std::snprintf(digits, sizeof(digits), "%04zu", Step));
    const std::size_t dot = rFile.rfind('.');
    if (dot == std::string::npos)
        return rFile + "." + digits;
    return rFile.substr(0, dot) + "." + digits + rFile.substr(dot);
}

/// `name.ext` as the case file's wildcard pattern `name.****.ext`.
std::string ensight_wildcard_file(const std::string& rFile) {
    const std::size_t dot = rFile.rfind('.');
    if (dot == std::string::npos)
        return rFile + ".****";
    return rFile.substr(0, dot) + ".****" + rFile.substr(dot);
}

}  // namespace

EnsightSeriesWriter::EnsightSeriesWriter(const std::string& rPath, bool Binary, bool Fortran)
    : mpImpl(std::make_unique<Impl>()) {
    bool ok = false;
    const auto paths = ensight_case_geo_paths(rPath, ok);
    if (!ok)
        throw WriteError("EnSight: must specify a .case or .geo file");
    mpImpl->mCasePath = paths.first;
    mpImpl->mGeoPath = paths.second;
    mpImpl->mDir = ensight_dirname(paths.second);
    mpImpl->mBase = ensight_basename(paths.second);
    mpImpl->mBinary = Binary;
    mpImpl->mFortran = Fortran;
    if (Fortran && !Binary)
        throw WriteError("EnSight: Fortran binary is a binary encoding (binary=true)");
}

EnsightSeriesWriter::~EnsightSeriesWriter() = default;
EnsightSeriesWriter::EnsightSeriesWriter(EnsightSeriesWriter&&) noexcept = default;
EnsightSeriesWriter& EnsightSeriesWriter::operator=(EnsightSeriesWriter&&) noexcept = default;

void EnsightSeriesWriter::Write(double Time, const Mesh& rMesh) {
    namespace fs = std::filesystem;
    if (!mpImpl)
        throw WriteError("EnSight series: the writer was moved from");
    Impl& s = *mpImpl;
    if (s.mClosed)
        throw WriteError("EnSight series: the writer is finalized");
    if (s.mSteps >= 10000)
        throw WriteError(
            "EnSight series: at most 10000 steps (the files are numbered with four "
            "digits)");
    if (s.mSteps > 0) {
        bool same = rMesh.NumPoints() == s.mPoints && rMesh.NumCellBlocks() == s.mBlockCells.size();
        for (std::size_t b = 0; same && b < s.mBlockCells.size(); ++b)
            same = rMesh.Cells(b).NumCells() == s.mBlockCells[b];
        if (!same)
            throw WriteError("EnSight series: step " + std::to_string(s.mSteps) +
                             "'s points or cells differ from the first step's; the geometry is "
                             "written once -- write one file per step with '{step}'");
    }
    // The whole case is written beside the series files and its variable files are taken
    // from it, so the geometry and variable layouts are exactly the ones `write_ensight`
    // writes.
    const fs::path scratch = fs::path(s.mDir.empty() ? "." : s.mDir) / (s.mBase + ".series_tmp");
    std::error_code ec;
    fs::remove_all(scratch, ec);
    fs::create_directories(scratch, ec);
    if (ec)
        throw WriteError("EnSight series: could not create " + scratch.string());
    struct Cleanup {
        fs::path mDir;
        ~Cleanup() {
            std::error_code e;
            fs::remove_all(mDir, e);
        }
    } cleanup{scratch};
    const std::string scratch_case = (scratch / "s.case").string();
    write_ensight(scratch_case, rMesh, s.mBinary, s.mFortran);

    std::vector<Impl::Variable> variables;
    std::vector<std::string> constants;
    {
        auto in = detail::make_classic_ifstream(scratch_case);
        std::string line;
        bool in_variable = false;
        while (std::getline(in, line)) {
            const std::string trimmed = ensight_trim(line);
            if (trimmed == "VARIABLE") {
                in_variable = true;
                continue;
            }
            if (!in_variable || trimmed.empty())
                continue;
            if (trimmed.starts_with("constant per case:")) {
                constants.push_back(trimmed);
                continue;
            }
            const std::size_t colon = trimmed.find(':');
            if (colon == std::string::npos)
                continue;
            std::vector<std::string> tokens;
            {
                detail::TextStream toks(trimmed.substr(colon + 1));
                std::string tok;
                while (toks >> tok)
                    tokens.push_back(tok);
            }
            if (tokens.size() < 2)
                continue;
            std::string name;
            for (std::size_t k = 0; k + 1 < tokens.size(); ++k)
                name += (k ? " " : "") + tokens[k];
            variables.push_back({trimmed.substr(0, colon), name, tokens.back()});
        }
    }
    if (s.mSteps == 0) {
        s.mVariables = variables;
        s.mConstants = constants;
        s.mPoints = rMesh.NumPoints();
        for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b)
            s.mBlockCells.push_back(rMesh.Cells(b).NumCells());
        fs::rename(scratch / "s.geo", s.mGeoPath, ec);
        if (ec)
            throw WriteError("EnSight series: could not write " + s.mGeoPath);
    } else {
        bool same = variables.size() == s.mVariables.size();
        for (std::size_t k = 0; same && k < variables.size(); ++k)
            same = variables[k].mKind == s.mVariables[k].mKind &&
                   variables[k].mName == s.mVariables[k].mName;
        if (!same)
            throw WriteError("EnSight series: step " + std::to_string(s.mSteps) +
                             "'s variables differ from the first step's");
    }
    for (const Impl::Variable& v : variables) {
        fs::rename(
            scratch / v.mFile,
            fs::path(s.mDir.empty() ? "." : s.mDir) / ensight_numbered_file(v.mFile, s.mSteps), ec);
        if (ec)
            throw WriteError("EnSight series: could not write " +
                             ensight_numbered_file(v.mFile, s.mSteps));
    }
    s.mTimes.push_back(Time);
    ++s.mSteps;
}

std::size_t EnsightSeriesWriter::NumSteps() const noexcept {
    return mpImpl ? mpImpl->mSteps : 0;
}

void EnsightSeriesWriter::Finalize() {
    if (!mpImpl || mpImpl->mClosed)
        return;
    Impl& s = *mpImpl;
    if (s.mSteps == 0)
        throw WriteError("EnSight series: no step was written");
    std::string out = "FORMAT\ntype: ensight gold\n\nGEOMETRY\nmodel: " + s.mBase + "\n";
    if (!s.mVariables.empty() || !s.mConstants.empty()) {
        out += "\nVARIABLE\n";
        for (const Impl::Variable& v : s.mVariables)
            out += v.mKind + ": " + v.mName + " " + ensight_wildcard_file(v.mFile) + "\n";
        for (const std::string& c : s.mConstants)
            out += c + "\n";
    }
    out += "\nTIME\ntime set: 1\nnumber of steps: " + std::to_string(s.mSteps) +
           "\nfilename start number: 0\nfilename increment: 1\ntime values:";
    char buf[40];
    for (const double t : s.mTimes) {
        detail::snprintf_c(buf, sizeof(buf), "%.17g", t);
        out += std::string("\n") + buf;
    }
    out += "\n";
    auto f = detail::make_classic_ofstream(s.mCasePath, std::ios::binary);
    if (!f)
        throw WriteError("Could not open file for writing: " + s.mCasePath);
    f.write(out.data(), static_cast<std::streamsize>(out.size()));
    s.mClosed = true;
}

}  // namespace meshioplusplus
