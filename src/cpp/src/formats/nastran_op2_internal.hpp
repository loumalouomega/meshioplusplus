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

#pragma once

/**
 * @file formats/nastran_op2_internal.hpp
 * @brief Internal types and helpers shared across the Nastran OP2 format units.
 *
 * Format-private (not installed).
 */

#include "../detail/flat_id_map.hpp"
#include "../detail/little_endian.hpp"
#include "../detail/nastran_model_flat.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <initializer_list>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <numeric>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/formats/nastran_op2.hpp"
#include "meshioplusplus/detail/byteswap.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "meshioplusplus/detail/file_source.hpp"
#include "meshioplusplus/detail/fortran_records.hpp"
#include "meshioplusplus/detail/nastran_model.hpp"
#include "meshioplusplus/detail/provenance.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/operations/sequence.hpp"
#include "../detail/nastran_write_common.hpp"
#include "../detail/text_utils.hpp"
#include "../detail/thread_annotations.hpp"
#include "../detail/typed_view.hpp"

namespace meshioplusplus::detail::op2_detail {

constexpr const char* kOp2Who = "Nastran OP2";
inline const double kOp2Nan = std::numeric_limits<double>::quiet_NaN();
constexpr std::size_t kOp2Npos = std::numeric_limits<std::size_t>::max();
constexpr std::int32_t kOp2wDevice = 1;

[[noreturn]] void op2_fail(const std::string& rMessage);
[[noreturn]] void op2w_fail(const std::string& rMessage);
float op2w_float(double V);
void op2w_i32(std::string& rBuf, std::int64_t V);

struct Op2Words {
    int mWs = 4;
    bool mSwap = false;

    std::int64_t Int(const char* p) const {
        if (mWs == 4) {
            std::uint32_t u = 0;
            std::memcpy(&u, p, 4);
            if (mSwap)
                u = detail::bswap32(u);
            return static_cast<std::int32_t>(u);
        }
        std::uint64_t u = 0;
        std::memcpy(&u, p, 8);
        if (mSwap)
            u = detail::bswap64(u);
        return static_cast<std::int64_t>(u);
    }

    double Float(const char* p) const {
        if (mWs == 4) {
            std::uint32_t u = 0;
            std::memcpy(&u, p, 4);
            if (mSwap)
                u = detail::bswap32(u);
            return static_cast<double>(std::bit_cast<float>(u));
        }
        return Double(p);
    }

    double Double(const char* p) const {
        std::uint64_t u = 0;
        std::memcpy(&u, p, 8);
        if (mSwap)
            u = detail::bswap64(u);
        return std::bit_cast<double>(u);
    }

    std::vector<std::int64_t> Ints(const std::string& rRaw) const {
        const std::size_t n = rRaw.size() / static_cast<std::size_t>(mWs);
        std::vector<std::int64_t> out(n);
        for (std::size_t i = 0; i < n; ++i)
            out[i] = Int(rRaw.data() + i * static_cast<std::size_t>(mWs));
        return out;
    }
};

struct Op2Record {
    std::vector<std::pair<std::size_t, std::size_t>> mSpans;  // (offset, size)

    std::size_t Size() const {
        std::size_t n = 0;
        for (const auto& s : mSpans)
            n += s.second;
        return n;
    }

    std::string Join(const char* pBase) const {
        std::string out;
        out.reserve(Size());
        for (const auto& [off, size] : mSpans)
            out.append(pBase + off, size);
        return out;
    }
};

class Op2Stream {
public:
    Op2Stream(const char* pData, std::size_t Size) : mpData(pData) {
        const auto layout = detail::sniff_fortran_records(pData, Size);
        if (!layout)
            op2_fail("the file is not Fortran unformatted (no record framing)");
        mBlocks = detail::fortran_records(pData, Size, *layout, kOp2Who);
        const std::size_t first = mBlocks.front().mSize;
        if (first != 4 && first != 8)
            op2_fail("the first record is not a one-word marker");
        mWords.mWs = static_cast<int>(first);
        mWords.mSwap = layout->mBigEndian != (std::endian::native == std::endian::big);
    }

    const Op2Words& Words() const { return mWords; }
    const char* Base() const { return mpData; }
    bool Done() const { return mI >= mBlocks.size(); }

    std::int64_t Peek() const { return MarkerValue(mI); }

    std::int64_t Marker() {
        const std::int64_t v = MarkerValue(mI);
        ++mI;
        return v;
    }

    std::pair<std::size_t, std::size_t> Block() {
        if (Done())
            op2_fail("the file is truncated");
        const auto& b = mBlocks[mI++];
        return {b.mOffset, b.mSize};
    }

    Op2Record Record() {
        const std::int64_t n = Marker();
        if (n <= 0)
            op2_fail("expected a record, found marker " + std::to_string(n));
        Op2Record r;
        r.mSpans.push_back(Block());
        while (!Done()) {
            const auto& b = mBlocks[mI];
            if (b.mSize != static_cast<std::size_t>(mWords.mWs) || MarkerValue(mI) <= 0)
                break;
            ++mI;
            r.mSpans.push_back(Block());
        }
        return r;
    }

private:
    std::int64_t MarkerValue(std::size_t Index) const {
        if (Index >= mBlocks.size())
            op2_fail("the file is truncated");
        const auto& b = mBlocks[Index];
        if (b.mSize != static_cast<std::size_t>(mWords.mWs))
            op2_fail("expected a marker at byte " + std::to_string(b.mOffset - 4) + ", found a " +
                     std::to_string(b.mSize) + "-byte record");
        return mWords.Int(mpData + b.mOffset);
    }

    const char* mpData;
    std::vector<detail::FortranRecord> mBlocks;
    Op2Words mWords;
    std::size_t mI = 0;
};

struct Op2Table {
    std::string mName;
    std::vector<std::pair<std::int64_t, Op2Record>> mRecords;  // (mark, record)
};

struct Op2Grids {
    std::vector<std::int64_t> mIds, mCp, mCd;
    std::vector<double> mXyz;
    std::unordered_set<std::int64_t> mScalarPoints;
    std::vector<detail::NastranCoordCard> mCords;
};

struct Op2wValueMember {
    const char* mName;
    std::size_t mWord;
    double mDefault;
    bool mInt;
};

struct Op2wValueCard {
    const char* mCard;
    std::vector<Op2wValueMember> mMembers;
};

struct Op2Member {
    std::size_t mWord;
    std::size_t mImag;
    std::string mName;
};

using Op2Layout = std::vector<Op2Member>;

enum class Op2Values {
    Row,      // one entry per element, members at fixed words
    Ply,      // one entry per ply of a composite element: word 1 is the ply
    Station,  // one entry per station along a bar (CBAR type 100), in order
    Blocks,   // one entry per element made of node blocks, each led by its GRID:
              // the centre then the corners, or a beam's stations
};

struct Op2ElementLayout {
    Op2Values mKind = Op2Values::Row;
    Op2Layout mMembers;       // Blocks: the word within a block (its GRID is word 0)
    std::size_t mFirst = 0;   // Blocks: word of the first block
    std::size_t mBlock = 0;   // Blocks: words per block
    std::size_t mBlocks = 1;  // Blocks: blocks per element
    bool mStations = false;   // Blocks: beam stations rather than centre + corners
    bool mCentre = true;      // Blocks: the first block is the element centre
};

enum class Op2Family { Stress, Force, Flux, Energy };

struct Op2wRowBuf {
    explicit Op2wRowBuf(std::size_t Size) : mWords(Size, 0u) {}
    void I(std::size_t At, std::int64_t V) { mWords[At] = static_cast<std::uint32_t>(V); }
    void F(std::size_t At, double V) { mWords[At] = std::bit_cast<std::uint32_t>(op2w_float(V)); }
    void Append(std::string& rOut) const {
        for (const std::uint32_t w : mWords)
            op2w_i32(rOut, static_cast<std::int32_t>(w));
    }
    std::vector<std::uint32_t> mWords;
};

enum Op2wProp {
    kOp2wNoProp = -1,
    kOp2wProd = 0,
    kOp2wPshell,
    kOp2wPsolid,
    kOp2wPtube,
    kOp2wPelas,
    kOp2wPdamp,
    kOp2wPbar,
    kOp2wPcomp,
    kOp2wPbeam,
    kOp2wPbush,
    kOp2wPvisc,
    kOp2wPshear,
    kOp2wPgap,
    kOp2wPmass,
    kOp2wPbarl,
    kOp2wPbeaml,
    kOp2wPcompg
};

// The property cards' names, in the order of `Op2wProp`.
constexpr const char* kOp2wPropNames[] = {"PROD", "PSHELL", "PSOLID", "PTUBE",  "PELAS", "PDAMP",
                                          "PBAR", "PCOMP",  "PBEAM",  "PBUSH",  "PVISC", "PSHEAR",
                                          "PGAP", "PMASS",  "PBARL",  "PBEAML", "PCOMPG"};
constexpr int kOp2wHexa20[20] = {0,  1,  2,  3,  4,  5,  6,  7,  8,  9,
                                 10, 11, 16, 17, 18, 19, 12, 13, 14, 15};
constexpr int kOp2wPenta15[15] = {0, 1, 2, 3, 4, 5, 6, 7, 8, 12, 13, 14, 9, 10, 11};

struct Op2wCard {
    const char* mName;
    std::int32_t mK1, mK2, mK3;
    std::size_t mSize;    // record words
    std::size_t mLinear;  // nodes of the linear card
    std::size_t mFirst;   // first node word
    const int* mPerm;     // to Nastran's order for the quadratic cell
    Op2wProp mProp;
    std::size_t mCorners;  // corner nodes with results (solids)
};

constexpr Op2wCard kOp2wCards[] = {
    {"CBAR", 2408, 24, 180, 16, 2, 2, nullptr, kOp2wPbar, 0},
    {"CBEAM", 5408, 54, 261, 18, 2, 2, nullptr, kOp2wPbeam, 0},
    {"CBUSH", 2608, 26, 60, 14, 2, 2, nullptr, kOp2wPbush, 0},
    {"CDAMP1", 201, 2, 69, 6, 2, 2, nullptr, kOp2wPdamp, 0},
    {"CDAMP2", 301, 3, 70, 6, 2, 2, nullptr, kOp2wNoProp, 0},
    {"CELAS1", 601, 6, 73, 6, 2, 2, nullptr, kOp2wPelas, 0},
    {"CELAS2", 701, 7, 74, 8, 2, 2, nullptr, kOp2wNoProp, 0},
    {"CGAP", 1908, 19, 104, 9, 2, 2, nullptr, kOp2wPgap, 0},
    {"CHEXA", 7308, 73, 253, 22, 8, 2, kOp2wHexa20, kOp2wPsolid, 8},
    {"CMASS1", 1001, 10, 65, 6, 2, 2, nullptr, kOp2wPmass, 0},
    {"CMASS2", 1101, 11, 66, 6, 2, 2, nullptr, kOp2wNoProp, 0},
    {"CONM1", 1401, 14, 63, 24, 1, 1, nullptr, kOp2wNoProp, 0},
    {"CONM2", 1501, 15, 64, 13, 1, 1, nullptr, kOp2wNoProp, 0},
    {"CONROD", 1601, 16, 47, 8, 2, 1, nullptr, kOp2wNoProp, 0},
    {"CPENTA", 4108, 41, 280, 17, 6, 2, kOp2wPenta15, kOp2wPsolid, 6},
    {"CPYRAM", 17200, 172, 1000, 16, 5, 2, nullptr, kOp2wPsolid, 5},
    {"CQUAD", 9108, 91, 507, 11, 4, 2, nullptr, kOp2wPshell, 0},
    {"CQUAD4", 2958, 51, 177, 14, 4, 2, nullptr, kOp2wPshell, 0},
    {"CQUAD8", 4701, 47, 326, 17, 4, 2, nullptr, kOp2wPshell, 0},
    {"CROD", 3001, 30, 48, 4, 2, 2, nullptr, kOp2wProd, 0},
    {"CSHEAR", 3101, 31, 61, 6, 4, 2, nullptr, kOp2wPshear, 0},
    {"CTETRA", 5508, 55, 217, 12, 4, 2, nullptr, kOp2wPsolid, 4},
    {"CTRIA3", 5959, 59, 282, 13, 3, 2, nullptr, kOp2wPshell, 0},
    {"CTRIA6", 4801, 48, 327, 14, 3, 2, nullptr, kOp2wPshell, 0},
    {"CTUBE", 3701, 37, 49, 4, 2, 2, nullptr, kOp2wPtube, 0},
    {"CVISC", 3901, 39, 50, 4, 2, 2, nullptr, kOp2wPvisc, 0},
    {"PLOTEL", 5201, 52, 11, 3, 2, 1, nullptr, kOp2wNoProp, 0},
};

constexpr std::size_t kOp2wNumCards = sizeof(kOp2wCards) / sizeof(kOp2wCards[0]);
using Op2wBlock = detail::NastranWriteBlock;
using Op2wRow = detail::NastranWriteRow;
using Op2wValues = detail::NastranValues;
using Op2wArrays = detail::NastranArrays;

struct Op2wCord {
    std::int64_t mCid = 0;
    int mType = 1;
    double mA[3] = {0, 0, 0};
    double mX[3] = {1, 0, 0};
    double mY[3] = {0, 1, 0};
    double mZ[3] = {0, 0, 1};
};

class Op2wModel {
public:
    explicit Op2wModel(const Mesh& rMesh);
    const detail::NastranSignature& Signature() const { return mSignature; }
    void ToOutput(std::vector<double>& rValues) const;
    bool HasOutputSystems() const { return !mCords.empty(); }
    const std::vector<std::int64_t>& Cd() const { return mCd; }
    const Op2wCord& OutputSystem(std::size_t Point) const { return mCords[mCordAt.at(mCd[Point])]; }
    const std::vector<double>& BasicPoints() const { return mPoints; }
    std::size_t NumPoints() const { return mNpoints; }
    const std::vector<std::int64_t>& NodeIds() const { return mNodeIds; }
    const std::vector<Op2wBlock>& Blocks() const { return mBlocks; }
    const std::vector<Op2wRow>& Rows(std::size_t Card) const { return mRows[Card]; }
    const std::set<std::string>& Skipped() const { return mSkipped; }
    const std::set<std::string>& Unwritten() const { return mUnwritten; }
    bool HasProperties() const;
    std::string Geom1() const;
    std::string Geom2() const;
    std::string Ept() const;
    std::map<std::int64_t, std::string> MaterialCards() const;
    std::string Mpt() const;

private:
    detail::NastranSignature mSignature;
    std::size_t mNpoints = 0;
    std::vector<double> mPoints;
    std::vector<std::int64_t> mCp;
    std::vector<std::int64_t> mCd;
    std::map<std::int64_t, std::size_t> mCordAt;
    std::vector<double> mLocal;
    std::vector<Op2wCord> mCords;
    std::vector<std::int64_t> mNodeIds;
    std::vector<Op2wBlock> mBlocks;
    std::vector<std::vector<Op2wRow>> mRows;
    std::set<std::int64_t> mProps[17];
    std::set<std::string> mSkipped;
    std::set<std::string> mUnwritten;
    Op2wValues mValues;
    detail::NastranPlies mPlies;
    Op2wArrays mArrays;
    Op2wArrays mBushes;
    Op2wArrays mPbarl;
    Op2wArrays mPbeaml;
    Op2wArrays mPcompg;
};

// Reader table helpers (nastran_op2_tables.cpp)
std::vector<Op2Table> op2_parse(Op2Stream& rS);
Op2Grids op2_read_grids(const Op2Stream& rS, const std::vector<Op2Table>& rTables);
bool op2_bgpdt_grids(const Op2Stream& rS, const std::vector<Op2Table>& rTables, Op2Grids& rOut);
std::vector<detail::NastranCardRows> op2_read_elements(
    const Op2Stream& rS, const std::vector<Op2Table>& rTables,
    const detail::FlatIdMap<std::size_t>& rGrids, std::vector<std::vector<std::int64_t>>& rComps,
    std::vector<std::vector<double>>& rBar);
std::map<std::int64_t, std::string> op2_read_properties(const Op2Stream& rS,
                                                        const std::vector<Op2Table>& rTables);
void op2_add_property_values(Mesh& rMesh, const Op2Stream& rS,
                             const std::vector<Op2Table>& rTables);
void op2_add_pcomp_values(Mesh& rMesh, const Op2Stream& rS, const std::vector<Op2Table>& rTables);
void op2_add_pbeam_values(Mesh& rMesh, const Op2Stream& rS, const std::vector<Op2Table>& rTables);
void op2_add_bush_values(Mesh& rMesh, const Op2Stream& rS, const std::vector<Op2Table>& rTables);
void op2_add_line_values(Mesh& rMesh, const Op2Stream& rS, const std::vector<Op2Table>& rTables);
const std::vector<Op2wValueCard>& op2w_value_cards();
const Op2wValueCard& op2w_value_card(const char* pCard);
const std::map<std::string, std::size_t>& op2_section_dims();
std::size_t op2_pbeam_slot(std::size_t I, std::size_t N);

// Reader result-layout helpers (nastran_op2.cpp)
std::int64_t op2_corner_nodes(std::int64_t Type);
std::int64_t op2_solid_nodes(std::int64_t Type);
std::optional<Op2ElementLayout> op2_element_layout(Op2Family Family, std::int64_t Type,
                                                   std::int64_t NumWide, std::int64_t SCode,
                                                   bool Complex, bool MagPhase);

// Writer framing & geometry helpers (nastran_op2_write.cpp)
void op2w_marker(std::string& rOut, std::int32_t V);
std::string op2w_table(const std::string& rName, const std::vector<std::string>& rRecords);
std::string op2w_file_header();
void op2w_vector_to_local(const Op2wCord& rC, const double* pPoint, const double* pV, double* pOut);

}  // namespace meshioplusplus::detail::op2_detail
