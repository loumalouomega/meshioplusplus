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
#include "nastran_op2_internal.hpp"

namespace meshioplusplus::detail::op2_detail {




[[noreturn]] void op2_fail(const std::string& rMessage) {
    throw ReadError(std::string(kOp2Who) + ": " + rMessage);
}

// --- words ---------------------------------------------------------------------------


// --- framing -------------------------------------------------------------------------

// A Nastran string: 8-byte words hold 4 characters then 4 blanks in NX 64-bit
// files (interlaced) and 8 characters in MSC ones.
std::string op2_text(const std::string& rRaw, int Ws) {
    if (Ws == 8 && rRaw.size() % 8 == 0 && rRaw.size() >= 16) {
        bool interlaced = rRaw.compare(8, 4, "    ") != 0;
        for (std::size_t k = 0; interlaced && k < rRaw.size(); k += 8)
            interlaced = rRaw.compare(k + 4, 4, "    ") == 0;
        if (interlaced) {
            std::string out;
            for (std::size_t k = 0; k < rRaw.size(); k += 8)
                out.append(rRaw, k, 4);
            return out;
        }
    }
    return rRaw;
}

std::string op2_strip(const std::string& rS) {
    return meshioplusplus::detail::TextUtils::Trim(
        rS, meshioplusplus::detail::TextUtils::kClassicSpace);
}


std::vector<Op2Table> op2_parse(Op2Stream& rS) {
    if (rS.Peek() == 3) {  // PARAM,POST,-1 header: date, tape code, version
        rS.Marker();
        rS.Block();
        rS.Marker();
        rS.Block();
        rS.Record();
        if (rS.Marker() != -1 || rS.Marker() != 0)
            op2_fail("the file header is not closed by the markers -1, 0");
    }
    std::vector<Op2Table> tables;
    while (!rS.Done()) {
        std::int64_t m = rS.Peek();
        if (m == 0) {
            rS.Marker();
            continue;
        }
        if (m < 0)
            op2_fail("expected a table name, found marker " + std::to_string(m));
        Op2Table t;
        t.mName = op2_strip(op2_text(rS.Record().Join(rS.Base()), rS.Words().mWs).substr(0, 8));
        std::int64_t mark = 0;
        while (true) {
            if (rS.Done())
                op2_fail("table " + t.mName + " is truncated");
            m = rS.Peek();
            if (m == 0) {
                rS.Marker();
                break;
            }
            if (m == -1) {
                rS.Marker();
                mark = -1;
                continue;
            }
            if (m < 0) {
                const std::int64_t a = rS.Marker(), b = rS.Marker(), c = rS.Marker();
                if (b != 1 || (c != 0 && c != 1))
                    op2_fail("table " + t.mName + ": malformed marker triple (" +
                             std::to_string(a) + ", " + std::to_string(b) + ", " +
                             std::to_string(c) + ")");
                mark = m;
                continue;
            }
            t.mRecords.emplace_back(mark, rS.Record());
        }
        tables.push_back(std::move(t));
    }
    return tables;
}

// --- geometry ------------------------------------------------------------------------

struct Op2ElementSpec {
    int mK1, mK2;
    const char* mCard;
    int mSizes[3];
    int mNumSizes;
    int mFirst;    // word of the first node
    int mCount;    // nodes
    int mPidWord;  // -1: none
};

// Where versions wrote different sizes (NX and MSC CQUAD4: 14 and 15 words) the
// first size whose entries validate (increasing ids, corners that are GRIDs)
// wins, in pyNastran's order.
constexpr Op2ElementSpec kOp2Elements[] = {
    {2408, 24, "CBAR", {16}, 1, 2, 2, 1},
    {5408, 54, "CBEAM", {18}, 1, 2, 2, 1},
    {2608, 26, "CBUSH", {14}, 1, 2, 2, 1},
    {201, 2, "CDAMP1", {6}, 1, 2, 2, 1},
    {301, 3, "CDAMP2", {6}, 1, 2, 2, -1},
    {601, 6, "CELAS1", {6}, 1, 2, 2, 1},
    {701, 7, "CELAS2", {8}, 1, 2, 2, -1},
    {1001, 10, "CMASS1", {6}, 1, 2, 2, 1},
    {1101, 11, "CMASS2", {6}, 1, 2, 2, -1},
    {1401, 14, "CONM1", {24}, 1, 1, 1, -1},
    {1501, 15, "CONM2", {13}, 1, 1, 1, -1},
    {1601, 16, "CONROD", {8}, 1, 1, 2, -1},
    {4108, 41, "CPENTA", {17}, 1, 2, 15, 1},
    {17200, 172, "CPYRAM", {16}, 1, 2, 13, 1},
    {9108, 91, "CQUAD", {11}, 1, 2, 9, 1},
    {2958, 51, "CQUAD4", {14, 15}, 2, 2, 4, 1},
    {4701, 47, "CQUAD8", {17, 16, 18}, 3, 2, 8, 1},
    {8009, 80, "CQUADR", {14, 15}, 2, 2, 4, 1},
    {3001, 30, "CROD", {4}, 1, 2, 2, 1},
    {3101, 31, "CSHEAR", {6}, 1, 2, 4, 1},
    {7308, 73, "CHEXA", {22}, 1, 2, 20, 1},
    {5508, 55, "CTETRA", {12}, 1, 2, 10, 1},
    {5959, 59, "CTRIA3", {13, 14}, 2, 2, 3, 1},
    {4801, 48, "CTRIA6", {13, 14, 15}, 3, 2, 6, 1},
    {9200, 92, "CTRIAR", {13, 14}, 2, 2, 3, 1},
    {3701, 37, "CTUBE", {4}, 1, 2, 2, 1},
    {3901, 39, "CVISC", {4}, 1, 2, 2, 1},
    {1908, 19, "CGAP", {9}, 1, 2, 2, 1},
    {5201, 52, "PLOTEL", {3}, 1, 1, 2, -1},
    // NX 2019 and later write CQUAD4/CTRIA3 as these (pyNastran's CQUADRN/CTRIARN)
    {15401, 154, "CQUAD4", {14, 15}, 2, 2, 4, 1},
    {15301, 153, "CTRIA3", {13, 14}, 2, 2, 3, 1},
};

// Every layout count fits its size array: the record loop indexes `mSizes` by it.
constexpr bool op2_element_sizes_fit() {
    for (const Op2ElementSpec& e : kOp2Elements)
        if (e.mNumSizes < 1 || e.mNumSizes > static_cast<int>(std::size(e.mSizes)))
            return false;
    return true;
}
static_assert(op2_element_sizes_fit(), "kOp2Elements: mNumSizes exceeds mSizes");

// Element records without a cell type, named in the warning.
constexpr std::tuple<int, int, const char*> kOp2NamedElements[] = {
    {801, 8, "CELAS3"},   {901, 9, "CELAS4"},     {401, 4, "CDAMP3"},    {501, 5, "CDAMP4"},
    {1201, 12, "CMASS3"}, {1301, 13, "CMASS4"},   {5608, 56, "CBUSH1D"}, {6108, 61, "CTRIAX6"},
    {9008, 90, "CQUADX"}, {10108, 101, "CTRIAX"},
};

enum class Op2PropLayout { Fixed, Sizes, Pcomp, Pcompg, Terminated };

struct Op2PropertySpec {
    int mK1, mK2;
    const char* mCard;
    Op2PropLayout mLayout;
    int mSizes[4];
    int mNumSizes;
};

constexpr Op2PropertySpec kOp2Properties[] = {
    {2302, 23, "PSHELL", Op2PropLayout::Fixed, {11}, 1},
    {2402, 24, "PSOLID", Op2PropLayout::Fixed, {7}, 1},
    {902, 9, "PROD", Op2PropLayout::Fixed, {6}, 1},
    {1002, 10, "PSHEAR", Op2PropLayout::Fixed, {6}, 1},
    {1602, 16, "PTUBE", Op2PropLayout::Fixed, {5}, 1},
    {52, 20, "PBAR", Op2PropLayout::Fixed, {19}, 1},
    {5402, 54, "PBEAM", Op2PropLayout::Fixed, {197}, 1},
    {302, 3, "PELAS", Op2PropLayout::Fixed, {4}, 1},
    {1802, 18, "PVISC", Op2PropLayout::Fixed, {3}, 1},
    {202, 2, "PDAMP", Op2PropLayout::Fixed, {2}, 1},
    {402, 4, "PMASS", Op2PropLayout::Fixed, {2}, 1},
    {2102, 21, "PGAP", Op2PropLayout::Fixed, {11}, 1},
    {4706, 47, "PLSOLID", Op2PropLayout::Fixed, {7}, 1},
    {4606, 46, "PLPLANE", Op2PropLayout::Fixed, {11}, 1},
    {1402, 14, "PBUSH", Op2PropLayout::Sizes, {18, 23, 24, 27}, 4},
    {2706, 27, "PCOMP", Op2PropLayout::Pcomp, {}, 0},
    {15006, 150, "PCOMPG", Op2PropLayout::Pcompg, {}, 0},
    {9102, 91, "PBARL", Op2PropLayout::Terminated, {}, 0},
    {9202, 92, "PBEAML", Op2PropLayout::Terminated, {}, 0},
};

// A card record: its key and its raw bytes (key included).
struct Op2CardRecord {
    std::int64_t mK1, mK2, mK3;
    std::string mRaw;
};

std::vector<Op2CardRecord> op2_geometry_records(const Op2Stream& rS,
                                                const std::vector<Op2Table>& rTables,
                                                const std::vector<std::string>& rPrefixes) {
    const Op2Words& w = rS.Words();
    const auto ws = static_cast<std::size_t>(w.mWs);
    std::vector<Op2CardRecord> out;
    for (const Op2Table& t : rTables) {
        bool match = false;
        for (const std::string& p : rPrefixes)
            match = match || t.mName.compare(0, p.size(), p) == 0;
        if (!match)
            continue;
        for (const auto& [mark, rec] : t.mRecords) {
            const std::size_t size = rec.Size();
            if (mark > -3 || size < 3 * ws || size % ws)
                continue;
            std::string raw = rec.Join(rS.Base());
            out.push_back({w.Int(raw.data()), w.Int(raw.data() + ws), w.Int(raw.data() + 2 * ws),
                           std::move(raw)});
        }
    }
    return out;
}


// CORD1R/C/S entries are `cid, type, 1|2, g1, g2, g3` (6 words); CORD2R/C/S
// entries `cid, type, 2, rid, a1..c3` (13 words, the coordinates in the
// file's precision) or, in 32-bit files, 22 words with the coordinates as
// doubles (NX's GEOM1N). Returns false when no layout fits.
bool op2_cord_rows(const Op2Words& rW, const std::string& rRaw, int Type, bool ByGrids,
                   std::vector<detail::NastranCoordCard>& rOut) {
    const auto ws = static_cast<std::size_t>(rW.mWs);
    const char* body = rRaw.data() + 3 * ws;
    const std::size_t nwords = (rRaw.size() - 3 * ws) / ws;
    const std::vector<std::size_t> layouts =
        ByGrids ? std::vector<std::size_t>{6} : std::vector<std::size_t>{13, 22};
    for (std::size_t size : layouts) {
        if ((size == 22 && ws != 4) || nwords == 0 || nwords % size)
            continue;
        std::vector<detail::NastranCoordCard> cards(nwords / size);
        bool ok = true;
        for (std::size_t i = 0; i < cards.size() && ok; ++i) {
            const char* e = body + i * size * ws;
            detail::NastranCoordCard& c = cards[i];
            c.mCid = rW.Int(e);
            c.mType = Type;
            c.mByGrids = ByGrids;
            ok = c.mCid > 0;
            if (ByGrids) {
                // The two flag words vary (pyNastran has seen 1 or 2 for a CORD1C).
                for (int k = 0; k < 3; ++k) {
                    c.mGrids[k] = rW.Int(e + (static_cast<std::size_t>(3 + k)) * ws);
                    ok = ok && c.mGrids[k] > 0;
                }
            } else {
                ok = ok && rW.Int(e + ws) == Type;
                c.mRid = rW.Int(e + 3 * ws);
                for (std::size_t k = 0; k < 9; ++k)
                    c.mAbc[k] = size == 13 ? rW.Float(e + (4 + k) * ws) : rW.Double(e + 16 + 8 * k);
                ok = ok && c.mRid >= 0;
            }
        }
        if (!ok)
            continue;
        rOut.insert(rOut.end(), cards.begin(), cards.end());
        return true;
    }
    return false;
}

// Entries are `id, cp, x, y, z, cd, ps, seid`: 8 words, the coordinates in the
// file's precision; or, in 32-bit files, 11 words with the coordinates as
// doubles (NX writes them under the key (4501, 45, 1120001)).
bool op2_grid_rows(const Op2Words& rW, const std::string& rRaw, std::int64_t K3, Op2Grids& rOut) {
    const auto ws = static_cast<std::size_t>(rW.mWs);
    const char* body = rRaw.data() + 3 * ws;
    const std::size_t nwords = (rRaw.size() - 3 * ws) / ws;
    const std::vector<std::size_t> layouts =
        K3 != 1120001 ? std::vector<std::size_t>{8, 11} : std::vector<std::size_t>{11, 8};
    for (std::size_t size : layouts) {
        if (size == 11 && ws != 4)
            continue;
        if (nwords == 0 || nwords % size)
            continue;
        const std::size_t n = nwords / size;
        const std::size_t stride = size * ws;
        std::vector<std::int64_t> id(n), cp(n), cd(n);
        std::vector<double> xyz(3 * n);
        bool ok = true;
        for (std::size_t i = 0; i < n && ok; ++i) {
            const char* e = body + i * stride;
            id[i] = rW.Int(e);
            cp[i] = rW.Int(e + ws);
            for (std::size_t k = 0; k < 3; ++k)
                xyz[3 * i + k] = size == 8 ? rW.Float(e + (2 + k) * ws) : rW.Double(e + 8 + 8 * k);
            cd[i] = rW.Int(e + (size == 8 ? 5 * ws : 32));
            // A fluid (acoustic) GRID's CD is -1: it has no output system.
            ok = id[i] > 0 && (i == 0 || id[i] > id[i - 1]) && cd[i] >= -1;
            cd[i] = std::max<std::int64_t>(cd[i], 0);
        }
        if (!ok)
            continue;
        rOut.mIds.insert(rOut.mIds.end(), id.begin(), id.end());
        rOut.mCp.insert(rOut.mCp.end(), cp.begin(), cp.end());
        rOut.mCd.insert(rOut.mCd.end(), cd.begin(), cd.end());
        rOut.mXyz.insert(rOut.mXyz.end(), xyz.begin(), xyz.end());
        return true;
    }
    return false;
}

Op2Grids op2_read_grids(const Op2Stream& rS, const std::vector<Op2Table>& rTables) {
    const Op2Words& w = rS.Words();
    Op2Grids g;
    for (const Op2CardRecord& r : op2_geometry_records(rS, rTables, {"GEOM1"})) {
        if (r.mK1 == 4501 && r.mK2 == 45) {
            if (!op2_grid_rows(w, r.mRaw, r.mK3, g))
                log::warn("{}: a GRID record of {} words matches no GRID layout; skipped", kOp2Who,
                          r.mRaw.size() / static_cast<std::size_t>(w.mWs) - 3);
            continue;
        }
        // CORD1C/R/S and CORD2C/R/S, keyed (1701, 17), (1801, 18), (1901, 19),
        // (2001, 20), (2101, 21), (2201, 22).
        static const std::map<std::pair<std::int64_t, std::int64_t>, std::pair<int, bool>> cords =
            {{{1701, 17}, {2, true}},  {{1801, 18}, {1, true}},  {{1901, 19}, {3, true}},
             {{2001, 20}, {2, false}}, {{2101, 21}, {1, false}}, {{2201, 22}, {3, false}}};
        const auto cord = cords.find({r.mK1, r.mK2});
        if (cord != cords.end() &&
            !op2_cord_rows(w, r.mRaw, cord->second.first, cord->second.second, g.mCords))
            log::warn(
                "{}: a coordinate system record ({}, {}) of {} words matches no layout; "
                "skipped",
                kOp2Who, r.mK1, r.mK2, r.mRaw.size() / static_cast<std::size_t>(w.mWs) - 3);
    }
    for (const Op2CardRecord& r : op2_geometry_records(rS, rTables, {"GEOM2", "GEOM1"}))
        if ((r.mK1 == 5551 && r.mK2 == 49) || (r.mK1 == 707 && r.mK2 == 7)) {
            const auto words = w.Ints(r.mRaw);
            for (std::size_t i = 3; i < words.size(); ++i)
                g.mScalarPoints.insert(words[i]);
        }
    return g;
}

// The first record of mark `Mark` of the first table whose name starts with
// `Prefix`, or nullptr.
const Op2Record* op2_table_record(const std::vector<Op2Table>& rTables, std::string_view Prefix,
                                  std::int64_t Mark) {
    for (const Op2Table& t : rTables) {
        if (t.mName.compare(0, Prefix.size(), Prefix) != 0)
            continue;
        for (const auto& [mark, rec] : t.mRecords)
            if (mark == Mark)
                return &rec;
        return nullptr;
    }
    return nullptr;
}

// The grid points of a file without GEOM1, from its basic grid point table
// (BGPDT/BGPDTS): basic coordinates and output system per point. BGPDTS rows
// are `cd, x, y, z` in internal order, named by EQEXIN (pairs `id, internal
// sequence` and `id, 10 * sil + type`: type 2 is a scalar point); NX's BGPDT
// rows carry the id: `cd, sil, id, 61, ps, 0, x, y, z` with the coordinates
// as doubles. Returns false when there is none or it matches no layout.
bool op2_bgpdt_grids(const Op2Stream& rS, const std::vector<Op2Table>& rTables, Op2Grids& rOut) {
    const Op2Words& w = rS.Words();
    const auto ws = static_cast<std::size_t>(w.mWs);
    const Op2Record* header = op2_table_record(rTables, "BGPDT", -1);
    const Op2Record* data = op2_table_record(rTables, "BGPDT", -3);
    if (header == nullptr || data == nullptr || header->Size() < 2 * ws)
        return false;
    const std::string head = header->Join(rS.Base());
    const std::string raw = data->Join(rS.Base());
    const std::int64_t n = w.Int(head.data() + ws);
    if (n <= 0 || raw.size() % static_cast<std::size_t>(n))
        return false;
    const auto count = static_cast<std::size_t>(n);
    const std::size_t row = raw.size() / count;  // bytes per point
    std::vector<std::int64_t> ids(count, 0);
    std::vector<char> scalar(count, 0);
    if (row == 4 * ws) {
        const Op2Record* order = op2_table_record(rTables, "EQEXIN", -3);
        const Op2Record* kinds = op2_table_record(rTables, "EQEXIN", -4);
        if (order == nullptr || kinds == nullptr)
            return false;
        const auto seq = w.Ints(order->Join(rS.Base()));
        const auto type = w.Ints(kinds->Join(rS.Base()));
        std::unordered_map<std::int64_t, std::int64_t> type_of;
        for (std::size_t i = 0; i + 1 < type.size(); i += 2)
            type_of[type[i]] = type[i + 1] % 10;
        for (std::size_t i = 0; i + 1 < seq.size(); i += 2) {
            const std::int64_t k = seq[i + 1] - 1;
            if (k < 0 || k >= n)
                return false;
            ids[static_cast<std::size_t>(k)] = seq[i];
            scalar[static_cast<std::size_t>(k)] = static_cast<char>(type_of[seq[i]] == 2 ? 1 : 0);
        }
    } else if (row != std::size_t{12} * 4 && !(ws == 8 && row == std::size_t{9} * 8)) {
        return false;
    }
    for (std::size_t k = 0; k < count; ++k) {
        const char* e = raw.data() + k * row;
        const std::int64_t id = row == 4 * ws ? ids[k] : w.Int(e + 2 * ws);
        if (id <= 0)
            return false;
        if (scalar[k]) {
            rOut.mScalarPoints.insert(id);
            continue;
        }
        rOut.mIds.push_back(id);
        rOut.mCp.push_back(0);
        rOut.mCd.push_back(std::max<std::int64_t>(w.Int(e), 0));
        for (std::size_t d = 0; d < 3; ++d)
            rOut.mXyz.push_back(row == 4 * ws ? w.Float(e + (1 + d) * ws)
                                              : w.Double(e + 6 * ws + 8 * d));
    }
    return !rOut.mIds.empty();
}

/// The fields a card's rows carry besides their nodes, as `op2_read_elements` reads them.
enum class Op2Fields { None, Cbar, Cbeam, Cgap, Cbush, Celas2, Scalar1, Conm1 };

/// `pCard`'s fields, named once per record: comparing the name on every row cost one
/// `strcmp` per row and card, whose count then hung on where the linker put the literals.
Op2Fields op2_fields_of(const char* pCard) {
    static constexpr std::pair<const char*, Op2Fields> card_fields[] = {
        {"CBAR", Op2Fields::Cbar},      {"CBEAM", Op2Fields::Cbeam},
        {"CGAP", Op2Fields::Cgap},      {"CBUSH", Op2Fields::Cbush},
        {"CELAS2", Op2Fields::Celas2},  {"CDAMP2", Op2Fields::Scalar1},
        {"CMASS2", Op2Fields::Scalar1}, {"CONM1", Op2Fields::Conm1}};
    for (const auto& [name, fields] : card_fields)
        if (std::strcmp(pCard, name) == 0)
            return fields;
    return Op2Fields::None;
}

std::vector<detail::NastranCardRows> op2_read_elements(
    const Op2Stream& rS, const std::vector<Op2Table>& rTables,
    const std::unordered_set<std::int64_t>& rGrids, std::vector<std::vector<std::int64_t>>& rComps,
    std::vector<std::vector<double>>& rBar) {
    const Op2Words& w = rS.Words();
    std::map<std::string, detail::NastranCardRows> cards;
    // Per card, two components per element: a spring's or damper's at each end.
    std::map<std::string, std::vector<std::int64_t>> comps;
    // Per CBAR, twelve doubles per element: its orientation, G0, pins and offsets.
    std::map<std::string, std::vector<double>> bars;
    std::vector<std::string> skipped;
    std::size_t grid_oriented = 0;     // CBEAMs whose X vector is not read
    std::size_t element_oriented = 0;  // CBUSHes oriented by their element system
    std::size_t conm1_oriented = 0;    // CONM1s whose mass matrix is in another system
    for (const Op2CardRecord& r : op2_geometry_records(rS, rTables, {"GEOM2"})) {
        if ((r.mK1 == 65535 && r.mK2 == 65535) || (r.mK1 == 5551 && r.mK2 == 49) ||
            (r.mK1 == 707 && r.mK2 == 7))
            continue;
        const Op2ElementSpec* spec = nullptr;
        for (const Op2ElementSpec& e : kOp2Elements)
            if (e.mK1 == r.mK1 && e.mK2 == r.mK2) {
                spec = &e;
                break;
            }
        if (spec == nullptr) {
            std::string name = "(" + std::to_string(r.mK1) + "," + std::to_string(r.mK2) + "," +
                               std::to_string(r.mK3) + ")";
            for (const auto& [k1, k2, n] : kOp2NamedElements)
                if (k1 == r.mK1 && k2 == r.mK2)
                    name = n;
            if (std::find(skipped.begin(), skipped.end(), name) == skipped.end())
                skipped.push_back(name);
            continue;
        }
        const std::vector<std::int64_t> all = w.Ints(r.mRaw);
        const std::vector<std::int64_t> words(all.begin() + 3, all.end());
        // A spring or damper's ends may be scalar points, or 0 (grounded).
        const bool scalar_ends = std::strncmp(spec->mCard, "CELAS", 5) == 0 ||
                                 std::strncmp(spec->mCard, "CDAMP", 5) == 0 ||
                                 std::strncmp(spec->mCard, "CMASS", 5) == 0;
        const std::size_t corners =
            scalar_ends ? 0 : detail::nastran_card_spec(spec->mCard)->mLinearNodes;
        const auto first = static_cast<std::size_t>(spec->mFirst);
        std::size_t chosen = 0;
        const int num_sizes = std::min(spec->mNumSizes, static_cast<int>(std::size(spec->mSizes)));
        for (int k = 0; k < num_sizes && chosen == 0; ++k) {
            const auto size = static_cast<std::size_t>(spec->mSizes[k]);
            if (words.size() % size)
                continue;
            const std::size_t n = words.size() / size;
            bool ok = n > 0;
            for (std::size_t i = 0; i < n && ok; ++i) {
                const std::int64_t* row = words.data() + i * size;
                ok = row[0] > 0 && (i == 0 || row[0] > words[(i - 1) * size]);
                for (std::size_t c = 0; c < corners && ok; ++c)
                    ok = row[first + c] > 0 && rGrids.count(row[first + c]) != 0;
            }
            if (ok)
                chosen = size;
        }
        if (chosen == 0) {
            log::warn("{}: a {} record of {} words matches no known layout; skipped", kOp2Who,
                      spec->mCard, words.size());
            continue;
        }
        detail::NastranCardRows& rows = cards[spec->mCard];
        rows.mCard = spec->mCard;
        rows.mWidth = static_cast<std::size_t>(spec->mCount);
        std::vector<std::int64_t>& card_comps = comps[spec->mCard];
        std::vector<double>& card_bars = bars[spec->mCard];
        const Op2Fields fields = op2_fields_of(spec->mCard);
        for (std::size_t i = 0; i < words.size() / chosen; ++i) {
            const std::int64_t* row = words.data() + i * chosen;
            rows.mEid.push_back(row[0]);
            rows.mPid.push_back(spec->mPidWord >= 0 ? row[spec->mPidWord] : -1);
            rows.mNodes.insert(rows.mNodes.end(), row + first, row + first + spec->mCount);
            // The component numbers follow the two ends of a spring or damper.
            const std::size_t after = first + static_cast<std::size_t>(spec->mCount);
            card_comps.push_back(scalar_ends ? row[after] : 0);
            card_comps.push_back(scalar_ends ? row[after + 1] : 0);
            // A float word of this row; the record's three key words come before the row.
            const std::size_t base = 3 + i * chosen;
            auto fword = [&](std::size_t Word) {
                return w.Float(r.mRaw.data() + (base + Word) * static_cast<std::size_t>(w.mWs));
            };
            const std::size_t row_start = card_bars.size();
            if (fields == Op2Fields::Cbar) {
                // X1..X3 at words 4 to 6, or a G0 at 4 with the flag 2 at 7; PA and PB at
                // 8 and 9; the offsets W1A..W3A and W1B..W3B at 10 to 15.
                const bool g0 = row[7] == 2;
                for (std::size_t k = 0; k < 3; ++k)
                    card_bars.push_back(g0 ? 0.0 : fword(4 + k));
                card_bars.push_back(g0 ? static_cast<double>(row[4]) : 0.0);
                card_bars.push_back(static_cast<double>(row[8]));
                card_bars.push_back(static_cast<double>(row[9]));
                for (std::size_t k = 0; k < 6; ++k)
                    card_bars.push_back(fword(10 + k));
            } else if (fields == Op2Fields::Cbeam) {
                // X1..X3 at words 6 to 8 when the flag at 9 names a vector (its low two bits:
                // 0 basic, 1 global), the G0 at word 6 when it is 2; PA and PB at 10 and 11;
                // the offsets at 12 to 17.
                const std::int64_t low = row[9] & 3;
                if (low == 3)
                    ++grid_oriented;
                for (std::size_t k = 0; k < 3; ++k)
                    card_bars.push_back(low <= 1 ? fword(6 + k) : 0.0);
                card_bars.push_back(low == 2 ? static_cast<double>(row[6]) : 0.0);
                card_bars.push_back(static_cast<double>(row[10]));
                card_bars.push_back(static_cast<double>(row[11]));
                for (std::size_t k = 0; k < 6; ++k)
                    card_bars.push_back(fword(12 + k));
            } else if (fields == Op2Fields::Cgap) {
                // X1..X3 at words 4 to 6 when the flag at 7 is not 2, the G0 at word 4 when it is.
                const bool g0 = row[7] == 2;
                for (std::size_t k = 0; k < 3; ++k)
                    card_bars.push_back(g0 ? 0.0 : fword(4 + k));
                card_bars.push_back(g0 ? static_cast<double>(row[4]) : 0.0);
                card_bars.insert(card_bars.end(), 8, 0.0);
            } else if (fields == Op2Fields::Cbush) {
                // X1..X3 at words 4 to 6 when the flag at 7 is 0 or 1, the G0 at word 4 when it
                // is 2; a flag of -1 orients the bush by its element system, which is not read.
                const std::int64_t flag = row[7];
                if (flag == -1)
                    ++element_oriented;
                for (std::size_t k = 0; k < 3; ++k)
                    card_bars.push_back((flag == 0 || flag == 1) ? fword(4 + k) : 0.0);
                card_bars.push_back(flag == 2 ? static_cast<double>(row[4]) : 0.0);
                card_bars.insert(card_bars.end(), 8, 0.0);
            } else if (fields == Op2Fields::Celas2) {
                // K at word 1, GE at 6 and S at 7.
                card_bars.push_back(fword(1));
                card_bars.push_back(fword(6));
                card_bars.push_back(fword(7));
                card_bars.insert(card_bars.end(), 9, 0.0);
            } else if (fields == Op2Fields::Scalar1) {
                // B (a damper's) or M (a mass's) at word 1.
                card_bars.push_back(fword(1));
                card_bars.insert(card_bars.end(), 11, 0.0);
            } else if (fields == Op2Fields::Conm1) {
                // The mass matrix M11, M21, M22, M31, ... M66 at words 3 to 23; a coordinate
                // system CID (word 2) other than the basic one is not read.
                if (row[2] > 0)
                    ++conm1_oriented;
                for (std::size_t k = 0; k < 21; ++k)
                    card_bars.push_back(fword(3 + k));
            }
            // Every row of a card with fields takes 21 columns, a CONM1's mass terms.
            if (card_bars.size() > row_start)
                card_bars.resize(row_start + 21, 0.0);
        }
    }
    if (!skipped.empty()) {
        std::string list;
        for (const std::string& s : skipped)
            list += (list.empty() ? "" : ", ") + s;
        log::warn("{}: skipped element records with no cell type: {}", kOp2Who, list);
    }
    if (grid_oriented > 0)
        log::warn(
            "{}: {} CBEAM element(s) are oriented by a local system; their X "
            "vector is read as zeros",
            kOp2Who, grid_oriented);
    if (conm1_oriented > 0)
        log::warn(
            "{}: {} CONM1 element(s) have their mass matrix in a coordinate system other than "
            "the basic one; it is read as given",
            kOp2Who, conm1_oriented);
    if (element_oriented > 0)
        log::warn(
            "{}: {} CBUSH element(s) are oriented by their element coordinate system; "
            "their X vector is read as zeros",
            kOp2Who, element_oriented);
    std::vector<detail::NastranCardRows> out;
    out.reserve(cards.size());
    rComps.clear();
    rBar.clear();
    for (auto& [card, rows] : cards) {
        out.push_back(std::move(rows));
        rComps.push_back(std::move(comps[card]));
        rBar.push_back(std::move(bars[card]));
    }
    return out;
}

// The property and material values the field data can set, as
// `nastran:<CARD>_<id>:<MEMBER>`: each member's word in the EPT/MPT record, default and
// whether it is an integer (the MID members).
const std::vector<Op2wValueCard>& op2w_value_cards() {
    static const std::vector<Op2wValueCard> cards = {
        {"PSHELL", {{"MID1", 1, 1, true}, {"T", 2, 1.0, false}, {"NSM", 7, 0.0, false}}},
        {"PROD",
         {{"MID", 1, 1, true},
          {"A", 2, 1.0, false},
          {"J", 3, 0.0, false},
          {"C", 4, 0.0, false},
          {"NSM", 5, 0.0, false}}},
        {"PTUBE",
         {{"MID", 1, 1, true},
          {"OD", 2, 1.0, false},
          {"T", 3, 0.0, false},
          {"NSM", 4, 0.0, false}}},
        {"PSOLID", {{"MID", 1, 1, true}}},
        {"PMASS", {{"M", 1, 1.0, false}}},
        {"PCOMP",
         {{"Z0", 2, 0.0, false},
          {"NSM", 3, 0.0, false},
          {"SB", 4, 0.0, false},
          {"FT", 5, 0.0, true},
          {"TREF", 6, 0.0, false},
          {"GE", 7, 0.0, false},
          {"SYM", 1, 0.0, true}}},
        {"PBAR",
         {{"MID", 1, 1, true},
          {"A", 2, 1.0, false},
          {"I1", 3, 0.0, false},
          {"I2", 4, 0.0, false},
          {"J", 5, 0.0, false},
          {"NSM", 6, 0.0, false},
          {"C1", 8, 0.0, false},
          {"C2", 9, 0.0, false},
          {"D1", 10, 0.0, false},
          {"D2", 11, 0.0, false},
          {"E1", 12, 0.0, false},
          {"E2", 13, 0.0, false},
          {"F1", 14, 0.0, false},
          {"F2", 15, 0.0, false},
          {"K1", 16, 0.0, false},
          {"K2", 17, 0.0, false},
          {"I12", 18, 0.0, false}}},
        {"PELAS", {{"K", 1, 1.0, false}, {"GE", 2, 0.0, false}, {"S", 3, 0.0, false}}},
        {"PDAMP", {{"B", 1, 1.0, false}}},
        {"PVISC", {{"CE", 1, 1.0, false}, {"CR", 2, 0.0, false}}},
        {"PGAP",
         {{"U0", 1, 0.0, false},
          {"F0", 2, 0.0, false},
          {"KA", 3, 1.0e8, false},
          {"KB", 4, 1.0e-6, false},
          {"KT", 5, 0.0, false},
          {"MU1", 6, 0.0, false},
          {"MU2", 7, 0.0, false},
          {"TMAX", 8, 0.0, false},
          {"MAR", 9, 100.0, false},
          {"TRMIN", 10, 0.001, false}}},
        {"PSHEAR",
         {{"MID", 1, 1, true},
          {"T", 2, 1.0, false},
          {"NSM", 3, 0.0, false},
          {"F1", 4, 0.0, false},
          {"F2", 5, 0.0, false}}},
        {"MAT1",
         {{"E", 1, 1.0, false},
          {"G", 2, 0.0, false},
          {"NU", 3, 0.3, false},
          {"RHO", 4, 0.0, false},
          {"A", 5, 0.0, false},
          {"TREF", 6, 0.0, false},
          {"GE", 7, 0.0, false}}},
        // The anisotropic shell material: the stiffness matrix, the thermal expansion and the
        // stress limits (the MAT2 record is 17 words).
        {"MAT2",
         {{"G11", 1, 1.0, false},
          {"G12", 2, 0.0, false},
          {"G13", 3, 0.0, false},
          {"G22", 4, 1.0, false},
          {"G23", 5, 0.0, false},
          {"G33", 6, 1.0, false},
          {"RHO", 7, 0.0, false},
          {"A1", 8, 0.0, false},
          {"A2", 9, 0.0, false},
          {"A3", 10, 0.0, false},
          {"TREF", 11, 0.0, false},
          {"GE", 12, 0.0, false},
          {"ST", 13, 0.0, false},
          {"SC", 14, 0.0, false},
          {"SS", 15, 0.0, false},
          {"MCSID", 16, 0, true}}},
        // The thermal conductivity material (the MAT4 record is 11 words).
        {"MAT4",
         {{"K", 1, 1.0, false},
          {"CP", 2, 0.0, false},
          {"RHO", 3, 1.0, false},
          {"H", 4, 0.0, false},
          {"MU", 5, 0.0, false},
          {"HGEN", 6, 1.0, false},
          {"REFENTH", 7, 0.0, false},
          {"TCH", 8, 0.0, false},
          {"TDELTA", 9, 0.0, false},
          {"QLAT", 10, 0.0, false}}},
        // The anisotropic thermal conductivity material (the MAT5 record is 10 words).
        {"MAT5",
         {{"K1", 1, 1.0, false},
          {"K2", 2, 0.0, false},
          {"K3", 3, 0.0, false},
          {"K4", 4, 1.0, false},
          {"K5", 5, 0.0, false},
          {"K6", 6, 1.0, false},
          {"CP", 7, 0.0, false},
          {"RHO", 8, 1.0, false},
          {"HGEN", 9, 1.0, false}}},
        // The anisotropic solid material: the upper triangle of the stiffness matrix by rows,
        // the density, the thermal expansion, TREF and GE (the MAT9 record is 35 words).
        {"MAT9", {{"G11", 1, 1.0, false},  {"G12", 2, 0.0, false},   {"G13", 3, 0.0, false},
                  {"G14", 4, 0.0, false},  {"G15", 5, 0.0, false},   {"G16", 6, 0.0, false},
                  {"G22", 7, 1.0, false},  {"G23", 8, 0.0, false},   {"G24", 9, 0.0, false},
                  {"G25", 10, 0.0, false}, {"G26", 11, 0.0, false},  {"G33", 12, 1.0, false},
                  {"G34", 13, 0.0, false}, {"G35", 14, 0.0, false},  {"G36", 15, 0.0, false},
                  {"G44", 16, 1.0, false}, {"G45", 17, 0.0, false},  {"G46", 18, 0.0, false},
                  {"G55", 19, 1.0, false}, {"G56", 20, 0.0, false},  {"G66", 21, 1.0, false},
                  {"RHO", 22, 0.0, false}, {"A1", 23, 0.0, false},   {"A2", 24, 0.0, false},
                  {"A3", 25, 0.0, false},  {"A4", 26, 0.0, false},   {"A5", 27, 0.0, false},
                  {"A6", 28, 0.0, false},  {"TREF", 29, 0.0, false}, {"GE", 30, 0.0, false}}},
        // The orthotropic ply material (the MAT8 record is 19 words).
        {"MAT8",
         {{"E1", 1, 1.0, false},
          {"E2", 2, 1.0, false},
          {"NU12", 3, 0.3, false},
          {"G12", 4, 0.0, false},
          {"G1Z", 5, 0.0, false},
          {"G2Z", 6, 0.0, false},
          {"RHO", 7, 0.0, false},
          {"A1", 8, 0.0, false},
          {"A2", 9, 0.0, false},
          {"TREF", 10, 0.0, false},
          {"XT", 11, 0.0, false},
          {"XC", 12, 0.0, false},
          {"YT", 13, 0.0, false},
          {"YC", 14, 0.0, false},
          {"S", 15, 0.0, false},
          {"GE", 16, 0.0, false},
          {"F12", 17, 0.0, false},
          {"STRN", 18, 0.0, false}}},
    };
    return cards;
}

/// The members of the value card named @p pCard.
const Op2wValueCard& op2w_value_card(const char* pCard) {
    for (const Op2wValueCard& c : op2w_value_cards())
        if (std::string_view(c.mCard) == pCard)
            return c;
    throw std::logic_error(std::string("no value card ") + pCard);
}

/// The cross-section types of PBARL and PBEAML and their dimensions per section.
const std::map<std::string, std::size_t>& op2_section_dims() {
    static const std::map<std::string, std::size_t> dims = {
        {"ROD", 1},  {"TUBE", 2},  {"TUBE2", 2}, {"L", 4},     {"I", 6},  {"CHAN", 4},
        {"T", 4},    {"BOX", 4},   {"BAR", 2},   {"CROSS", 4}, {"H", 4},  {"T1", 4},
        {"I1", 4},   {"CHAN1", 4}, {"Z", 4},     {"CHAN2", 4}, {"T2", 4}, {"BOX1", 6},
        {"HEXA", 3}, {"HAT", 4},   {"HAT1", 5},  {"DBOX", 10}};
    return dims;
}

/// A text of up to eight characters as a `uint8` array, without its padding.
NDArray op2_text_array(const std::string& rText) {
    NDArray a(DType::UInt8, {rText.size()});
    std::copy(rText.begin(), rText.end(), a.As<std::uint8_t>());
    return a;
}

/// `nastran:<CARD>_<id>:<MEMBER>` field data of the PBARL, PBEAML and PCOMPG records. A PBARL or
/// PBEAML is the id, MID, GROUP and TYPE (two words each, text) and the values up to a -1: a
/// PBARL's dimensions then NSM, a PBEAML's stations as SO, X/XB, the dimensions and NSM. They
/// give `MID` (int64), `GROUP` and `TYPE` (`uint8` text) and `DIM` (`(n)`, or `(stations, n)`),
/// `NSM`, and a PBEAML's `SO` and `XXB`. A PCOMPG is pid, LAMOPT, Z0, NSM, SB, FT, TREF and GE,
/// then the plies as GPLYID, MID, T, THETA and SOUT up to five -1: `LAMOPT` and `FT` (int64),
/// the scalars, and `PLY`, `(n, 5)` rows. A file of 8-byte words gives none (its texts are
/// four characters a word). The first record of an id wins.
void op2_add_line_values(Mesh& rMesh, const Op2Stream& rS, const std::vector<Op2Table>& rTables) {
    const Op2Words& w = rS.Words();
    if (w.mWs != 4)
        return;
    const auto put_floats = [&](const std::string& rName, const std::vector<double>& rValues,
                                std::vector<std::size_t> Shape) {
        NDArray a(DType::Float64, std::move(Shape));
        std::copy(rValues.begin(), rValues.end(), a.As<double>());
        rMesh.AddFieldData(rName, std::move(a));
    };
    const auto put_int = [&](const std::string& rName, std::int64_t Value) {
        NDArray a(DType::Int64, {1});
        a.As<std::int64_t>()[0] = Value;
        rMesh.AddFieldData(rName, std::move(a));
    };
    for (const Op2CardRecord& r : op2_geometry_records(rS, rTables, {"EPT"})) {
        const bool pcompg = r.mK1 == 15006 && r.mK2 == 150;
        const bool pbarl = r.mK1 == 9102 && r.mK2 == 91;
        const bool pbeaml = r.mK1 == 9202 && r.mK2 == 92;
        if (!pcompg && !pbarl && !pbeaml)
            continue;
        const std::size_t body = 12;
        if (r.mRaw.size() <= body || (r.mRaw.size() - body) % 4)
            continue;
        const std::size_t total = (r.mRaw.size() - body) / 4;
        const char* base = r.mRaw.data() + body;
        const auto int_at = [&](std::size_t k) { return w.Int(base + k * 4); };
        const auto float_at = [&](std::size_t k) { return w.Float(base + k * 4); };
        std::size_t k = 0;
        if (pcompg) {
            while (k + 8 <= total && int_at(k) > 0) {
                const std::int64_t pid = int_at(k);
                const std::size_t start = k + 8;
                std::size_t at = start;
                const auto terminator = [&](std::size_t At) {
                    for (std::size_t j = 0; j < 5; ++j)
                        if (int_at(At + j) != -1)
                            return false;
                    return true;
                };
                while (at + 5 <= total && !terminator(at))
                    at += 5;
                if (at + 5 > total)
                    break;
                const std::string prefix = "nastran:PCOMPG_" + std::to_string(pid) + ":";
                if (!rMesh.HasFieldData(prefix + "PLY")) {
                    const std::size_t count = (at - start) / 5;
                    std::vector<double> plies(count * 5);
                    for (std::size_t j = 0; j < count; ++j) {
                        const std::size_t p = start + 5 * j;
                        plies[5 * j] = static_cast<double>(int_at(p));
                        plies[5 * j + 1] = static_cast<double>(int_at(p + 1));
                        plies[5 * j + 2] = float_at(p + 2);
                        plies[5 * j + 3] = float_at(p + 3);
                        plies[5 * j + 4] = static_cast<double>(int_at(p + 4));
                    }
                    put_floats(prefix + "PLY", plies, {count, 5});
                    put_int(prefix + "LAMOPT", int_at(k + 1));
                    put_int(prefix + "FT", int_at(k + 5));
                    for (const auto& [member, word] : {std::pair<const char*, std::size_t>{"Z0", 2},
                                                       {"NSM", 3},
                                                       {"SB", 4},
                                                       {"TREF", 6},
                                                       {"GE", 7}})
                        put_floats(prefix + member, {float_at(k + word)}, {1});
                }
                k = at + 5;
            }
            continue;
        }
        const std::string card = pbarl ? "PBARL" : "PBEAML";
        while (k + 6 <= total && int_at(k) > 0) {
            std::size_t end = k + 6;
            while (end < total && int_at(end) != -1)
                ++end;
            if (end >= total)
                break;
            const std::int64_t pid = int_at(k);
            const std::int64_t mid = int_at(k + 1);
            const std::string prefix = "nastran:" + card + "_" + std::to_string(pid) + ":";
            const auto text_at = [&](std::size_t At) {
                std::string t(base + At * 4, 8);
                const std::size_t last = t.find_last_not_of(std::string(" \0", 2));
                return last == std::string::npos ? std::string() : t.substr(0, last + 1);
            };
            const std::string group = text_at(k + 2);
            std::string section = text_at(k + 4);
            for (char& c : section)
                c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
            std::vector<double> values;
            for (std::size_t j = k + 6; j < end; ++j)
                values.push_back(float_at(j));
            k = end + 1;
            if (rMesh.HasFieldData(prefix + "TYPE"))
                continue;
            if (pbarl) {
                if (values.empty())
                    continue;
                const double nsm = values.back();
                values.pop_back();
                put_floats(prefix + "DIM", values, {values.size()});
                put_floats(prefix + "NSM", {nsm}, {1});
            } else {
                const auto it = op2_section_dims().find(section);
                if (it == op2_section_dims().end() || values.empty() ||
                    values.size() % (it->second + 3) != 0)
                    continue;
                const std::size_t ndim = it->second;
                const std::size_t n = values.size() / (ndim + 3);
                std::vector<double> so(n), xxb(n), nsm(n), dim(n * ndim);
                for (std::size_t j = 0; j < n; ++j) {
                    const double* row = values.data() + j * (ndim + 3);
                    so[j] = row[0];
                    xxb[j] = row[1];
                    std::copy(row + 2, row + 2 + ndim, dim.begin() + static_cast<long>(j * ndim));
                    nsm[j] = row[ndim + 2];
                }
                put_floats(prefix + "SO", so, {n});
                put_floats(prefix + "XXB", xxb, {n});
                put_floats(prefix + "DIM", dim, {n, ndim});
                put_floats(prefix + "NSM", nsm, {n});
            }
            put_int(prefix + "MID", mid);
            rMesh.AddFieldData(prefix + "GROUP", op2_text_array(group));
            rMesh.AddFieldData(prefix + "TYPE", op2_text_array(section));
        }
    }
}

/// `nastran:<CARD>_<id>:<MEMBER>` field data of the PSHELL, PROD, PTUBE, PSOLID and MAT1
/// records (the members `op2w_value_cards` lists).
/// `nastran:PCOMP_<id>:<MEMBER>` field data of the PCOMP records: the scalars Z0, NSM, SB,
/// TREF and GE, the failure theory FT and SYM (1 for a symmetric layup), and PLY, the
/// plies as (n, 4) rows of MID, T, THETA and SOUT. The first record of an id wins.
void op2_add_pcomp_values(Mesh& rMesh, const Op2Stream& rS, const std::vector<Op2Table>& rTables) {
    const Op2Words& w = rS.Words();
    const auto ws = static_cast<std::size_t>(w.mWs);
    const auto put_float = [&](const std::string& rName, double Value) {
        if (rMesh.HasFieldData(rName))
            return;
        NDArray a(DType::Float64, {1});
        a.As<double>()[0] = Value;
        rMesh.AddFieldData(rName, std::move(a));
    };
    const auto put_int = [&](const std::string& rName, std::int64_t Value) {
        if (rMesh.HasFieldData(rName))
            return;
        NDArray a(DType::Int64, {1});
        a.As<std::int64_t>()[0] = Value;
        rMesh.AddFieldData(rName, std::move(a));
    };
    for (const Op2CardRecord& r : op2_geometry_records(rS, rTables, {"EPT"})) {
        if (r.mK1 != 2706 || r.mK2 != 27)
            continue;
        const std::size_t body = 3 * ws;
        if (r.mRaw.size() <= body || (r.mRaw.size() - body) % ws)
            continue;
        const std::size_t total = (r.mRaw.size() - body) / ws;
        const char* base = r.mRaw.data() + body;
        const auto int_at = [&](std::size_t k) { return w.Int(base + k * ws); };
        const auto float_at = [&](std::size_t k) { return w.Float(base + k * ws); };
        std::size_t k = 0;
        while (k + 8 <= total) {
            const std::int64_t pid = int_at(k);
            const std::int64_t nlayers = int_at(k + 1);
            const auto count = static_cast<std::size_t>(nlayers < 0 ? -nlayers : nlayers);
            if (pid <= 0 || count == 0 || k + 8 + 4 * count > total)
                break;
            const std::string prefix = "nastran:PCOMP_" + std::to_string(pid);
            put_float(prefix + ":Z0", float_at(k + 2));
            put_float(prefix + ":NSM", float_at(k + 3));
            put_float(prefix + ":SB", float_at(k + 4));
            put_int(prefix + ":FT", int_at(k + 5));
            put_float(prefix + ":TREF", float_at(k + 6));
            put_float(prefix + ":GE", float_at(k + 7));
            put_int(prefix + ":SYM", nlayers < 0 ? 1 : 0);
            if (!rMesh.HasFieldData(prefix + ":PLY")) {
                NDArray plies(DType::Float64, {count, 4});
                double* out = plies.As<double>();
                for (std::size_t j = 0; j < count; ++j) {
                    const std::size_t at = k + 8 + 4 * j;
                    out[4 * j] = static_cast<double>(int_at(at));
                    out[4 * j + 1] = float_at(at + 1);
                    out[4 * j + 2] = float_at(at + 2);
                    out[4 * j + 3] = static_cast<double>(int_at(at + 3));
                }
                rMesh.AddFieldData(prefix + ":PLY", std::move(plies));
            }
            k += 8 + 4 * count;
        }
    }
}

/// `nastran:PBUSH_<id>:<MEMBER>` field data of the PBUSH records: K and B as (6,) arrays, GE
/// as one value (the 18-word NX layout) or six (the 23-word MSC layout), and SA, ST, EA and ET
/// as scalars. A record of another size is not read. The first record of an id wins.
void op2_add_bush_values(Mesh& rMesh, const Op2Stream& rS, const std::vector<Op2Table>& rTables) {
    const Op2Words& w = rS.Words();
    const auto ws = static_cast<std::size_t>(w.mWs);
    static const char* const scalar_names[] = {"SA", "ST", "EA", "ET"};
    for (const Op2CardRecord& r : op2_geometry_records(rS, rTables, {"EPT"})) {
        if (r.mK1 != 1402 || r.mK2 != 14)
            continue;
        const std::size_t body = 3 * ws;
        if (r.mRaw.size() != body + 18 * ws && r.mRaw.size() != body + 23 * ws)
            continue;
        const std::size_t words = (r.mRaw.size() - body) / ws;
        const char* base = r.mRaw.data() + body;
        const std::string prefix = "nastran:PBUSH_" + std::to_string(w.Int(base)) + ":";
        if (rMesh.HasFieldData(prefix + "K"))
            continue;
        const auto put_array = [&](const char* pMember, std::size_t First, std::size_t Count) {
            NDArray a(DType::Float64, {Count});
            double* out = a.As<double>();
            for (std::size_t k = 0; k < Count; ++k)
                out[k] = w.Float(base + (First + k) * ws);
            rMesh.AddFieldData(prefix + pMember, std::move(a));
        };
        put_array("K", 1, 6);
        put_array("B", 7, 6);
        put_array("GE", 13, words - 17);
        for (std::size_t k = 0; k < 4; ++k)
            put_array(scalar_names[k], words - 4 + k, 1);
    }
}

/// The word of station @p I (of @p N) in a PBEAM record's eleven station slots: the first
/// station in slot 0, the last in slot 10, and any between them in the slots after the first.
std::size_t op2_pbeam_slot(std::size_t I, std::size_t N) {
    return I == 0 ? 0 : (I + 1 == N ? 10 : I);
}

/// `nastran:PBEAM_<id>:<MEMBER>` field data of the PBEAM records: MID, NSEG and CCF as
/// scalars, each station's SO, XXB, A, I1, I2, I12, J and NSM as (n,) arrays and the points
/// C1, C2, D1 and D2 as (n, 2) rows, for the n = NSEG + 1 stations. The first record of an
/// id wins.
void op2_add_pbeam_values(Mesh& rMesh, const Op2Stream& rS, const std::vector<Op2Table>& rTables) {
    const Op2Words& w = rS.Words();
    const auto ws = static_cast<std::size_t>(w.mWs);
    static const char* const station_names[] = {"SO", "XXB", "A", "I1", "I2", "I12", "J", "NSM"};
    static const char* const point_names[] = {"C1", "C2", "D1", "D2"};
    for (const Op2CardRecord& r : op2_geometry_records(rS, rTables, {"EPT"})) {
        if (r.mK1 != 5402 || r.mK2 != 54)
            continue;
        const std::size_t body = 3 * ws;
        if (r.mRaw.size() != body + 197 * ws)
            continue;
        const char* base = r.mRaw.data() + body;
        const std::int64_t pid = w.Int(base);
        const std::int64_t mid = w.Int(base + ws);
        const std::int64_t nseg = w.Int(base + 2 * ws);
        const std::int64_t ccf = w.Int(base + 3 * ws);
        if (nseg < 1 || nseg > 10)
            continue;
        const auto n = static_cast<std::size_t>(nseg) + 1;
        const std::string prefix = "nastran:PBEAM_" + std::to_string(pid) + ":";
        if (rMesh.HasFieldData(prefix + "MID"))
            continue;
        const auto put_int = [&](const std::string& rName, std::int64_t Value) {
            NDArray a(DType::Int64, {1});
            a.As<std::int64_t>()[0] = Value;
            rMesh.AddFieldData(rName, std::move(a));
        };
        put_int(prefix + "MID", mid);
        put_int(prefix + "NSEG", nseg);
        put_int(prefix + "CCF", ccf);
        const auto station = [&](std::size_t I, std::size_t Word) {
            return w.Float(base + (5 + 16 * op2_pbeam_slot(I, n) + Word) * ws);
        };
        for (std::size_t m = 0; m < 8; ++m) {
            NDArray a(DType::Float64, {n});
            double* out = a.As<double>();
            for (std::size_t i = 0; i < n; ++i)
                out[i] = station(i, m);
            rMesh.AddFieldData(prefix + station_names[m], std::move(a));
        }
        for (std::size_t p = 0; p < 4; ++p) {
            NDArray a(DType::Float64, {n, 2});
            double* out = a.As<double>();
            for (std::size_t i = 0; i < n; ++i) {
                out[2 * i] = station(i, 8 + 2 * p);
                out[2 * i + 1] = station(i, 9 + 2 * p);
            }
            rMesh.AddFieldData(prefix + point_names[p], std::move(a));
        }
    }
}

void op2_add_property_values(Mesh& rMesh, const Op2Stream& rS,
                             const std::vector<Op2Table>& rTables) {
    const Op2Words& w = rS.Words();
    const auto ws = static_cast<std::size_t>(w.mWs);
    auto take = [&](const std::string& rCard, const std::string& rRaw, std::size_t Size) {
        if (rRaw.size() <= 3 * ws || (rRaw.size() - 3 * ws) % (Size * ws))
            return;
        const std::size_t rows = (rRaw.size() - 3 * ws) / (Size * ws);
        for (const Op2wValueCard& c : op2w_value_cards()) {
            if (rCard != c.mCard)
                continue;
            for (std::size_t r = 0; r < rows; ++r) {
                const char* row = rRaw.data() + 3 * ws + r * Size * ws;
                const std::int64_t ident = w.Int(row);
                if (rCard == "PSHELL" && w.Int(row + ws) >= 100000000)
                    continue;  // NX's PSHELL twin of a PCOMP
                for (const Op2wValueMember& m : c.mMembers) {
                    const std::string name =
                        "nastran:" + rCard + "_" + std::to_string(ident) + ":" + m.mName;
                    if (rMesh.HasFieldData(name))
                        continue;  // the first record wins
                    const char* at = row + m.mWord * ws;
                    NDArray a(m.mInt ? DType::Int64 : DType::Float64, {1});
                    if (m.mInt)
                        a.As<std::int64_t>()[0] = w.Int(at);
                    else
                        a.As<double>()[0] = w.Float(at);
                    rMesh.AddFieldData(name, std::move(a));
                }
            }
        }
    };
    for (const Op2CardRecord& r : op2_geometry_records(rS, rTables, {"EPT"})) {
        for (const Op2PropertySpec& p : kOp2Properties)
            if (p.mK1 == r.mK1 && p.mK2 == r.mK2) {
                const std::string card = p.mCard;
                if (card == "PSHELL" || card == "PROD" || card == "PTUBE" || card == "PSOLID" ||
                    card == "PBAR" || card == "PELAS" || card == "PDAMP" || card == "PVISC" ||
                    card == "PGAP" || card == "PSHEAR" || card == "PMASS")
                    take(card, r.mRaw, static_cast<std::size_t>(p.mSizes[0]));
                break;
            }
    }
    for (const Op2CardRecord& r : op2_geometry_records(rS, rTables, {"MPT", "MAT"}))
        if (r.mK1 == 103 && r.mK2 == 1)
            take("MAT1", r.mRaw, 12);
        else if (r.mK1 == 203 && r.mK2 == 2)
            take("MAT2", r.mRaw, 17);
        else if (r.mK1 == 2103 && r.mK2 == 21)
            take("MAT4", r.mRaw, 11);
        else if (r.mK1 == 2203 && r.mK2 == 22)
            take("MAT5", r.mRaw, 10);
        else if (r.mK1 == 2503 && r.mK2 == 25)
            take("MAT8", r.mRaw, 19);
        else if (r.mK1 == 2603 && r.mK2 == 26)
            take("MAT9", r.mRaw, 35);
}

// NX also writes each PCOMP as a PSHELL whose material ids are 100000000 and
// up; those PSHELL entries are ignored, and a PCOMPG wins over a PCOMP of the
// same id, as pyNastran reads them.
std::map<std::int64_t, std::string> op2_read_properties(const Op2Stream& rS,
                                                        const std::vector<Op2Table>& rTables) {
    const Op2Words& w = rS.Words();
    std::map<std::int64_t, std::vector<std::string>> found;
    for (const Op2CardRecord& r : op2_geometry_records(rS, rTables, {"EPT"})) {
        const Op2PropertySpec* spec = nullptr;
        for (const Op2PropertySpec& p : kOp2Properties)
            if (p.mK1 == r.mK1 && p.mK2 == r.mK2) {
                spec = &p;
                break;
            }
        if (spec == nullptr)
            continue;
        const std::vector<std::int64_t> all = w.Ints(r.mRaw);
        const std::vector<std::int64_t> words(all.begin() + 3, all.end());
        const std::size_t n = words.size();
        std::vector<std::int64_t> pids;
        switch (spec->mLayout) {
            case Op2PropLayout::Fixed: {
                const auto size = static_cast<std::size_t>(spec->mSizes[0]);
                if (n % size == 0)
                    for (std::size_t k = 0; k < n; k += size)
                        if (std::string(spec->mCard) != "PSHELL" || words[k + 1] < 100000000)
                            pids.push_back(words[k]);
                break;
            }
            case Op2PropLayout::Sizes:
                for (int s = 0;
                     s < std::min(spec->mNumSizes, static_cast<int>(std::size(spec->mSizes)));
                     ++s) {
                    const auto size = static_cast<std::size_t>(spec->mSizes[s]);
                    if (n % size)
                        continue;
                    bool ok = true;
                    for (std::size_t k = 0; k < n && ok; k += size)
                        ok = words[k] > 0 && (k == 0 || words[k] > words[k - size]);
                    if (ok) {
                        for (std::size_t k = 0; k < n; k += size)
                            pids.push_back(words[k]);
                        break;
                    }
                }
                break;
            case Op2PropLayout::Pcomp: {
                std::size_t k = 0;
                while (k + 8 <= n) {
                    const std::size_t nlayers = static_cast<std::size_t>(std::abs(words[k + 1]));
                    if (words[k] <= 0 || nlayers == 0 || k + 8 + 4 * nlayers > n)
                        break;
                    pids.push_back(words[k]);
                    k += 8 + 4 * nlayers;
                }
                break;
            }
            case Op2PropLayout::Pcompg: {
                std::size_t k = 0;
                while (k + 8 <= n) {
                    if (words[k] <= 0)
                        break;
                    const std::int64_t pid = words[k];
                    k += 8;
                    const auto terminator = [&](std::size_t At) {
                        for (std::size_t j = 0; j < 5; ++j)
                            if (words[At + j] != -1)
                                return false;
                        return true;
                    };
                    while (k + 5 <= n && !terminator(k))
                        k += 5;
                    if (k + 5 > n)
                        break;
                    pids.push_back(pid);
                    k += 5;
                }
                break;
            }
            case Op2PropLayout::Terminated: {
                std::size_t k = 0;
                while (k + 6 <= n) {
                    if (words[k] <= 0 || (!pids.empty() && words[k] <= pids.back()))
                        break;
                    std::size_t end = k + 6;
                    while (end < n && words[end] != -1)
                        ++end;
                    if (end >= n)
                        break;
                    pids.push_back(words[k]);
                    k = end + 1;
                }
                break;
            }
        }
        for (std::int64_t p : pids)
            found[p].emplace_back(spec->mCard);
    }
    std::map<std::int64_t, std::string> ptype;
    for (const auto& [pid, list] : found) {
        std::string chosen = list.front();
        for (const char* priority : {"PCOMPG", "PCOMP"})
            if (std::find(list.begin(), list.end(), priority) != list.end()) {
                chosen = priority;
                break;
            }
        ptype[pid] = chosen;
    }
    return ptype;
}


}  // namespace meshioplusplus::detail::op2_detail
