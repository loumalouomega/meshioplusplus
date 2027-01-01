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

namespace meshioplusplus {

using namespace detail::op2_detail;

namespace {

std::int64_t op2w_scalar_int(const Mesh& rMesh, const std::string& rName, std::int64_t Default) {
    if (!rMesh.HasFieldData(rName))
        return Default;
    const NDArray& a = rMesh.FieldData(rName);
    if (a.Size() == 0)
        return Default;
    return detail::Int64View(a).Data()[0];
}

double op2w_time_of(const Mesh& rMesh) {
    if (!rMesh.HasFieldData(kSequenceTimeKey))
        return 0.0;
    const NDArray& a = rMesh.FieldData(kSequenceTimeKey);
    return a.Size() == 0 ? 0.0 : detail::DoubleView(a).Data()[0];
}

/// The step words every result header carries.
struct Op2wHeader {
    Op2wHeader(const Mesh& rMesh, double Time) {
        mTime = static_cast<double>(op2w_float(Time));
        mSubcase = op2w_scalar_int(rMesh, "nastran:subcase", 1);
        mAnalysis = op2w_scalar_int(rMesh, "nastran:analysis", mTime == 0.0 ? 1 : 6);
        mMode = op2w_scalar_int(rMesh, "nastran:mode", 1);
        if (mSubcase <= 0 || mAnalysis <= 0 || mAnalysis > 99)
            op2w_fail("'nastran:subcase' and 'nastran:analysis' must be positive codes");
        mW5 = 1;
        mW6 = 0.0;
        if (mAnalysis == 5 || mAnalysis == 6 || mAnalysis == 10 || mAnalysis == 12) {
            mW5 = std::bit_cast<std::int32_t>(op2w_float(mTime));
        } else if (mAnalysis == 2 || mAnalysis == 8 || mAnalysis == 9) {
            mW5 = mMode;
            mW6 = mTime;
        }
    }

    std::tuple<std::int64_t, std::int64_t, std::int64_t> Key() const {
        return {mSubcase, mAnalysis, mW5};
    }

    std::string Words(std::int32_t TCode, std::int32_t EType, std::size_t NumWide,
                      std::int32_t SCode = 0, std::int32_t Thermal = 0,
                      std::int32_t FormatCode = 1) const {
        Op2wRowBuf w(146);
        for (std::size_t i = 50; i < 146; ++i)
            w.mWords[i] = 0x20202020u;  // the title, subtitle and label: blanks
        w.I(0, mAnalysis * 10 + kOp2wDevice);
        w.I(1, TCode);
        w.I(2, EType);
        w.I(3, mSubcase);
        w.mWords[4] = static_cast<std::uint32_t>(mW5);
        w.F(5, mW6);
        w.I(8, FormatCode);
        w.I(9, static_cast<std::int64_t>(NumWide));
        w.I(10, SCode);
        w.I(22, Thermal);
        std::string out;
        w.Append(out);
        return out;
    }

    double mTime = 0.0;
    std::int64_t mSubcase = 1, mAnalysis = 1, mMode = 1, mW5 = 1;
    double mW6 = 0.0;
};

/// One step's records per result table, and the (table, table code, element
/// type) of every block.
struct Op2wStep {
    std::map<std::string, std::vector<std::string>> mTables;
    std::vector<std::tuple<std::string, std::int32_t, std::int32_t>> mLayout;
    std::tuple<std::int64_t, std::int64_t, std::int64_t> mKey;
};

struct Op2wNodal {
    const char* mName;
    const char* mTable;
    std::int32_t mTCode;
    bool mThermal;
};
constexpr Op2wNodal kOp2wNodal[] = {
    {"DISPLACEMENT", "OUGV1", 1, false}, {"EIGENVECTOR", "OUGV1", 7, false},
    {"VELOCITY", "OUGV1", 10, false},    {"ACCELERATION", "OUGV1", 11, false},
    {"TEMPERATURE", "OUGV1", 1, true},   {"SPC_FORCE", "OQG1", 3, false},
    {"MPC_FORCE", "OQMG1", 3, false},    {"APPLIED_LOAD", "OPG1", 2, false},
};

/// A cell-data array of the cells of a card, in the card's row order: one value per
/// row (the first column of a wider array), or @p Width per row for a per-location
/// array. Empty when no block has it.
std::vector<double> op2w_gather(const Mesh& rMesh, const Op2wModel& rModel,
                                const std::string& rName, const std::vector<Op2wRow>& rRows,
                                std::size_t Width) {
    if (!rMesh.HasCellData(rName))
        return {};
    const std::size_t stride = Width == 0 ? 1 : Width;
    std::vector<double> out(rRows.size() * stride, std::numeric_limits<double>::quiet_NaN());
    std::vector<char> used(rModel.Blocks().size(), 0);
    for (const Op2wRow& row : rRows)
        used[row.mBlock] = 1;
    std::vector<std::unique_ptr<detail::DoubleView>> views(rModel.Blocks().size());
    std::vector<std::size_t> columns(rModel.Blocks().size(), 0);
    for (std::size_t bi = 0; bi < rModel.Blocks().size(); ++bi) {
        const Op2wBlock& blk = rModel.Blocks()[bi];
        if (blk.mCount == 0 || !used[bi])
            continue;
        const NDArray& a = rMesh.CellData(rName, blk.mIndex);
        const auto& shape = a.Shape();
        if (Width == 0) {
            if (a.Size() < blk.mCount || a.Size() % blk.mCount != 0)
                op2w_fail("'" + rName + "' must have one value per cell");
            columns[bi] = a.Size() / blk.mCount;
        } else {
            if (shape.size() != 2 || shape[0] != blk.mCount)
                continue;
            columns[bi] = shape[1];
        }
        views[bi] = std::make_unique<detail::DoubleView>(a);
    }
    for (std::size_t r = 0; r < rRows.size(); ++r) {
        const std::size_t bi = rRows[r].mBlock;
        if (!views[bi])
            continue;
        const double* row = views[bi]->Data() + rRows[r].mRow * columns[bi];
        for (std::size_t k = 0; k < (Width == 0 ? 1 : std::min(Width, columns[bi])); ++k)
            out[r * stride + k] = row[k];
    }
    return out;
}

// -- element result tables, driven by the reader's layouts --------------------------
//
// The reader decodes an element table through `op2_element_layout` (which words hold
// which member, per element type, word count and complex/random flag); the writer uses
// the same table the other way round, so what one reads the other writes. An element
// type is chosen from the arrays the mesh has: for a card, the first of its alternatives
// (element type, whether its location arrays are required) the mesh has data for.

constexpr std::uint32_t kOp2wCen = 0x2F4E4543u;   // 'CEN/'
constexpr std::uint32_t kOp2wGrid = 0x44495247u;  // 'GRID'

struct Op2wResultAlt {
    std::int32_t mEtype;
    bool mStrict;  // needs its location arrays (`@corner`, `@station`, `@ply`)
};

struct Op2wResultCard {
    const char* mCard;
    std::vector<Op2wResultAlt> mAlts;
};

/// The cards that have element results, in file order, with the element types of their
/// tables.
const std::vector<Op2wResultCard>& op2w_result_cards() {
    static const std::vector<Op2wResultCard> cards = {
        {"CROD", {{1, false}}},
        {"CTUBE", {{3, false}}},
        {"CONROD", {{10, false}}},
        {"CQUAD4", {{95, true}, {144, true}, {33, false}}},
        {"CTETRA", {{39, false}}},
        {"CHEXA", {{67, false}}},
        {"CPENTA", {{68, false}}},
        {"CTRIA3", {{97, true}, {74, false}}},
        {"CPYRAM", {{255, false}}},
        {"CQUAD8", {{96, true}, {64, false}}},
        {"CTRIA6", {{98, true}, {75, false}}},
        {"CBAR", {{100, true}, {34, false}}},
        {"CBEAM", {{2, false}}},
        {"CBUSH", {{102, false}}},
        {"CSHEAR", {{4, false}}},
        {"CELAS1", {{11, false}}},
        {"CELAS2", {{12, false}}},
        {"CDAMP1", {{20, false}}},
        {"CDAMP2", {{21, false}}},
        {"CVISC", {{24, false}}},
    };
    return cards;
}

struct Op2wResultGroup {
    const char* mName;  // the cell-data prefix
    Op2Family mFamily;
    std::int32_t mBase;  // the table code
    const char* mTable;
    const char* mRandomPrefix;  // a random table's name starts with it
    std::int32_t mThermal;
};
constexpr Op2wResultGroup kOp2wResultGroups[] = {
    {"ELEMENT_FORCE", Op2Family::Force, 4, "OEF1X", "OEF", 0},
    {"STRESS", Op2Family::Stress, 5, "OES1X1", "OES", 0},
    {"STRAIN", Op2Family::Stress, 5, "OSTR1X", "OSTR", 0},
    {"HEAT_FLUX", Op2Family::Flux, 4, "HOEF1", "", 1},
    {"ENERGY", Op2Family::Energy, 18, "ONRGY1", "", 0},
    {"KINETIC_ENERGY", Op2Family::Energy, 36, "OEKE1", "", 0},
};

// The random tables' suffixes and the hundreds of their table codes, in file order.
constexpr std::pair<const char*, std::int32_t> kOp2wRandomKinds[] = {
    {"_CRM", 5}, {"_PSD", 6}, {"_ATO", 7}, {"_RMS", 8}, {"_NO", 9}};

/// The result tables in file order: the model's, then the random ones.
const std::vector<std::string>& op2w_table_order() {
    static const std::vector<std::string> tables = [] {
        std::vector<std::string> out = {"OUGV1",  "OQG1",   "OQMG1",  "OPG1",  "OEF1X", "HOEF1",
                                        "OES1X1", "OSTR1X", "ONRGY1", "OEKE1", "OGPFB1"};
        for (const char* prefix : {"OES", "OSTR", "OEF"})
            for (const auto& kind : kOp2wRandomKinds)
                out.push_back(std::string(prefix) + (kind.first + 1) + "1");
        return out;
    }();
    return tables;
}

struct Op2wCandidate {
    Op2ElementLayout mLayout;
    std::size_t mNumWide;
    std::int32_t mSCode;
};

/// The layouts a (family, element type, complex, random) can take, scanned once from
/// the reader's table: the stress code with von Mises first, so that it wins a tie.
const std::vector<Op2wCandidate>& op2w_candidates(Op2Family Family, std::int32_t Etype,
                                                  bool Complex, bool Random) {
    static detail::AnnotatedMutex lock;
    static std::map<std::tuple<int, std::int32_t, bool, bool>, std::vector<Op2wCandidate>> cache
        MIO_GUARDED_BY(lock);
    const detail::AnnotatedLockGuard guard(lock);
    const auto key = std::make_tuple(static_cast<int>(Family), Etype, Complex, Random);
    auto it = cache.find(key);
    if (it != cache.end())
        return it->second;
    std::vector<Op2wCandidate> found;
    for (const std::int32_t s_code : {1, 0})
        for (std::size_t wide = 2; wide < 400; ++wide) {
            auto layout = op2_element_layout(Family, Etype, static_cast<std::int64_t>(wide), s_code,
                                             Complex, Random);
            if (layout)
                found.push_back({std::move(*layout), wide, s_code});
        }
    return cache.emplace(key, std::move(found)).first->second;
}

/// The suffix of a layout's location arrays, or nullptr for plain rows.
const char* op2w_location(const Op2ElementLayout& rLayout) {
    if (rLayout.mKind == Op2Values::Ply)
        return "@ply";
    if (rLayout.mKind == Op2Values::Station || rLayout.mStations)
        return "@station";
    if (rLayout.mKind == Op2Values::Blocks)
        return "@corner";
    return nullptr;
}

/// The array names of a layout member and the word of each: itself (with a random
/// table's suffix) or its real and imaginary parts.
std::vector<std::pair<std::string, std::size_t>> op2w_names_of(const Op2Member& rMember,
                                                               const std::string& rSuffix) {
    if (rMember.mImag == kOp2Npos)
        return {{rMember.mName + rSuffix, rMember.mWord}};
    return {{rMember.mName + "_real", rMember.mWord}, {rMember.mName + "_imag", rMember.mImag}};
}

/// A per-location array, `mWidth` columns per row; zero columns: the mesh has none.
struct Op2wWide {
    std::vector<double> mData;
    std::size_t mWidth = 0;
    double At(std::size_t Row, std::size_t Col) const { return mData[Row * mWidth + Col]; }
};

Op2wWide op2w_wide_gather(const Mesh& rMesh, const Op2wModel& rModel, const std::string& rName,
                          const std::vector<Op2wRow>& rRows) {
    Op2wWide out;
    if (!rMesh.HasCellData(rName))
        return out;
    std::vector<char> used(rModel.Blocks().size(), 0);
    for (const Op2wRow& row : rRows)
        used[row.mBlock] = 1;
    for (std::size_t bi = 0; bi < rModel.Blocks().size(); ++bi) {
        if (!used[bi])
            continue;
        const NDArray& a = rMesh.CellData(rName, rModel.Blocks()[bi].mIndex);
        const auto& shape = a.Shape();
        const std::size_t width = shape.size() >= 2 ? detail::cols(a) : (a.Size() ? 1 : 0);
        out.mWidth = std::max(out.mWidth, width);
    }
    if (out.mWidth == 0)
        return out;
    out.mData = op2w_gather(rMesh, rModel, rName, rRows, out.mWidth);
    return out;
}

double op2w_zero_nan(double V) {
    return std::isnan(V) ? 0.0 : V;
}

/// One table block of a card in one element type; false when the mesh holds none of
/// its arrays.
bool op2w_card_table(const Mesh& rMesh, const Op2wModel& rModel, const Op2wHeader& rHeader,
                     Op2wStep& rStep, std::set<std::string>& rTaken, const Op2wResultGroup& rGroup,
                     const char* pCard, std::int32_t Etype, bool Strict, const std::string& rSuffix,
                     bool Complex, bool Random) {
    const std::size_t card = detail::nastran_card_index(kOp2wCards, pCard);
    const std::vector<Op2wRow>& rows = rModel.Rows(card);
    if (rows.empty())
        return false;
    const bool stress_like = rGroup.mFamily == Op2Family::Stress;
    const std::vector<Op2wCandidate>& candidates =
        op2w_candidates(rGroup.mFamily, Etype, Complex, Random && stress_like);
    if (candidates.empty())
        return false;
    const std::string prefix = std::string(rGroup.mName) + ":";
    std::map<std::string, std::vector<double>> plain_cache;
    std::map<std::string, Op2wWide> wide_cache;
    const auto plain = [&](const std::string& rName) -> const std::vector<double>& {
        auto it = plain_cache.find(rName);
        if (it == plain_cache.end())
            it = plain_cache.emplace(rName, op2w_gather(rMesh, rModel, prefix + rName, rows, 0))
                     .first;
        return it->second;
    };
    const auto wide = [&](const std::string& rName) -> const Op2wWide& {
        auto it = wide_cache.find(rName);
        if (it == wide_cache.end())
            it = wide_cache.emplace(rName, op2w_wide_gather(rMesh, rModel, prefix + rName, rows))
                     .first;
        return it->second;
    };

    const Op2wCandidate* best = nullptr;
    int best_score = 0;
    for (const Op2wCandidate& cand : candidates) {
        const Op2ElementLayout& lay = cand.mLayout;
        const char* loc = op2w_location(lay);
        const bool is_plain = !loc || (lay.mKind == Op2Values::Blocks && !lay.mStations);
        int score = 0, own = 0;
        bool have_loc = false;
        for (const Op2Member& member : lay.mMembers)
            for (const auto& [name, word] : op2w_names_of(member, rSuffix)) {
                // a complex or random table needs an array of its own: the real-only
                // members of a complex layout (the fibre distances) are shared
                const bool is_own =
                    !(Complex || Random) || name != member.mName || !rSuffix.empty();
                if (is_plain && !plain(name).empty()) {
                    ++score;
                    own += is_own;
                }
                if (loc && wide(name + loc).mWidth != 0) {
                    ++score;
                    own += is_own;
                    have_loc = true;
                }
            }
        if ((Strict && !have_loc) || !score || !own)
            continue;
        if (!best || score > best_score) {
            best = &cand;
            best_score = score;
        }
    }
    if (!best)
        return false;
    const Op2ElementLayout& lay = best->mLayout;
    const std::size_t num_wide = best->mNumWide;
    const char* loc = op2w_location(lay);
    const bool by_entry = lay.mKind == Op2Values::Station || lay.mKind == Op2Values::Ply;
    std::vector<std::pair<std::string, std::size_t>> members;
    for (const Op2Member& member : lay.mMembers)
        for (auto& pair : op2w_names_of(member, rSuffix))
            members.push_back(std::move(pair));
    std::map<std::string, const std::vector<double>*> plain_values;
    std::map<std::string, const Op2wWide*> loc_values;
    for (const auto& [name, word] : members) {
        const std::vector<double>& a = plain(name);
        if (!a.empty() &&
            (lay.mKind == Op2Values::Row || (lay.mKind == Op2Values::Blocks && !lay.mStations))) {
            plain_values[name] = &a;
            rTaken.insert(prefix + name);
        }
        if (loc) {
            const Op2wWide& b = wide(name + loc);
            if (b.mWidth != 0) {
                loc_values[name] = &b;
                rTaken.insert(prefix + name + loc);
            }
        }
    }

    const std::size_t count = rows.size();
    std::string data;
    double energy_total = 0.0;  // an energy table's header holds the sum of its energies
    if (by_entry) {
        // one entry per station or ply with any value, in element order
        std::size_t most = 0;
        for (const auto& [name, b] : loc_values)
            most = std::max(most, b->mWidth);
        std::size_t kept = 0;
        for (std::size_t r = 0; r < count; ++r)
            for (std::size_t c = 0; c < most; ++c) {
                bool any = false;
                for (const auto& [name, b] : loc_values)
                    any = any || (c < b->mWidth && !std::isnan(b->At(r, c)));
                if (!any)
                    continue;
                ++kept;
                Op2wRowBuf w(num_wide);
                w.I(0, rows[r].mEid * 10 + kOp2wDevice);
                if (lay.mKind == Op2Values::Ply)
                    w.I(1, static_cast<std::int64_t>(c) + 1);
                for (const auto& [name, word] : members) {
                    const auto it = loc_values.find(name);
                    if (it == loc_values.end() || c >= it->second->mWidth)
                        continue;
                    w.F(word, op2w_zero_nan(it->second->At(r, c)));
                }
                w.Append(data);
            }
        if (kept == 0)
            return false;
    } else {
        std::vector<std::size_t> keep;
        for (std::size_t r = 0; r < count; ++r) {
            bool shown = false;
            for (const auto& [name, a] : plain_values)
                shown = shown || !std::isnan((*a)[r]);
            for (const auto& [name, b] : loc_values)
                for (std::size_t c = 0; c < b->mWidth; ++c)
                    shown = shown || !std::isnan(b->At(r, c));
            if (shown)
                keep.push_back(r);
        }
        if (keep.empty())
            return false;
        const std::int64_t solid_nodes = op2_solid_nodes(Etype);
        const std::int64_t plate_nodes = op2_corner_nodes(Etype);
        const std::size_t ncorner =
            lay.mStations ? 0
                          : static_cast<std::size_t>((solid_nodes ? solid_nodes : plate_nodes) - 1);
        for (const std::size_t r : keep) {
            Op2wRowBuf w(num_wide);
            w.I(0, rows[r].mEid * 10 + kOp2wDevice);
            if (lay.mKind == Op2Values::Row) {
                for (const auto& [name, word] : members) {
                    const auto it = plain_values.find(name);
                    if (it != plain_values.end())
                        w.F(word, op2w_zero_nan((*it->second)[r]));
                }
                if (rGroup.mFamily == Op2Family::Energy) {
                    const auto it = plain_values.find(members[0].first);
                    if (it != plain_values.end())
                        energy_total += op2w_zero_nan((*it->second)[r]);
                }
                w.Append(data);
                continue;
            }
            const Op2wBlock& blk = rModel.Blocks()[rows[r].mBlock];
            const std::int64_t* conn = blk.mConn.data() + rows[r].mRow * blk.mNodes;
            const auto node_id = [&](std::size_t K) {
                return rModel.NodeIds()[static_cast<std::size_t>(conn[K])];
            };
            if (plate_nodes)
                w.mWords[1] = kOp2wCen;
            if (solid_nodes) {
                w.mWords[2] = kOp2wGrid;
                w.I(3, static_cast<std::int64_t>(ncorner));
            }
            for (std::size_t k = 0; k < lay.mBlocks; ++k) {
                const std::size_t base = lay.mFirst + k * lay.mBlock;
                if (lay.mStations) {
                    // the ends carry their GRIDs, the stations between them none
                    if (k == 0)
                        w.I(base, node_id(0));
                    else if (k == lay.mBlocks - 1)
                        w.I(base, node_id(1));
                } else if (k == 0) {  // the centre
                    w.mWords[base] = solid_nodes ? kOp2wCen : 0u;
                } else {
                    w.I(base, node_id(k - 1));
                }
                for (const auto& [name, word] : members) {
                    if (lay.mStations) {
                        const auto it = loc_values.find(name);
                        if (it != loc_values.end() && k < it->second->mWidth)
                            w.F(base + word, op2w_zero_nan(it->second->At(r, k)));
                        continue;
                    }
                    double v = 0.0;
                    const auto pit = plain_values.find(name);
                    if (pit != plain_values.end())
                        v = op2w_zero_nan((*pit->second)[r]);
                    if (k > 0) {
                        const auto lit = loc_values.find(name);
                        if (lit != loc_values.end() && k - 1 < lit->second->mWidth) {
                            const double c = lit->second->At(r, k - 1);
                            if (!std::isnan(c))
                                v = c;
                        }
                    }
                    w.F(base + word, v);
                }
            }
            w.Append(data);
        }
    }
    std::int32_t tcode = rGroup.mBase;
    std::string name = rGroup.mTable;
    if (Random) {
        for (const auto& kind : kOp2wRandomKinds)
            if (rSuffix == kind.first) {
                tcode += 4000 + 100 * kind.second;
                name = std::string(rGroup.mRandomPrefix) + (kind.first + 1) + "1";
            }
    } else if (Complex) {
        tcode += 1000;
    }
    const std::int32_t s_out =
        stress_like ? ((std::string_view(rGroup.mName) == "STRAIN" ? 10 : 0) | (best->mSCode & 1))
                    : 0;
    rStep.mLayout.emplace_back(name, tcode, Etype);
    auto& records = rStep.mTables[name];
    const std::int32_t header_type = rGroup.mFamily == Op2Family::Energy
                                         ? std::bit_cast<std::int32_t>(op2w_float(energy_total))
                                         : Etype;
    records.push_back(
        rHeader.Words(tcode, header_type, num_wide, s_out, rGroup.mThermal, Complex ? 2 : 1));
    records.push_back(std::move(data));
    return true;
}

/// Every element result table of the step: the forces, stresses, strains and heat
/// fluxes of the cards that have results, in the reader's layouts.
void op2w_result_tables(const Mesh& rMesh, const Op2wModel& rModel, const Op2wHeader& rHeader,
                        Op2wStep& rStep, std::set<std::string>& rTaken) {
    for (const Op2wResultGroup& group : kOp2wResultGroups) {
        struct Variant {
            std::string mSuffix;
            bool mComplex, mRandom;
        };
        std::vector<Variant> variants = {{"", false, false}, {"", true, false}};
        if (group.mFamily == Op2Family::Stress || group.mFamily == Op2Family::Force)
            for (const auto& kind : kOp2wRandomKinds)
                variants.push_back({kind.first, false, true});
        for (const Variant& variant : variants)
            for (const Op2wResultCard& card : op2w_result_cards()) {
                // an energy table holds any element
                static const std::vector<Op2wResultAlt> any = {{0, false}};
                for (const Op2wResultAlt& alt :
                     group.mFamily == Op2Family::Energy ? any : card.mAlts)
                    if (op2w_card_table(rMesh, rModel, rHeader, rStep, rTaken, group, card.mCard,
                                        alt.mEtype, alt.mStrict, variant.mSuffix, variant.mComplex,
                                        variant.mRandom))
                        break;
            }
    }
}

constexpr const char* kOp2wGpfMembers[6] = {"F1", "F2", "F3", "M1", "M2", "M3"};

/// Word @p K (0 or 1) of an 8-character text, blank padded.
std::uint32_t op2w_text_word(const std::string& rText, std::size_t K) {
    std::string t = rText.substr(0, 8);
    t.resize(8, ' ');
    std::uint32_t w = 0;
    std::memcpy(&w, t.data() + 4 * K, 4);
    return w;
}

/// Grid point forces, one `OGPFB1` record: a row per node of each element with
/// `GRID_FORCE:F1`...`M3` cell data (`(cells, nodes)` per block, a column per node of
/// the connectivity), then a row per point of each `GRID_FORCE:<label>:<M>` point data
/// (label `TOTALS`, `APP-LOAD`, `F-OF-SPC`...) with element 0.
void op2w_grid_force_tables(const Mesh& rMesh, const Op2wModel& rModel, const Op2wHeader& rHeader,
                            Op2wStep& rStep, std::set<std::string>& rTaken) {
    std::string data;
    std::size_t kept = 0;
    // The forces and moments (basic) in the output system of the row's point.
    const auto output = [&](std::size_t Point, double* pV) {
        if (rModel.Cd()[Point] == 0)
            return;
        const Op2wCord& system = rModel.OutputSystem(Point);
        const double* at = rModel.BasicPoints().data() + 3 * Point;
        double out[3];
        op2w_vector_to_local(system, at, pV, out);
        std::copy(out, out + 3, pV);
        op2w_vector_to_local(system, at, pV + 3, out);
        std::copy(out, out + 3, pV + 3);
    };
    for (std::size_t card = 0; card < kOp2wNumCards; ++card) {
        const std::vector<Op2wRow>& rows = rModel.Rows(card);
        if (rows.empty())
            continue;
        std::array<Op2wWide, 6> arrays;
        std::size_t width = 0;
        for (std::size_t k = 0; k < 6; ++k) {
            arrays[k] = op2w_wide_gather(rMesh, rModel,
                                         std::string("GRID_FORCE:") + kOp2wGpfMembers[k], rows);
            if (arrays[k].mWidth != 0) {
                rTaken.insert(std::string("GRID_FORCE:") + kOp2wGpfMembers[k]);
                width = std::max(width, arrays[k].mWidth);
            }
        }
        if (width == 0)
            continue;
        for (std::size_t r = 0; r < rows.size(); ++r) {
            const Op2wBlock& blk = rModel.Blocks()[rows[r].mBlock];
            const std::int64_t* conn = blk.mConn.data() + rows[r].mRow * blk.mNodes;
            for (std::size_t c = 0; c < std::min(width, blk.mNodes); ++c) {
                bool shown = false;
                for (const Op2wWide& a : arrays)
                    shown = shown || (c < a.mWidth && !std::isnan(a.At(r, c)));
                if (!shown)
                    continue;
                ++kept;
                Op2wRowBuf w(10);
                const auto point = static_cast<std::size_t>(conn[c]);
                w.I(0, rModel.NodeIds()[point] * 10 + kOp2wDevice);
                w.I(1, rows[r].mEid);
                w.mWords[2] = op2w_text_word(kOp2wCards[card].mName, 0);
                w.mWords[3] = op2w_text_word(kOp2wCards[card].mName, 1);
                double v[6];
                for (std::size_t k = 0; k < 6; ++k)
                    v[k] = c < arrays[k].mWidth ? op2w_zero_nan(arrays[k].At(r, c)) : 0.0;
                output(point, v);
                for (std::size_t k = 0; k < 6; ++k)
                    w.F(4 + k, v[k]);
                w.Append(data);
            }
        }
    }
    std::set<std::string> labels;
    for (const std::string& n : rMesh.PointDataNames()) {
        if (!n.starts_with("GRID_FORCE:"))
            continue;
        const std::size_t last = n.rfind(':');
        const std::size_t first = n.find(':');
        if (last == first || n.find(':', first + 1) != last)
            continue;
        const std::string member = n.substr(last + 1);
        if (std::find(std::begin(kOp2wGpfMembers), std::end(kOp2wGpfMembers), member) !=
            std::end(kOp2wGpfMembers))
            labels.insert(n.substr(first + 1, last - first - 1));
    }
    const std::size_t npts = rModel.NumPoints();
    std::vector<std::size_t> by_id(npts);  // the rows are by GRID id
    std::iota(by_id.begin(), by_id.end(), std::size_t{0});
    std::stable_sort(by_id.begin(), by_id.end(), [&rModel](std::size_t A, std::size_t B) {
        return rModel.NodeIds()[A] < rModel.NodeIds()[B];
    });
    for (const std::string& label : labels) {
        std::array<std::optional<detail::DoubleView>, 6> columns;
        for (std::size_t k = 0; k < 6; ++k) {
            const std::string name = "GRID_FORCE:" + label + ":" + kOp2wGpfMembers[k];
            if (!rMesh.HasPointData(name))
                continue;
            rTaken.insert(name);
            const NDArray& a = rMesh.PointData(name);
            if (a.Size() != npts)
                op2w_fail("'" + name + "' must have one value per point");
            columns[k].emplace(a);
        }
        const std::string text = label == "TOTALS" ? "*TOTALS*" : label;
        for (const std::size_t i : by_id) {
            bool shown = false;
            for (const auto& c : columns)
                shown = shown || (c && !std::isnan(c->Data()[i]));
            if (!shown)
                continue;
            ++kept;
            Op2wRowBuf w(10);
            w.I(0, rModel.NodeIds()[i] * 10 + kOp2wDevice);
            w.mWords[2] = op2w_text_word(text, 0);
            w.mWords[3] = op2w_text_word(text, 1);
            double v[6];
            for (std::size_t k = 0; k < 6; ++k)
                v[k] = columns[k] ? op2w_zero_nan(columns[k]->Data()[i]) : 0.0;
            output(i, v);
            for (std::size_t k = 0; k < 6; ++k)
                w.F(4 + k, v[k]);
            w.Append(data);
        }
    }
    if (kept == 0)
        return;
    rStep.mLayout.emplace_back("OGPFB1", 19, 0);
    auto& records = rStep.mTables["OGPFB1"];
    records.push_back(rHeader.Words(19, 0, 10));
    records.push_back(std::move(data));
}

Op2wStep op2w_step_tables(const Mesh& rMesh, const Op2wModel& rModel, double Time,
                          std::set<std::string>& rTaken) {
    const Op2wHeader header(rMesh, Time);
    Op2wStep step;
    step.mKey = header.Key();
    const std::size_t npts = rModel.NumPoints();
    for (const Op2wNodal& nodal : kOp2wNodal) {
        if (!rMesh.HasPointData(nodal.mName))
            continue;
        rTaken.insert(nodal.mName);
        const NDArray& base_array = rMesh.PointData(nodal.mName);
        const std::size_t ncomp = nodal.mThermal ? 1 : 3;
        if (base_array.Size() != npts * ncomp)
            op2w_fail(std::string("'") + nodal.mName + "' must have " + std::to_string(ncomp) +
                      " component(s) per point");
        const detail::DoubleView base_view(base_array);
        std::vector<double> base(base_view.Data(), base_view.Data() + npts * ncomp);
        if (!nodal.mThermal)
            rModel.ToOutput(base);  // in each point's output system
        std::vector<double> rot;
        bool has_rot = false;
        if (!nodal.mThermal) {
            const std::string rot_name = std::string(nodal.mName) + "_ROT";
            if (rMesh.HasPointData(rot_name)) {
                rTaken.insert(rot_name);
                const NDArray& rot_array = rMesh.PointData(rot_name);
                if (rot_array.Size() != npts * 3)
                    op2w_fail("'" + rot_name + "' must have 3 components per point");
                const detail::DoubleView rot_view(rot_array);
                rot.assign(rot_view.Data(), rot_view.Data() + npts * 3);
                rModel.ToOutput(rot);
                has_rot = true;
            }
        }
        std::string data;
        std::size_t kept = 0;
        std::vector<std::size_t> by_id(npts);  // the rows are by GRID id
        std::iota(by_id.begin(), by_id.end(), std::size_t{0});
        std::stable_sort(by_id.begin(), by_id.end(), [&rModel](std::size_t A, std::size_t B) {
            return rModel.NodeIds()[A] < rModel.NodeIds()[B];
        });
        for (const std::size_t i : by_id) {
            bool all_nan = true;
            for (std::size_t k = 0; k < ncomp; ++k)
                all_nan = all_nan && std::isnan(base[i * ncomp + k]);
            if (all_nan)
                continue;
            ++kept;
            Op2wRowBuf w(8);
            w.I(0, rModel.NodeIds()[i] * 10 + kOp2wDevice);
            w.I(1, 1);
            for (std::size_t k = 0; k < ncomp; ++k)
                w.F(2 + k, base[i * ncomp + k]);
            if (has_rot)
                for (std::size_t k = 0; k < 3; ++k)
                    w.F(5 + k, rot[i * 3 + k]);
            w.Append(data);
        }
        if (kept == 0)
            continue;
        step.mLayout.emplace_back(nodal.mTable, nodal.mTCode, 0);
        auto& records = step.mTables[nodal.mTable];
        records.push_back(header.Words(nodal.mTCode, 0, 8, 0, nodal.mThermal ? 1 : 0));
        records.push_back(std::move(data));
    }
    // Complex nodal tables: `<name>_real`/`_imag` and their `_ROT_` rotations, table code
    // 1000 + the real one, format code 2 (real/imaginary).
    for (const Op2wNodal& nodal : kOp2wNodal) {
        const std::string name = nodal.mName;
        if (nodal.mThermal || !rMesh.HasPointData(name + "_real") ||
            !rMesh.HasPointData(name + "_imag"))
            continue;
        std::array<std::vector<double>, 4> parts;  // empty: the mesh has no such part
        static const char* const suffixes[] = {"_real", "_imag", "_ROT_real", "_ROT_imag"};
        for (std::size_t k = 0; k < 4; ++k) {
            if (!rMesh.HasPointData(name + suffixes[k]))
                continue;
            rTaken.insert(name + suffixes[k]);
            const NDArray& a = rMesh.PointData(name + suffixes[k]);
            if (a.Size() != npts * 3)
                op2w_fail("'" + name + suffixes[k] + "' must have 3 components per point");
            const detail::DoubleView view(a);
            parts[k].assign(view.Data(), view.Data() + npts * 3);
            rModel.ToOutput(parts[k]);
        }
        std::string data;
        std::size_t kept = 0;
        std::vector<std::size_t> by_id(npts);
        std::iota(by_id.begin(), by_id.end(), std::size_t{0});
        std::stable_sort(by_id.begin(), by_id.end(), [&rModel](std::size_t A, std::size_t B) {
            return rModel.NodeIds()[A] < rModel.NodeIds()[B];
        });
        for (const std::size_t i : by_id) {
            bool all_nan = true;
            for (std::size_t k = 0; k < 3; ++k)
                all_nan =
                    all_nan && std::isnan(parts[0][i * 3 + k]) && std::isnan(parts[1][i * 3 + k]);
            if (all_nan)
                continue;
            ++kept;
            Op2wRowBuf w(14);
            w.I(0, rModel.NodeIds()[i] * 10 + kOp2wDevice);
            w.I(1, 1);
            for (std::size_t k = 0; k < 3; ++k) {
                w.F(2 + k, parts[0][i * 3 + k]);
                w.F(8 + k, parts[1][i * 3 + k]);
                if (!parts[2].empty())
                    w.F(5 + k, parts[2][i * 3 + k]);
                if (!parts[3].empty())
                    w.F(11 + k, parts[3][i * 3 + k]);
            }
            w.Append(data);
        }
        if (kept == 0)
            continue;
        step.mLayout.emplace_back(nodal.mTable, 1000 + nodal.mTCode, 0);
        auto& records = step.mTables[nodal.mTable];
        records.push_back(header.Words(1000 + nodal.mTCode, 0, 14, 0, 0, 2));
        records.push_back(std::move(data));
    }
    op2w_result_tables(rMesh, rModel, header, step, rTaken);
    op2w_grid_force_tables(rMesh, rModel, header, step, rTaken);
    return step;
}

void op2w_warn_dropped(const Mesh& rMesh, const Op2wModel& rModel,
                       const std::set<std::string>& rTaken) {
    std::set<std::string> names;
    for (const std::string& n : rMesh.PointDataNames())
        if (rTaken.count(n) == 0 && n != "nastran:cp" && n != "nastran:cd" && n != "nastran:nid")
            names.insert(n);
    for (const std::string& n : rMesh.CellDataNames())
        if (rTaken.count(n) == 0 && n != "nastran:eid" && n != "nastran:pid" &&
            n != "nastran:card" && n != "nastran:c1" && n != "nastran:c2" && n != "nastran:x" &&
            n != "nastran:g0" && n != "nastran:pin" && n != "nastran:w" && n != "nastran:k" &&
            n != "nastran:ge" && n != "nastran:s" && n != "nastran:b" && n != "nastran:m" &&
            n != "nastran:conm1")
            names.insert(n);
    for (const std::string& n : rMesh.FieldDataNames())
        if (n != kSequenceTimeKey && !n.starts_with("nastran:"))
            names.insert(n);
    if (!names.empty()) {
        const std::string list = detail::nastran_join(names);
        log::warn("Nastran OP2: arrays without a place in the file are not written: {}", list);
    }
    if (!rModel.Skipped().empty()) {
        const std::string list = detail::nastran_join(rModel.Skipped());
        log::warn("Nastran OP2: cell blocks with no element card are not written: {}", list);
    }
    if (!rModel.Unwritten().empty()) {
        const std::string list = detail::nastran_join(rModel.Unwritten());
        log::warn("Nastran OP2: element cards not written yet, their elements are left out: {}",
                  list);
    }
}

/// The whole file: header, model tables, then every result table with all steps'
/// blocks, step by step.
std::string op2w_assemble(const Op2wModel& rModel, const std::vector<Op2wStep>& rSteps) {
    std::string out = op2w_file_header();
    out += rModel.Geom1();
    out += rModel.Geom2();
    out += rModel.Ept();
    if (rModel.HasProperties())
        out += rModel.Mpt();
    for (const std::string& table : op2w_table_order()) {
        std::vector<std::string> records;
        for (const Op2wStep& step : rSteps) {
            const auto it = step.mTables.find(table);
            if (it != step.mTables.end())
                records.insert(records.end(), it->second.begin(), it->second.end());
        }
        if (!records.empty())
            out += op2w_table(table, records);
    }
    op2w_marker(out, 0);  // the end of the file
    return out;
}

void op2w_save(const std::string& rPath, const std::string& rBytes) {
    auto out = detail::make_classic_ofstream(rPath, std::ios::binary);
    if (!out)
        throw WriteError("Could not open file for writing: " + rPath);
    out.write(rBytes.data(), static_cast<std::streamsize>(rBytes.size()));
    out.close();
    if (!out)
        op2w_fail("failed writing " + rPath);
}

}  // namespace

void write_nastran_op2(const std::string& rPath, const Mesh& rMesh) {
    const detail::ProvenanceSlotlessWrite slotless;
    const Op2wModel model(rMesh);
    std::set<std::string> taken;
    const Op2wStep step = op2w_step_tables(rMesh, model, op2w_time_of(rMesh), taken);
    op2w_warn_dropped(rMesh, model, taken);
    op2w_save(rPath, op2w_assemble(model, {step}));
}

struct NastranOp2SeriesWriter::Impl {
    std::string mPath;
    std::optional<Op2wModel> mModel;
    std::vector<Op2wStep> mSteps;
    bool mDone = false;
};

NastranOp2SeriesWriter::NastranOp2SeriesWriter(const std::string& rPath)
    : mpImpl(std::make_unique<Impl>()) {
    mpImpl->mPath = rPath;
    // Fail now, not when the last step is written, if the path cannot be written.
    auto probe = detail::make_classic_ofstream(rPath, std::ios::binary);
    if (!probe)
        throw WriteError("Could not open file for writing: " + rPath);
}

NastranOp2SeriesWriter::~NastranOp2SeriesWriter() = default;
NastranOp2SeriesWriter::NastranOp2SeriesWriter(NastranOp2SeriesWriter&&) noexcept = default;
NastranOp2SeriesWriter& NastranOp2SeriesWriter::operator=(NastranOp2SeriesWriter&&) noexcept =
    default;

void NastranOp2SeriesWriter::Write(double Time, const Mesh& rMesh) {
    if (!mpImpl)
        op2w_fail("series: the writer was moved from");
    Impl& s = *mpImpl;
    const std::size_t index = s.mSteps.size();
    if (!s.mModel) {
        s.mModel.emplace(rMesh);
    } else if (s.mModel->Signature() != detail::nastran_signature(rMesh)) {
        op2w_fail("series: step " + std::to_string(index) +
                  "'s points or cells differ from the first step's; an OP2 file holds one "
                  "model -- write one file per step with '{step}'");
    }
    std::set<std::string> taken;
    Op2wStep step = op2w_step_tables(rMesh, *s.mModel, Time, taken);
    if (s.mSteps.empty()) {
        op2w_warn_dropped(rMesh, *s.mModel, taken);
    } else if (step.mLayout != s.mSteps.front().mLayout) {
        op2w_fail("series: step " + std::to_string(index) +
                  "'s result arrays differ from the first step's; a result table holds one "
                  "block per step");
    }
    // A step with no result table is no step of the file: its key is free.
    if (!step.mLayout.empty())
        for (const Op2wStep& earlier : s.mSteps)
            if (earlier.mKey == step.mKey)
                op2w_fail("series: step " + std::to_string(index) +
                          " has the subcase, analysis and load set, mode or time of an earlier "
                          "step; give it a 'nastran:subcase' or a different time");
    s.mSteps.push_back(std::move(step));
}

std::size_t NastranOp2SeriesWriter::NumSteps() const noexcept {
    return mpImpl ? mpImpl->mSteps.size() : 0;
}

void NastranOp2SeriesWriter::Finalize() {
    if (!mpImpl || mpImpl->mDone)
        return;
    if (mpImpl->mSteps.empty())
        op2w_fail("series: no step was written to " + mpImpl->mPath);
    mpImpl->mDone = true;
    if (const auto& model = mpImpl->mModel; model.has_value())
        op2w_save(mpImpl->mPath, op2w_assemble(*model, mpImpl->mSteps));
}

}  // namespace meshioplusplus
