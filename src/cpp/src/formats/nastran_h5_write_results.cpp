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

#ifdef MESHIOPLUSPLUS_HAS_HDF5

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <set>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>

// Project includes
#include "nastran_h5_internal.hpp"
#include "../detail/typed_view.hpp"
#include "meshioplusplus/ndarray.hpp"
#include "meshioplusplus/operations/sequence.hpp"

namespace meshioplusplus::detail::nh5_detail {

namespace {

bool nh5w_starts_with(const std::string& rS, const char* pPrefix) {
    return std::string_view(rS).starts_with(pPrefix);
}

std::int64_t nh5w_scalar_int(const Mesh& rMesh, const std::string& rName, std::int64_t Default) {
    if (!rMesh.HasFieldData(rName))
        return Default;
    const NDArray& a = rMesh.FieldData(rName);
    if (a.Size() == 0)
        return Default;
    return detail::Int64View(a).Data()[0];
}

double nh5w_scalar_double(const Mesh& rMesh, const std::string& rName, double Default) {
    if (!rMesh.HasFieldData(rName))
        return Default;
    const NDArray& a = rMesh.FieldData(rName);
    if (a.Size() == 0)
        return Default;
    return detail::DoubleView(a).Data()[0];
}

bool nh5w_ends_with(const std::string& rS, const std::string& rSuffix) {
    return std::string_view(rS).ends_with(rSuffix);
}

/// Insert or replace a member in a table's ordered members.
void nh5w_put(Nh5wMembers& rMembers, const std::string& rName, std::vector<double> Values) {
    for (auto& [name, values] : rMembers)
        if (name == rName) {
            values = std::move(Values);
            return;
        }
    rMembers.emplace_back(rName, std::move(Values));
}

bool nh5w_quiet_point(const std::string& rName) {
    return rName == "nastran:cp" || rName == "nastran:cd" || nh5w_starts_with(rName, "nastran:");
}

/// `{table: {member: (npoints,)}}` from the point data, members in order.
void nh5w_nodal_members(const Mesh& rMesh, std::size_t NumPoints, std::set<std::string>& rTaken,
                        std::map<std::string, Nh5wMembers>& rTables) {
    const std::vector<std::string> names = rMesh.PointDataNames();  // sorted
    auto values_of = [&](const std::string& rName) {
        const NDArray& a = rMesh.PointData(rName);
        const detail::DoubleView view(a);
        return std::vector<double>(view.Data(), view.Data() + a.Size());
    };
    // The three columns of a (n, 3) array.
    auto vector_of = [&](const std::string& rName) {
        const NDArray& a = rMesh.PointData(rName);
        if (a.Size() != NumPoints * 3)
            nh5w_fail("'" + rName + "' must have 3 components per point");
        rTaken.insert(rName);
        const std::vector<double> flat = values_of(rName);
        std::array<std::vector<double>, 3> cols;
        for (std::size_t k = 0; k < 3; ++k) {
            cols[k].resize(NumPoints);
            for (std::size_t i = 0; i < NumPoints; ++i)
                cols[k][i] = flat[i * 3 + k];
        }
        return cols;
    };
    for (const std::string& name : names) {
        if (nh5w_quiet_point(name))
            continue;
        if (nh5w_ends_with(name, "_real") &&
            rMesh.HasPointData(name.substr(0, name.size() - 5) + "_imag")) {
            const std::string base = name.substr(0, name.size() - 5);
            const bool rot = nh5w_ends_with(base, "_ROT");
            const std::string table = (rot ? base.substr(0, base.size() - 4) : base) + "_CPLX";
            const std::string prefix = rot ? "R" : "";
            const auto re = vector_of(base + "_real");
            const auto im = vector_of(base + "_imag");
            const char axes[] = {'X', 'Y', 'Z'};
            // MSC's column order: every real component, then every imaginary one.
            for (std::size_t k = 0; k < 3; ++k)
                nh5w_put(rTables[table], prefix + axes[k] + "R", re[k]);
            for (std::size_t k = 0; k < 3; ++k)
                nh5w_put(rTables[table], prefix + axes[k] + "I", im[k]);
        }
    }
    for (const std::string& name : names) {
        if (rTaken.count(name) || nh5w_quiet_point(name))
            continue;
        const NDArray& a = rMesh.PointData(name);
        const std::size_t colon = name.find(':');
        if (colon != std::string::npos) {
            if (a.Size() != NumPoints)
                continue;
            nh5w_put(rTables[name.substr(0, colon)], name.substr(colon + 1), values_of(name));
            rTaken.insert(name);
        } else if (nh5w_ends_with(name, "_ROT") && a.Size() == NumPoints * 3) {
            const std::string table = name.substr(0, name.size() - 4);
            const auto cols = vector_of(name);
            const char* axes[] = {"RX", "RY", "RZ"};
            for (std::size_t k = 0; k < 3; ++k)
                nh5w_put(rTables[table], axes[k], cols[k]);
        } else if (a.Size() == NumPoints * 3) {
            const auto cols = vector_of(name);
            const char* axes[] = {"X", "Y", "Z"};
            for (std::size_t k = 0; k < 3; ++k)
                nh5w_put(rTables[name], axes[k], cols[k]);
        } else if (a.Size() == NumPoints) {
            nh5w_put(rTables[name], "VALUE", values_of(name));
            rTaken.insert(name);
        }
    }
}

bool nh5w_is_group_name(const std::string& rS) {
    if (rS.empty() || !(rS[0] >= 'A' && rS[0] <= 'Z'))
        return false;
    for (const char c : rS)
        if (!((c >= 'A' && c <= 'Z') || (c >= '0' && c <= '9') || c == '_'))
            return false;
    return true;
}

/// A cell-data array of the cells of a card, in the card's row order, as its first column;
/// false when no block of the card has it.
bool nh5w_gather(const Mesh& rMesh, const std::string& rName, const Nh5wModel& rModel,
                 std::size_t Card, std::vector<double>& rOut) {
    if (!rMesh.HasCellData(rName))
        return false;
    const std::size_t nblocks = rMesh.CellDataNumBlocks(rName);
    const auto& rows = rModel.Rows(Card);
    rOut.assign(rows.size(), std::numeric_limits<double>::quiet_NaN());
    std::map<std::size_t, std::vector<double>> by_block;
    for (const Nh5wRow& row : rows) {
        const Nh5wBlock& blk = rModel.Blocks()[row.mBlock];
        if (by_block.find(row.mBlock) == by_block.end()) {
            if (blk.mIndex >= nblocks)
                nh5w_fail("'" + rName + "' has no array for every cell block");
            const NDArray& a = rMesh.CellData(rName, blk.mIndex);
            const std::size_t n = blk.mCount;
            if (n && (a.Size() < n || a.Size() % n))
                nh5w_fail("'" + rName + "' must have one value per cell");
            const detail::DoubleView view(a);
            const std::size_t width = n ? a.Size() / n : 1;
            std::vector<double> first(n);
            for (std::size_t i = 0; i < n; ++i)
                first[i] = view.Data()[i * width];
            by_block.emplace(row.mBlock, std::move(first));
        }
    }
    for (std::size_t i = 0; i < rows.size(); ++i)
        rOut[i] = by_block[rows[i].mBlock][rows[i].mRow];
    return true;
}

/// A `(cells, columns)` cell-data array of the cells of a card, in the card's row order, NaN
/// where a block lacks columns: `rWidth` is the widest block's. False when no block of the card
/// has it.
bool nh5w_gather_columns(const Mesh& rMesh, const std::string& rName, const Nh5wModel& rModel,
                         std::size_t Card, std::vector<double>& rOut, std::size_t& rWidth) {
    if (!rMesh.HasCellData(rName))
        return false;
    const std::size_t nblocks = rMesh.CellDataNumBlocks(rName);
    const auto& rows = rModel.Rows(Card);
    std::map<std::size_t, std::pair<std::size_t, std::vector<double>>> by_block;
    rWidth = 0;
    for (const Nh5wRow& row : rows) {
        const Nh5wBlock& blk = rModel.Blocks()[row.mBlock];
        if (by_block.find(row.mBlock) != by_block.end())
            continue;
        if (blk.mIndex >= nblocks)
            nh5w_fail("'" + rName + "' has no array for every cell block");
        const NDArray& a = rMesh.CellData(rName, blk.mIndex);
        const std::size_t n = blk.mCount;
        if (n && (a.Size() < n || a.Size() % n))
            nh5w_fail("'" + rName + "' must have one value per cell and column");
        const detail::DoubleView view(a);
        const std::size_t w = n ? a.Size() / n : 1;
        rWidth = std::max(rWidth, w);
        by_block.emplace(row.mBlock, std::make_pair(w, std::vector<double>(
                                                           view.Data(), view.Data() + a.Size())));
    }
    rWidth = std::max<std::size_t>(rWidth, 1);
    rOut.assign(rows.size() * rWidth, std::numeric_limits<double>::quiet_NaN());
    for (std::size_t i = 0; i < rows.size(); ++i) {
        const auto& [w, v] = by_block[rows[i].mBlock];
        for (std::size_t j = 0; j < w; ++j)
            rOut[i * rWidth + j] = v[rows[i].mRow * w + j];
    }
    return true;
}

/// A `@corner` cell-data array of the cells of a card, in the card's row order, as `Width`
/// entries per row: entry 0 is left NaN for the centre and entry j + 1 holds column j (the
/// cell's j-th node).
bool nh5w_gather_wide(const Mesh& rMesh, const std::string& rName, const Nh5wModel& rModel,
                      std::size_t Card, std::size_t Width, std::vector<double>& rOut) {
    if (!rMesh.HasCellData(rName))
        return false;
    const std::size_t nblocks = rMesh.CellDataNumBlocks(rName);
    const auto& rows = rModel.Rows(Card);
    rOut.assign(rows.size() * Width, std::numeric_limits<double>::quiet_NaN());
    std::map<std::size_t, std::pair<std::size_t, std::vector<double>>> by_block;
    for (const Nh5wRow& row : rows) {
        if (by_block.find(row.mBlock) != by_block.end())
            continue;
        const Nh5wBlock& blk = rModel.Blocks()[row.mBlock];
        if (blk.mIndex >= nblocks)
            nh5w_fail("'" + rName + "' has no array for every cell block");
        const NDArray& a = rMesh.CellData(rName, blk.mIndex);
        const std::size_t n = blk.mCount;
        if (n && (a.Size() < n || a.Size() % n))
            nh5w_fail("'" + rName + "' must have one value per cell and node");
        const detail::DoubleView view(a);
        by_block.emplace(row.mBlock,
                         std::make_pair(n ? a.Size() / n : 1,
                                        std::vector<double>(view.Data(), view.Data() + a.Size())));
    }
    for (std::size_t i = 0; i < rows.size(); ++i) {
        const auto& [w, v] = by_block[rows[i].mBlock];
        for (std::size_t j = 0; j < w && j + 1 < Width; ++j)
            rOut[i * Width + 1 + j] = v[rows[i].mRow * w + j];
    }
    return true;
}

bool nh5w_is_station_card(std::size_t Card) {
    return std::string_view(kNh5wCards[Card].mName) == "CBAR" ||
           std::string_view(kNh5wCards[Card].mName) == "CBEAM";
}

/// The shells a composite's plies are results of, and the family their ply tables take.
const char* nh5w_ply_family(std::size_t Card) {
    const std::string_view name = kNh5wCards[Card].mName;
    if (name == "CQUAD4")
        return "QUAD4";
    if (name == "CTRIA3")
        return "TRIA3";
    if (name == "CQUAD")
        return "QUADR";
    if (name == "CQUAD8")
        return "QUAD8";
    if (name == "CTRIA6")
        return "TRIA6";
    return nullptr;
}

std::vector<std::int64_t> nh5w_eids(const Nh5wModel& rModel, std::size_t Card) {
    std::vector<std::int64_t> out;
    for (const Nh5wRow& row : rModel.Rows(Card))
        out.push_back(row.mEid);
    return out;
}

/// The names of the cell-data arrays `<G>:<M><suffix>` ('' for the plain ones), by group and
/// member, both sorted.
std::map<std::string, std::map<std::string, std::string>> nh5w_split_names(
    const Mesh& rMesh, const std::string& rSuffix) {
    std::map<std::string, std::map<std::string, std::string>> found;
    for (const std::string& name : rMesh.CellDataNames()) {
        const std::size_t colon = name.find(':');
        if (colon == std::string::npos)
            continue;
        std::string base = name;
        if (!rSuffix.empty()) {
            if (!nh5w_ends_with(name, rSuffix))
                continue;
            base = name.substr(0, name.size() - rSuffix.size());
        }
        const std::string group = base.substr(0, colon);
        const std::string member = base.substr(colon + 1);
        if (!nh5w_is_group_name(group) || member.empty() || member.find('@') != std::string::npos)
            continue;
        found[group][member] = name;
    }
    return found;
}

void nh5w_element_members(const Mesh& rMesh, const Nh5wModel& rModel, std::set<std::string>& rTaken,
                          std::map<Nh5wKey, Nh5wTable>& rOut) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    // The centre values.
    for (const auto& [group, members] : nh5w_split_names(rMesh, "")) {
        for (std::size_t card = 0; card < kNh5wNumCards; ++card) {
            if (kNh5wCards[card].mFamily == nullptr || rModel.Rows(card).empty() ||
                nh5w_is_station_card(card))
                continue;
            Nh5wTable table;
            for (const auto& [member, name] : members) {
                std::vector<double> column;
                if (nh5w_gather(rMesh, name, rModel, card, column)) {
                    rTaken.insert(name);
                    table.mColumns.push_back(nh5w_floats(member, std::move(column)));
                }
            }
            if (!table.mColumns.empty()) {
                table.mEid = nh5w_eids(rModel, card);
                rOut[{group, card, ""}] = std::move(table);
            }
        }
    }
    // `<G>:<M>@corner` (cells, nodes): the corner entries of the array member `M`, whose entry
    // 0 is the centre value `<G>:<M>`.
    for (const std::string& name : rMesh.CellDataNames()) {
        if (!nh5w_ends_with(name, "@corner"))
            continue;
        const std::string base = name.substr(0, name.size() - 7);
        const std::size_t colon = base.find(':');
        if (colon == std::string::npos)
            continue;
        const std::string group = base.substr(0, colon);
        const std::string member = base.substr(colon + 1);
        if (!nh5w_is_group_name(group) || member.empty())
            continue;
        for (std::size_t card = 0; card < kNh5wNumCards; ++card) {
            const auto& rows = rModel.Rows(card);
            if (kNh5wCards[card].mFamily == nullptr || rows.empty() || nh5w_is_station_card(card))
                continue;
            std::size_t width = 1;
            for (const Nh5wRow& row : rows)
                width = std::max(width, rModel.Blocks()[row.mBlock].mNodes + 1);
            std::vector<double> wide;
            if (!nh5w_gather_wide(rMesh, name, rModel, card, width, wide))
                continue;
            Nh5wTable& table = rOut[{group, card, ""}];
            if (table.mEid.empty())
                table.mEid = nh5w_eids(rModel, card);
            if (nh5w_find(table.mColumns, "GRID") == nullptr) {
                std::vector<std::int64_t> grid(rows.size() * width, 0);
                for (std::size_t i = 0; i < rows.size(); ++i) {
                    const Nh5wBlock& blk = rModel.Blocks()[rows[i].mBlock];
                    for (std::size_t j = 0; j < blk.mNodes; ++j)
                        grid[i * width + 1 + j] = rModel.NodeIds()[static_cast<std::size_t>(
                            blk.mConn[rows[i].mRow * blk.mNodes + j])];
                }
                table.mColumns.push_back(nh5w_ints("GRID", std::move(grid), width));
            }
            for (auto m = table.mColumns.begin(); m != table.mColumns.end(); ++m)
                if (m->mName == member && m->mArity == 1 && m->mFloat) {
                    for (std::size_t i = 0; i < rows.size(); ++i)
                        wide[i * width] = m->mF[i];
                    table.mColumns.erase(m);
                    break;
                }
            table.mColumns.push_back(nh5w_floats(member, std::move(wide), width));
            rTaken.insert(name);
        }
    }
    // `<G>:<M>@ply` of the shells as rows of a `<FAMILY>_COMP` table: one per ply with any
    // value, `PLY` (from 1) and the members.
    for (const auto& [group, members] : nh5w_split_names(rMesh, "@ply")) {
        for (std::size_t card = 0; card < kNh5wNumCards; ++card) {
            if (nh5w_ply_family(card) == nullptr || rModel.Rows(card).empty())
                continue;
            std::vector<std::pair<std::string, std::vector<double>>> arrays;
            std::vector<std::size_t> widths;
            for (const auto& [member, name] : members) {
                std::vector<double> wide;
                std::size_t w = 0;
                if (nh5w_gather_columns(rMesh, name, rModel, card, wide, w)) {
                    arrays.emplace_back(member, std::move(wide));
                    widths.push_back(w);
                    rTaken.insert(name);
                }
            }
            if (arrays.empty())
                continue;
            const std::size_t width = *std::max_element(widths.begin(), widths.end());
            const std::size_t n = rModel.Rows(card).size();
            // gather_columns pads to the block's own width: re-pad to the widest
            for (std::size_t a = 0; a < arrays.size(); ++a)
                if (widths[a] != width) {
                    std::vector<double> padded(n * width, nan);
                    for (std::size_t i = 0; i < n; ++i)
                        std::copy(arrays[a].second.begin() + static_cast<long>(i * widths[a]),
                                  arrays[a].second.begin() + static_cast<long>((i + 1) * widths[a]),
                                  padded.begin() + static_cast<long>(i * width));
                    arrays[a].second = std::move(padded);
                }
            const std::vector<std::int64_t> all_eids = nh5w_eids(rModel, card);
            Nh5wTable table;
            std::vector<std::int64_t> ply;
            std::vector<std::pair<std::size_t, std::size_t>> rows;
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t c = 0; c < width; ++c) {
                    bool shown = false;
                    for (const auto& [m, v] : arrays)
                        shown = shown || !std::isnan(v[i * width + c]);
                    if (shown)
                        rows.emplace_back(i, c);
                }
            for (const auto& [i, c] : rows) {
                table.mEid.push_back(all_eids[i]);
                ply.push_back(static_cast<std::int64_t>(c) + 1);
            }
            table.mColumns.push_back(nh5w_ints("PLY", std::move(ply)));
            for (const auto& [m, v] : arrays) {
                std::vector<double> column;
                column.reserve(rows.size());
                for (const auto& [i, c] : rows)
                    column.push_back(v[i * width + c]);
                table.mColumns.push_back(nh5w_floats(m, std::move(column)));
            }
            rOut[{group, card, "ply"}] = std::move(table);
        }
    }
    // The bars and beams: a `BEAM` row per beam with 11-slot arrays (`GRID` names its two ends,
    // `SD` the station along it) and a `BARS` row per station of a bar, from
    // `<G>:<M>@station` (entry 0 is end A) and the plain `<G>:<M>` (end A).
    const auto plain = nh5w_split_names(rMesh, "");
    const auto stations = nh5w_split_names(rMesh, "@station");
    std::set<std::string> station_groups;
    for (const auto& [group, members] : plain)
        station_groups.insert(group);
    for (const auto& [group, members] : stations)
        station_groups.insert(group);
    for (const std::string& group : station_groups) {
        for (std::size_t card = 0; card < kNh5wNumCards; ++card) {
            if (!nh5w_is_station_card(card) || rModel.Rows(card).empty())
                continue;
            const auto& rows = rModel.Rows(card);
            const std::size_t n = rows.size();
            const auto plain_group = plain.find(group);
            const auto station_group = stations.find(group);
            std::set<std::string> member_names;
            if (plain_group != plain.end())
                for (const auto& [m, name] : plain_group->second)
                    member_names.insert(m);
            if (station_group != stations.end())
                for (const auto& [m, name] : station_group->second)
                    member_names.insert(m);
            std::vector<std::pair<std::string, std::pair<std::size_t, std::vector<double>>>> arrays;
            for (const std::string& member : member_names) {
                std::vector<double> wide;
                std::size_t w = 0;
                bool have = false;
                if (station_group != stations.end() && station_group->second.count(member)) {
                    const std::string& name = station_group->second.at(member);
                    have = nh5w_gather_columns(rMesh, name, rModel, card, wide, w);
                    rTaken.insert(name);
                }
                if (plain_group != plain.end() && plain_group->second.count(member)) {
                    const std::string& name = plain_group->second.at(member);
                    std::vector<double> single;
                    if (nh5w_gather(rMesh, name, rModel, card, single)) {
                        rTaken.insert(name);
                        if (!have) {
                            wide = std::move(single);
                            w = 1;
                            have = true;
                        } else {
                            for (std::size_t i = 0; i < n; ++i)
                                if (std::isnan(wide[i * w]))
                                    wide[i * w] = single[i];
                        }
                    }
                }
                if (have)
                    arrays.push_back({member, {w, std::move(wide)}});
            }
            if (arrays.empty())
                continue;
            const bool has_sd = std::any_of(arrays.begin(), arrays.end(),
                                            [](const auto& A) { return A.first == "SD"; });
            Nh5wTable table;
            if (std::string_view(kNh5wCards[card].mName) == "CBEAM") {
                table.mEid = nh5w_eids(rModel, card);
                std::vector<bool> shown(n * 11, false);
                std::vector<Nh5wColumn> members;
                for (const auto& [member, wv] : arrays) {
                    const auto& [w, v] = wv;
                    std::vector<double> full(n * 11, nan);
                    for (std::size_t i = 0; i < n; ++i)
                        for (std::size_t k = 0; k < std::min<std::size_t>(11, w); ++k) {
                            full[i * 11 + k] = v[i * w + k];
                            if (!std::isnan(full[i * 11 + k]))
                                shown[i * 11 + k] = true;
                        }
                    members.push_back(nh5w_floats(member, std::move(full), 11));
                }
                std::vector<std::int64_t> grid(n * 11, 0);
                for (std::size_t i = 0; i < n; ++i) {
                    const Nh5wBlock& blk = rModel.Blocks()[rows[i].mBlock];
                    const std::int64_t* conn = blk.mConn.data() + rows[i].mRow * blk.mNodes;
                    grid[i * 11] = rModel.NodeIds()[static_cast<std::size_t>(conn[0])];
                    grid[i * 11 + 10] = rModel.NodeIds()[static_cast<std::size_t>(conn[1])];
                }
                table.mColumns.push_back(nh5w_ints("GRID", std::move(grid), 11));
                if (!has_sd) {  // the station along the beam: 0 to 1 over the 11 slots
                    std::vector<double> sd(n * 11, 0.0);
                    for (std::size_t i = 0; i < n; ++i)
                        for (std::size_t k = 0; k < 11; ++k)
                            sd[i * 11 + k] =
                                shown[i * 11 + k] ? static_cast<double>(k) / 10.0 : 0.0;
                    table.mColumns.push_back(nh5w_floats("SD", std::move(sd), 11));
                }
                for (Nh5wColumn& c : members)
                    table.mColumns.push_back(std::move(c));
            } else {
                std::size_t width = 1;
                for (const auto& [member, wv] : arrays)
                    width = std::max(width, wv.first);
                std::vector<std::pair<std::size_t, std::size_t>> rowcols;
                for (std::size_t i = 0; i < n; ++i)
                    for (std::size_t c = 0; c < width; ++c) {
                        bool shown = false;
                        for (const auto& [member, wv] : arrays)
                            shown =
                                shown || (c < wv.first && !std::isnan(wv.second[i * wv.first + c]));
                        if (shown)
                            rowcols.emplace_back(i, c);
                    }
                const std::vector<std::int64_t> all_eids = nh5w_eids(rModel, card);
                for (const auto& [i, c] : rowcols)
                    table.mEid.push_back(all_eids[i]);
                if (!has_sd) {
                    std::vector<double> sd;
                    sd.reserve(rowcols.size());
                    for (const auto& [i, c] : rowcols)
                        sd.push_back(static_cast<double>(c) /
                                     static_cast<double>(std::max<std::size_t>(width - 1, 1)));
                    table.mColumns.push_back(nh5w_floats("SD", std::move(sd)));
                }
                for (const auto& [member, wv] : arrays) {
                    std::vector<double> column;
                    column.reserve(rowcols.size());
                    for (const auto& [i, c] : rowcols)
                        column.push_back(c < wv.first ? wv.second[i * wv.first + c] : nan);
                    table.mColumns.push_back(nh5w_floats(member, std::move(column)));
                }
            }
            rOut[{group, card, ""}] = std::move(table);
        }
    }
}

/// One result table over the steps that have rows for it, and its INDEX twin.
/// `Columns(step)` gives the step's `(member, values)` pairs (ids first).
struct Nh5wTableRows {
    std::vector<std::int64_t> mDomain;
    std::vector<Nh5wColumn> mColumns;
    std::vector<std::int64_t> mIndexDomain, mIndexPosition, mIndexLength;
};

void nh5w_emit(hid_t File, const std::string& rParent, const std::string& rName,
               const std::vector<std::pair<std::int64_t, std::vector<Nh5wColumn>>>& rPerStep) {
    Nh5wTableRows out;
    std::size_t position = 0;
    for (const auto& [domain, columns] : rPerStep) {
        const std::size_t count = columns.front().Rows();
        if (count == 0)
            continue;
        if (out.mColumns.empty())
            for (const Nh5wColumn& c : columns) {
                if (c.mName == "DOMAIN_ID")
                    continue;  // the table's last column: every row's step
                Nh5wColumn empty;
                empty.mName = c.mName;
                empty.mFloat = c.mFloat;
                empty.mString = c.mString;
                empty.mArity = c.mArity;
                out.mColumns.push_back(std::move(empty));
            }
        std::size_t dst_at = 0;
        for (const Nh5wColumn& src : columns) {
            if (src.mName == "DOMAIN_ID")
                continue;
            auto& dst = out.mColumns[dst_at++];
            dst.mI.insert(dst.mI.end(), src.mI.begin(), src.mI.end());
            dst.mF.insert(dst.mF.end(), src.mF.begin(), src.mF.end());
            dst.mS += src.mS;
        }
        out.mDomain.insert(out.mDomain.end(), count, domain);
        out.mIndexDomain.push_back(domain);
        out.mIndexPosition.push_back(static_cast<std::int64_t>(position));
        out.mIndexLength.push_back(static_cast<std::int64_t>(count));
        position += count;
    }
    if (out.mColumns.empty())
        return;
    out.mColumns.push_back(nh5w_ints("DOMAIN_ID", out.mDomain));
    nh5w_require_group(File, "/NASTRAN/RESULT/" + rParent);
    nh5w_write_table(File, "/NASTRAN/RESULT/" + rParent + "/" + rName, out.mColumns);
    nh5w_require_group(File, "/INDEX/NASTRAN/RESULT/" + rParent);
    nh5w_write_table(
        File, "/INDEX/NASTRAN/RESULT/" + rParent + "/" + rName,
        {nh5w_ints("DOMAIN_ID", out.mIndexDomain), nh5w_ints("POSITION", out.mIndexPosition),
         nh5w_ints("LENGTH", out.mIndexLength)});
}

/// The name of a result table: the card's family (MSC calls a CQUAD4's stresses and strains
/// `QUAD_CN` and its forces `QUAD4_CN`), `_COMP` for plies.
std::string nh5w_table_name(const std::string& rGroup, std::size_t Card,
                            const std::string& rVariant) {
    if (rVariant == "ply")
        return std::string(nh5w_ply_family(Card)) + "_COMP";
    if (std::string_view(kNh5wCards[Card].mName) == "CQUAD4")
        return rGroup == "ELEMENT_FORCE" ? "QUAD4_CN" : "QUAD_CN";
    return kNh5wCards[Card].mFamily;
}

}  // namespace

double nh5w_time_of(const Mesh& rMesh) {
    return nh5w_scalar_double(rMesh, kSequenceTimeKey, 0.0);
}

Nh5wStep nh5w_make_step(const Mesh& rMesh, const Nh5wModel& rModel, double Time, std::size_t Index,
                        std::set<std::string>& rTaken) {
    Nh5wStep step;
    step.mDomain = static_cast<std::int64_t>(Index) + 1;
    step.mSubcase = nh5w_scalar_int(rMesh, "nastran:subcase", 1);
    step.mStep = nh5w_scalar_int(rMesh, "nastran:step", static_cast<std::int64_t>(Index));
    step.mAnalysis = nh5w_scalar_int(rMesh, "nastran:analysis", Time == 0.0 ? 1 : 6);
    step.mTime = Time;
    step.mEigi = nh5w_scalar_double(rMesh, "nastran:eigi", 0.0);
    step.mMode = nh5w_scalar_int(rMesh, "nastran:mode", 1);
    nh5w_nodal_members(rMesh, rModel.NumPoints(), rTaken, step.mNodal);
    nh5w_element_members(rMesh, rModel, rTaken, step.mElemental);
    for (const auto& [table, members] : step.mNodal) {
        step.mSignature += "N:" + table;
        for (const auto& [m, v] : members)
            step.mSignature += "," + m;
        step.mSignature += ";";
    }
    for (const auto& [key, table] : step.mElemental) {
        step.mSignature += "E:" + std::get<0>(key) + "/" + std::to_string(std::get<1>(key)) + "/" +
                           std::get<2>(key);
        for (const Nh5wColumn& c : table.mColumns)
            step.mSignature += "," + c.mName;
        step.mSignature += ";";
    }
    return step;
}

void nh5w_write_results(hid_t File, const Nh5wModel& rModel, const std::vector<Nh5wStep>& rSteps) {
    bool any = false;
    for (const Nh5wStep& s : rSteps)
        any = any || !s.mNodal.empty() || !s.mElemental.empty();
    if (!any)
        return;
    nh5w_require_group(File, "/NASTRAN/RESULT");
    {
        std::vector<std::int64_t> id, subcase, step, analysis, mode;
        std::vector<double> time, eigi;
        for (const Nh5wStep& s : rSteps) {
            id.push_back(s.mDomain);
            subcase.push_back(s.mSubcase);
            step.push_back(s.mStep);
            analysis.push_back(s.mAnalysis);
            time.push_back(s.mTime);
            eigi.push_back(s.mEigi);
            mode.push_back(s.mMode);
        }
        const std::vector<std::int64_t> zeros(rSteps.size(), 0);
        std::vector<Nh5wColumn> columns = {nh5w_ints("ID", id),
                                           nh5w_ints("SUBCASE", subcase),
                                           nh5w_ints("STEP", step),
                                           nh5w_ints("ANALYSIS", analysis),
                                           nh5w_floats("TIME_FREQ_EIGR", time),
                                           nh5w_floats("EIGI", eigi),
                                           nh5w_ints("MODE", mode)};
        for (const char* extra : {"DESIGN_CYCLE", "RANDOM", "SE", "AFPM", "TRMC", "INSTANCE",
                                  "MODULE", "SUBSTEP", "IMPFID"})
            columns.push_back(nh5w_ints(extra, zeros));
        nh5w_write_table(File, "/NASTRAN/RESULT/DOMAINS", columns);
    }
    std::set<std::string> tables;
    for (const Nh5wStep& s : rSteps)
        for (const auto& [t, m] : s.mNodal)
            tables.insert(t);
    for (const std::string& table : tables) {
        std::vector<std::pair<std::int64_t, std::vector<Nh5wColumn>>> per_step;
        for (const Nh5wStep& s : rSteps) {
            const auto it = s.mNodal.find(table);
            if (it == s.mNodal.end())
                continue;
            const Nh5wMembers& members = it->second;
            std::vector<std::size_t> keep;
            for (std::size_t i = 0; i < rModel.NumPoints(); ++i) {
                bool all_nan = true;
                for (const auto& [m, v] : members)
                    all_nan = all_nan && std::isnan(v[i]);
                if (!all_nan)
                    keep.push_back(i);
            }
            std::vector<Nh5wColumn> columns;
            std::vector<std::int64_t> ids;
            ids.reserve(keep.size());
            for (const std::size_t i : keep)
                ids.push_back(rModel.NodeIds()[i]);
            columns.push_back(nh5w_ints("ID", ids));
            for (const auto& [m, v] : members) {
                std::vector<double> picked;
                picked.reserve(keep.size());
                for (const std::size_t i : keep)
                    picked.push_back(v[i]);
                columns.push_back(nh5w_floats(m, std::move(picked)));
            }
            per_step.emplace_back(
                s.mDomain, nh5w_fill("RESULT/NODAL/" + table, std::move(columns), keep.size()));
        }
        nh5w_emit(File, "NODAL", table, per_step);
    }
    std::set<Nh5wKey> keys;
    for (const Nh5wStep& s : rSteps)
        for (const auto& [k, t] : s.mElemental)
            keys.insert(k);
    for (const Nh5wKey& key : keys) {
        const std::string& group = std::get<0>(key);
        const std::string name = nh5w_table_name(group, std::get<1>(key), std::get<2>(key));
        const std::string path = std::string("RESULT/ELEMENTAL/").append(group).append("/") + name;
        std::vector<std::pair<std::int64_t, std::vector<Nh5wColumn>>> per_step;
        for (const Nh5wStep& s : rSteps) {
            const auto it = s.mElemental.find(key);
            if (it == s.mElemental.end())
                continue;
            const Nh5wTable& table = it->second;
            const std::size_t rows = table.mEid.size();
            std::vector<std::size_t> keep;
            for (std::size_t i = 0; i < rows; ++i) {
                bool all_nan = true;
                for (const Nh5wColumn& c : table.mColumns)
                    if (c.mFloat)
                        for (std::size_t k = 0; k < c.mArity; ++k)
                            all_nan = all_nan && std::isnan(c.mF[i * c.mArity + k]);
                if (!all_nan)
                    keep.push_back(i);
            }
            std::vector<Nh5wColumn> provided;
            std::vector<std::int64_t> eids;
            eids.reserve(keep.size());
            for (const std::size_t i : keep)
                eids.push_back(table.mEid[i]);
            provided.push_back(nh5w_ints(group == "ENERGY" ? "ID" : "EID", eids));
            for (const Nh5wColumn& c : table.mColumns) {
                Nh5wColumn picked;
                picked.mName = c.mName;
                picked.mFloat = c.mFloat;
                picked.mArity = c.mArity;
                for (const std::size_t i : keep) {
                    if (c.mFloat)
                        picked.mF.insert(picked.mF.end(),
                                         c.mF.begin() + static_cast<long>(i * c.mArity),
                                         c.mF.begin() + static_cast<long>((i + 1) * c.mArity));
                    else
                        picked.mI.insert(picked.mI.end(),
                                         c.mI.begin() + static_cast<long>(i * c.mArity),
                                         c.mI.begin() + static_cast<long>((i + 1) * c.mArity));
                }
                provided.push_back(std::move(picked));
            }
            per_step.emplace_back(s.mDomain, nh5w_fill(path, std::move(provided), keep.size()));
        }
        nh5w_emit(File, "ELEMENTAL/" + group, name, per_step);
    }
}

}  // namespace meshioplusplus::detail::nh5_detail

#endif  // MESHIOPLUSPLUS_HAS_HDF5
