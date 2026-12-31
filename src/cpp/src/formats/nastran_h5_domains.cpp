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
#include <cctype>
#include <cstddef>
#include <cstdint>
#include <map>
#include <set>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

// Project includes
#include "nastran_h5_internal.hpp"
#include "meshioplusplus/detail/hdf5_util.hpp"
#include "meshioplusplus/detail/nastran_model.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/ndarray.hpp"
#include "meshioplusplus/read_options.hpp"

namespace meshioplusplus::detail::nh5_detail {

const std::vector<Nh5ValueCard>& nh5_value_cards() {
    static const std::vector<Nh5ValueCard> cards = {
        {"PSHELL",
         "PID",
         {{"MID1", nullptr, true, 1}, {"T", nullptr, false, 1.0}, {"NSM", nullptr, false, 0.0}}},
        {"PROD",
         "PID",
         {{"MID", nullptr, true, 1},
          {"A", nullptr, false, 1.0},
          {"J", nullptr, false, 0.0},
          {"C", nullptr, false, 0.0},
          {"NSM", nullptr, false, 0.0}}},
        {"PTUBE",
         "PID",
         {{"MID", nullptr, true, 1},
          {"OD", nullptr, false, 1.0},
          {"T", nullptr, false, 0.0},
          {"NSM", nullptr, false, 0.0}}},
        {"PSOLID", "PID", {{"MID", nullptr, true, 1}}},
        {"PBAR",
         "PID",
         {{"MID", nullptr, true, 1},
          {"A", nullptr, false, 1.0},
          {"I1", nullptr, false, 0.0},
          {"I2", nullptr, false, 0.0},
          {"J", nullptr, false, 0.0},
          {"NSM", nullptr, false, 0.0},
          {"C1", nullptr, false, 0.0},
          {"C2", nullptr, false, 0.0},
          {"D1", nullptr, false, 0.0},
          {"D2", nullptr, false, 0.0},
          {"E1", nullptr, false, 0.0},
          {"E2", nullptr, false, 0.0},
          {"F1", nullptr, false, 0.0},
          {"F2", nullptr, false, 0.0},
          {"K1", nullptr, false, 0.0},
          {"K2", nullptr, false, 0.0},
          {"I12", nullptr, false, 0.0}}},
        {"PELAS",
         "PID",
         {{"K", nullptr, false, 1.0}, {"GE", nullptr, false, 0.0}, {"S", nullptr, false, 0.0}}},
        {"PDAMP", "PID", {{"B", nullptr, false, 1.0}}},
        {"PVISC", "PID", {{"CE", nullptr, false, 1.0}, {"CR", nullptr, false, 0.0}}},
        {"PSHEAR",
         "PID",
         {{"MID", nullptr, true, 1},
          {"T", nullptr, false, 1.0},
          {"NSM", nullptr, false, 0.0},
          {"F1", nullptr, false, 0.0},
          {"F2", nullptr, false, 0.0}}},
        {"MAT1",
         "MID",
         {{"E", nullptr, false, 1.0},
          {"G", nullptr, false, 0.0},
          {"NU", nullptr, false, 0.3},
          {"RHO", nullptr, false, 0.0},
          {"A", nullptr, false, 0.0},
          {"TREF", nullptr, false, 0.0},
          {"GE", nullptr, false, 0.0}}},
        {"MAT2",
         "MID",
         {{"G11", nullptr, false, 1.0},
          {"G12", nullptr, false, 0.0},
          {"G13", nullptr, false, 0.0},
          {"G22", nullptr, false, 1.0},
          {"G23", nullptr, false, 0.0},
          {"G33", nullptr, false, 1.0},
          {"RHO", nullptr, false, 0.0},
          {"A1", nullptr, false, 0.0},
          {"A2", nullptr, false, 0.0},
          {"A3", "A12", false, 0.0},
          {"TREF", nullptr, false, 0.0},
          {"GE", nullptr, false, 0.0},
          {"ST", nullptr, false, 0.0},
          {"SC", nullptr, false, 0.0},
          {"SS", nullptr, false, 0.0},
          {"MCSID", nullptr, true, 0}}},
        {"MAT4",
         "MID",
         {{"K", nullptr, false, 1.0},
          {"CP", nullptr, false, 0.0},
          {"RHO", nullptr, false, 1.0},
          {"H", nullptr, false, 0.0},
          {"MU", nullptr, false, 0.0},
          {"HGEN", nullptr, false, 1.0},
          {"REFENTH", nullptr, false, 0.0},
          {"TCH", nullptr, false, 0.0},
          {"TDELTA", nullptr, false, 0.0},
          {"QLAT", nullptr, false, 0.0}}},
    };
    return cards;
}

[[noreturn]] void nh5_fail(const std::string& rMessage) {
    throw ReadError("MSC Nastran HDF5: " + rMessage);
}

std::string nh5_path(const std::string& rParent, const std::string& rName) {
    std::string path = rParent;
    path += '/';
    path += rName;
    return path;
}

bool nh5_has_member(const std::vector<h5::CompoundMember>& rMembers, const std::string& rName) {
    for (const h5::CompoundMember& m : rMembers)
        if (m.mName == rName)
            return true;
    return false;
}

bool nh5_is_dataset(hid_t loc, const std::string& rName) {
    h5::SilenceErrors quiet;
    h5::Hid obj(H5Oopen(loc, rName.c_str(), H5P_DEFAULT), H5Oclose);
    return obj.Valid() && H5Iget_type(obj) == H5I_DATASET;
}

bool nh5_is_group(hid_t loc, const std::string& rName) {
    h5::SilenceErrors quiet;
    h5::Hid obj(H5Oopen(loc, rName.c_str(), H5P_DEFAULT), H5Oclose);
    return obj.Valid() && H5Iget_type(obj) == H5I_GROUP;
}

/** An integer member, all rows, as int64 (shape kept). */
std::vector<std::int64_t> nh5_int_member(hid_t file, const std::string& rPath,
                                         const std::string& rMember, std::size_t Row0,
                                         std::size_t Count, std::size_t* pWidth) {
    const DType as = DType::Int64;
    const NDArray a = h5::read_compound_member(file, rPath, rMember, Row0, Count, &as);
    const std::int64_t* p = a.As<std::int64_t>();
    if (pWidth != nullptr) {
        std::size_t width = 1;
        for (std::size_t k = 1; k < a.Shape().size(); ++k)
            width *= a.Shape()[k];
        *pWidth = width;
    }
    return {p, p + a.Size()};
}

/** A float member as double, reduced to its first entry per row when it is an array. */
std::vector<double> nh5_float_member(hid_t file, const std::string& rPath,
                                     const std::string& rMember, std::size_t Row0,
                                     std::size_t Count) {
    const DType as = DType::Float64;
    const NDArray a = h5::read_compound_member(file, rPath, rMember, Row0, Count, &as);
    const double* p = a.As<double>();
    const std::size_t width = Count == 0 ? 1 : a.Size() / Count;
    std::vector<double> out(Count);
    for (std::size_t i = 0; i < Count; ++i)
        out[i] = p[i * width];
    return out;
}

/** A float member as double, every entry: (Count * width) values and the width. */
std::vector<double> nh5_float_member_all(hid_t file, const std::string& rPath,
                                         const std::string& rMember, std::size_t Row0,
                                         std::size_t Count, std::size_t& rWidth) {
    const DType as = DType::Float64;
    const NDArray a = h5::read_compound_member(file, rPath, rMember, Row0, Count, &as);
    rWidth = Count == 0 ? 1 : a.Size() / Count;
    const double* p = a.As<double>();
    return {p, p + a.Size()};
}

bool nh5_is_float(const h5::CompoundMember& rM) {
    return rM.mNumeric && (rM.mDtype == DType::Float32 || rM.mDtype == DType::Float64);
}

namespace {

/// Whether @p rCard is a material card (its table is below /MATERIAL).
bool nh5_is_material(const std::string& rCard) {
    return rCard.compare(0, 3, "MAT") == 0;
}

/** Sorted names of the datasets (or groups) directly under a path; none if it is absent. */
std::vector<std::string> nh5_children(hid_t file, const std::string& rPath, bool Groups) {
    std::vector<std::string> out;
    if (!h5::exists(file, rPath) || !nh5_is_group(file, rPath))
        return out;
    const h5::Hid g = h5::open_group(file, rPath);
    for (const std::string& name : h5::link_names(g)) {
        const std::string full = nh5_path(rPath, name);
        if (Groups ? nh5_is_group(file, full) : nh5_is_dataset(file, full))
            out.push_back(name);
    }
    std::sort(out.begin(), out.end());
    return out;
}

std::size_t nh5_rows(hid_t file, const std::string& rPath) {
    return h5::dataset_num_rows(file, rPath);
}

/** The CORD1R/C/S and CORD2R/C/S tables of /NASTRAN/INPUT/COORDINATE_SYSTEM. */
std::vector<detail::NastranCoordCard> nh5_coord_cards(hid_t File) {
    const std::string dir = "/NASTRAN/INPUT/COORDINATE_SYSTEM";
    std::vector<detail::NastranCoordCard> out;
    static const std::pair<const char*, int> tables[] = {
        {"CORD2R", 1}, {"CORD2C", 2}, {"CORD2S", 3}, {"CORD1R", 1}, {"CORD1C", 2}, {"CORD1S", 3}};
    for (const auto& [name, type] : tables) {
        const std::string path = nh5_path(dir, name);
        if (!nh5_is_dataset(File, path))
            continue;
        const auto members = h5::compound_members(File, path);
        const std::size_t n = nh5_rows(File, path);
        const bool by_grids = name[4] == '1';
        const std::vector<const char*> needed =
            by_grids ? std::vector<const char*>{"CID", "G1", "G2", "G3"}
                     : std::vector<const char*>{"CID", "RID", "A1", "A2", "A3", "B1",
                                                "B2",  "B3",  "C1", "C2", "C3"};
        bool complete = true;
        for (const char* m : needed)
            complete = complete && nh5_has_member(members, m);
        if (!complete) {
            log::warn("MSC Nastran HDF5: {} lacks the expected columns; its systems are not read",
                      path);
            continue;
        }
        const auto cid = nh5_int_member(File, path, "CID", 0, n);
        std::vector<std::vector<std::int64_t>> ints;
        std::vector<std::vector<double>> reals;
        for (std::size_t k = 1; k < needed.size(); ++k) {
            if (by_grids || k == 1)
                ints.push_back(nh5_int_member(File, path, needed[k], 0, n));
            else
                reals.push_back(nh5_float_member(File, path, needed[k], 0, n));
        }
        for (std::size_t i = 0; i < n; ++i) {
            detail::NastranCoordCard c;
            c.mCid = cid[i];
            c.mType = type;
            c.mByGrids = by_grids;
            if (by_grids) {
                for (int k = 0; k < 3; ++k)
                    c.mGrids[k] = ints[static_cast<std::size_t>(k)][i];
            } else {
                c.mRid = ints[0][i];
                for (std::size_t k = 0; k < 9; ++k)
                    c.mAbc[k] = reals[k][i];
            }
            out.push_back(c);
        }
    }
    return out;
}

std::string nh5_join(const std::vector<std::string>& rV) {
    std::string out;
    for (const std::string& s : rV)
        out += (out.empty() ? "" : ", ") + s;
    return out;
}

/// The element tables: the rows of each card, with its components and its card fields.
struct Nh5ElementTables {
    std::vector<detail::NastranCardRows> mCards;
    std::vector<std::vector<std::int64_t>> mComps;  // per card: two components per element
    std::vector<std::vector<double>> mBars;         // per card: 21 doubles per element, or none
};

// A spring's or damper's components; the values the cell data keep: a CBAR's and
// CBEAM's orientation, G0, pins and offsets (the CBAR layout of the shared model),
// a CELAS2's K, GE and S, a CDAMP2's B. Each element takes 21 columns.
void nh5_read_card_fields(hid_t f, const std::string& rCard, const std::string& rPath,
                          const std::vector<h5::CompoundMember>& rMembers, std::size_t n,
                          Nh5ElementTables& rTables) {
    const auto ints = [&](const char* pName) {
        return nh5_has_member(rMembers, pName) ? nh5_int_member(f, rPath, pName, 0, n)
                                               : std::vector<std::int64_t>(n, 0);
    };
    const auto floats = [&](const char* pName, std::size_t Width) {
        std::size_t w = 1;
        if (!nh5_has_member(rMembers, pName))
            return std::vector<double>(n * Width, 0.0);
        std::vector<double> v = nh5_float_member_all(f, rPath, pName, 0, n, w);
        v.resize(n * Width, 0.0);
        return v;
    };
    std::vector<std::int64_t> c(2 * n, 0);
    std::vector<double> bar;
    if (rCard == "CELAS1" || rCard == "CDAMP1" || rCard == "CELAS2" || rCard == "CDAMP2") {
        const auto c1 = ints("C1");
        const auto c2 = ints("C2");
        for (std::size_t i = 0; i < n; ++i) {
            c[2 * i] = c1[i];
            c[2 * i + 1] = c2[i];
        }
    }
    const auto put = [&](std::size_t I, const std::vector<double>& rRow) {
        bar.resize((I + 1) * 21, 0.0);
        std::copy(rRow.begin(), rRow.end(), bar.begin() + static_cast<long>(I * 21));
    };
    if (rCard == "CELAS2") {
        const auto k = floats("K", 1), ge = floats("GE", 1), sv = floats("S", 1);
        for (std::size_t i = 0; i < n; ++i)
            put(i, {k[i], ge[i], sv[i]});
    } else if (rCard == "CDAMP2") {
        const auto b = floats("B", 1);
        for (std::size_t i = 0; i < n; ++i)
            put(i, {b[i]});
    } else if (rCard == "CBAR") {
        const auto flag = ints("FLAG"), go = ints("GO"), pa = ints("PA"), pb = ints("PB");
        const auto x1 = floats("X1", 1), x2 = floats("X2", 1), x3 = floats("X3", 1);
        const char* const w_names[6] = {"W1A", "W2A", "W3A", "W1B", "W2B", "W3B"};
        std::vector<std::vector<double>> w;
        for (const char* name : w_names)
            w.push_back(floats(name, 1));
        for (std::size_t i = 0; i < n; ++i) {
            const bool g0 = flag[i] == 2;
            std::vector<double> row = {
                g0 ? 0.0 : x1[i],           g0 ? 0.0 : x2[i],
                g0 ? 0.0 : x3[i],           g0 ? static_cast<double>(go[i]) : 0.0,
                static_cast<double>(pa[i]), static_cast<double>(pb[i])};
            for (std::size_t k = 0; k < 6; ++k)
                row.push_back(w[k][i]);
            put(i, row);
        }
    } else if (rCard == "CBEAM") {
        const auto flag = ints("F"), g0v = ints("G0"), pa = ints("PA"), pb = ints("PB");
        const auto x = floats("X", 3), wa = floats("WA", 3), wb = floats("WB", 3);
        for (std::size_t i = 0; i < n; ++i) {
            const std::int64_t low = flag[i] & 3;
            std::vector<double> row;
            for (std::size_t k = 0; k < 3; ++k)
                row.push_back(low <= 1 ? x[3 * i + k] : 0.0);
            row.push_back(low == 2 ? static_cast<double>(g0v[i]) : 0.0);
            row.push_back(static_cast<double>(pa[i]));
            row.push_back(static_cast<double>(pb[i]));
            for (std::size_t k = 0; k < 3; ++k)
                row.push_back(wa[3 * i + k]);
            for (std::size_t k = 0; k < 3; ++k)
                row.push_back(wb[3 * i + k]);
            put(i, row);
        }
    }
    rTables.mComps.push_back(std::move(c));
    rTables.mBars.push_back(std::move(bar));
}

Nh5ElementTables nh5_read_elements(hid_t f) {
    Nh5ElementTables tables;
    std::vector<std::string> skipped_cards;
    for (const std::string& card : nh5_children(f, kNh5Elements, false)) {
        const detail::NastranCardSpec* spec = detail::nastran_card_spec(card);
        if (spec == nullptr) {
            skipped_cards.push_back(card);
            continue;
        }
        const std::string path = nh5_path(kNh5Elements, card);
        const auto members = h5::compound_members(f, path);
        const std::size_t n = nh5_rows(f, path);
        if (!nh5_has_member(members, "EID"))
            nh5_fail(path + " has no EID column");
        detail::NastranCardRows rows;
        rows.mCard = card;
        rows.mEid = nh5_int_member(f, path, "EID", 0, n);
        rows.mPid = nh5_has_member(members, "PID") ? nh5_int_member(f, path, "PID", 0, n)
                                                   : std::vector<std::int64_t>(n, -1);
        if (nh5_has_member(members, "G")) {
            rows.mNodes = nh5_int_member(f, path, "G", 0, n, &rows.mWidth);
        } else {
            const char* a = nh5_has_member(members, "GA") ? "GA" : "G1";
            const char* b = nh5_has_member(members, "GA") ? "GB" : "G2";
            if (!nh5_has_member(members, a) || !nh5_has_member(members, b))
                nh5_fail(path + " has no G, GA/GB or G1/G2 columns");
            const auto ga = nh5_int_member(f, path, a, 0, n);
            const auto gb = nh5_int_member(f, path, b, 0, n);
            rows.mWidth = 2;
            rows.mNodes.resize(2 * n);
            for (std::size_t i = 0; i < n; ++i) {
                rows.mNodes[2 * i] = ga[i];
                rows.mNodes[2 * i + 1] = gb[i];
            }
        }
        if (rows.mWidth < spec->mLinearNodes)
            nh5_fail(std::string(path)
                         .append(" has ")
                         .append(std::to_string(rows.mWidth))
                         .append(" node columns, ")
                         .append(card)
                         .append(" needs ")
                         .append(std::to_string(spec->mLinearNodes)));
        nh5_read_card_fields(f, card, path, members, n, tables);
        tables.mCards.push_back(std::move(rows));
    }
    if (!skipped_cards.empty())
        log::warn("MSC Nastran HDF5: skipped element tables with no cell type: {}",
                  nh5_join(skipped_cards));
    return tables;
}

void nh5_read_points(const Nh5File& rFile, Nh5ReadModel& rModel) {
    const hid_t f = rFile.mFile;
    const std::size_t npts = rFile.mGridIds.size();
    const DType as = DType::Float64;
    NDArray x = h5::read_compound_member(f, kNh5Grid, "X", 0, npts, &as);
    if (x.Shape().size() != 2 || x.Shape()[1] != 3)
        nh5_fail("GRID X is not a 3-vector");
    rModel.mMesh.AssignPoints(std::move(x));
    const auto members = h5::compound_members(f, kNh5Grid);
    auto frame = [&](const char* pName) {
        return nh5_has_member(members, pName) ? nh5_int_member(f, kNh5Grid, pName, 0, npts)
                                              : std::vector<std::int64_t>(npts, 0);
    };
    rModel.mCd = frame("CD");
    rModel.mSystems = detail::nastran_apply_frames(rModel.mMesh, nh5_coord_cards(f), rFile.mGridIds,
                                                   frame("CP"), rModel.mCd, "MSC Nastran HDF5");
    rModel.mBasic = rModel.mMesh.Points();
}

/// The property card of each property id.
std::map<std::int64_t, std::string> nh5_property_cards(hid_t f) {
    std::map<std::int64_t, std::string> ptype;
    for (const std::string& prop : nh5_children(f, kNh5Properties, false)) {
        const std::string path = nh5_path(kNh5Properties, prop);
        if (!nh5_has_member(h5::compound_members(f, path), "PID"))
            continue;
        for (std::int64_t p : nh5_int_member(f, path, "PID", 0, nh5_rows(f, path)))
            ptype.emplace(p, prop);
    }
    // Grouped properties (PCOMP/IDENTITY) live one level deeper.
    for (const std::string& prop : nh5_children(f, kNh5Properties, true)) {
        const std::string path = nh5_path(kNh5Properties, prop + "/IDENTITY");
        if (!nh5_is_dataset(f, path) || !nh5_has_member(h5::compound_members(f, path), "PID"))
            continue;
        for (std::int64_t p : nh5_int_member(f, path, "PID", 0, nh5_rows(f, path)))
            ptype.emplace(p, prop);
    }
    return ptype;
}

void nh5_read_cells(const Nh5File& rFile, Nh5ReadModel& rModel) {
    const Nh5ElementTables tables = nh5_read_elements(rFile.mFile);
    const std::map<std::int64_t, std::string> ptype = nh5_property_cards(rFile.mFile);
    Mesh& mesh = rModel.mMesh;
    detail::NastranCellIds ids;
    rModel.mCells =
        detail::nastran_add_cells(mesh, tables.mCards, rFile.mGridIndex, rFile.mScalarPoints, ptype,
                                  "MSC Nastran HDF5", tables.mComps, tables.mBars, &ids);
    if (!ids.mCard.empty()) {
        mesh.AddCellData("nastran:card", std::move(ids.mCard));
        mesh.AddCellData("nastran:c1", std::move(ids.mC1));
        mesh.AddCellData("nastran:c2", std::move(ids.mC2));
    }
    if (ids.mHasBar) {
        mesh.AddCellData("nastran:x", std::move(ids.mX));
        mesh.AddCellData("nastran:g0", std::move(ids.mG0));
        mesh.AddCellData("nastran:pin", std::move(ids.mPin));
        mesh.AddCellData("nastran:w", std::move(ids.mW));
    }
    if (ids.mHasSpring) {
        mesh.AddCellData("nastran:k", std::move(ids.mK));
        mesh.AddCellData("nastran:ge", std::move(ids.mGe));
        mesh.AddCellData("nastran:s", std::move(ids.mS));
    }
    if (ids.mHasDamper)
        mesh.AddCellData("nastran:b", std::move(ids.mB));
}

// The property and material values (`nh5_value_cards`).
void nh5_read_values(hid_t f, Mesh& rMesh) {
    for (const Nh5ValueCard& card : nh5_value_cards()) {
        const std::string path = (nh5_is_material(card.mCard) ? std::string(kNh5Materials)
                                                              : std::string(kNh5Properties)) +
                                 "/" + card.mCard;
        if (!nh5_is_dataset(f, path))
            continue;
        const auto members = h5::compound_members(f, path);
        if (!nh5_has_member(members, card.mKey))
            continue;
        const std::size_t rows = nh5_rows(f, path);
        const auto inner_ids = nh5_int_member(f, path, card.mKey, 0, rows);
        for (const Nh5Member& m : card.mMembers) {
            const std::string member = m.mName;
            const std::string column = m.mColumn != nullptr ? m.mColumn : m.mName;
            const bool is_int = m.mInt;
            if (!nh5_has_member(members, column))
                continue;
            std::vector<double> floats;
            std::vector<std::int64_t> ints;
            if (is_int)
                ints = nh5_int_member(f, path, column, 0, rows);
            else
                floats = nh5_float_member(f, path, column, 0, rows);
            for (std::size_t r = 0; r < inner_ids.size(); ++r) {
                const std::string name = std::string("nastran:") + card.mCard + "_" +
                                         std::to_string(inner_ids[r]) + ":" + member;
                if (rMesh.HasFieldData(name))
                    continue;
                NDArray a(is_int ? DType::Int64 : DType::Float64, {1});
                if (is_int)
                    a.As<std::int64_t>()[0] = ints[r];
                else
                    a.As<double>()[0] = floats[r];
                rMesh.AddFieldData(name, std::move(a));
            }
        }
    }
}

// PBEAM: MID, NSEG (NSEGS) and CCF, then SO, XXB, A, I1, I2, I12, J and NSM per station and
// the outline points C1, C2, D1 and D2 as (n, 2) rows (the columns C1/C2, D1/D2, E1/E2,
// F1/F2). The stations are NSEGS + 1: the first in slot 0, the last in slot 10, any
// between them in the slots after the first.
void nh5_read_pbeam(hid_t f, Mesh& rMesh) {
    if (const std::string path = std::string(kNh5Properties) + "/PBEAM"; nh5_is_dataset(f, path)) {
        const auto members = h5::compound_members(f, path);
        const std::size_t rows = nh5_rows(f, path);
        if (nh5_has_member(members, "PID") && nh5_has_member(members, "MID") &&
            nh5_has_member(members, "NSEGS")) {
            const auto pid = nh5_int_member(f, path, "PID", 0, rows);
            const auto mid = nh5_int_member(f, path, "MID", 0, rows);
            const auto nsegs = nh5_int_member(f, path, "NSEGS", 0, rows);
            const auto ccf = nh5_has_member(members, "CCF")
                                 ? nh5_int_member(f, path, "CCF", 0, rows)
                                 : std::vector<std::int64_t>(rows, 0);
            const char* const stations[] = {"SO", "XXB", "A", "I1", "I2", "I12", "J", "NSM"};
            const char* const points[4][2] = {
                {"C1", "C2"}, {"D1", "D2"}, {"E1", "E2"}, {"F1", "F2"}};
            const char* const point_names[] = {"C1", "C2", "D1", "D2"};
            std::map<std::string, std::vector<double>> columns;  // column -> rows x 11
            for (const char* name : stations)
                if (nh5_has_member(members, name)) {
                    std::size_t w = 1;
                    columns[name] = nh5_float_member_all(f, path, name, 0, rows, w);
                    columns[name].resize(rows * 11, 0.0);
                }
            for (const auto& pair : points)
                for (const char* name : pair)
                    if (nh5_has_member(members, name)) {
                        std::size_t w = 1;
                        columns[name] = nh5_float_member_all(f, path, name, 0, rows, w);
                        columns[name].resize(rows * 11, 0.0);
                    }
            for (std::size_t r = 0; r < rows; ++r) {
                const std::string prefix = "nastran:PBEAM_" + std::to_string(pid[r]) + ":";
                if (nsegs[r] < 1 || nsegs[r] > 10 || rMesh.HasFieldData(prefix + "MID"))
                    continue;
                const auto n = static_cast<std::size_t>(nsegs[r]) + 1;
                const auto slot = [&](std::size_t I) {
                    return I == 0 ? std::size_t{0} : I == n - 1 ? std::size_t{10} : I;
                };
                const auto put_int = [&](const char* pName, std::int64_t V) {
                    NDArray a(DType::Int64, {1});
                    a.As<std::int64_t>()[0] = V;
                    rMesh.AddFieldData(prefix + pName, std::move(a));
                };
                put_int("MID", mid[r]);
                put_int("NSEG", nsegs[r]);
                put_int("CCF", ccf[r]);
                for (const char* name : stations) {
                    const auto it = columns.find(name);
                    if (it == columns.end())
                        continue;
                    NDArray a(DType::Float64, {n});
                    for (std::size_t i = 0; i < n; ++i)
                        a.As<double>()[i] = it->second[r * 11 + slot(i)];
                    rMesh.AddFieldData(prefix + name, std::move(a));
                }
                for (std::size_t p = 0; p < 4; ++p) {
                    const auto u = columns.find(points[p][0]);
                    const auto v = columns.find(points[p][1]);
                    if (u == columns.end() || v == columns.end())
                        continue;
                    NDArray a(DType::Float64, {n, std::size_t{2}});
                    for (std::size_t i = 0; i < n; ++i) {
                        a.As<double>()[2 * i] = u->second[r * 11 + slot(i)];
                        a.As<double>()[2 * i + 1] = v->second[r * 11 + slot(i)];
                    }
                    rMesh.AddFieldData(prefix + point_names[p], std::move(a));
                }
            }
        }
    }
}

// PCOMP (the grouped IDENTITY and PLY tables): Z0, NSM, SB, TREF, GE, FT and SYM (0), and
// PLY, the plies as (n, 4) rows of MID, T, THETA and SOUT.
void nh5_read_pcomp(hid_t f, Mesh& rMesh) {
    const std::string ident = std::string(kNh5Properties) + "/PCOMP/IDENTITY";
    const std::string plies = std::string(kNh5Properties) + "/PCOMP/PLY";
    if (nh5_is_dataset(f, ident) && nh5_is_dataset(f, plies)) {
        const auto members = h5::compound_members(f, ident);
        const auto ply_members = h5::compound_members(f, plies);
        if (nh5_has_member(members, "PID") && nh5_has_member(members, "PLY_POS") &&
            nh5_has_member(members, "PLY_LEN") && nh5_has_member(ply_members, "MID") &&
            nh5_has_member(ply_members, "T") && nh5_has_member(ply_members, "THETA") &&
            nh5_has_member(ply_members, "SOUT")) {
            const std::size_t rows = nh5_rows(f, ident);
            const std::size_t total = nh5_rows(f, plies);
            const auto pid = nh5_int_member(f, ident, "PID", 0, rows);
            const auto pos = nh5_int_member(f, ident, "PLY_POS", 0, rows);
            const auto len = nh5_int_member(f, ident, "PLY_LEN", 0, rows);
            const auto mid = nh5_int_member(f, plies, "MID", 0, total);
            const auto t = nh5_float_member(f, plies, "T", 0, total);
            const auto theta = nh5_float_member(f, plies, "THETA", 0, total);
            const auto sout = nh5_int_member(f, plies, "SOUT", 0, total);
            const char* const scalars[] = {"Z0", "NSM", "SB", "TREF", "GE"};
            std::map<std::string, std::vector<double>> columns;
            for (const char* name : scalars)
                if (nh5_has_member(members, name))
                    columns[name] = nh5_float_member(f, ident, name, 0, rows);
            const auto ft = nh5_has_member(members, "FT") ? nh5_int_member(f, ident, "FT", 0, rows)
                                                          : std::vector<std::int64_t>(rows, 0);
            for (std::size_t r = 0; r < rows; ++r) {
                const std::string prefix = "nastran:PCOMP_" + std::to_string(pid[r]) + ":";
                if (rMesh.HasFieldData(prefix + "PLY") || len[r] <= 0 || pos[r] < 0 ||
                    static_cast<std::size_t>(pos[r]) + static_cast<std::size_t>(len[r]) > total)
                    continue;
                const auto count = static_cast<std::size_t>(len[r]);
                NDArray a(DType::Float64, {count, std::size_t{4}});
                for (std::size_t j = 0; j < count; ++j) {
                    const auto at = static_cast<std::size_t>(pos[r]) + j;
                    a.As<double>()[4 * j] = static_cast<double>(mid[at]);
                    a.As<double>()[4 * j + 1] = t[at];
                    a.As<double>()[4 * j + 2] = theta[at];
                    a.As<double>()[4 * j + 3] = static_cast<double>(sout[at]);
                }
                rMesh.AddFieldData(prefix + "PLY", std::move(a));
                for (const char* name : scalars) {
                    const auto it = columns.find(name);
                    if (it == columns.end())
                        continue;
                    NDArray v(DType::Float64, {1});
                    v.As<double>()[0] = it->second[r];
                    rMesh.AddFieldData(prefix + name, std::move(v));
                }
                NDArray f_t(DType::Int64, {1});
                f_t.As<std::int64_t>()[0] = ft[r];
                rMesh.AddFieldData(prefix + "FT", std::move(f_t));
                NDArray sym(DType::Int64, {1});
                sym.As<std::int64_t>()[0] = 0;
                rMesh.AddFieldData(prefix + "SYM", std::move(sym));
            }
        }
    }
}

}  // namespace

Nh5File::Nh5File(const std::string& rPath) {
    {
        h5::SilenceErrors quiet;
        try {
            mFile = h5::open_file_read(rPath);
        } catch (const ReadError&) {
            nh5_fail("'" + rPath + "' is not an HDF5 file that can be opened");
        }
    }
    if (!h5::exists(mFile, "/NASTRAN") || !h5::exists(mFile, "/NASTRAN/INPUT") ||
        !h5::exists(mFile, "/NASTRAN/INPUT/NODE") || !nh5_is_dataset(mFile, kNh5Grid))
        nh5_fail("'" + rPath +
                 "' has no /NASTRAN/INPUT/NODE/GRID table; it is not an MSC Nastran HDF5 "
                 "result file");
    {
        const h5::Hid nastran = h5::open_group(mFile, "/NASTRAN");
        if (h5::has_attr(nastran, "VERSION")) {
            std::string version = h5::read_attr_string(nastran, "VERSION");
            std::string lower = version;
            std::transform(lower.begin(), lower.end(), lower.begin(),
                           [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
            const auto first = lower.find_first_not_of(" \t");
            if (first == std::string::npos || lower.compare(first, 3, "msc") != 0)
                nh5_fail("'" + rPath + "' was written by '" + version +
                         "', not MSC Nastran; other vendors' HDF5 schemas are not supported");
        }
    }
    ReadGrids();
    ReadResultTables();
}

void Nh5File::ReadGrids() {
    const std::size_t n = nh5_rows(mFile, kNh5Grid);
    mGridIds = nh5_int_member(mFile, kNh5Grid, "ID", 0, n);
    mGridIndex.reserve(n);
    for (std::size_t i = 0; i < n; ++i)
        if (!mGridIndex.emplace(mGridIds[i], i).second)
            nh5_fail("GRID " + std::to_string(mGridIds[i]) + " is defined twice");
    for (const char* table : {"/NASTRAN/INPUT/NODE/SPOINT", "/NASTRAN/INPUT/NODE/EPOINT"}) {
        if (!nh5_is_dataset(mFile, table) ||
            !nh5_has_member(h5::compound_members(mFile, table), "ID"))
            continue;
        for (std::int64_t id : nh5_int_member(mFile, table, "ID", 0, nh5_rows(mFile, table)))
            mScalarPoints.insert(id);
    }
}

void Nh5File::AddTable(const std::string& rPath, const std::string& rGroup,
                       const std::string& rName, bool Nodal) {
    Nh5ResultTable t;
    t.mPath = rPath;
    t.mGroup = rGroup;
    t.mName = rName;
    t.mNodal = Nodal;
    t.mMembers = h5::compound_members(mFile, rPath);
    // A table without DOMAIN_ID is a lookup table (ENERGY/IDENT), not a result.
    if (!nh5_has_member(t.mMembers, "DOMAIN_ID"))
        return;
    if (!Nodal && nh5_has_member(t.mMembers, "EID"))
        t.mKey = "EID";
    else if (nh5_has_member(t.mMembers, "ID"))
        t.mKey = "ID";
    else {
        log::warn("MSC Nastran HDF5: result table {} has no ID/EID column; skipped", rPath);
        return;
    }
    const std::string index = "/INDEX" + rPath;
    if (!nh5_is_dataset(mFile, index)) {
        log::warn("MSC Nastran HDF5: result table {} has no {} table; skipped", rPath, index);
        return;
    }
    const std::size_t n = nh5_rows(mFile, index);
    const auto dom = nh5_int_member(mFile, index, "DOMAIN_ID", 0, n);
    const auto pos = nh5_int_member(mFile, index, "POSITION", 0, n);
    const auto len = nh5_int_member(mFile, index, "LENGTH", 0, n);
    const std::size_t rows = nh5_rows(mFile, rPath);
    for (std::size_t i = 0; i < n; ++i) {
        if (pos[i] < 0 || len[i] < 0 ||
            static_cast<std::size_t>(pos[i]) + static_cast<std::size_t>(len[i]) > rows)
            nh5_fail(std::string(index).append(" gives rows outside ").append(rPath));
        t.mIndex[dom[i]] = {static_cast<std::size_t>(pos[i]), static_cast<std::size_t>(len[i])};
    }
    mTables.push_back(std::move(t));
}

void Nh5File::ReadResultTables() {
    for (const std::string& name : nh5_children(mFile, kNh5Nodal, false))
        AddTable(nh5_path(kNh5Nodal, name), "", name, true);
    for (const std::string& group : nh5_children(mFile, kNh5Elemental, true)) {
        const std::string gpath = nh5_path(kNh5Elemental, group);
        for (const std::string& name : nh5_children(mFile, gpath, false))
            AddTable(nh5_path(gpath, name), group, name, false);
    }
    if (mTables.empty())
        return;
    if (!nh5_is_dataset(mFile, kNh5Domains))
        nh5_fail("the file has result tables but no /NASTRAN/RESULT/DOMAINS table");
    const std::size_t n = nh5_rows(mFile, kNh5Domains);
    const auto members = h5::compound_members(mFile, kNh5Domains);
    auto ints = [&](const char* pName) {
        return nh5_has_member(members, pName) ? nh5_int_member(mFile, kNh5Domains, pName, 0, n)
                                              : std::vector<std::int64_t>(n, 0);
    };
    auto reals = [&](const char* pName) {
        return nh5_has_member(members, pName) ? nh5_float_member(mFile, kNh5Domains, pName, 0, n)
                                              : std::vector<double>(n, 0.0);
    };
    if (!nh5_has_member(members, "ID"))
        nh5_fail("/NASTRAN/RESULT/DOMAINS has no ID column");
    const auto id = ints("ID");
    const auto subcase = ints("SUBCASE");
    const auto step = ints("STEP");
    const auto analysis = ints("ANALYSIS");
    const auto mode = ints("MODE");
    const auto tfe = reals("TIME_FREQ_EIGR");
    const auto eigi = reals("EIGI");
    std::set<std::int64_t> used;
    for (const Nh5ResultTable& t : mTables)
        for (const auto& kv : t.mIndex)
            used.insert(kv.first);
    std::set<std::int64_t> known;
    for (std::size_t i = 0; i < n; ++i) {
        known.insert(id[i]);
        if (used.count(id[i]) == 0)
            continue;
        Nh5Domain d;
        d.mId = id[i];
        d.mSubcase = subcase[i];
        d.mStep = step[i];
        d.mAnalysis = analysis[i];
        d.mTimeFreqEigr = tfe[i];
        d.mEigi = eigi[i];
        d.mMode = mode[i];
        mSteps.push_back(d);
        used.erase(id[i]);  // a repeated DOMAINS row is one step
    }
    for (std::int64_t missing : used)
        if (known.count(missing) == 0)
            nh5_fail("a result table names domain " + std::to_string(missing) +
                     ", which /NASTRAN/RESULT/DOMAINS does not define");
}

Nh5ReadModel nh5_read_model(const Nh5File& rFile, const ReadOptions& rOpts) {
    Nh5ReadModel model;
    nh5_read_points(rFile, model);
    nh5_read_cells(rFile, model);
    nh5_read_values(rFile.mFile, model.mMesh);
    nh5_read_pbeam(rFile.mFile, model.mMesh);
    nh5_read_pcomp(rFile.mFile, model.mMesh);
    // GRID ids that are not 1 to n, as point data: only when point data is wanted
    // (`points_only` drops it, and `arrays` names what to keep).
    if (rOpts.WantsAnyData() && rOpts.WantsArray("nastran:nid"))
        for (std::size_t i = 0; i < rFile.mGridIds.size(); ++i)
            if (rFile.mGridIds[i] != static_cast<std::int64_t>(i + 1)) {  // not 1 to n: keep them
                NDArray nid(DType::Int64, {rFile.mGridIds.size()});
                std::copy(rFile.mGridIds.begin(), rFile.mGridIds.end(), nid.As<std::int64_t>());
                model.mMesh.AddPointData("nastran:nid", std::move(nid));
                break;
            }
    return model;
}

}  // namespace meshioplusplus::detail::nh5_detail

#endif  // MESHIOPLUSPLUS_HAS_HDF5
