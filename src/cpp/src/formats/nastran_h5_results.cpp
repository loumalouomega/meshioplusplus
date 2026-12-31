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
#include <cstddef>
#include <cstdint>
#include <limits>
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
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/ndarray.hpp"
#include "meshioplusplus/operations/sequence.hpp"
#include "meshioplusplus/read_options.hpp"

namespace meshioplusplus::detail::nh5_detail {

namespace {

/** A fixed-length string member, trailing blanks and NULs removed. */
std::vector<std::string> nh5_string_member(hid_t file, const std::string& rPath,
                                           const std::string& rMember, std::size_t Row0,
                                           std::size_t Count) {
    h5::Hid d(H5Dopen2(file, rPath.c_str(), H5P_DEFAULT), H5Dclose);
    // This read is a raw H5Dread, so the chunks it reaches are verified here, as hdf5_util does.
    h5::verify_chunk_rows(d, rPath, Row0, Count);
    h5::Hid ftype(H5Dget_type(d), H5Tclose);
    const int index = H5Tget_member_index(ftype, rMember.c_str());
    if (index < 0)
        nh5_fail(rPath + " has no " + rMember + " column");
    h5::Hid mtype(H5Tget_member_type(ftype, static_cast<unsigned>(index)), H5Tclose);
    if (H5Tget_class(mtype) != H5T_STRING || H5Tis_variable_str(mtype) > 0)
        nh5_fail(rPath + " " + rMember + " is not a fixed-length string");
    const std::size_t len = H5Tget_size(mtype);
    std::vector<std::string> out(Count);
    if (Count == 0)
        return out;
    h5::Hid str(H5Tcopy(H5T_C_S1), H5Tclose);
    H5Tset_size(str, len);
    H5Tset_strpad(str, H5T_STR_NULLPAD);
    h5::Hid mem_type(H5Tcreate(H5T_COMPOUND, len), H5Tclose);
    if (!mem_type.Valid() || H5Tinsert(mem_type, rMember.c_str(), 0, str) < 0)
        nh5_fail("could not build a memory type for " + rPath + " " + rMember);
    h5::Hid space(H5Dget_space(d), H5Sclose);
    const hsize_t start = Row0;
    const hsize_t count = Count;
    H5Sselect_hyperslab(space, H5S_SELECT_SET, &start, nullptr, &count, nullptr);
    h5::Hid mem(H5Screate_simple(1, &count, nullptr), H5Sclose);
    std::vector<char> buf(len * Count);
    if (H5Dread(d, mem_type, mem, space, H5P_DEFAULT, buf.data()) < 0)
        nh5_fail("failed reading " + rPath + " " + rMember);
    for (std::size_t i = 0; i < Count; ++i) {
        std::string v(buf.data() + i * len, len);
        while (!v.empty() && (v.back() == ' ' || v.back() == '\0'))
            v.pop_back();
        out[i] = std::move(v);
    }
    return out;
}

NDArray nh5_scalar(DType Type, double Value) {
    NDArray out(Type, {std::size_t{1}});
    if (Type == DType::Float64)
        *out.As<double>() = Value;
    else
        *out.As<std::int64_t>() = static_cast<std::int64_t>(Value);
    return out;
}

/** The nodal arrays a table yields: output name -> member names (1 or 3). */
std::vector<std::pair<std::string, std::vector<std::string>>> nh5_nodal_outputs(
    const Nh5ResultTable& rT) {
    std::vector<std::pair<std::string, std::vector<std::string>>> out;
    std::set<std::string> taken{rT.mKey, "DOMAIN_ID"};
    std::set<std::string> floats;
    for (const h5::CompoundMember& m : rT.mMembers)
        if (nh5_is_float(m) && taken.count(m.mName) == 0)
            floats.insert(m.mName);
    const std::string suffix = "_CPLX";
    const bool cplx = rT.mName.size() > suffix.size() &&
                      rT.mName.compare(rT.mName.size() - suffix.size(), suffix.size(), suffix) == 0;
    const std::string base = cplx ? rT.mName.substr(0, rT.mName.size() - suffix.size()) : rT.mName;
    auto group = [&](const std::string& rName, std::vector<std::string> members) {
        for (const std::string& m : members)
            if (floats.count(m) == 0)
                return;
        for (const std::string& m : members)
            floats.erase(m);
        out.emplace_back(rName, std::move(members));
    };
    if (cplx) {
        group(base + "_real", {"XR", "YR", "ZR"});
        group(base + "_imag", {"XI", "YI", "ZI"});
        group(base + "_ROT_real", {"RXR", "RYR", "RZR"});
        group(base + "_ROT_imag", {"RXI", "RYI", "RZI"});
    } else {
        group(base, {"X", "Y", "Z"});
        group(base + "_ROT", {"RX", "RY", "RZ"});
    }
    if (floats.size() == 1 && *floats.begin() == "VALUE") {
        out.emplace_back(rT.mName, std::vector<std::string>{"VALUE"});
        floats.clear();
    }
    // Remaining members in declaration order.
    for (const h5::CompoundMember& m : rT.mMembers)
        if (floats.count(m.mName) != 0)
            out.emplace_back(rT.mName + ":" + m.mName, std::vector<std::string>{m.mName});
    return out;
}

bool nh5_has_int_member(const Nh5ResultTable& rT, const char* pName, std::size_t Dims) {
    for (const h5::CompoundMember& m : rT.mMembers)
        if (m.mName == pName && m.mNumeric && m.mDtype != DType::Float32 &&
            m.mDtype != DType::Float64 && m.mDims.size() == Dims)
            return true;
    return false;
}

constexpr std::size_t kNpos = std::numeric_limits<std::size_t>::max();
constexpr double kNan = std::numeric_limits<double>::quiet_NaN();

/// Reads the result tables of one step into a model's mesh.
class Nh5StepReader {
public:
    Nh5StepReader(const Nh5File& rFile, const ReadOptions& rOpts, Nh5ReadModel& rModel)
        : mrFile(rFile),
          mrOpts(rOpts),
          mrModel(rModel),
          mpBasic(rModel.mBasic.As<double>()),
          mNumPoints(rFile.mGridIds.size()) {}

    void Read(std::int64_t DomainId) {
        for (const Nh5ResultTable& t : mrFile.mTables) {
            const auto it = t.mIndex.find(DomainId);
            if (it == t.mIndex.end())
                continue;
            const auto [row0, count] = it->second;
            if (!ReadMulti(t, row0, count))
                ReadPlain(t, row0, count);
        }
        AddCellArrays();
        AddWideArrays();
    }

private:
    // Multi-valued cell arrays (per ply, per station, per corner or element node) gather
    // (cell, column, value) and are laid out once every table is read, as (cells, columns)
    // with NaN where a cell has no value.
    struct Wide {
        std::vector<std::size_t> mCell, mCol;
        std::vector<double> mValue;
    };

    void Push(const std::string& rName, std::size_t Cell, std::size_t Col, double V) {
        Wide& w = mWide[rName];
        w.mCell.push_back(Cell);
        w.mCol.push_back(Col);
        w.mValue.push_back(V);
    }
    std::size_t NodePosition(std::size_t Cell, std::int64_t Grid) const;
    bool ReadMulti(const Nh5ResultTable& rT, std::size_t Row0, std::size_t Count);
    void ReadGridForce(const Nh5ResultTable& rT, std::size_t Row0, std::size_t Count,
                       const std::vector<std::string>& rFloats,
                       const std::vector<std::int64_t>& rKeys);
    void ReadRows(const Nh5ResultTable& rT, std::size_t Row0, std::size_t Count, bool Ply,
                  const std::vector<std::string>& rFloats, const std::vector<std::int64_t>& rKeys,
                  const std::vector<std::size_t>& rTarget);
    void ReadArrays(const Nh5ResultTable& rT, std::size_t Row0, std::size_t Count,
                    const std::vector<std::string>& rFloats, const std::vector<std::int64_t>& rKeys,
                    const std::vector<std::size_t>& rTarget);
    void ReadPlain(const Nh5ResultTable& rT, std::size_t Row0, std::size_t Count);
    void AddCellArrays();
    void AddWideArrays();

    const Nh5File& mrFile;
    const ReadOptions& mrOpts;
    Nh5ReadModel& mrModel;
    const double* mpBasic;
    std::size_t mNumPoints;
    std::vector<std::string> mUsedPointNames;
    // Elemental arrays accumulate across tables: <G>:<M> -> per-global-cell values.
    std::map<std::string, std::vector<double>> mCellArrays;
    std::vector<std::string> mCellOrder;
    std::map<std::string, Wide> mWide;
};

/// The position of GRID `Grid` in the connectivity of global cell `Cell`.
std::size_t Nh5StepReader::NodePosition(std::size_t Cell, std::int64_t Grid) const {
    const auto g = mrFile.mGridIndex.find(Grid);
    if (g == mrFile.mGridIndex.end())
        return kNpos;
    const std::size_t b = static_cast<std::size_t>(
        std::upper_bound(mrModel.mCells.mOffsets.begin(), mrModel.mCells.mOffsets.end(), Cell) -
        mrModel.mCells.mOffsets.begin() - 1);
    const auto block = mrModel.mMesh.Cells(b);
    const NDArray& conn = block.Conn();
    const std::size_t width = conn.Shape()[1];
    const std::size_t row = Cell - mrModel.mCells.mOffsets[b];
    for (std::size_t k = 0; k < width; ++k)
        if (static_cast<std::size_t>(detail::read_int(conn, row * width + k)) == g->second)
            return k;
    return kNpos;
}

/// The tables with several values per element or node: false when `rT` is not one.
bool Nh5StepReader::ReadMulti(const Nh5ResultTable& rT, std::size_t Row0, std::size_t Count) {
    const bool ply = !rT.mNodal && nh5_has_int_member(rT, "PLY", 0);
    const bool inner_bars = !rT.mNodal && (rT.mName == "BARS" || rT.mName == "BARS_CPLX");
    const bool arrays = !rT.mNodal && nh5_has_int_member(rT, "GRID", 1);
    const bool grid_force = rT.mNodal && rT.mName == "GRID_FORCE" &&
                            nh5_has_int_member(rT, "EID", 0) &&
                            nh5_has_member(rT.mMembers, "ELNAME");
    if (!ply && !inner_bars && !arrays && !grid_force)
        return false;
    std::vector<std::string> floats;
    for (const h5::CompoundMember& m : rT.mMembers)
        if (nh5_is_float(m) && m.mName != rT.mKey && m.mName != "DOMAIN_ID")
            floats.push_back(m.mName);
    const auto keys = nh5_int_member(mrFile.mFile, rT.mPath, rT.mKey, Row0, Count);
    if (grid_force) {
        ReadGridForce(rT, Row0, Count, floats, keys);
        return true;
    }
    std::vector<std::size_t> target(Count, kNpos);
    for (std::size_t r = 0; r < Count; ++r) {
        const auto c = mrModel.mCells.mCellIndex.find(keys[r]);
        if (c != mrModel.mCells.mCellIndex.end())
            target[r] = c->second;
    }
    if (ply || inner_bars)
        ReadRows(rT, Row0, Count, ply, floats, keys, target);
    else
        ReadArrays(rT, Row0, Count, floats, keys, target);
    return true;
}

/// Element rows (EID > 0) are the forces on each element node, as (cells, nodes) in the cell's
/// node order; the others (*TOTALS*, APP-LOAD, F-OF-SPC, ...) are point data named after
/// ELNAME. Both are in the GRID's output system (CD), rotated to basic.
void Nh5StepReader::ReadGridForce(const Nh5ResultTable& rT, std::size_t Row0, std::size_t Count,
                                  const std::vector<std::string>& rFloats,
                                  const std::vector<std::int64_t>& rKeys) {
    const auto eids = nh5_int_member(mrFile.mFile, rT.mPath, "EID", Row0, Count);
    const auto elname = nh5_string_member(mrFile.mFile, rT.mPath, "ELNAME", Row0, Count);
    std::vector<std::vector<double>> v;
    v.reserve(rFloats.size());
    for (const std::string& m : rFloats)
        v.push_back(nh5_float_member(mrFile.mFile, rT.mPath, m, Row0, Count));
    const bool triplets = rFloats.size() == 6;
    std::map<std::string, std::vector<double>> totals;
    std::vector<std::string> total_order;
    for (std::size_t r = 0; r < Count; ++r) {
        const auto g = mrFile.mGridIndex.find(rKeys[r]);
        if (g == mrFile.mGridIndex.end())
            continue;
        const std::size_t p = g->second;
        std::vector<double> row(rFloats.size());
        for (std::size_t c = 0; c < rFloats.size(); ++c)
            row[c] = v[c][r];
        if (triplets)
            detail::nastran_rotate_to_basic(mrModel.mSystems, mrModel.mCd[p], mpBasic + 3 * p,
                                            row.data(), 2);
        if (eids[r] > 0) {
            const auto c = mrModel.mCells.mCellIndex.find(eids[r]);
            if (c == mrModel.mCells.mCellIndex.end())
                continue;
            const std::size_t pos = NodePosition(c->second, rKeys[r]);
            if (pos == kNpos)
                continue;
            for (std::size_t k = 0; k < rFloats.size(); ++k) {
                const std::string name = rT.mName + ":" + rFloats[k];
                if (mrOpts.WantsArray(name))
                    Push(name, c->second, pos, row[k]);
            }
            continue;
        }
        std::string label;
        for (char ch : elname[r])
            if (ch != ' ' && ch != '*')
                label += ch;
        for (std::size_t k = 0; k < rFloats.size(); ++k) {
            const std::string name = rT.mName + ":" + label + ":" + rFloats[k];
            if (!mrOpts.WantsArray(name))
                continue;
            auto& values = totals[name];
            if (values.empty()) {
                values.assign(mNumPoints, std::numeric_limits<double>::quiet_NaN());
                total_order.push_back(name);
            }
            values[p] = row[k];
        }
    }
    for (const std::string& name : total_order) {
        NDArray a(DType::Float64, {mNumPoints});
        std::copy(totals[name].begin(), totals[name].end(), a.As<double>());
        mrModel.mMesh.AddPointData(name, std::move(a));
    }
}

/// One row per ply (column PLY - 1) or per station along a bar (columns in row order).
void Nh5StepReader::ReadRows(const Nh5ResultTable& rT, std::size_t Row0, std::size_t Count,
                             bool Ply, const std::vector<std::string>& rFloats,
                             const std::vector<std::int64_t>& rKeys,
                             const std::vector<std::size_t>& rTarget) {
    std::vector<std::size_t> column(Count, 0);
    if (Ply) {
        const auto plies = nh5_int_member(mrFile.mFile, rT.mPath, "PLY", Row0, Count);
        for (std::size_t r = 0; r < Count; ++r)
            column[r] = plies[r] >= 1 ? static_cast<std::size_t>(plies[r] - 1) : kNpos;
    } else {
        std::unordered_map<std::int64_t, std::size_t> seen;
        for (std::size_t r = 0; r < Count; ++r)
            column[r] = seen[rKeys[r]]++;
    }
    const std::string prefix = rT.mGroup + ":";
    const char* const suffix = Ply ? "@ply" : "@station";
    for (const std::string& m : rFloats) {
        const std::string name = (prefix + m).append(suffix);
        if (!mrOpts.WantsArray(name))
            continue;
        const auto v = nh5_float_member(mrFile.mFile, rT.mPath, m, Row0, Count);
        for (std::size_t r = 0; r < Count; ++r)
            if (rTarget[r] != kNpos && column[r] != kNpos)
                Push(name, rTarget[r], column[r], v[r]);
    }
}

/// One row per element with arrays: entry 0 is the centre (or end A of a beam), which stays
/// the plain `<G>:<M>` value. A BEAM's entries are its 11 stations; the others' entries 1..
/// are corners, placed at their GRID's position in the cell.
void Nh5StepReader::ReadArrays(const Nh5ResultTable& rT, std::size_t Row0, std::size_t Count,
                               const std::vector<std::string>& rFloats,
                               const std::vector<std::int64_t>& rKeys,
                               const std::vector<std::size_t>& rTarget) {
    {
        std::unordered_set<std::int64_t> once;
        for (std::int64_t k : rKeys)
            if (!once.insert(k).second) {
                log::warn("MSC Nastran HDF5: {} has several rows per element; skipped", rT.mPath);
                return;
            }
    }
    const bool beam = rT.mName.starts_with("BEAM");
    std::size_t gw = 1;
    const auto grids = nh5_int_member(mrFile.mFile, rT.mPath, "GRID", Row0, Count, &gw);
    // A beam station with no GRID and no distance (SD) was not output.
    std::size_t sw = 0;
    const auto sd = beam && nh5_has_member(rT.mMembers, "SD")
                        ? nh5_float_member_all(mrFile.mFile, rT.mPath, "SD", Row0, Count, sw)
                        : std::vector<double>();
    for (const std::string& m : rFloats) {
        const std::string centre = rT.mGroup + ":" + m;
        const std::string name = centre + (beam ? "@station" : "@corner");
        const bool want_centre = mrOpts.WantsArray(centre);
        const bool want_wide = mrOpts.WantsArray(name);
        if (!want_centre && !want_wide)
            continue;
        std::size_t w = 1;
        const auto v = nh5_float_member_all(mrFile.mFile, rT.mPath, m, Row0, Count, w);
        if (want_centre) {
            auto& values = mCellArrays[centre];
            if (values.empty()) {
                values.assign(mrModel.mCells.mNumCells, std::numeric_limits<double>::quiet_NaN());
                mCellOrder.push_back(centre);
            }
            for (std::size_t r = 0; r < Count; ++r)
                if (rTarget[r] != kNpos)
                    values[rTarget[r]] = v[r * w];
        }
        if (!want_wide || w < 2)
            continue;
        for (std::size_t r = 0; r < Count; ++r) {
            if (rTarget[r] == kNpos)
                continue;
            for (std::size_t k = beam ? 0 : 1; k < w; ++k) {
                std::size_t col = k;
                if (beam && k > 0 && w == gw && sw == w && grids[r * gw + k] == 0 &&
                    sd[r * sw + k] == 0.0)
                    continue;
                if (!beam) {
                    if (w != gw || grids[r * gw + k] <= 0)
                        continue;
                    col = NodePosition(rTarget[r], grids[r * gw + k]);
                    if (col == kNpos)
                        continue;
                }
                Push(name, rTarget[r], col, v[r * w + k]);
            }
        }
    }
}

/// The tables with one value per row: point data, or a value per cell.
void Nh5StepReader::ReadPlain(const Nh5ResultTable& rT, std::size_t Row0, std::size_t Count) {
    // Which outputs of this table are wanted, before any payload is read.
    std::vector<std::pair<std::string, std::vector<std::string>>> outputs;
    if (rT.mNodal) {
        for (auto& o : nh5_nodal_outputs(rT)) {
            std::string name = o.first;
            for (int k = 2; std::find(mUsedPointNames.begin(), mUsedPointNames.end(), name) !=
                            mUsedPointNames.end();
                 ++k)
                name = o.first + "_" + std::to_string(k);
            if (mrOpts.WantsArray(name))
                outputs.emplace_back(name, std::move(o.second));
        }
    } else {
        for (const h5::CompoundMember& m : rT.mMembers)
            if (nh5_is_float(m) && m.mName != rT.mKey && m.mName != "DOMAIN_ID" &&
                mrOpts.WantsArray(rT.mGroup + ":" + m.mName))
                outputs.emplace_back(rT.mGroup + ":" + m.mName, std::vector<std::string>{m.mName});
    }
    if (outputs.empty())
        return;

    const auto keys = nh5_int_member(mrFile.mFile, rT.mPath, rT.mKey, Row0, Count);
    {
        std::unordered_set<std::int64_t> seen;
        bool repeated = false;
        for (std::int64_t k : keys)
            repeated = repeated || !seen.insert(k).second;
        if (repeated) {
            log::warn("MSC Nastran HDF5: {} has several rows per {}; skipped", rT.mPath,
                      rT.mNodal ? "node" : "element");
            return;
        }
    }
    // Row -> target index (point or global cell), or kNpos when not in the mesh.
    std::vector<std::size_t> target(Count, kNpos);
    std::size_t mapped = 0;
    for (std::size_t r = 0; r < Count; ++r) {
        if (rT.mNodal) {
            const auto g = mrFile.mGridIndex.find(keys[r]);
            if (g != mrFile.mGridIndex.end())
                target[r] = g->second;
        } else {
            const auto c = mrModel.mCells.mCellIndex.find(keys[r]);
            if (c != mrModel.mCells.mCellIndex.end())
                target[r] = c->second;
        }
        mapped += target[r] != kNpos ? 1U : 0U;
    }
    if (mapped == 0)
        return;

    for (auto& [name, members] : outputs) {
        const std::size_t nc = members.size();
        if (rT.mNodal) {
            NDArray data = nc == 1 ? NDArray(DType::Float64, {mNumPoints})
                                   : NDArray(DType::Float64, {mNumPoints, nc});
            double* out = data.As<double>();
            std::fill(out, out + data.Size(), kNan);
            for (std::size_t c = 0; c < nc; ++c) {
                const auto v = nh5_float_member(mrFile.mFile, rT.mPath, members[c], Row0, Count);
                for (std::size_t r = 0; r < Count; ++r)
                    if (target[r] != kNpos)
                        out[target[r] * nc + c] = v[r];
            }
            // Vector results are in each GRID's output system (CD).
            if (nc == 3)
                for (std::size_t r = 0; r < Count; ++r)
                    if (target[r] != kNpos)
                        detail::nastran_rotate_to_basic(mrModel.mSystems, mrModel.mCd[target[r]],
                                                        mpBasic + 3 * target[r],
                                                        out + 3 * target[r], 1);
            mUsedPointNames.push_back(name);
            mrModel.mMesh.AddPointData(name, std::move(data));
        } else {
            auto& values = mCellArrays[name];
            if (values.empty()) {
                values.assign(mrModel.mCells.mNumCells, kNan);
                mCellOrder.push_back(name);
            }
            const auto v = nh5_float_member(mrFile.mFile, rT.mPath, members[0], Row0, Count);
            for (std::size_t r = 0; r < Count; ++r)
                if (target[r] != kNpos)
                    values[target[r]] = v[r];
        }
    }
}

void Nh5StepReader::AddCellArrays() {
    for (const std::string& name : mCellOrder) {
        const std::vector<double>& values = mCellArrays[name];
        std::vector<NDArray> per_block;
        for (std::size_t b = 0; b < mrModel.mCells.mSizes.size(); ++b) {
            NDArray a(DType::Float64, {mrModel.mCells.mSizes[b]});
            std::copy(values.begin() + static_cast<std::ptrdiff_t>(mrModel.mCells.mOffsets[b]),
                      values.begin() + static_cast<std::ptrdiff_t>(mrModel.mCells.mOffsets[b] +
                                                                   mrModel.mCells.mSizes[b]),
                      a.As<double>());
            per_block.push_back(std::move(a));
        }
        mrModel.mMesh.AddCellData(name, std::move(per_block));
    }
}

void Nh5StepReader::AddWideArrays() {
    for (const auto& [name, w] : mWide) {
        std::size_t width = 0;
        for (std::size_t col : w.mCol)
            width = std::max(width, col + 1);
        std::vector<NDArray> per_block;
        for (const std::size_t rows : mrModel.mCells.mSizes) {
            NDArray a(DType::Float64, {rows, width});
            std::fill(a.As<double>(), a.As<double>() + a.Size(), kNan);
            per_block.push_back(std::move(a));
        }
        for (std::size_t i = 0; i < w.mCell.size(); ++i) {
            const std::size_t b = static_cast<std::size_t>(
                std::upper_bound(mrModel.mCells.mOffsets.begin(), mrModel.mCells.mOffsets.end(),
                                 w.mCell[i]) -
                mrModel.mCells.mOffsets.begin() - 1);
            per_block[b]
                .As<double>()[(w.mCell[i] - mrModel.mCells.mOffsets[b]) * width + w.mCol[i]] =
                w.mValue[i];
        }
        mrModel.mMesh.AddCellData(name, std::move(per_block));
        NDArray layout(DType::Int64, {std::size_t{2}});
        layout.As<std::int64_t>()[0] = static_cast<std::int64_t>(width);
        layout.As<std::int64_t>()[1] = 1;
        mrModel.mMesh.AddFieldData("nastran:layout:" + name, std::move(layout));
    }
}

}  // namespace

void nh5_read_step(const Nh5File& rFile, const ReadOptions& rOpts, Nh5ReadModel& rModel) {
    const Nh5Domain& dom = rFile.mSteps[rOpts.ResolveTimeStep(rFile.mSteps.size())];
    rModel.mMesh.AddFieldData(kSequenceTimeKey, nh5_scalar(DType::Float64, dom.mTimeFreqEigr));
    rModel.mMesh.AddFieldData("nastran:domain",
                              nh5_scalar(DType::Int64, static_cast<double>(dom.mId)));
    rModel.mMesh.AddFieldData("nastran:subcase",
                              nh5_scalar(DType::Int64, static_cast<double>(dom.mSubcase)));
    rModel.mMesh.AddFieldData("nastran:step",
                              nh5_scalar(DType::Int64, static_cast<double>(dom.mStep)));
    rModel.mMesh.AddFieldData("nastran:analysis",
                              nh5_scalar(DType::Int64, static_cast<double>(dom.mAnalysis)));
    rModel.mMesh.AddFieldData("nastran:mode",
                              nh5_scalar(DType::Int64, static_cast<double>(dom.mMode)));
    rModel.mMesh.AddFieldData("nastran:eigi", nh5_scalar(DType::Float64, dom.mEigi));
    if (rOpts.WantsAnyData())
        Nh5StepReader(rFile, rOpts, rModel).Read(dom.mId);
}

}  // namespace meshioplusplus::detail::nh5_detail

#endif  // MESHIOPLUSPLUS_HAS_HDF5
