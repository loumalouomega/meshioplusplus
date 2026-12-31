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

#pragma once

/**
 * @file formats/nastran_h5_internal.hpp
 * @brief Internal types and helpers shared across the MSC Nastran HDF5 format units.
 *
 * Format-private (not installed). `nastran_h5.cpp` holds the public functions,
 * `nastran_h5_domains.cpp` the file's structure and the model (`/NASTRAN/INPUT`),
 * `nastran_h5_results.cpp` one step of results (`/NASTRAN/RESULT`), `nastran_h5_write.cpp` the
 * tables and the model written, `nastran_h5_write_results.cpp` the steps written.
 */

#ifdef MESHIOPLUSPLUS_HAS_HDF5

// System includes
#include <cstddef>
#include <cstdint>
#include <map>
#include <set>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

// Project includes
#include "../detail/nastran_write_common.hpp"
#include "meshioplusplus/detail/hdf5_util.hpp"
#include "meshioplusplus/detail/nastran_model.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/mesh_api.hpp"
#include "meshioplusplus/ndarray.hpp"
#include "meshioplusplus/read_options.hpp"

namespace meshioplusplus::detail::nh5_detail {

// -- reading: the file's structure ---------------------------------------------------------

constexpr const char* kNh5Grid = "/NASTRAN/INPUT/NODE/GRID";
constexpr const char* kNh5Elements = "/NASTRAN/INPUT/ELEMENT";
constexpr const char* kNh5Properties = "/NASTRAN/INPUT/PROPERTY";
constexpr const char* kNh5Materials = "/NASTRAN/INPUT/MATERIAL";
constexpr const char* kNh5Domains = "/NASTRAN/RESULT/DOMAINS";
constexpr const char* kNh5Nodal = "/NASTRAN/RESULT/NODAL";
constexpr const char* kNh5Elemental = "/NASTRAN/RESULT/ELEMENTAL";

[[noreturn]] void nh5_fail(const std::string& rMessage);

// The property and material members `nastran:<CARD>_<id>:<MEMBER>` field data sets and
// reads: the field data name, the table's column when it is called otherwise, whether it is an
// integer (the MID ones), and the value the writer gives a member the mesh has none for.
struct Nh5Member {
    const char* mName;
    const char* mColumn;  // null: the same
    bool mInt;
    double mDefault;
};
struct Nh5ValueCard {
    const char* mCard;
    const char* mKey;  // the id column
    std::vector<Nh5Member> mMembers;
};

/// The property and material tables whose values become field data.
const std::vector<Nh5ValueCard>& nh5_value_cards();

/// `<rParent>/<rName>`, the path of a table or group.
std::string nh5_path(const std::string& rParent, const std::string& rName);

bool nh5_has_member(const std::vector<h5::CompoundMember>& rMembers, const std::string& rName);
bool nh5_is_dataset(hid_t loc, const std::string& rName);
bool nh5_is_group(hid_t loc, const std::string& rName);
bool nh5_is_float(const h5::CompoundMember& rM);

/** An integer member, all rows, as int64 (shape kept). */
std::vector<std::int64_t> nh5_int_member(hid_t file, const std::string& rPath,
                                         const std::string& rMember, std::size_t Row0,
                                         std::size_t Count, std::size_t* pWidth = nullptr);
/** A float member as double, reduced to its first entry per row when it is an array. */
std::vector<double> nh5_float_member(hid_t file, const std::string& rPath,
                                     const std::string& rMember, std::size_t Row0,
                                     std::size_t Count);
/** A float member as double, every entry: (Count * width) values and the width. */
std::vector<double> nh5_float_member_all(hid_t file, const std::string& rPath,
                                         const std::string& rMember, std::size_t Row0,
                                         std::size_t Count, std::size_t& rWidth);

/** One row of /NASTRAN/RESULT/DOMAINS. */
struct Nh5Domain {
    std::int64_t mId = 0;
    std::int64_t mSubcase = 0;
    std::int64_t mStep = 0;
    std::int64_t mAnalysis = 0;
    double mTimeFreqEigr = 0.0;
    double mEigi = 0.0;
    std::int64_t mMode = 0;
};

/** One result table and its INDEX: domain id -> (position, length). */
struct Nh5ResultTable {
    std::string mPath;   // /NASTRAN/RESULT/NODAL/<T> or .../ELEMENTAL/<G>/<T>
    std::string mGroup;  // "" for a nodal table, <G> for an elemental one
    std::string mName;   // <T>
    bool mNodal = true;
    std::string mKey;  // "ID" or "EID"
    std::vector<h5::CompoundMember> mMembers;
    std::map<std::int64_t, std::pair<std::size_t, std::size_t>> mIndex;
};

/** The file's structure: everything but the result payloads. */
struct Nh5File {
    h5::Hid mFile;
    std::vector<std::int64_t> mGridIds;
    std::unordered_map<std::int64_t, std::size_t> mGridIndex;
    std::unordered_set<std::int64_t> mScalarPoints;  // SPOINT/EPOINT ids
    std::vector<Nh5Domain> mSteps;                   // result domains, DOMAINS-row order
    std::vector<Nh5ResultTable> mTables;

    explicit Nh5File(const std::string& rPath);

private:
    void ReadGrids();
    void AddTable(const std::string& rPath, const std::string& rGroup, const std::string& rName,
                  bool Nodal);
    void ReadResultTables();
};

/** The model as read, and what the results need of it. */
struct Nh5ReadModel {
    Mesh mMesh;
    detail::NastranCoordSystems mSystems;
    std::vector<std::int64_t> mCd;  // the output system of each GRID
    NDArray mBasic;                 // the GRIDs in the basic system
    detail::NastranCells mCells;
};

/// Points, cells, regions and property values: everything but the results.
Nh5ReadModel nh5_read_model(const Nh5File& rFile, const ReadOptions& rOpts);

/// The step `rOpts` asks for, added to the mesh of `rModel`.
void nh5_read_step(const Nh5File& rFile, const ReadOptions& rOpts, Nh5ReadModel& rModel);

// -- writing -------------------------------------------------------------------------------

[[noreturn]] void nh5w_fail(const std::string& rMessage);

enum Nh5wProp {
    kNh5wNoProp = -1,
    kNh5wProd = 0,
    kNh5wPshell,
    kNh5wPsolid,
    kNh5wPtube,
    kNh5wPbar,
    kNh5wPbeam,
    kNh5wPelas,
    kNh5wPdamp,
    kNh5wPvisc,
    kNh5wPshear,
    kNh5wPcomp,
    kNh5wNumProps
};
// The property cards' names, in the order of `Nh5wProp`.
constexpr const char* kNh5wPropNames[] = {"PROD",  "PSHELL", "PSOLID", "PTUBE",  "PBAR", "PBEAM",
                                          "PELAS", "PDAMP",  "PVISC",  "PSHEAR", "PCOMP"};

constexpr int kNh5wHexa20[20] = {0,  1,  2,  3,  4,  5,  6,  7,  8,  9,
                                 10, 11, 16, 17, 18, 19, 12, 13, 14, 15};
constexpr int kNh5wPenta15[15] = {0, 1, 2, 3, 4, 5, 6, 7, 8, 12, 13, 14, 9, 10, 11};

struct Nh5wCard {
    const char* mName;
    std::int64_t mCode;   // the card's type number: `nastran:card`
    std::size_t mLinear;  // nodes of the linear card
    std::size_t mWidth;   // columns of G
    const int* mPerm;     // quadratic cell -> Nastran's order
    Nh5wProp mProp;
    const char* mFamily;  // result tables' name; null: no results
    bool mHasPid;
};

// In card-name order.
constexpr Nh5wCard kNh5wCards[] = {
    {"CBAR", 24, 2, 2, nullptr, kNh5wPbar, "BARS", true},
    {"CBEAM", 54, 2, 2, nullptr, kNh5wPbeam, "BEAM", true},
    {"CDAMP1", 2, 2, 2, nullptr, kNh5wPdamp, nullptr, true},
    {"CDAMP2", 3, 2, 2, nullptr, kNh5wNoProp, nullptr, false},
    {"CELAS1", 6, 2, 2, nullptr, kNh5wPelas, "ELAS1", true},
    {"CELAS2", 7, 2, 2, nullptr, kNh5wNoProp, "ELAS2", false},
    {"CHEXA", 73, 8, 20, kNh5wHexa20, kNh5wPsolid, "HEXA", true},
    {"CONM2", 15, 1, 1, nullptr, kNh5wNoProp, nullptr, false},
    {"CONROD", 16, 2, 2, nullptr, kNh5wNoProp, "CONROD", false},
    {"CPENTA", 41, 6, 15, kNh5wPenta15, kNh5wPsolid, "PENTA", true},
    {"CPYRAM", 172, 5, 13, nullptr, kNh5wPsolid, "PYRAM", true},
    {"CQUAD", 91, 4, 9, nullptr, kNh5wPshell, "QUADR", true},
    {"CQUAD4", 51, 4, 4, nullptr, kNh5wPshell, "QUAD4", true},
    {"CQUAD8", 47, 4, 8, nullptr, kNh5wPshell, "QUAD8", true},
    {"CROD", 30, 2, 2, nullptr, kNh5wProd, "ROD", true},
    {"CSHEAR", 31, 4, 4, nullptr, kNh5wPshear, "SHEAR", true},
    {"CTETRA", 55, 4, 10, nullptr, kNh5wPsolid, "TETRA", true},
    {"CTRIA3", 59, 3, 3, nullptr, kNh5wPshell, "TRIA3", true},
    {"CTRIA6", 48, 3, 6, nullptr, kNh5wPshell, "TRIA6", true},
    {"CTUBE", 37, 2, 2, nullptr, kNh5wPtube, "TUBE", true},
    {"CVISC", 39, 2, 2, nullptr, kNh5wPvisc, nullptr, true},
    {"PLOTEL", 52, 2, 2, nullptr, kNh5wNoProp, nullptr, false},
};
constexpr std::size_t kNh5wNumCards = sizeof(kNh5wCards) / sizeof(kNh5wCards[0]);

/// The columns of a row's card fields: a CBAR's X1..X3, G0, PA, PB and W1A..W3B (12), a CELAS2's
/// K, GE and S, a CDAMP2's B (the card's first columns).
constexpr std::size_t kNh5wBarWidth = 12;

using Nh5wBlock = detail::NastranWriteBlock;
using Nh5wRow = detail::NastranWriteRow;
using Nh5wValues = detail::NastranValues;
using Nh5wArrays = detail::NastranArrays;

/// The mesh as the file holds it: GRIDs, element cards and properties.
class Nh5wModel {
public:
    explicit Nh5wModel(const Mesh& rMesh);

    const detail::NastranSignature& Signature() const { return mSignature; }
    std::size_t NumPoints() const { return mNpoints; }
    const std::vector<double>& Points() const { return mPoints; }
    const std::vector<std::int64_t>& NodeIds() const { return mNodeIds; }
    const Nh5wValues& Values() const { return mValues; }
    const detail::NastranPlies& Plies() const { return mPlies; }
    const Nh5wArrays& Beams() const { return mBeams; }
    const std::vector<Nh5wBlock>& Blocks() const { return mBlocks; }
    const std::vector<Nh5wRow>& Rows(std::size_t Card) const { return mRows[Card]; }
    const std::set<std::int64_t>& Props(int Prop) const { return mProps[Prop]; }
    const std::set<std::string>& Skipped() const { return mSkipped; }
    const std::set<std::string>& Unwritten() const { return mUnwritten; }

    /// The card of each material id the field data gives (`nastran:MAT1_<id>:*`, `MAT2` or
    /// `MAT4`); an id given as two cards is an error. An id with none is a MAT1.
    std::map<std::int64_t, std::string> MaterialCards() const;

private:
    detail::NastranSignature mSignature;
    std::size_t mNpoints = 0;
    std::vector<double> mPoints;
    std::vector<std::int64_t> mNodeIds;
    Nh5wValues mValues;
    detail::NastranPlies mPlies;
    Nh5wArrays mBeams;
    std::vector<Nh5wBlock> mBlocks;
    std::vector<std::vector<Nh5wRow>> mRows;
    std::set<std::int64_t> mProps[kNh5wNumProps];
    std::set<std::string> mSkipped;
    std::set<std::string> mUnwritten;  // element cards the file has no table for
    std::set<std::pair<std::string, std::int64_t>> mOtherMaterials;
};

/// A column of an HDF5 table: int64 or float64 values, or a 4-byte string per row, with
/// `mArity` entries per row.
struct Nh5wColumn {
    std::string mName;
    bool mFloat = false;
    bool mString = false;  // a fixed 4-byte string per row (mS holds the bytes)
    std::size_t mArity = 1;
    std::vector<std::int64_t> mI;
    std::vector<double> mF;
    std::string mS;
    std::size_t Rows() const {
        return (mString ? mS.size() / 4 : mFloat ? mF.size() : mI.size()) / mArity;
    }
    std::size_t Bytes() const { return mString ? 4 * mArity : 8 * mArity; }
};

Nh5wColumn nh5w_ints(std::string Name, std::vector<std::int64_t> Values, std::size_t Arity = 1);
Nh5wColumn nh5w_string4(std::string Name, const std::string& rValue, std::size_t Rows);
Nh5wColumn nh5w_floats(std::string Name, std::vector<double> Values, std::size_t Arity = 1);
Nh5wColumn* nh5w_find(std::vector<Nh5wColumn>& rColumns, const std::string& rName);

/// Create the group at an absolute path, with the groups above it, unless it exists.
void nh5w_require_group(hid_t File, const std::string& rPath);
/// A compound dataset at an absolute path, from its columns (equal row counts).
void nh5w_write_table(hid_t File, const std::string& rPath,
                      const std::vector<Nh5wColumn>& rColumns);
/// The columns of the table at @p rPath (below `/NASTRAN`) as MSC's schema has them.
std::vector<Nh5wColumn> nh5w_fill(const std::string& rPath, std::vector<Nh5wColumn> Provided,
                                  std::size_t Rows);
/// The `/NASTRAN/INPUT` tables.
void nh5w_write_model(hid_t File, const Nh5wModel& rModel);

using Nh5wMembers = std::vector<std::pair<std::string, std::vector<double>>>;

/// One element result table of a step: its rows' element ids and its columns (`GRID` and
/// `PLY` as integers, the members as floats; arity 1 or the array's length).
struct Nh5wTable {
    std::vector<std::int64_t> mEid;
    std::vector<Nh5wColumn> mColumns;
};

using Nh5wKey = std::tuple<std::string, std::size_t, std::string>;  // group, card, variant

struct Nh5wStep {
    std::int64_t mDomain = 1, mSubcase = 1, mStep = 0, mAnalysis = 1, mMode = 1;
    double mTime = 0.0, mEigi = 0.0;
    std::map<std::string, Nh5wMembers> mNodal;  // table -> members
    std::map<Nh5wKey, Nh5wTable> mElemental;
    std::string mSignature;  // the tables and their members, in a canonical text
};

/// The time a mesh carries, 0 without one.
double nh5w_time_of(const Mesh& rMesh);
/// Step `Index` at `Time`, from the mesh's data; `rTaken` gathers the names it used.
Nh5wStep nh5w_make_step(const Mesh& rMesh, const Nh5wModel& rModel, double Time, std::size_t Index,
                        std::set<std::string>& rTaken);
/// The `/NASTRAN/RESULT` tables and their `/INDEX` twins.
void nh5w_write_results(hid_t File, const Nh5wModel& rModel, const std::vector<Nh5wStep>& rSteps);

}  // namespace meshioplusplus::detail::nh5_detail

#endif  // MESHIOPLUSPLUS_HAS_HDF5
