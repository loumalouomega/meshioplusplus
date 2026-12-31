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
 * @file detail/fluent_case.hpp
 * @brief A Fluent case as its files give it, and the mesh that comes of it: what the
 *        legacy (`ansys.cpp`) and the HDF5 (`fluent_h5.cpp`) readers share.
 *
 * A **core-private** header. A Fluent file lists faces, each with its nodes and the
 * cells `c0 c1` on either side, and only ranges of cell ids; the volume cells are
 * rebuilt here. The right-hand normal of a face points into `c0` (in 2-D, walking
 * `n0 -> n1` leaves `c0` on the left), so a face is outward for `c1` and reversed for
 * `c0`. Twin of `_from_faces` in `ansys/_ansys.py`.
 */

// System includes
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <set>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

// Project includes
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/ndarray.hpp"

namespace meshioplusplus {
namespace detail {

constexpr std::int64_t kFluentInterior = 2;   ///< Face-zone type: between two cells.
constexpr std::int64_t kFluentRefined = 31;   ///< Face-zone type: refined into smaller faces.
constexpr std::int64_t kFluentInactive = 32;  ///< Cell-zone type: refined into smaller cells.

/// One face row.
struct FluentFace {
    std::int64_t mZone, mBc, mC0, mC1;
    std::vector<std::int64_t> mNodes;
    std::int64_t mId = 0;  ///< the face id, for `.dat` face-zone values
};

/// One range of cell ids.
struct FluentCellZone {
    std::int64_t mZone, mFirst, mLast;
    std::int64_t mType = 1;
};

/// The number of ids in [First, Last], 0 when it is empty. The bounds are
/// arbitrary 64-bit values from the file, so `Last - First + 1` overflows; the
/// span is taken in unsigned arithmetic and saturates, and the callers compare
/// it with what the file can hold.
inline std::size_t fluent_id_span(std::int64_t First, std::int64_t Last) {
    if (Last < First)
        return 0;
    const std::uint64_t span = static_cast<std::uint64_t>(Last) - static_cast<std::uint64_t>(First);
    if (span >= std::numeric_limits<std::size_t>::max())
        return std::numeric_limits<std::size_t>::max();
    return static_cast<std::size_t>(span) + 1;
}

/// `Id - Base` for ids read from the file, wrapping instead of overflowing; a
/// wrapped value lies outside every range the callers then check it against.
inline std::int64_t fluent_offset(std::int64_t Id, std::int64_t Base) {
    return static_cast<std::int64_t>(static_cast<std::uint64_t>(Id) -
                                     static_cast<std::uint64_t>(Base));
}

/// What a case file says, ids and all.
struct FluentCase {
    std::int64_t mDim = 0;
    std::int64_t mBase = 0;  ///< The id of the first point.
    NDArray mPoints;         ///< `(n, d)` Float64.
    std::vector<FluentFace> mFaces;
    std::vector<FluentCellZone> mCellZones;
    std::map<std::int64_t, std::string> mNames;     ///< Zone id to name.
    std::map<std::string, std::string> mZoneTypes;  ///< Zone name to type.
    /// The smaller faces of each refined face, for a cell to keep the refined one, as
    /// Fluent draws it, unless it is in `mPolyhedra`. Without an entry a cell takes the
    /// smaller faces.
    std::unordered_map<std::int64_t, std::vector<std::int64_t>> mTree;
    std::unordered_set<std::int64_t> mParents;    ///< Cells refined into others.
    std::unordered_set<std::int64_t> mPolyhedra;  ///< Cells the file calls polyhedra.
};

/// The Fluent id of every cell of the mesh, for the values of a data file.
struct FluentIds {
    std::vector<std::vector<std::int64_t>> mIds;  ///< Per block, per row.
    std::vector<bool> mVolume;                    ///< Whether a block's ids are cell ids.
    std::set<std::int64_t> mCellZones;
};

/// The values of one variable on ranges of cell ids and of face ids. A later range
/// has the last word on an id two of them hold.
struct FluentField {
    struct Range {
        std::int64_t mFirst, mLast;
        std::size_t mOffset;  ///< Where its rows start in `mValues`.
    };
    std::size_t mWidth = 1;
    std::vector<Range> mCell, mFace;
    std::vector<double> mValues;
};

/**
 * @brief The mesh of a case: volume cells rebuilt from their faces, boundary faces as
 *        surface cells, one region per zone, `cell_data["ansys:zone"]` and
 *        `field_data["fluent:zone_type:<name>"]`.
 * @throws ReadError if a face names a point outside the mesh.
 */
Mesh build_fluent_mesh(FluentCase&& rCase, FluentIds& rIds);

/// Adds each field as cell data, NaN where a cell has no value.
void add_fluent_fields(Mesh& rMesh, const FluentIds& rIds,
                       const std::map<std::string, FluentField>& rFields);

/// `field_data` of this prefix and a zone's name holds the zone's type.
inline const std::string kFluentZoneType = "fluent:zone_type:";

/// One face of a written case.
struct FluentOutFace {
    std::vector<std::int64_t> mNodes;  ///< 0-based, wound for `mC0`, `mC1`.
    std::int64_t mC0, mC1;             ///< Cell ids, 0 for none.
    std::int64_t mCell;                ///< The mesh cell that lies on it, -1 for none.
};

/// A zone of a written case: the cell or face ids from `mFirst` to `mLast`.
struct FluentOutZone {
    std::int64_t mId;
    std::string mType, mName;
    std::int64_t mCode;  ///< Of a face zone's type; 1 for a cell zone.
    std::int64_t mFirst, mLast;
};

/// A mesh as a Fluent case lists it, cells and faces in the order of their ids.
struct FluentOut {
    int mDim = 0;
    std::int64_t mNodeZone = 0;
    std::vector<std::int64_t> mCells;  ///< The mesh cell of each cell id.
    std::vector<int> mCellTypes;       ///< Fluent's element type of each cell id.
    std::vector<FluentOutFace> mFaces;
    std::vector<FluentOutZone> mCellZones, mFaceZones;

    /// The one element type of a cell zone, 0 when it has several.
    int ElementType(const FluentOutZone& rZone) const;
    /// 2, 3 or 4 for a face zone of that many nodes a face, 5 with larger faces, 0 mixed.
    int FaceType(const FluentOutZone& rZone) const;
};

/// One cell data array on the cell ids and face ids of a case, NaN where a face has no
/// cell of the mesh.
struct FluentOutField {
    std::size_t mWidth = 1;
    bool mSingle = true;  ///< Whether it is float32.
    std::vector<double> mCells, mFaces;

    /// Whether a zone has a value in `rValues`, one of the two above.
    bool Holds(const std::vector<double>& rValues, const FluentOutZone& rZone) const;
};

/**
 * @brief The case that holds a mesh: the blocks of the highest dimension as cells, their
 *        faces, and the blocks one dimension lower as boundary zones.
 *
 * `cell_data["ansys:zone"]` gives the zone ids, the regions their names and
 * `field_data["fluent:zone_type:<name>"]` their types.
 * @throws WriteError if the mesh has no cells Fluent can hold.
 */
FluentOut fluent_case_of(const Mesh& rMesh);

/// The cell data arrays a data file can hold.
std::vector<std::string> fluent_out_names(const Mesh& rMesh);
FluentOutField fluent_out_field(const Mesh& rMesh, const FluentOut& rOut,
                                const std::string& rName);

/// Notes and warns about the arrays a write leaves out; `Data` says that it writes a data
/// file, and `rUnknown` which arrays that cannot hold, because `rWhy`.
void fluent_out_report(const Mesh& rMesh, bool Data, const std::vector<std::string>& rUnknown,
                       const std::string& rWhy);

/// The data file beside a case (`run.cas` and `run.dat`, before `rSuffix`), or an empty
/// string for another name.
std::string fluent_data_beside(const std::string& rCase, const std::string& rSuffix);

/// Warns when a case is written without data beside the data file of an older one.
void fluent_out_stale(const std::string& rData);

}  // namespace detail
}  // namespace meshioplusplus
