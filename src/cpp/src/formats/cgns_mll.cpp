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
// The optional cgnslib (CGNS Mid-Level Library) reader. Additive: the
// hand-rolled ADF-over-HDF5 reader in cgns.cpp is untouched and remains the
// default, so a build without this flag behaves exactly as before. See
// formats/cgns.hpp's read_cgns_mll doc comment for what it buys.
//
// The whole file is behind the guard, so CMake's GLOB_RECURSE still compiles it
// down to an empty translation unit when the flag is off -- the same shape
// cgns.cpp uses for MESHIOPLUSPLUS_HAS_HDF5.

// Project includes
#include "../detail/library_lock.hpp"
#include "meshioplusplus/formats/cgns.hpp"

#ifdef MESHIOPLUSPLUS_HAS_HDF5

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <map>
#include <set>
#include <string>
#include <unordered_map>
#include <vector>

// Project includes
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/detail/format_compat.hpp"
#include "meshioplusplus/detail/length_unit.hpp"
#include "meshioplusplus/detail/node_order.hpp"

#ifdef MESHIOPLUSPLUS_HAS_CGNSLIB
#include <cgnslib.h>

#include "../detail/cgns_units.hpp"
#include "../detail/cgns_zone_cells.hpp"
#include "../detail/data_plumbing.hpp"
#include "../detail/polyhedron_groups.hpp"
#endif

namespace meshioplusplus {

bool cgns_has_cgnslib() {
#ifdef MESHIOPLUSPLUS_HAS_CGNSLIB
    return true;
#else
    return false;
#endif
}

#ifndef MESHIOPLUSPLUS_HAS_CGNSLIB

Mesh read_cgns_mll(const std::string& rPath) {
    return read_cgns_mll(rPath, ReadOptions{});
}

Mesh read_cgns_mll(const std::string& rPath, const ReadOptions& /*rOptions*/) {
    detail::LibraryLock lock;
    // Always present and throwing by name -- the partition_kahip_parts
    // contract. A link error would break the Python-fallback contract, and a
    // silent downgrade to the raw-HDF5 reader would answer a question the
    // caller did not ask (that reader cannot open an ADF file at all).
    throw ReadError(detail::format_compat(
        "meshio++: cannot read '{}' through cgnslib: this build has no cgnslib support "
        "(rebuild with -DMESHIOPLUSPLUS_WITH_CGNSLIB=ON and CGNS_ROOT pointing at an install)",
        rPath));
}

MeshMetadata read_cgns_mll_metadata(const std::string& rPath, const ReadOptions& /*rOptions*/) {
    detail::LibraryLock lock;
    throw ReadError(detail::format_compat(
        "meshio++: cannot read '{}' through cgnslib: this build has no cgnslib support "
        "(rebuild with -DMESHIOPLUSPLUS_WITH_CGNSLIB=ON and CGNS_ROOT pointing at an install)",
        rPath));
}

#else

namespace {

/// Raise with cgnslib's own error text, which is the only useful diagnostic it
/// gives -- the return code alone says nothing about what was wrong.
[[noreturn]] void cgns_mll_fail(const std::string& rWhat, const std::string& rPath) {
    throw ReadError(detail::format_compat("meshio++: CGNS (cgnslib): {} while reading '{}': {}",
                                          rWhat, rPath, cg_get_error()));
}

/// RAII for the library's integer file handle: every early return below would
/// otherwise leak it, and cgnslib keeps global state per open file.
class CgnsFile {
public:
    CgnsFile(const std::string& rPath) : mPath(rPath) {
        if (cg_open(rPath.c_str(), CG_MODE_READ, &mFn) != CG_OK)
            cgns_mll_fail("cg_open failed", rPath);
    }
    ~CgnsFile() {
        if (mFn >= 0)
            cg_close(mFn);
    }
    CgnsFile(const CgnsFile&) = delete;
    CgnsFile& operator=(const CgnsFile&) = delete;
    int Fn() const { return mFn; }

private:
    std::string mPath;
    int mFn = -1;
};

/// meshio++ name for a fixed-size CGNS ElementType_t, or empty when the type is
/// one this reader deliberately does not claim (see the header).
std::string cgns_mll_meshio_name(CGNS_ENUMT(ElementType_t) type) {
    switch (type) {
        case CGNS_ENUMV(NODE):
            return "vertex";
        case CGNS_ENUMV(BAR_2):
            return "line";
        case CGNS_ENUMV(BAR_3):
            return "line3";
        case CGNS_ENUMV(TRI_3):
            return "triangle";
        case CGNS_ENUMV(TRI_6):
            return "triangle6";
        case CGNS_ENUMV(QUAD_4):
            return "quad";
        case CGNS_ENUMV(QUAD_8):
            return "quad8";
        case CGNS_ENUMV(QUAD_9):
            return "quad9";
        case CGNS_ENUMV(TETRA_4):
            return "tetra";
        case CGNS_ENUMV(TETRA_10):
            return "tetra10";
        case CGNS_ENUMV(PYRA_5):
            return "pyramid";
        case CGNS_ENUMV(PYRA_13):
            return "pyramid13";
        case CGNS_ENUMV(PYRA_14):
            return "pyramid14";
        case CGNS_ENUMV(PENTA_6):
            return "wedge";
        case CGNS_ENUMV(PENTA_15):
            return "wedge15";
        case CGNS_ENUMV(PENTA_18):
            return "wedge18";
        case CGNS_ENUMV(HEXA_8):
            return "hexahedron";
        case CGNS_ENUMV(HEXA_20):
            return "hexahedron20";
        case CGNS_ENUMV(HEXA_27):
            return "hexahedron27";
        default:
            return std::string();
    }
}

/// One section's raw description, gathered before anything is decoded.
struct MllSection {
    int mIndex = 0;
    std::string mName;
    CGNS_ENUMT(ElementType_t) mType = CGNS_ENUMV(ElementTypeNull);
    cgsize_t mStart = 0;
    cgsize_t mEnd = 0;
};

/// Read one fixed-size section into a rectangular block.
void cgns_mll_read_fixed(int fn, int B, int Z, const MllSection& rSec, const std::string& rMeshio,
                         std::int64_t PointOffset, const std::string& rPath, Mesh& rMesh) {
    const int npc = [&] {
        int n = 0;
        cg_npe(rSec.mType, &n);
        return n;
    }();
    if (npc <= 0)
        cgns_mll_fail("cg_npe returned no node count for section '" + rSec.mName + "'", rPath);

    const std::size_t ncells = static_cast<std::size_t>(rSec.mEnd - rSec.mStart + 1);
    std::vector<cgsize_t> raw(ncells * static_cast<std::size_t>(npc));
    if (cg_elements_read(fn, B, Z, rSec.mIndex, raw.data(), nullptr) != CG_OK)
        cgns_mll_fail("cg_elements_read failed for section '" + rSec.mName + "'", rPath);

    NDArray conn = NDArray::Uninit(DType::Int64, {ncells, static_cast<std::size_t>(npc)});
    std::int64_t* dst = conn.As<std::int64_t>();
    // The SIDS order of the types whose ordering differs lives in the
    // node-ordering registry (detail/node_order.cpp); CGNS node ids are 1-based.
    const detail::NodeOrder* order = detail::node_order("cgns", rMeshio);
    const std::vector<int>* perm = order && order->mToMeshio.size() == static_cast<std::size_t>(npc)
                                       ? &order->mToMeshio
                                       : nullptr;
    for (std::size_t c = 0; c < ncells; ++c) {
        const cgsize_t* src = raw.data() + c * static_cast<std::size_t>(npc);
        for (int k = 0; k < npc; ++k)
            dst[c * static_cast<std::size_t>(npc) + k] =
                static_cast<std::int64_t>(src[perm ? (*perm)[k] : k]) - 1 + PointOffset;
    }
    rMesh.AddCellBlock(rMeshio, std::move(conn));
}

/// A face list decoded from an NGON_n section: CSR over 0-based node ids.
struct MllFaces {
    std::vector<std::int64_t> mNodes;
    std::vector<std::int64_t> mOffsets;  // numFaces + 1
    cgsize_t mFirstId = 0;               // the section's ElementRange start
    std::size_t Count() const { return mOffsets.empty() ? 0 : mOffsets.size() - 1; }
};

/// The poly offsets cg_poly_elements_read filled, checked before they index
/// `elems`: starting at 0, never decreasing, ending at the section's data size,
/// each entry at least `MinPerEntry` long. A 4.x-declared file whose section
/// lost its ElementStartOffset comes back as all zeros, which this refuses
/// rather than reading an empty section (roadmap 7.1.4, the first cgnslib run).
void cgns_mll_check_offsets(const std::vector<cgsize_t>& rOffsets, cgsize_t DataSize,
                            std::size_t MinPerEntry, const std::string& rSection,
                            const std::string& rPath) {
    bool ok = !rOffsets.empty() && rOffsets.front() == 0 && rOffsets.back() == DataSize;
    for (std::size_t i = 0; ok && i + 1 < rOffsets.size(); ++i)
        ok = rOffsets[i + 1] - rOffsets[i] >= static_cast<cgsize_t>(MinPerEntry);
    if (!ok)
        cgns_mll_fail("section '" + rSection +
                          "' has no valid ElementStartOffset for its connectivity (a CGNS "
                          "4.x file written in the 3.x layout?)",
                      rPath);
}

MllFaces cgns_mll_read_ngon(int fn, int B, int Z, const MllSection& rSec, std::int64_t PointOffset,
                            const std::string& rPath) {
    const std::size_t nfaces = static_cast<std::size_t>(rSec.mEnd - rSec.mStart + 1);
    cgsize_t data_size = 0;
    if (cg_ElementDataSize(fn, B, Z, rSec.mIndex, &data_size) != CG_OK)
        cgns_mll_fail("cg_ElementDataSize failed for NGON_n section '" + rSec.mName + "'", rPath);

    std::vector<cgsize_t> elems(static_cast<std::size_t>(data_size));
    std::vector<cgsize_t> offsets(nfaces + 1, 0);
    // cg_poly_elements_read is what makes this worth doing at all: it presents
    // both the CGNS 3.x layout (each face prefixed by its node count) and the
    // 4.0 one (a separate ElementStartOffset array) through this one shape.
    if (cg_poly_elements_read(fn, B, Z, rSec.mIndex, elems.data(), offsets.data(), nullptr) !=
        CG_OK)
        cgns_mll_fail("cg_poly_elements_read failed for NGON_n section '" + rSec.mName + "'",
                      rPath);
    cgns_mll_check_offsets(offsets, data_size, 3, rSec.mName, rPath);

    MllFaces out;
    out.mFirstId = rSec.mStart;
    out.mOffsets.reserve(nfaces + 1);
    out.mNodes.reserve(static_cast<std::size_t>(data_size));
    out.mOffsets.push_back(0);
    for (std::size_t f = 0; f < nfaces; ++f) {
        for (cgsize_t i = offsets[f]; i < offsets[f + 1]; ++i)
            out.mNodes.push_back(static_cast<std::int64_t>(elems[static_cast<std::size_t>(i)]) - 1 +
                                 PointOffset);
        out.mOffsets.push_back(static_cast<std::int64_t>(out.mNodes.size()));
    }
    return out;
}

/// Rejoin `<base>_0.._k-1` siblings into one k-component array, mirroring
/// cgns.cpp's cgns_read_solution. Names with no such contiguous run stay scalar.
void cgns_mll_group_components(const std::vector<std::string>& rNames,
                               std::vector<std::string>& rBases,
                               std::vector<std::vector<std::size_t> >& rGroups) {
    std::vector<char> taken(rNames.size(), 0);
    for (std::size_t i = 0; i < rNames.size(); ++i) {
        if (taken[i])
            continue;
        const std::string& n = rNames[i];
        const std::size_t us = n.rfind('_');
        bool grouped = false;
        if (us != std::string::npos && us + 1 < n.size() &&
            n.find_first_not_of("0123456789", us + 1) == std::string::npos &&
            n.substr(us + 1) == "0") {
            const std::string base = n.substr(0, us);
            std::vector<std::size_t> run{i};
            for (std::size_t k = 1;; ++k) {
                const std::string want = base + "_" + std::to_string(k);
                std::size_t found = rNames.size();
                for (std::size_t j = 0; j < rNames.size(); ++j)
                    if (!taken[j] && j != i && rNames[j] == want)
                        found = j;
                if (found == rNames.size())
                    break;
                run.push_back(found);
            }
            if (run.size() > 1) {
                for (std::size_t j : run)
                    taken[j] = 1;
                rBases.push_back(base);
                rGroups.push_back(std::move(run));
                grouped = true;
            }
        }
        if (!grouped) {
            taken[i] = 1;
            rBases.push_back(n);
            rGroups.push_back({i});
        }
    }
}

/// The Base's transient step data: `BaseIterativeData_t/TimeValues` and
/// `ZoneIterativeData_t/FlowSolutionPointers` (one FlowSolution_t name per
/// step), both empty when the file carries neither.
struct CgnsMllIterativeData {
    std::vector<double> mTimeValues;
    std::vector<std::string> mFlowSolutionPointers;
};

/// The metres per unit of the `DimensionalUnits_t` under whatever node
/// `cg_goto` last selected; -1 when it has none or its length is not named.
double cgns_mll_length_unit() {
    CGNS_ENUMT(MassUnits_t) mass;
    CGNS_ENUMT(LengthUnits_t) length;
    CGNS_ENUMT(TimeUnits_t) time;
    CGNS_ENUMT(TemperatureUnits_t) temperature;
    CGNS_ENUMT(AngleUnits_t) angle;
    if (cg_units_read(&mass, &length, &time, &temperature, &angle) != CG_OK)
        return -1.0;
    switch (length) {
        case CGNS_ENUMV(Meter):
            return 1.0;
        case CGNS_ENUMV(Centimeter):
            return 0.01;
        case CGNS_ENUMV(Millimeter):
            return 0.001;
        case CGNS_ENUMV(Foot):
            return 0.3048;
        case CGNS_ENUMV(Inch):
            return 0.0254;
        default:
            return -1.0;
    }
}

/// The SIDS unit (detail/cgns_units.hpp) of the `DataArray_t` `cg_goto` last
/// selected, when its DimensionalExponents state one (roadmap 9.10.1).
bool cgns_mll_array_unit(FieldUnit& rOut) {
    int nexp = 0;
    CGNS_ENUMT(DataType_t) dt = CGNS_ENUMV(DataTypeNull);
    if (cg_exponents_info(&dt) != CG_OK || cg_nexponents(&nexp) != CG_OK || nexp < 5)
        return false;
    std::array<double, 8> all{};
    if (dt == CGNS_ENUMV(RealSingle)) {
        std::array<float, 8> f{};
        if (cg_exponents_read(f.data()) != CG_OK)
            return false;
        for (int i = 0; i < nexp && i < 8; ++i)
            all[static_cast<std::size_t>(i)] = f[static_cast<std::size_t>(i)];
    } else if (cg_exponents_read(all.data()) != CG_OK) {
        return false;
    }
    const std::array<double, 5> exps{all[0], all[1], all[2], all[3], all[4]};
    const std::array<double, 3> extra{nexp >= 8 ? all[5] : 0.0, nexp >= 8 ? all[6] : 0.0,
                                      nexp >= 8 ? all[7] : 0.0};
    double conv[2] = {1.0, 0.0};
    if (cg_conversion_info(&dt) == CG_OK) {
        if (dt == CGNS_ENUMV(RealSingle)) {
            float f[2] = {1.0f, 0.0f};
            if (cg_conversion_read(f) == CG_OK) {
                conv[0] = f[0];
                conv[1] = f[1];
            }
        } else {
            cg_conversion_read(conv);
        }
    }
    if (conv[1] != 0.0)
        return false;
    std::array<std::string, 5> names;
    CGNS_ENUMT(MassUnits_t) mass;
    CGNS_ENUMT(LengthUnits_t) length;
    CGNS_ENUMT(TimeUnits_t) time;
    CGNS_ENUMT(TemperatureUnits_t) temperature;
    CGNS_ENUMT(AngleUnits_t) angle;
    if (cg_units_read(&mass, &length, &time, &temperature, &angle) == CG_OK) {
        const auto name = [](const char* pText) {
            const std::string s = pText ? pText : "";
            return s == "Null" || s == "UserDefined" ? std::string() : s;
        };
        names = {name(cg_MassUnitsName(mass)), name(cg_LengthUnitsName(length)),
                 name(cg_TimeUnitsName(time)), name(cg_TemperatureUnitsName(temperature)),
                 name(cg_AngleUnitsName(angle))};
    }
    return detail::cgns_unit_from_sids(exps, extra, conv[0], names, rOut);
}

/// Read one named `DataArray_t` under whatever node `cg_goto` last selected,
/// as `RealDouble` -- used for `TimeValues`, whose file dtype is always real.
bool cgns_mll_read_double_array(const std::string& rWantedName, std::vector<double>& rOut) {
    int narrays = 0;
    if (cg_narrays(&narrays) != CG_OK)
        return false;
    for (int A = 1; A <= narrays; ++A) {
        char name[33] = {0};
        CGNS_ENUMT(DataType_t) dt = CGNS_ENUMV(DataTypeNull);
        int ndim = 0;
        cgsize_t dims[12] = {0};
        if (cg_array_info(A, name, &dt, &ndim, dims) != CG_OK)
            continue;
        if (rWantedName != name)
            continue;
        cgsize_t total = 1;
        for (int d = 0; d < ndim; ++d)
            total *= dims[d];
        rOut.assign(static_cast<std::size_t>(total), 0.0);
        return cg_array_read_as(A, CGNS_ENUMV(RealDouble), rOut.data()) == CG_OK;
    }
    return false;
}

CgnsMllIterativeData cgns_mll_read_iterative_data(int fn, int B, int Z) {
    CgnsMllIterativeData out;

    char bitername[33] = {0};
    int nsteps = 0;
    if (cg_biter_read(fn, B, bitername, &nsteps) == CG_OK && nsteps > 0 &&
        cg_goto(fn, B, "BaseIterativeData_t", 1, "end") == CG_OK) {
        cgns_mll_read_double_array("TimeValues", out.mTimeValues);
    }

    char zitername[33] = {0};
    if (cg_ziter_read(fn, B, Z, zitername) == CG_OK &&
        cg_goto(fn, B, "Zone_t", Z, "ZoneIterativeData_t", 1, "end") == CG_OK) {
        int narrays = 0;
        if (cg_narrays(&narrays) == CG_OK) {
            for (int A = 1; A <= narrays; ++A) {
                char name[33] = {0};
                CGNS_ENUMT(DataType_t) dt = CGNS_ENUMV(DataTypeNull);
                int ndim = 0;
                cgsize_t dims[12] = {0};
                if (cg_array_info(A, name, &dt, &ndim, dims) != CG_OK)
                    continue;
                if (std::string(name) != "FlowSolutionPointers")
                    continue;
                // ADF/Fortran dims {32, N} -- 32-char names, N steps; the MLL
                // fills the buffer in that same order (name-width fastest),
                // so N fixed-width, space-padded strings back to back.
                constexpr std::size_t kWidth = 32;
                cgsize_t total = 1;
                for (int d = 0; d < ndim; ++d)
                    total *= dims[d];
                std::vector<char> buf(static_cast<std::size_t>(total), ' ');
                if (cg_array_read_as(A, CGNS_ENUMV(Character), buf.data()) != CG_OK)
                    continue;
                const std::size_t count = buf.size() / kWidth;
                out.mFlowSolutionPointers.reserve(count);
                for (std::size_t i = 0; i < count; ++i) {
                    std::string s(buf.data() + i * kWidth, kWidth);
                    while (!s.empty() && (s.back() == ' ' || s.back() == '\0'))
                        s.pop_back();
                    out.mFlowSolutionPointers.push_back(std::move(s));
                }
            }
        }
    }

    return out;
}

/// Read FlowSolution_t node(s) into point_data / cell_data. With `pTarget`
/// non-null, only the ONE solution named by it is read (the transient-step
/// case); otherwise every FlowSolution_t is read (today's behaviour),
/// warning when two of them write the same array name instead of silently
/// letting the later one win.
void cgns_mll_read_solutions(int fn, int B, int Z, std::size_t NumPoints, Mesh& rMesh,
                             const detail::CgnsRegroupedCells& rRegrouped, const std::string& rPath,
                             const std::string* pTarget) {
    int nsols = 0;
    if (cg_nsols(fn, B, Z, &nsols) != CG_OK || nsols < 1)
        return;

    // cell_data is per-BLOCK in meshio++ but per-ZONE in CGNS, so a zone-wide
    // array is split back across the blocks of the zone's own dimension in
    // ElementRange order -- the same rule cgns.cpp applies.
    std::vector<std::size_t> block_cells;
    for (const auto cb : rMesh.CellRange())
        block_cells.push_back(cb.NumCells());
    std::size_t total_cells = 0;
    const std::vector<std::int64_t> cell_rows = rRegrouped.Rows(rMesh, 0, block_cells, total_cells);

    std::unordered_map<std::string, std::string> point_array_origin, cell_array_origin;
    bool found_target = pTarget == nullptr;
    for (int S = 1; S <= nsols; ++S) {
        char sol_name[33] = {0};
        CGNS_ENUMT(GridLocation_t) loc = CGNS_ENUMV(GridLocationNull);
        if (cg_sol_info(fn, B, Z, S, sol_name, &loc) != CG_OK)
            cgns_mll_fail("cg_sol_info failed", rPath);
        if (pTarget != nullptr) {
            if (*pTarget != sol_name)
                continue;
            found_target = true;
        }
        if (loc != CGNS_ENUMV(Vertex) && loc != CGNS_ENUMV(CellCenter)) {
            log::warn(
                "CGNS (cgnslib): FlowSolution '{}' has GridLocation {} (only Vertex and "
                "CellCenter are mapped); skipping it",
                sol_name, static_cast<int>(loc));
            continue;
        }
        const bool vertex = loc == CGNS_ENUMV(Vertex);
        const std::size_t rows = vertex ? NumPoints : total_cells;
        if (rows == 0)
            continue;

        int nfields = 0;
        if (cg_nfields(fn, B, Z, S, &nfields) != CG_OK)
            cgns_mll_fail("cg_nfields failed", rPath);
        std::vector<std::string> names;
        for (int F = 1; F <= nfields; ++F) {
            CGNS_ENUMT(DataType_t) dt = CGNS_ENUMV(DataTypeNull);
            char fname[33] = {0};
            if (cg_field_info(fn, B, Z, S, F, &dt, fname) != CG_OK)
                cgns_mll_fail("cg_field_info failed", rPath);
            names.emplace_back(fname);
        }

        std::vector<std::string> bases;
        std::vector<std::vector<std::size_t> > groups;
        cgns_mll_group_components(names, bases, groups);

        const cgsize_t rmin = 1;
        const cgsize_t rmax = static_cast<cgsize_t>(rows);
        for (std::size_t g = 0; g < groups.size(); ++g) {
            const std::size_t ncomp = groups[g].size();
            std::vector<double> buf(rows);
            NDArray arr = ncomp == 1 ? NDArray::Uninit(DType::Float64, {rows})
                                     : NDArray::Uninit(DType::Float64, {rows, ncomp});
            double* dst = arr.As<double>();
            for (std::size_t k = 0; k < ncomp; ++k) {
                if (cg_field_read(fn, B, Z, S, names[groups[g][k]].c_str(), CGNS_ENUMV(RealDouble),
                                  &rmin, &rmax, buf.data()) != CG_OK)
                    cgns_mll_fail("cg_field_read failed for '" + names[groups[g][k]] + "'", rPath);
                for (std::size_t r = 0; r < rows; ++r)
                    dst[r * ncomp + k] = buf[r];
            }
            // The first component's SIDS unit, as the raw reader takes it.
            FieldUnit unit;
            const int field_index = static_cast<int>(groups[g][0]) + 1;
            const bool has_unit = cg_goto(fn, B, "Zone_t", Z, "FlowSolution_t", S, "DataArray_t",
                                          field_index, "end") == CG_OK &&
                                  cgns_mll_array_unit(unit);
            if (vertex) {
                auto [it, inserted] = point_array_origin.emplace(bases[g], sol_name);
                if (!inserted && it->second != sol_name)
                    log::warn(
                        "CGNS (cgnslib): point array '{}' is written by both FlowSolution '{}' "
                        "and '{}'; the later one wins.",
                        bases[g], it->second, sol_name);
                it->second = sol_name;
                rMesh.AddPointData(bases[g], std::move(arr));
                FieldUnit existing;
                if (has_unit && !get_field_unit(rMesh, bases[g], existing))
                    set_field_unit(rMesh, bases[g], unit);
            } else {
                auto [it, inserted] = cell_array_origin.emplace(bases[g], sol_name);
                if (!inserted && it->second != sol_name)
                    log::warn(
                        "CGNS (cgnslib): cell array '{}' is written by both FlowSolution '{}' "
                        "and '{}'; the later one wins.",
                        bases[g], it->second, sol_name);
                it->second = sol_name;
                std::vector<NDArray> blocks;
                std::size_t at = 0;
                if (!cell_rows.empty()) {
                    std::set<std::size_t> touched;
                    detail::cgns_scatter_cells(arr, cell_rows, block_cells, blocks, touched);
                }
                for (std::size_t n : cell_rows.empty() ? block_cells : std::vector<std::size_t>{}) {
                    NDArray b = ncomp == 1 ? NDArray::Uninit(DType::Float64, {n})
                                           : NDArray::Uninit(DType::Float64, {n, ncomp});
                    std::memcpy(b.Data(), arr.As<double>() + at * ncomp,
                                n * ncomp * sizeof(double));
                    blocks.push_back(std::move(b));
                    at += n;
                }
                rMesh.AddCellData(bases[g], std::move(blocks));
                FieldUnit existing;
                if (has_unit && !get_field_unit(rMesh, bases[g], existing))
                    set_field_unit(rMesh, bases[g], unit);
            }
        }
        if (pTarget != nullptr)
            break;
    }
    if (pTarget != nullptr && !found_target)
        cgns_mll_fail("ZoneIterativeData_t/FlowSolutionPointers names '" + *pTarget +
                          "', which no FlowSolution_t in this zone has",
                      rPath);
}

/// The solutions of several zones as `point_data` / `cell_data` of `rMesh`: each array stacked
/// over the zones in block order, a zone without it filled with NaN -- the raw-HDF5 reader's
/// rule (`cgns_add_zone_fields`). `rZones` are per-zone scratch meshes holding that zone's
/// blocks and solution arrays; `rZonePoints` their point counts.
void cgns_mll_add_zone_fields(Mesh& rMesh, const std::vector<Mesh>& rZones,
                              const std::vector<std::size_t>& rZonePoints) {
    std::vector<std::string> point_names, cell_names;
    for (const Mesh& z : rZones) {
        for (const auto& n : z.PointDataNames())
            if (std::find(point_names.begin(), point_names.end(), n) == point_names.end())
                point_names.push_back(n);
        for (const auto& n : z.CellDataNames())
            if (std::find(cell_names.begin(), cell_names.end(), n) == cell_names.end())
                cell_names.push_back(n);
    }
    // A zone's SIDS unit of an array, the first zone that states one.
    for (const Mesh& z : rZones)
        for (const auto& n : z.FieldDataNames()) {
            const std::string prefix = kFieldUnitPrefix;
            if (n.rfind(prefix, 0) == 0 && !rMesh.HasFieldData(n))
                rMesh.AddFieldData(n, z.FieldData(n));
        }
    auto nan_like = [](const NDArray& rTmpl, std::size_t Rows) {
        std::vector<std::size_t> shape = rTmpl.Shape();
        shape[0] = Rows;
        NDArray out = NDArray::Uninit(DType::Float64, shape);
        std::fill(out.As<double>(), out.As<double>() + out.Size(), std::nan(""));
        return out;
    };
    for (const std::string& name : point_names) {
        const NDArray* tmpl = nullptr;
        for (const Mesh& z : rZones)
            if (z.HasPointData(name)) {
                tmpl = &z.PointData(name);
                break;
            }
        std::size_t total = 0;
        for (std::size_t n : rZonePoints)
            total += n;
        const std::size_t cols = tmpl->Shape().size() > 1 ? tmpl->Shape()[1] : 1;
        std::vector<std::size_t> shape = tmpl->Shape();
        shape[0] = total;
        NDArray out = NDArray::Uninit(DType::Float64, shape);
        double* dst = out.As<double>();
        for (std::size_t zi = 0; zi < rZones.size(); ++zi) {
            const std::size_t n = rZonePoints[zi] * cols;
            if (rZones[zi].HasPointData(name))
                std::memcpy(dst, rZones[zi].PointData(name).As<double>(), n * sizeof(double));
            else
                std::fill(dst, dst + n, std::nan(""));
            dst += n;
        }
        rMesh.AddPointData(name, std::move(out));
    }
    for (const std::string& name : cell_names) {
        const NDArray* tmpl = nullptr;
        for (const Mesh& z : rZones)
            if (z.HasCellData(name) && z.NumCellBlocks() > 0) {
                tmpl = &z.CellData(name, 0);
                break;
            }
        std::vector<NDArray> blocks;
        for (const Mesh& z : rZones) {
            for (std::size_t b = 0; b < z.NumCellBlocks(); ++b) {
                if (z.HasCellData(name)) {
                    const NDArray& src = z.CellData(name, b);
                    NDArray copy = NDArray::Uninit(DType::Float64, src.Shape());
                    std::memcpy(copy.Data(), src.Data(), src.Size() * sizeof(double));
                    blocks.push_back(std::move(copy));
                } else {
                    blocks.push_back(nan_like(*tmpl, z.Cells(b).NumCells()));
                }
            }
        }
        rMesh.AddCellData(name, std::move(blocks));
    }
}

/// Read zone `Z`'s element sections into blocks appended to `rMesh`, node ids
/// shifted by `PointOffset` (the points of the zones read before it), in
/// ascending ElementRange order -- the raw-HDF5 reader's rule per zone.
void cgns_mll_read_zone_cells(int fn, int B, int Z, std::int64_t PointOffset,
                              const std::string& rPath, Mesh& rMesh,
                              detail::CgnsRegroupedCells& rRegrouped) {
    // The cells read so far, for the sections split by node count.
    const std::size_t blocks_before = rMesh.NumCellBlocks();
    const auto zone_cells = [&] {
        std::size_t n = 0;
        for (std::size_t b = blocks_before; b < rMesh.NumCellBlocks(); ++b)
            n += rMesh.Cells(b).NumCells();
        return n;
    };
    // --- sections ----------------------------------------------------------
    int nsections = 0;
    if (cg_nsections(fn, B, Z, &nsections) != CG_OK)
        cgns_mll_fail("cg_nsections failed", rPath);

    std::vector<MllSection> secs;
    for (int S = 1; S <= nsections; ++S) {
        MllSection sec;
        sec.mIndex = S;
        char name[33] = {0};
        int nbndry = 0, parent_flag = 0;
        if (cg_section_read(fn, B, Z, S, name, &sec.mType, &sec.mStart, &sec.mEnd, &nbndry,
                            &parent_flag) != CG_OK)
            cgns_mll_fail("cg_section_read failed", rPath);
        sec.mName = name;
        secs.push_back(std::move(sec));
    }
    // Ascending ElementRange, which reproduces a writer's own block order.
    std::sort(secs.begin(), secs.end(),
              [](const MllSection& a, const MllSection& b) { return a.mStart < b.mStart; });

    // NGON_n/NFACE_n are read together: NFACE_n's cells reference face ids that
    // only NGON_n can resolve, so the faces are gathered before any block is emitted.
    std::map<int, MllFaces> ngons;  // by section index
    bool any_nface = false;
    for (const MllSection& sec : secs) {
        if (sec.mType == CGNS_ENUMV(NGON_n))
            ngons.emplace(sec.mIndex, cgns_mll_read_ngon(fn, B, Z, sec, PointOffset, rPath));
        any_nface = any_nface || sec.mType == CGNS_ENUMV(NFACE_n);
    }
    if (any_nface && ngons.empty())
        throw ReadError(detail::format_compat(
            "meshio++: CGNS (cgnslib): '{}' has an NFACE_n section but no NGON_n to resolve "
            "its face ids against",
            rPath));
    // One flat face table across every NGON_n section, indexed by the CGNS
    // element id the NFACE_n entries carry.
    std::map<cgsize_t, std::pair<const MllFaces*, std::size_t> > by_id;
    if (any_nface)
        for (const auto& [index, faces] : ngons)
            for (std::size_t f = 0; f < faces.Count(); ++f)
                by_id.emplace(faces.mFirstId + static_cast<cgsize_t>(f), std::make_pair(&faces, f));

    for (const MllSection& sec : secs) {
        if (sec.mType == CGNS_ENUMV(NGON_n)) {
            if (any_nface)
                continue;
            // Faces with no cells referencing them: a face mesh, not a volume one.
            // Grouped by corner count into `polygon<n>` blocks, as the raw-HDF5
            // reader groups them, so both engines read a face mesh alike.
            const MllFaces& faces = ngons.at(sec.mIndex);
            std::map<std::size_t, std::vector<std::size_t> > by_n;
            for (std::size_t i = 0; i < faces.Count(); ++i)
                by_n[static_cast<std::size_t>(faces.mOffsets[i + 1] - faces.mOffsets[i])].push_back(
                    i);
            const std::size_t section_start = zone_cells();
            for (const auto& [n, members] : by_n) {
                if (by_n.size() > 1)
                    rRegrouped.Add(section_start, faces.Count(), zone_cells(), members);
                std::vector<std::int64_t> flat;
                std::vector<std::int64_t> offsets(1, 0);
                flat.reserve(members.size() * n);
                for (const std::size_t i : members) {
                    flat.insert(
                        flat.end(),
                        faces.mNodes.begin() + static_cast<std::ptrdiff_t>(faces.mOffsets[i]),
                        faces.mNodes.begin() + static_cast<std::ptrdiff_t>(faces.mOffsets[i + 1]));
                    offsets.push_back(static_cast<std::int64_t>(flat.size()));
                }
                rMesh.AddPolygonBlock("polygon" + std::to_string(n), std::move(flat),
                                      std::move(offsets));
            }
            continue;
        }
        if (sec.mType == CGNS_ENUMV(NFACE_n)) {
            const std::size_t ncells = static_cast<std::size_t>(sec.mEnd - sec.mStart + 1);
            cgsize_t data_size = 0;
            if (cg_ElementDataSize(fn, B, Z, sec.mIndex, &data_size) != CG_OK)
                cgns_mll_fail("cg_ElementDataSize failed for NFACE_n '" + sec.mName + "'", rPath);
            std::vector<cgsize_t> elems(static_cast<std::size_t>(data_size));
            std::vector<cgsize_t> offsets(ncells + 1, 0);
            if (cg_poly_elements_read(fn, B, Z, sec.mIndex, elems.data(), offsets.data(),
                                      nullptr) != CG_OK)
                cgns_mll_fail("cg_poly_elements_read failed for NFACE_n '" + sec.mName + "'",
                              rPath);
            cgns_mll_check_offsets(offsets, data_size, 1, sec.mName, rPath);

            // Stage every cell's faces as one CSR triple (rings reversed in
            // place for a negative id), then group by unique node count into
            // polyhedron<N>, the convention the OpenFOAM and EnSight readers
            // already use.
            std::vector<std::int64_t> flat, rows{0}, cell_faces{0};
            rows.reserve(static_cast<std::size_t>(data_size) + 1);
            cell_faces.reserve(ncells + 1);
            for (std::size_t c = 0; c < ncells; ++c) {
                for (cgsize_t i = offsets[c]; i < offsets[c + 1]; ++i) {
                    const cgsize_t signed_id = elems[static_cast<std::size_t>(i)];
                    const cgsize_t id = signed_id < 0 ? -signed_id : signed_id;
                    auto it = by_id.find(id);
                    if (it == by_id.end())
                        throw ReadError(detail::format_compat(
                            "meshio++: CGNS (cgnslib): NFACE_n section '{}' references face id "
                            "{}, which no NGON_n section defines",
                            sec.mName, static_cast<long long>(id)));
                    const MllFaces& faces = *it->second.first;
                    const std::size_t f = it->second.second;
                    const auto first = flat.size();
                    flat.insert(flat.end(), faces.mNodes.begin() + faces.mOffsets[f],
                                faces.mNodes.begin() + faces.mOffsets[f + 1]);
                    // A negative id means "this face, traversed the other way"
                    // -- CGNS's way of orienting a shared face outward from
                    // each of the two cells that use it.
                    if (signed_id < 0)
                        std::reverse(flat.begin() + static_cast<std::ptrdiff_t>(first), flat.end());
                    rows.push_back(static_cast<std::int64_t>(flat.size()));
                }
                cell_faces.push_back(static_cast<std::int64_t>(rows.size() - 1));
            }
            const std::size_t section_start = zone_cells();
            for (auto& g : detail::group_polyhedra_by_node_count(std::move(flat), std::move(rows),
                                                                 std::move(cell_faces))) {
                if (g.mCells.size() != ncells)
                    rRegrouped.Add(section_start, ncells, zone_cells(), g.mCells);
                rMesh.AddPolyhedronBlock("polyhedron" + std::to_string(g.mNodeCount),
                                         std::move(g.mFlat), std::move(g.mRowOffsets),
                                         std::move(g.mFaceOffsets));
            }
            continue;
        }
        if (sec.mType == CGNS_ENUMV(MIXED))
            throw ReadError(detail::format_compat(
                "meshio++: CGNS (cgnslib): element section '{}' has ElementType MIXED (20); "
                "MIXED sections are not supported.",
                sec.mName));
        const std::string meshio = cgns_mll_meshio_name(sec.mType);
        if (meshio.empty())
            throw ReadError(detail::format_compat(
                "meshio++: CGNS (cgnslib): element section '{}' has ElementType {}, whose node "
                "ordering meshio++ has not verified (the cubic/quartic Lagrange family); "
                "refusing to guess.",
                sec.mName, static_cast<int>(sec.mType)));
        cgns_mll_read_fixed(fn, B, Z, sec, meshio, PointOffset, rPath, rMesh);
    }
}

/// Zone `Z`'s GridCoordinates as a Float64 `(npoints, dim)` array, `dim` the
/// zone's own coordinate count clamped to [2, 3].
NDArray cgns_mll_read_coords(int fn, int B, int Z, std::size_t NumPoints,
                             const std::string& rPath) {
    int ncoords = 0;
    if (cg_ncoords(fn, B, Z, &ncoords) != CG_OK)
        cgns_mll_fail("cg_ncoords failed", rPath);
    const std::size_t dim = static_cast<std::size_t>(std::max(2, std::min(3, ncoords)));
    NDArray points = NDArray::Uninit(DType::Float64, {NumPoints, dim});
    double* dst = points.As<double>();
    std::vector<double> buf(NumPoints);
    const cgsize_t rmin = 1;
    const cgsize_t rmax = static_cast<cgsize_t>(NumPoints);
    static const char* kNames[3] = {"CoordinateX", "CoordinateY", "CoordinateZ"};
    for (std::size_t d = 0; d < dim; ++d) {
        if (cg_coord_read(fn, B, Z, kNames[d], CGNS_ENUMV(RealDouble), &rmin, &rmax, buf.data()) !=
            CG_OK)
            cgns_mll_fail(std::string("cg_coord_read failed for ") + kNames[d], rPath);
        for (std::size_t i = 0; i < NumPoints; ++i)
            dst[i * dim + d] = buf[i];
    }
    return points;
}

/// The zone indices of base `B`, Unstructured or not, ordered by zone name: the
/// order the raw-HDF5 reader walks them in (HDF5's name index), so a file reads
/// to the same block order with and without cgnslib.
std::vector<std::pair<std::string, int> > cgns_mll_zones_by_name(int fn, int B,
                                                                 const std::string& rPath) {
    int nzones = 0;
    if (cg_nzones(fn, B, &nzones) != CG_OK || nzones < 1)
        cgns_mll_fail("no Zone_t found", rPath);
    std::vector<std::pair<std::string, int> > zones;
    for (int Z = 1; Z <= nzones; ++Z) {
        char zone_name[33] = {0};
        cgsize_t zsize[9] = {0};
        if (cg_zone_read(fn, B, Z, zone_name, zsize) != CG_OK)
            cgns_mll_fail("cg_zone_read failed", rPath);
        zones.emplace_back(zone_name, Z);
    }
    std::sort(zones.begin(), zones.end());
    return zones;
}

/// Whether the base has boundary conditions or families, which this reader does not map.
bool cgns_mll_has_regions(int fn, int B, const std::vector<std::pair<std::string, int> >& rZones) {
    int count = 0;
    if (cg_nfamilies(fn, B, &count) == CG_OK && count > 0)
        return true;
    return std::any_of(rZones.begin(), rZones.end(), [&](const auto& rZone) {
        int nbocos = 0;
        return cg_nbocos(fn, B, rZone.second, &nbocos) == CG_OK && nbocos > 0;
    });
}

}  // namespace

Mesh read_cgns_mll(const std::string& rPath) {
    return read_cgns_mll(rPath, ReadOptions{});
}

Mesh read_cgns_mll(const std::string& rPath, const ReadOptions& rOptions) {
    detail::LibraryLock lock;
    CgnsFile file(rPath);
    const int fn = file.Fn();

    int nbases = 0;
    if (cg_nbases(fn, &nbases) != CG_OK || nbases < 1)
        cgns_mll_fail("no CGNSBase_t found", rPath);
    if (nbases > 1)
        log::warn("CGNS (cgnslib): '{}' has {} bases; reading the first only", rPath, nbases);
    const int B = 1;

    char base_name[33] = {0};
    int cell_dim = 0, phys_dim = 0;
    if (cg_base_read(fn, B, base_name, &cell_dim, &phys_dim) != CG_OK)
        cgns_mll_fail("cg_base_read failed", rPath);

    // Every zone, concatenated as the raw-HDF5 reader does (roadmap 2.3.1.1):
    // points stacked zone after zone, each zone's node ids shifted by the
    // points before it, blocks zone-major and ElementRange-ordered within.
    const std::vector<std::pair<std::string, int> > zones = cgns_mll_zones_by_name(fn, B, rPath);
    const std::size_t nzones = zones.size();
    if (cgns_mll_has_regions(fn, B, zones))
        log::warn(
            "CGNS (cgnslib): the boundary conditions and families of '{}' are not read "
            "(rewrite it as HDF5, e.g. with cgnsconvert -h, to have them as regions)",
            rPath);

    Mesh mesh;
    std::vector<NDArray> point_chunks;
    std::vector<Mesh> zone_meshes;
    std::vector<std::size_t> zone_point_counts;
    std::int64_t point_offset = 0;
    std::size_t npoints = 0;
    detail::CgnsRegroupedCells regrouped;  // the only zone's
    for (const auto& [zone_name, Z] : zones) {
        CGNS_ENUMT(ZoneType_t) ztype = CGNS_ENUMV(ZoneTypeNull);
        if (cg_zone_type(fn, B, Z, &ztype) != CG_OK)
            cgns_mll_fail("cg_zone_type failed", rPath);
        if (ztype != CGNS_ENUMV(Unstructured))
            throw ReadError(detail::format_compat(
                "meshio++: CGNS (cgnslib): '{}' zone '{}' is Structured; meshio++ reads "
                "unstructured zones only",
                rPath, zone_name));

        char name[33] = {0};
        cgsize_t zsize[9] = {0};
        if (cg_zone_read(fn, B, Z, name, zsize) != CG_OK)
            cgns_mll_fail("cg_zone_read failed", rPath);
        const std::size_t zone_points = static_cast<std::size_t>(zsize[0]);

        point_chunks.push_back(cgns_mll_read_coords(fn, B, Z, zone_points, rPath));
        regrouped = {};
        cgns_mll_read_zone_cells(fn, B, Z, point_offset, rPath, mesh, regrouped);

        // Across zones every zone's FlowSolution_t is read into a scratch mesh of just
        // that zone and the arrays are stacked afterwards (NaN where a zone lacks one).
        if (nzones > 1) {
            Mesh scratch;
            regrouped = {};
            cgns_mll_read_zone_cells(fn, B, Z, 0, rPath, scratch, regrouped);
            cgns_mll_read_solutions(fn, B, Z, zone_points, scratch, regrouped, rPath, nullptr);
            zone_meshes.push_back(std::move(scratch));
            zone_point_counts.push_back(zone_points);
        }
        point_offset += static_cast<std::int64_t>(zone_points);
        npoints += zone_points;
    }

    // Zones may differ in coordinate count; the widest wins and the others pad
    // with zeros.
    if (point_chunks.size() == 1) {
        mesh.AssignPoints(std::move(point_chunks.front()));
    } else {
        mesh.AssignPoints(detail::stack_padded_rows(point_chunks, 2));
    }

    // --- FlowSolution_t ----------------------------------------------------
    //
    // CGNS has no component concept, so a k-component meshio++ array is stored
    // as k siblings suffixed `_0.._k-1` and rejoined here from a CONTIGUOUS
    // run starting at 0 -- exactly the convention cgns.cpp writes and
    // documents. Anything else (a lone `foo_7`, a gap) stays a scalar under its
    // literal name; guessing would invent components.
    //
    // With BaseIterativeData_t/ZoneIterativeData_t present, only the ONE
    // FlowSolution_t the resolved step's FlowSolutionPointers names is read;
    // without it, every FlowSolution_t is read, as before.
    if (nzones == 1) {
        const int Z = zones.front().second;
        const CgnsMllIterativeData iter = cgns_mll_read_iterative_data(fn, B, Z);
        if (!iter.mFlowSolutionPointers.empty()) {
            const std::size_t step = rOptions.ResolveTimeStep(iter.mFlowSolutionPointers.size());
            const std::string target = iter.mFlowSolutionPointers[step];
            cgns_mll_read_solutions(fn, B, Z, npoints, mesh, regrouped, rPath, &target);
        } else {
            cgns_mll_read_solutions(fn, B, Z, npoints, mesh, regrouped, rPath, nullptr);
        }
    }

    if (nzones > 1)
        cgns_mll_add_zone_fields(mesh, zone_meshes, zone_point_counts);

    // DimensionalUnits_t: a zone's overrides the base's, and with several
    // zones the last one that names a unit wins, as in the raw reader.
    double length_unit = -1.0;
    if (cg_goto(fn, B, "end") == CG_OK)
        length_unit = cgns_mll_length_unit();
    for (const auto& zone : zones) {
        if (cg_goto(fn, B, "Zone_t", zone.second, "end") != CG_OK)
            continue;
        const double zone_unit = cgns_mll_length_unit();
        if (zone_unit > 0.0)
            length_unit = zone_unit;
    }
    if (length_unit > 0.0)
        detail::set_mesh_length_unit(mesh, length_unit);

    return mesh;
}

MeshMetadata read_cgns_mll_metadata(const std::string& rPath, const ReadOptions& /*rOptions*/) {
    detail::LibraryLock lock;
    CgnsFile file(rPath);
    const int fn = file.Fn();

    int nbases = 0;
    if (cg_nbases(fn, &nbases) != CG_OK || nbases < 1)
        cgns_mll_fail("no CGNSBase_t found", rPath);
    const int B = 1;

    // Every zone, summed as the raw-HDF5 metadata reader sums them.
    const std::vector<std::pair<std::string, int> > zones = cgns_mll_zones_by_name(fn, B, rPath);

    MeshMetadata meta;
    meta.mFormat = "cgns";
    for (const auto& zone : zones) {
        const int Z = zone.second;
        char zone_name[33] = {0};
        cgsize_t zsize[9] = {0};
        if (cg_zone_read(fn, B, Z, zone_name, zsize) != CG_OK)
            cgns_mll_fail("cg_zone_read failed", rPath);
        meta.mNumPoints += static_cast<std::size_t>(zsize[0]);

        int nsections = 0;
        if (cg_nsections(fn, B, Z, &nsections) == CG_OK) {
            for (int S = 1; S <= nsections; ++S) {
                char name[33] = {0};
                CGNS_ENUMT(ElementType_t) type = CGNS_ENUMV(ElementTypeNull);
                cgsize_t start = 0, end = 0;
                int nbndry = 0, parent_flag = 0;
                if (cg_section_read(fn, B, Z, S, name, &type, &start, &end, &nbndry,
                                    &parent_flag) != CG_OK)
                    continue;
                if (end < start)
                    continue;
                CellBlockInfo block;
                block.mNumCells = static_cast<std::size_t>(end - start + 1);
                if (type == CGNS_ENUMV(NGON_n)) {
                    block.mType = "polygon";
                    block.mRagged = true;
                } else if (type == CGNS_ENUMV(NFACE_n)) {
                    block.mType = "polyhedron";
                    block.mRagged = true;
                } else if (type == CGNS_ENUMV(MIXED)) {
                    continue;  // structurally unsupported; the full reader names it
                } else {
                    const std::string meshio = cgns_mll_meshio_name(type);
                    if (meshio.empty())
                        continue;
                    block.mType = meshio;
                    int npc = 0;
                    cg_npe(type, &npc);
                    block.mNodesPerCell = npc > 0 ? static_cast<std::size_t>(npc) : 0;
                }
                meta.mCellBlocks.push_back(std::move(block));
            }
        }
    }

    const CgnsMllIterativeData iter = cgns_mll_read_iterative_data(fn, B, zones.front().second);
    meta.mTimeValues = iter.mTimeValues;

    return meta;
}

#endif  // MESHIOPLUSPLUS_HAS_CGNSLIB

}  // namespace meshioplusplus

#endif  // MESHIOPLUSPLUS_HAS_HDF5
