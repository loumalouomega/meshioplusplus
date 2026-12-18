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
#include <numbers>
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

namespace fs = std::filesystem;

namespace meshioplusplus {

namespace detail::op2_detail {

// --- results -------------------------------------------------------------------------

bool op2_starts(const std::string& rName, std::initializer_list<std::string_view> Prefixes) {
    for (const std::string_view p : Prefixes)
        if (rName.compare(0, p.size(), p) == 0)
            return true;
    return false;
}

const char* op2_nodal_name(std::int64_t TableCode) {
    switch (TableCode) {
        case 1:
            return "DISPLACEMENT";
        case 7:
            return "EIGENVECTOR";
        case 10:
            return "VELOCITY";
        case 11:
            return "ACCELERATION";
        case 3:
            return "SPC_FORCE";
        case 39:
            return "MPC_FORCE";
        case 2:
            return "APPLIED_LOAD";
        default:
            return nullptr;
    }
}

std::string op2_element_type_name(std::int64_t Type) {
    static const std::map<std::int64_t, const char*> names = {{1, "CROD"},
                                                              {2, "CBEAM"},
                                                              {3, "CTUBE"},
                                                              {4, "CSHEAR"},
                                                              {10, "CONROD"},
                                                              {11, "CELAS1"},
                                                              {12, "CELAS2"},
                                                              {13, "CELAS3"},
                                                              {14, "CELAS4"},
                                                              {20, "CDAMP1"},
                                                              {21, "CDAMP2"},
                                                              {22, "CDAMP3"},
                                                              {23, "CDAMP4"},
                                                              {24, "CVISC"},
                                                              {38, "CGAP"},
                                                              {53, "CTRIAX6"},
                                                              {69, "CBEND"},
                                                              {33, "CQUAD4"},
                                                              {34, "CBAR"},
                                                              {39, "CTETRA"},
                                                              {64, "CQUAD8"},
                                                              {67, "CHEXA"},
                                                              {68, "CPENTA"},
                                                              {70, "CTRIAR"},
                                                              {74, "CTRIA3"},
                                                              {75, "CTRIA6"},
                                                              {82, "CQUADR"},
                                                              {95, "CQUAD4 composite"},
                                                              {96, "CQUAD8 composite"},
                                                              {97, "CTRIA3 composite"},
                                                              {98, "CTRIA6 composite"},
                                                              {100, "CBAR stations"},
                                                              {102, "CBUSH"},
                                                              {107, "CHBDYE"},
                                                              {108, "CHBDYG"},
                                                              {109, "CHBDYP"},
                                                              {110, "CONV"},
                                                              {126, "CFAST"},
                                                              {227, "CTRIAR"},
                                                              {228, "CQUADR"},
                                                              {232, "CQUADR composite"},
                                                              {233, "CTRIAR composite"},
                                                              {280, "CBEAR"},
                                                              {300, "CHEXA"},
                                                              {301, "CPENTA"},
                                                              {302, "CTETRA"},
                                                              {303, "CPYRAM"},
                                                              {144, "CQUAD4 corner"},
                                                              {255, "CPYRAM"}};
    const auto it = names.find(Type);
    return it != names.end() ? it->second : "type " + std::to_string(Type);
}

// One value of an element entry: its word (within the entry, or within a node
// block), the word of its imaginary part in a complex table (kOp2Npos: real),
// and its member name.

// How an element table's entries hold their values.

// What an element table holds: stresses or strains (OES, OSTR), forces (OEF),
// heat fluxes (a heat-transfer OEF) or energies (ONRGY, OEKE).

// Real members `rNames` at words First, First + 1 ...
Op2Layout op2_real(const std::vector<std::string>& rNames, std::size_t First) {
    Op2Layout out;
    for (std::size_t k = 0; k < rNames.size(); ++k)
        out.push_back({First + k, kOp2Npos, rNames[k]});
    return out;
}

// Complex members, all real parts from First, then all imaginary parts.
Op2Layout op2_block(const std::vector<std::string>& rNames, std::size_t First) {
    Op2Layout out;
    for (std::size_t k = 0; k < rNames.size(); ++k)
        out.push_back({First + k, First + rNames.size() + k, rNames[k]});
    return out;
}

// Complex members as (real, imaginary) pairs from First.
Op2Layout op2_pairs(const std::vector<std::string>& rNames, std::size_t First) {
    Op2Layout out;
    for (std::size_t k = 0; k < rNames.size(); ++k)
        out.push_back({First + 2 * k, First + 2 * k + 1, rNames[k]});
    return out;
}

Op2Layout op2_join(Op2Layout A, const Op2Layout& rB) {
    A.insert(A.end(), rB.begin(), rB.end());
    return A;
}

// The node blocks (the centre, then the corners) of a plate type that reports its
// corners and of a solid type; 0 for any other type.
std::int64_t op2_corner_nodes(std::int64_t Type) {
    switch (Type) {
        case 64:
        case 82:
        case 144:
            return 5;
        case 70:
        case 75:
            return 4;
        default:
            return 0;
    }
}

std::int64_t op2_solid_nodes(std::int64_t Type) {
    switch (Type) {
        case 39:
            return 5;
        case 67:
            return 9;
        case 68:
            return 7;
        case 255:
            return 6;
        default:
            return 0;
    }
}

std::optional<Op2ElementLayout> op2_element_layout(Op2Family Family, std::int64_t Type,
                                                   std::int64_t NumWide, std::int64_t SCode,
                                                   bool Complex, bool Random) {
    static const char* plate[16] = {"FD1",    "X1",     "Y1",     "TXY1", "ANGLE1", "MAJOR1",
                                    "MINOR1", nullptr,  "FD2",    "X2",   "Y2",     "TXY2",
                                    "ANGLE2", "MAJOR2", "MINOR2", nullptr};
    static const char* bar[15] = {"X1A", "X2A", "X3A", "X4A", "AX",   "MAXA", "MINA", "MST",
                                  "X1B", "X2B", "X3B", "X4B", "MAXB", "MINB", "MSC"};
    static const std::pair<std::size_t, const char*> solid[] = {
        {1, "X"},     {2, "TXY"},  {3, "PRINCIPAL_A"}, {7, "PRESSURE"},
        {8, nullptr}, {9, "Y"},    {10, "TYZ"},        {11, "PRINCIPAL_B"},
        {15, "Z"},    {16, "TZX"}, {17, "PRINCIPAL_C"}};
    const std::string vm = (SCode & 1) ? "VON_MISES" : "MAX_SHEAR";
    const auto is = [&](std::initializer_list<std::int64_t> Types) {
        return std::find(Types.begin(), Types.end(), Type) != Types.end();
    };
    Op2ElementLayout out;
    const auto rows = [&](Op2Layout Members) {
        out.mMembers = std::move(Members);
        return out;
    };
    const auto blocks = [&](Op2Layout Members, std::size_t First, std::size_t Block,
                            std::size_t Count) {
        out.mKind = Op2Values::Blocks;
        out.mFirst = First;
        out.mBlock = Block;
        out.mBlocks = Count;
        out.mMembers = std::move(Members);
        return out;
    };
    const std::int64_t cn = op2_corner_nodes(Type), sn = op2_solid_nodes(Type);
    const std::vector<std::string> shell_force = {"MX",  "MY",   "MXY", "BMX",
                                                  "BMY", "BMXY", "TX",  "TY"};
    const std::vector<std::string> bush = {"FX", "FY", "FZ", "MX", "MY", "MZ"};

    if (Family == Op2Family::Energy) {
        if (!Complex && NumWide == 4)
            return rows(op2_real({"ENERGY", "PCT", "DEN"}, 1));
        if (Complex && NumWide == 5)
            return rows(op2_join({{1, 2, "ENERGY"}}, op2_real({"PCT", "DEN"}, 3)));
        return std::nullopt;
    }

    if (Family == Op2Family::Flux) {
        const std::vector<std::string> flux = {"XGRAD", "YGRAD", "ZGRAD",
                                               "XFLUX", "YFLUX", "ZFLUX"};
        if (is({1, 2, 3, 10, 34, 69, 33, 53, 64, 74, 75}) && NumWide == 9)
            return rows(op2_real(flux, 3));
        if (is({39, 67, 68}) && NumWide == 10)
            return rows(op2_real(flux, 3));
        if (is({107, 108, 109}) && NumWide == 8)
            return rows(op2_real({"FAPPLIED", "FREECONV", "FORCECONV", "FRAD", "FTOTAL"}, 3));
        if (Type == 110 && NumWide == 4)
            return rows({{1, kOp2Npos, "FREECONV"}, {3, kOp2Npos, "FREECONVK"}});
        return std::nullopt;
    }

    if (Family == Op2Family::Force) {
        // Random force tables use the real layouts.
        const auto real_or_complex = [&](const std::vector<std::string>& rNames,
                                         std::int64_t RealWide) -> std::optional<Op2ElementLayout> {
            if (!Complex && NumWide == RealWide)
                return rows(op2_real(rNames, 1));
            if (Complex && NumWide == 1 + 2 * static_cast<std::int64_t>(rNames.size()))
                return rows(op2_block(rNames, 1));
            return std::nullopt;
        };
        if (is({1, 3, 10, 24}))
            return real_or_complex({"AF", "TRQ"}, 3);
        if (is({11, 12, 13, 14, 20, 21, 22, 23}))
            return real_or_complex({"F"}, 2);
        if (Type == 34)
            return real_or_complex({"BM1A", "BM2A", "BM1B", "BM2B", "TS1", "TS2", "AF", "TRQ"}, 9);
        if (Type == 100 && !Complex && NumWide == 8) {
            out.mKind = Op2Values::Station;
            return rows(op2_real({"SD", "BM1", "BM2", "TS1", "TS2", "AF", "TRQ"}, 1));
        }
        if (Type == 4) {
            const std::vector<std::string> forces = {"F41", "F21", "F12", "F32",
                                                     "F23", "F43", "F34", "F14"};
            const std::vector<std::string> kicks = {"KF1", "S12", "KF2", "S23",
                                                    "KF3", "S34", "KF4", "S41"};
            if (!Complex && NumWide == 17)
                return rows(op2_join(op2_real(forces, 1), op2_real(kicks, 9)));
            // The forces' real then imaginary parts, then the kick forces' and
            // shear flows' (pyNastran pairs words 1-16 with 17-32 instead).
            if (Complex && NumWide == 33)
                return rows(op2_join(op2_block(forces, 1), op2_block(kicks, 17)));
            return std::nullopt;
        }
        if (is({33, 74, 227, 228}))
            return real_or_complex(shell_force, 9);
        if (is({102, 126, 280}))
            return real_or_complex(bush, 7);
        if (Type == 38 && !Complex && NumWide == 9)
            return rows(op2_real({"FX", "SFY", "SFZ", "U", "V", "W", "SV", "SW"}, 1));
        if (Type == 2) {
            const std::vector<std::string> beam = {"BM1", "BM2",  "TS1", "TS2",
                                                   "AF",  "TTRQ", "WTRQ"};
            out.mStations = true;
            if (!Complex && NumWide == 100)
                return blocks(op2_join({{1, kOp2Npos, "SD"}}, op2_real(beam, 2)), 1, 9, 11);
            if (Complex && NumWide == 177)
                return blocks(op2_join({{1, kOp2Npos, "SD"}}, op2_block(beam, 2)), 1, 16, 11);
            return std::nullopt;
        }
        if (cn && !Complex && NumWide == 2 + 9 * cn)
            return blocks(op2_real(shell_force, 1), 2, 9, static_cast<std::size_t>(cn));
        if (cn && Complex && NumWide == 2 + 17 * cn)
            return blocks(op2_block(shell_force, 1), 2, 17, static_cast<std::size_t>(cn));
        return std::nullopt;
    }

    // Stresses and strains.
    const Op2Layout plate_c =
        op2_join(op2_join({{1, kOp2Npos, "FD1"}}, op2_pairs({"X1", "Y1", "TXY1"}, 2)),
                 op2_join({{8, kOp2Npos, "FD2"}}, op2_pairs({"X2", "Y2", "TXY2"}, 9)));
    const Op2Layout plate_cvm =
        op2_join(op2_join(op2_join({{1, kOp2Npos, "FD1"}}, op2_pairs({"X1", "Y1", "TXY1"}, 2)),
                          {{8, kOp2Npos, "VON_MISES1"}, {9, kOp2Npos, "FD2"}}),
                 op2_join(op2_pairs({"X2", "Y2", "TXY2"}, 10), {{16, kOp2Npos, "VON_MISES2"}}));
    const std::vector<std::string> tensor = {"X", "Y", "Z", "TXY", "TYZ", "TZX"};
    const std::vector<std::string> ply = {"X1", "Y1", "T1", "L1", "L2"};
    const std::vector<std::string> bush_stress = {"TX", "TY", "TZ", "RX", "RY", "RZ"};
    if (Random) {
        // Magnitudes only (PSD, RMS ...): pyNastran's random layouts.
        const std::vector<std::string> rp = {"FD1", "X1", "Y1", "TXY1", "FD2", "X2", "Y2", "TXY2"};
        const std::vector<std::string> rpvm = {"FD1", "X1", "Y1", "TXY1", "VON_MISES1",
                                               "FD2", "X2", "Y2", "TXY2", "VON_MISES2"};
        if (is({1, 10}) && NumWide == 3)
            return rows(op2_real({"A", "T"}, 1));
        if (Type == 3 && NumWide == 3)
            return rows(op2_real({"AS", "TS"}, 1));
        if (Type == 4 && NumWide == 3)
            return rows(op2_real({"TMAX", "TAVG"}, 1));
        if (Type == 34 && NumWide == 10)
            return rows(
                op2_real({"X1A", "X2A", "X3A", "X4A", "AX", "X1B", "X2B", "X3B", "X4B"}, 1));
        if (Type == 2 && NumWide == 67) {
            out.mStations = true;
            return blocks(op2_real({"SD", "XC", "XD", "XE", "XF"}, 1), 1, 6, 11);
        }
        if (is({33, 74, 227, 228}) && NumWide == 9)
            return rows(op2_real(rp, 1));
        if (is({33, 74, 227, 228}) && NumWide == 11)
            return rows(op2_real(rpvm, 1));
        if (cn && NumWide == 2 + 9 * cn)
            return blocks(op2_real(rp, 1), 2, 9, static_cast<std::size_t>(cn));
        if (cn && NumWide == 2 + 11 * cn)
            return blocks(op2_real(rpvm, 1), 2, 11, static_cast<std::size_t>(cn));
        if (sn && NumWide == 4 + 7 * sn)
            return blocks(op2_real(tensor, 1), 4, 7, static_cast<std::size_t>(sn));
        if (sn && NumWide == 4 + 8 * sn)
            return blocks(op2_join(op2_real(tensor, 1), {{7, kOp2Npos, "VON_MISES"}}), 4, 8,
                          static_cast<std::size_t>(sn));
        if (is({95, 96, 97, 98, 232, 233}) && (NumWide == 7 || NumWide == 8)) {
            out.mKind = Op2Values::Ply;
            Op2Layout m = op2_real(ply, 2);
            if (NumWide == 8)
                m.push_back({7, kOp2Npos, "VON_MISES"});
            return rows(std::move(m));
        }
        if (Type == 102 && NumWide == 7)
            return rows(op2_real(bush_stress, 1));
        return std::nullopt;
    }
    if (Complex) {
        if (is({1, 10}) && NumWide == 5)
            return rows(op2_pairs({"A", "T"}, 1));
        if (Type == 3 && NumWide == 5)
            return rows(op2_pairs({"AS", "TS"}, 1));
        if (is({11, 12, 13, 14}) && NumWide == 3)
            return rows({{1, 2, "S"}});
        if (Type == 4 && NumWide == 5)
            return rows(op2_pairs({"TMAX", "TAVG"}, 1));
        if (Type == 34 && NumWide == 19)
            return rows(op2_join(op2_block({"X1A", "X2A", "X3A", "X4A", "AX"}, 1),
                                 op2_block({"X1B", "X2B", "X3B", "X4B"}, 11)));
        if (Type == 2 && NumWide == 111) {
            out.mStations = true;
            return blocks(op2_join({{1, kOp2Npos, "SD"}}, op2_block({"XC", "XD", "XE", "XF"}, 2)),
                          1, 10, 11);
        }
        if (is({33, 74, 227, 228}) && NumWide == 15)
            return rows(plate_c);
        if (is({33, 74, 227, 228}) && NumWide == 17)
            return rows(plate_cvm);
        if (cn && NumWide == 2 + 15 * cn)
            return blocks(plate_c, 2, 15, static_cast<std::size_t>(cn));
        if (cn && NumWide == 2 + 17 * cn)
            return blocks(plate_cvm, 2, 17, static_cast<std::size_t>(cn));
        if (sn && NumWide == 4 + 13 * sn)
            return blocks(op2_block(tensor, 1), 4, 13, static_cast<std::size_t>(sn));
        if (sn && NumWide == 4 + 14 * sn)
            return blocks(op2_join(op2_block(tensor, 1), {{13, kOp2Npos, "VON_MISES"}}), 4, 14,
                          static_cast<std::size_t>(sn));
        if (is({95, 96, 97, 98, 232, 233}) && (NumWide == 12 || NumWide == 13)) {
            out.mKind = Op2Values::Ply;
            Op2Layout m = op2_block(ply, 2);
            if (NumWide == 13)
                m.push_back({12, kOp2Npos, "VON_MISES"});
            return rows(std::move(m));
        }
        if (Type == 102 && NumWide == 13)
            return rows(op2_block(bush_stress, 1));
        return std::nullopt;
    }
    if ((Type == 1 || Type == 10) && NumWide == 5)
        return rows(op2_real({"A", "MSA", "T", "MST"}, 1));
    if (Type == 3 && NumWide == 5)
        return rows(op2_real({"AS", "MSA", "TS", "MST"}, 1));
    if (Type == 4 && NumWide == 4)
        return rows(op2_real({"TMAX", "TAVG", "MS"}, 1));
    if (is({11, 12, 13, 14}) && NumWide == 2)
        return rows(op2_real({"S"}, 1));
    if (Type == 102 && NumWide == 7)
        return rows(op2_real(bush_stress, 1));
    if (Type == 34 && NumWide == 16) {
        for (std::size_t k = 0; k < 15; ++k)
            out.mMembers.push_back({1 + k, kOp2Npos, bar[k]});
        return out;
    }
    // CBAR stations (100): sd, the four fibres, axial, max, min, margin.
    if (Type == 100 && NumWide == 10) {
        out.mKind = Op2Values::Station;
        return rows(op2_real({"SD", "XC", "XD", "XE", "XF", "AX", "MAX", "MIN", "MS"}, 1));
    }
    // Composite shells (QUAD4, QUAD8, TRIA3, TRIA6; NX QUADR, TRIAR): one entry
    // per ply, the MSC HDF5 names.
    if (is({95, 96, 97, 98, 232, 233}) && NumWide == 11) {
        out.mKind = Op2Values::Ply;
        return rows(op2_real({"X1", "Y1", "T1", "L1", "L2", "ANGLE", "MAJOR", "MINOR", vm}, 2));
    }
    // CBEAM (2): 11 stations of grid, sd, the four fibres, max, min and margins.
    if (Type == 2 && NumWide == 111) {
        out.mStations = true;
        return blocks(op2_real({"SD", "XC", "XD", "XE", "XF", "MAX", "MIN", "MST", "MSC"}, 1), 1,
                      10, 11);
    }
    Op2Layout shell;
    for (std::size_t k = 0; k < 16; ++k)
        shell.push_back(
            {1 + k, kOp2Npos, plate[k] ? std::string(plate[k]) : vm + std::to_string(1 + k / 8)});
    if (is({33, 74}) && NumWide == 17)
        return rows(shell);
    if (cn && NumWide == 2 + 17 * cn)
        return blocks(shell, 2, 17, static_cast<std::size_t>(cn));
    if (sn && NumWide == 4 + 21 * sn) {
        const std::string octa = (SCode & 1) ? "VON_MISES" : "OCT_SHEAR";
        Op2Layout m;
        for (const auto& [word, name] : solid)
            m.push_back({word, kOp2Npos, name ? std::string(name) : octa});
        return blocks(std::move(m), 4, 21, static_cast<std::size_t>(sn));
    }
    // NX's newer solids (CHEXA 300, CPENTA 301, CTETRA 302, CPYRAM 303): the
    // corners only, no centre.
    const std::int64_t nx = Type == 300   ? 8
                            : Type == 301 ? 6
                            : Type == 302 ? 4
                            : Type == 303 ? 5
                                          : 0;
    if (nx && NumWide == 3 + 8 * nx) {
        out.mCentre = false;
        return blocks(op2_join(op2_real(tensor, 1), {{7, kOp2Npos, "VON_MISES"}}), 3, 8,
                      static_cast<std::size_t>(nx));
    }
    return std::nullopt;
}

// A complex value's real and imaginary parts from its two words: themselves,
// or a magnitude and a phase in degrees.
std::pair<double, double> op2_complex(double A, double B, bool MagPhase) {
    if (!MagPhase)
        return {A, B};
    constexpr double degree = std::numbers::pi / 180.0;
    return {A * std::cos(B * degree), A * std::sin(B * degree)};
}

double op2_time_of(std::int64_t Analysis, double W5, double W6) {
    switch (Analysis) {
        case 5:
        case 6:
        case 10:
        case 12:
            return W5;
        case 2:
        case 8:
        case 9:
            return W6;
        default:
            return 0.0;
    }
}

struct Op2Step {
    std::int64_t mSubcase, mAnalysis, mMode;
    double mTime;
    std::int64_t mW5;    // its word 5 (a SORT2 row's first word): the key of its rows
    double mEigi = 0.0;  // a complex mode's imaginary eigenvalue
};

struct Op2Block {
    std::size_t mStep = 0;
    bool mNodal = false;
    bool mBasic = false;  // BOUG*: already in the basic system
    std::string mBase;    // nodal: point data name; element: STRESS/STRAIN
    Op2ElementLayout mLayout;
    std::size_t mNumWide = 8;
    bool mGridForce = false;  // OGPFB: grid point forces
    const Op2Record* mRecord = nullptr;
    bool mComplex = false;   // real and imaginary parts (format 2) ...
    bool mMagPhase = false;  // ... or magnitude and phase in degrees (format 3)
    std::string mSuffix;     // a random table's: _PSD, _ATO, _RMS, _NO, _CRM
    // SORT2: one entity's rows over every step, each led by the step's word 5;
    // the entity's id * 10 + device, as the file writes it.
    bool mSort2 = false;
    std::int64_t mSubcase = 0, mAnalysis = 0;
    std::string mEntity;
};

}  // namespace detail::op2_detail

using namespace detail::op2_detail;

namespace {

const detail::FileSource& op2_nonempty(const detail::FileSource& rSource,
                                       const std::string& rPath) {
    if (rSource.Size() == 0)
        op2_fail("'" + rPath + "' is empty");
    return rSource;
}

// The whole file: its tables, and the result blocks of the supported tables.
class Op2Reader {
public:
    explicit Op2Reader(const std::string& rPath)
        : mPath(rPath),
          mSource(rPath),
          mStream(op2_nonempty(mSource, rPath).Data(), mSource.Size()) {
        mTables = op2_parse(mStream);
        ScanResults();
    }

    const std::string mPath;
    detail::FileSource mSource;
    Op2Stream mStream;
    std::vector<Op2Table> mTables;
    std::vector<Op2Step> mSteps;
    std::vector<Op2Block> mBlocks;
    std::vector<std::string> mSkipped;

private:
    void Skip(const std::string& rReason) {
        if (std::find(mSkipped.begin(), mSkipped.end(), rReason) == mSkipped.end())
            mSkipped.push_back(rReason);
    }

    void ScanResults() {
        const Op2Words& w = mStream.Words();
        const auto ws = static_cast<std::size_t>(w.mWs);
        std::map<std::tuple<std::int64_t, std::int64_t, std::int64_t>, std::size_t> step_index;
        struct Deferred {
            std::tuple<std::int64_t, std::int64_t, std::int64_t> mKey;
            Op2Block mBlock;
            std::string mTable;
            std::optional<Op2Step> mOwn;  // the step it makes when none matches
        };
        std::vector<Deferred> deferred;
        // Complex eigenvalues (CLAMA): mode -> (real, imaginary part); rows are
        // `mode, order, eigr, eigi, frequency, damping`.
        std::map<std::int64_t, std::pair<double, double>> clama;
        for (const Op2Table& t : mTables) {
            if (!op2_starts(t.mName, {"CLAMA"}))
                continue;
            for (const auto& [mark, rec] : t.mRecords) {
                if (mark > -3 || rec.Size() == 146 * ws || rec.Size() % (6 * ws))
                    continue;
                const std::string raw = rec.Join(mStream.Base());
                for (std::size_t r0 = 0; r0 < raw.size(); r0 += 6 * ws)
                    clama.emplace(w.Int(raw.data() + r0),
                                  std::make_pair(w.Float(raw.data() + r0 + 2 * ws),
                                                 w.Float(raw.data() + r0 + 3 * ws)));
            }
        }
        for (const Op2Table& t : mTables) {
            const bool nodal = op2_starts(t.mName, {"OUG", "BOUG", "OQG", "OQMG", "OPG"});
            const bool elemental =
                op2_starts(t.mName, {"OES", "OSTR", "OEF", "HOEF", "ONRGY", "OEKE"});
            const bool grid_force = op2_starts(t.mName, {"OGPF"});
            if (!nodal && !elemental && !grid_force) {
                if (!t.mName.empty() && t.mName[0] == 'O')
                    Skip(t.mName);
                continue;
            }
            std::string header;
            for (const auto& [mark, rec] : t.mRecords) {
                if (mark > -3)
                    continue;
                if (rec.Size() == 146 * ws) {
                    header = rec.Join(mStream.Base());
                    continue;
                }
                if (header.empty())
                    continue;
                const char* h = header.data();
                const auto word = [&](std::size_t I) { return w.Int(h + I * ws); };
                const std::int64_t approach = word(0), tcode = word(1), etype = word(2),
                                   subcase = word(3);
                const std::int64_t device = approach % 10;
                const std::int64_t analysis = (approach - device) / 10;
                const std::int64_t table_code = tcode % 1000;
                const std::int64_t sort_code = tcode / 1000;
                const std::int64_t format_code = word(8);
                const std::int64_t num_wide = word(9);
                const std::int64_t s_code = word(10);
                const std::int64_t thermal = word(22);
                const bool complex = (sort_code & 1) != 0;
                const bool sort2 = (sort_code & 2) != 0;
                // Random tables: the hundreds of the table code name the
                // quantity (5 CRM, 6 PSD, 7 ATO, 8 RMS, 9 NO), the rest what.
                const bool random = (sort_code & 4) != 0 || table_code >= 500;
                std::int64_t what = table_code;
                std::string suffix;
                if (random) {
                    static const char* const random_names[] = {"_CRM", "_PSD", "_ATO", "_RMS",
                                                               "_NO"};
                    const std::int64_t kind = table_code / 100;
                    if (kind < 5 || kind > 9 || complex || grid_force) {
                        Skip(t.mName + " (random)");
                        continue;
                    }
                    suffix = random_names[kind - 5];
                    what = table_code % 100;
                }
                if (complex && grid_force) {
                    Skip(t.mName + " (complex)");
                    continue;
                }
                Op2Block block;
                block.mNodal = nodal;
                block.mBasic = op2_starts(t.mName, {"BOUG"});
                block.mRecord = &rec;
                block.mComplex = complex;
                block.mMagPhase = complex && format_code == 3;
                block.mSuffix = suffix;
                if (grid_force) {
                    if (table_code != 19 || num_wide != 10) {
                        Skip(t.mName + " (table code " + std::to_string(table_code) + ", " +
                             std::to_string(num_wide) + " words)");
                        continue;
                    }
                    block.mGridForce = true;
                    block.mBase = "GRID_FORCE";
                    block.mNumWide = 10;
                } else if (nodal) {
                    const char* base = op2_nodal_name(what);
                    // MPC forces share the SPC forces' table code; the name tells.
                    if (op2_starts(t.mName, {"OQMG"}) && (what == 3 || what == 39))
                        base = "MPC_FORCE";
                    if (base == nullptr) {
                        Skip(t.mName + " (table code " + std::to_string(table_code) + ")");
                        continue;
                    }
                    if (num_wide != (complex ? 14 : 8)) {
                        Skip(t.mName + " (" + std::to_string(num_wide) + " words per node)");
                        continue;
                    }
                    if (thermal == 1) {
                        if (what != 1 || complex) {
                            Skip(t.mName + " (thermal table code " + std::to_string(table_code) +
                                 ")");
                            continue;
                        }
                        base = "TEMPERATURE";
                    }
                    block.mBase = base;
                    block.mNumWide = static_cast<std::size_t>(num_wide);
                } else {
                    Op2Family family = Op2Family::Stress;
                    if (what == 5) {
                        block.mBase = (s_code & 8) ? "STRAIN" : "STRESS";
                    } else if (what == 4) {
                        family = thermal == 1 ? Op2Family::Flux : Op2Family::Force;
                        block.mBase = thermal == 1 ? "HEAT_FLUX" : "ELEMENT_FORCE";
                    } else if (what == 18 || what == 36) {
                        family = Op2Family::Energy;
                        block.mBase = what == 18 ? "ENERGY" : "KINETIC_ENERGY";
                    } else {
                        Skip(t.mName + " (table code " + std::to_string(table_code) + ")");
                        continue;
                    }
                    auto layout = op2_element_layout(family, etype, num_wide, s_code, complex,
                                                     random && family == Op2Family::Stress);
                    if (!layout) {
                        // An energy table's word 3 is the total energy, not a type.
                        Skip(t.mName + " " +
                             (family == Op2Family::Energy ? std::string("energy")
                                                          : op2_element_type_name(etype)) +
                             (complex ? " complex" : "") + " (" + std::to_string(num_wide) +
                             " words)");
                        continue;
                    }
                    block.mLayout = std::move(*layout);
                    block.mNumWide = static_cast<std::size_t>(num_wide);
                }
                const std::int64_t w5 = word(4);
                const bool moded = analysis == 2 || analysis == 8 || analysis == 9;
                if (sort2) {
                    if (grid_force) {
                        Skip(t.mName + " (SORT2)");
                        continue;
                    }
                    // Every row makes (or joins) the step its first word names.
                    const std::string raw = rec.Join(mStream.Base());
                    const std::size_t width = block.mNumWide * ws;
                    if (width == 0 || raw.size() % width)
                        op2_fail("a SORT2 " + t.mName + " record is not a whole number of rows");
                    for (std::size_t r0 = 0; r0 < raw.size(); r0 += width) {
                        const std::int64_t key5 = w.Int(raw.data() + r0);
                        const auto key = std::make_tuple(subcase, analysis, key5);
                        if (step_index.count(key))
                            continue;
                        step_index.emplace(key, mSteps.size());
                        const double time = w.Float(raw.data() + r0);
                        mSteps.push_back({subcase, analysis, moded ? key5 : 0,
                                          op2_time_of(analysis, time, time), key5});
                    }
                    block.mSort2 = true;
                    block.mSubcase = subcase;
                    block.mAnalysis = analysis;
                    block.mEntity.assign(h + 4 * ws, ws);
                    mBlocks.push_back(std::move(block));
                    continue;
                }
                const auto key = std::make_tuple(subcase, analysis, w5);
                auto it = step_index.find(key);
                const Op2Step own{subcase, analysis, moded ? w5 : 0,
                                  op2_time_of(analysis, w.Float(h + 4 * ws), w.Float(h + 5 * ws)),
                                  w5};
                if (grid_force) {
                    deferred.push_back({key, std::move(block), t.mName, std::nullopt});
                    continue;
                }
                // Energies too: ONRGY writes 0 in word 5 where the other tables
                // of a static step write the load set.
                if (block.mBase == "ENERGY" || block.mBase == "KINETIC_ENERGY") {
                    deferred.push_back({key, std::move(block), t.mName, own});
                    continue;
                }
                if (it == step_index.end()) {
                    it = step_index.emplace(key, mSteps.size()).first;
                    mSteps.push_back(own);
                }
                block.mStep = it->second;
                mBlocks.push_back(std::move(block));
            }
        }
        // Grid point forces join a step the other tables made, never a new one:
        // MSC writes 0 in their word 5 where the other tables of a static step
        // write the load set, and a buckling run's forces carry analysis 2.
        for (Deferred& d : deferred) {
            auto it = step_index.find(d.mKey);
            if (it == step_index.end()) {
                std::size_t same = 0;
                for (auto s = step_index.begin(); s != step_index.end(); ++s)
                    if (std::get<0>(s->first) == std::get<0>(d.mKey) &&
                        std::get<1>(s->first) == std::get<1>(d.mKey)) {
                        it = s;
                        ++same;
                    }
                if (same == 0 && d.mOwn) {
                    it = step_index.emplace(d.mKey, mSteps.size()).first;
                    mSteps.push_back(*d.mOwn);
                } else if (same != 1) {
                    Skip(d.mTable + " (no matching step)");
                    continue;
                }
            }
            d.mBlock.mStep = it->second;
            mBlocks.push_back(std::move(d.mBlock));
        }
        for (Op2Step& st : mSteps)
            if (st.mAnalysis == 9)
                if (const auto it = clama.find(st.mMode); it != clama.end()) {
                    st.mTime = it->second.first;
                    st.mEigi = it->second.second;
                }
    }
};

NDArray op2_int_array(const std::vector<std::int64_t>& rV) {
    NDArray a(DType::Int64, {rV.size()});
    std::copy(rV.begin(), rV.end(), a.As<std::int64_t>());
    return a;
}

// GRID ids that are not 1 to n, as `nastran:nid` point data, from the model's GRID index
// (GRID id -> point index).
void op2_add_node_ids(Mesh& rMesh, const detail::FlatIdMap<std::size_t>& rGridIndex) {
    const std::size_t n = rMesh.NumPoints();
    std::vector<std::int64_t> ids(n, 0);
    for (const auto& [id, index] : rGridIndex.Entries())
        if (index < n)
            ids[index] = id;
    for (std::size_t i = 0; i < n; ++i)
        if (ids[i] != static_cast<std::int64_t>(i + 1)) {
            rMesh.AddPointData("nastran:nid", op2_int_array(ids));
            return;
        }
}

NDArray op2_scalar(double V, DType T) {
    NDArray a(T, {1});
    if (T == DType::Float64)
        a.As<double>()[0] = V;
    else
        a.As<std::int64_t>()[0] = static_cast<std::int64_t>(V);
    return a;
}

// The input deck beside an OP2, and the paths tried.
std::pair<std::string, std::vector<std::string>> op2_sibling_deck(const std::string& rPath) {
    // os.path.splitext: the last dot of the file name, leading dots excluded.
    const std::size_t slash = rPath.find_last_of("/\\");
    const std::size_t name = slash == std::string::npos ? 0 : slash + 1;
    std::size_t lead = name;
    while (lead < rPath.size() && rPath[lead] == '.')
        ++lead;
    const std::size_t dot = rPath.find_last_of('.');
    const std::string stem =
        (dot != std::string::npos && dot > lead) ? rPath.substr(0, dot) : rPath;
    std::vector<std::string> tried;
    for (const char* ext : {".bdf", ".dat", ".nas", ".blk", ".BDF", ".DAT", ".NAS", ".BLK"}) {
        tried.push_back(stem + ext);
        std::error_code ec;
        if (fs::is_regular_file(tried.back(), ec))
            return {tried.back(), tried};
    }
    return {std::string(), tried};
}

struct Op2Model {
    Mesh mMesh;
    detail::NastranCoordSystems mSystems;
    std::vector<std::int64_t> mCd;       // per point; empty for a deck-built model
    std::vector<std::int64_t> mCordIds;  // the id of every coordinate system card the file holds
    detail::FlatIdMap<std::size_t> mGridIndex;
    detail::FlatIdMap<std::size_t> mCellIndex;
    std::vector<std::size_t> mOffsets, mSizes;
};

Op2Model op2_build_mesh(const Op2Reader& rR) {
    Op2Model m;
    Op2Grids g = op2_read_grids(rR.mStream, rR.mTables);
    bool from_bgpdt = false;
    if (g.mIds.empty()) {
        auto [deck, tried] = op2_sibling_deck(rR.mPath);
        if (deck.empty() && op2_bgpdt_grids(rR.mStream, rR.mTables, g)) {
            from_bgpdt = true;
        } else if (deck.empty()) {
            std::string list;
            for (const std::string& t : tried)
                list += (list.empty() ? "" : ", ") + t;
            op2_fail(
                "the file has no GEOM1 GRID records and no basic grid point table (rerun with "
                "PARAM,POST,-1 or provide the input deck beside it); looked for " +
                list);
        }
    }
    if (g.mIds.empty()) {
        auto [deck, tried] = op2_sibling_deck(rR.mPath);
        std::vector<std::int64_t> grid_ids, cell_ids;
        m.mMesh = detail::nastran_read_deck(deck, grid_ids, cell_ids);
        m.mGridIndex.Reserve(grid_ids.size());
        for (std::size_t i = 0; i < grid_ids.size(); ++i)
            m.mGridIndex.Push(grid_ids[i], i);
        m.mCellIndex.Reserve(cell_ids.size());
        std::vector<NDArray> eids;
        std::size_t base = 0;
        for (const auto cb : m.mMesh.CellRange()) {
            const std::size_t n = cb.NumCells();
            m.mOffsets.push_back(base);
            m.mSizes.push_back(n);
            std::vector<std::int64_t> ids(cell_ids.begin() + static_cast<std::ptrdiff_t>(base),
                                          cell_ids.begin() + static_cast<std::ptrdiff_t>(base + n));
            for (std::size_t i = 0; i < n; ++i)
                m.mCellIndex.Push(ids[i], base + i);
            eids.push_back(op2_int_array(ids));
            base += n;
        }
        if (!eids.empty())
            m.mMesh.AddCellData("nastran:eid", std::move(eids));
        return m;
    }
    // A file can repeat a GRID in a second GEOM1 table (a restart's): kept
    // once when both definitions agree.
    bool strictly_increasing = true;
    for (std::size_t i = 1; i < g.mIds.size(); ++i)
        if (g.mIds[i] <= g.mIds[i - 1]) {
            strictly_increasing = false;
            break;
        }
    if (!strictly_increasing) {
        Op2Grids unique;
        unique.mScalarPoints = g.mScalarPoints;
        unique.mCords = g.mCords;
        std::unordered_map<std::int64_t, std::size_t> seen;
        seen.reserve(g.mIds.size());
        for (std::size_t i = 0; i < g.mIds.size(); ++i) {
            const auto [it, fresh] = seen.emplace(g.mIds[i], i);
            if (!fresh) {
                const std::size_t j = it->second;
                const double* xyz = g.mXyz.data();
                const bool same = g.mCp[i] == g.mCp[j] && g.mCd[i] == g.mCd[j] &&
                                  std::equal(xyz + 3 * i, xyz + 3 * i + 3, xyz + 3 * j);
                if (!same)
                    op2_fail("GRID " + std::to_string(g.mIds[i]) + " is defined twice");
                continue;
            }
            unique.mIds.push_back(g.mIds[i]);
            unique.mCp.push_back(g.mCp[i]);
            unique.mCd.push_back(g.mCd[i]);
            unique.mXyz.insert(unique.mXyz.end(), g.mXyz.data() + 3 * i, g.mXyz.data() + 3 * i + 3);
        }
        g = std::move(unique);
    }
    m.mGridIndex.Reserve(g.mIds.size());
    for (std::size_t i = 0; i < g.mIds.size(); ++i)
        m.mGridIndex.Push(g.mIds[i], i);
    NDArray points(DType::Float64, {g.mIds.size(), 3});
    std::copy(g.mXyz.begin(), g.mXyz.end(), points.As<double>());
    m.mMesh.AssignPoints(std::move(points));
    if (from_bgpdt) {
        log::warn(
            "{}: no GEOM1 table and no input deck beside the file; the {} points come from "
            "the basic grid point table (BGPDT)",
            kOp2Who, g.mIds.size());
        if (std::any_of(g.mCd.begin(), g.mCd.end(), [](std::int64_t C) { return C > 0; }))
            log::warn(
                "{}: without GEOM1 the output coordinate systems are unknown; results "
                "stay in them",
                kOp2Who);
        std::fill(g.mCd.begin(), g.mCd.end(), 0);
    }
    m.mSystems = detail::nastran_apply_frames(m.mMesh, g.mCords, g.mIds, g.mCp, g.mCd, kOp2Who);
    for (const detail::NastranCoordCard& c : g.mCords)
        m.mCordIds.push_back(c.mCid);
    m.mCd = g.mCd;
    std::vector<std::vector<std::int64_t>> comps;
    std::vector<std::vector<double>> bars;
    const auto cards = op2_read_elements(rR.mStream, rR.mTables, m.mGridIndex, comps, bars);
    detail::NastranCellIds ids;
    detail::NastranCellsFlat cells = detail::nastran_add_cells_flat(
        m.mMesh, cards, m.mGridIndex, g.mScalarPoints, op2_read_properties(rR.mStream, rR.mTables),
        kOp2Who, comps, bars, &ids);
    if (!ids.mCard.empty()) {
        m.mMesh.AddCellData("nastran:card", std::move(ids.mCard));
        m.mMesh.AddCellData("nastran:c1", std::move(ids.mC1));
        m.mMesh.AddCellData("nastran:c2", std::move(ids.mC2));
    }
    if (ids.mHasBar) {
        m.mMesh.AddCellData("nastran:x", std::move(ids.mX));
        m.mMesh.AddCellData("nastran:g0", std::move(ids.mG0));
        m.mMesh.AddCellData("nastran:pin", std::move(ids.mPin));
        m.mMesh.AddCellData("nastran:w", std::move(ids.mW));
    }
    if (ids.mHasSpring) {
        m.mMesh.AddCellData("nastran:k", std::move(ids.mK));
        m.mMesh.AddCellData("nastran:ge", std::move(ids.mGe));
        m.mMesh.AddCellData("nastran:s", std::move(ids.mS));
    }
    if (ids.mHasDamper)
        m.mMesh.AddCellData("nastran:b", std::move(ids.mB));
    m.mCellIndex = std::move(cells.mCellIndex);
    m.mOffsets = std::move(cells.mOffsets);
    m.mSizes = std::move(cells.mSizes);
    return m;
}

void op2_warn_skipped(const Op2Reader& rR) {
    if (rR.mSkipped.empty())
        return;
    std::string list;
    for (const std::string& s : rR.mSkipped)
        list += (list.empty() ? "" : ", ") + s;
    log::warn("{}: result tables not read: {}", kOp2Who, list);
}

// A 3-vector as a float64 array.
NDArray op2_vec3(const double* pV) {
    NDArray a(DType::Float64, {3});
    std::copy(pV, pV + 3, a.As<double>());
    return a;
}

// The coordinate systems the file defines, as `nastran:CORD2_<id>:*` field data: the type,
// the origin A and the axes X, Y and Z, all in basic coordinates. A write puts GRIDs back in
// them from these.
void op2_add_cord_systems(Mesh& rMesh, const detail::NastranCoordSystems& rSystems,
                          const std::vector<std::int64_t>& rIds) {
    for (const std::int64_t cid : std::set<std::int64_t>(rIds.begin(), rIds.end())) {
        if (cid == 0 || !rSystems.Has(cid))
            continue;
        const detail::NastranCoordSystems::System& s = rSystems.Get(cid);
        const std::string prefix = "nastran:CORD2_" + std::to_string(cid) + ":";
        rMesh.AddFieldData(prefix + "TYPE", op2_scalar(static_cast<double>(s.mType), DType::Int64));
        rMesh.AddFieldData(prefix + "A", op2_vec3(s.mOrigin));
        rMesh.AddFieldData(prefix + "X", op2_vec3(s.mAxes));
        rMesh.AddFieldData(prefix + "Y", op2_vec3(s.mAxes + 3));
        rMesh.AddFieldData(prefix + "Z", op2_vec3(s.mAxes + 6));
    }
}

}  // namespace

Mesh read_nastran_op2(const std::string& rPath, const ReadOptions& rOpts) {
    const Op2Reader r(rPath);
    Op2Model model = op2_build_mesh(r);
    Mesh& mesh = model.mMesh;
    // GRID ids that are not 1 to n, as point data: only when point data is wanted
    // (`points_only` drops it, and `arrays` names what to keep).
    if (rOpts.WantsAnyData() && rOpts.WantsArray("nastran:nid"))
        op2_add_node_ids(mesh, model.mGridIndex);
    op2_add_property_values(mesh, r.mStream, r.mTables);
    op2_add_pcomp_values(mesh, r.mStream, r.mTables);
    op2_add_pbeam_values(mesh, r.mStream, r.mTables);
    op2_add_bush_values(mesh, r.mStream, r.mTables);
    op2_add_line_values(mesh, r.mStream, r.mTables);
    op2_add_cord_systems(mesh, model.mSystems, model.mCordIds);
    const std::size_t n = r.mSteps.size();
    if (n == 0) {
        if (rOpts.mTimeStep != 0 && rOpts.mTimeStep != -1)
            throw ReadError("time step " + std::to_string(rOpts.mTimeStep) +
                            " is out of range: the file has no steps");
        op2_warn_skipped(r);
        return std::move(mesh);  // a reference into the local model
    }
    const std::size_t index = rOpts.ResolveTimeStep(n);
    const Op2Step& step = r.mSteps[index];
    mesh.AddFieldData(kSequenceTimeKey, op2_scalar(step.mTime, DType::Float64));
    mesh.AddFieldData("nastran:subcase",
                      op2_scalar(static_cast<double>(step.mSubcase), DType::Int64));
    mesh.AddFieldData("nastran:analysis",
                      op2_scalar(static_cast<double>(step.mAnalysis), DType::Int64));
    mesh.AddFieldData("nastran:mode", op2_scalar(static_cast<double>(step.mMode), DType::Int64));
    if (step.mAnalysis == 9)
        mesh.AddFieldData("nastran:eigi", op2_scalar(step.mEigi, DType::Float64));
    op2_warn_skipped(r);
    if (rOpts.mPointsOnly)
        return std::move(mesh);  // a reference into the local model

    const Op2Words& w = r.mStream.Words();
    const auto ws = static_cast<std::size_t>(w.mWs);
    const std::size_t npts = mesh.NumPoints();
    std::size_t ncells = 0;
    for (std::size_t s : model.mSizes)
        ncells += s;
    // name -> (components, values)
    std::map<std::string, std::pair<std::size_t, std::vector<double>>> point_arrays;
    std::map<std::string, std::vector<double>> cell_arrays;
    const NDArray basic_points = mesh.Points();
    const double* basic = basic_points.As<double>();
    // Multi-valued cell arrays (per ply, station, corner or element node):
    // (cell, column, value), laid out once every block is read; the first value
    // of a cell and column wins, as for the centre values.
    struct Wide {
        std::vector<std::size_t> mCell, mCol;
        std::vector<double> mValue;
    };
    std::map<std::string, Wide> wide;
    auto push = [&](const std::string& rName, std::size_t Cell, std::size_t Col, double V) {
        Wide& e = wide[rName];
        e.mCell.push_back(Cell);
        e.mCol.push_back(Col);
        e.mValue.push_back(V);
    };
    // The position of point `Point` in the connectivity of global cell `Cell`.
    auto node_position = [&](std::size_t Cell, std::size_t Point) -> std::size_t {
        const std::size_t b = static_cast<std::size_t>(
            std::upper_bound(model.mOffsets.begin(), model.mOffsets.end(), Cell) -
            model.mOffsets.begin() - 1);
        const NDArray& conn = mesh.Cells(b).Conn();
        const std::size_t width = conn.Shape()[1];
        const std::size_t row = Cell - model.mOffsets[b];
        for (std::size_t k = 0; k < width; ++k)
            if (static_cast<std::size_t>(detail::read_int(conn, row * width + k)) == Point)
                return k;
        return kOp2Npos;
    };
    for (const Op2Block& b : r.mBlocks) {
        std::string raw;
        if (b.mSort2) {
            // This step's rows of the entity, rewritten as SORT1 rows.
            if (b.mSubcase != step.mSubcase || b.mAnalysis != step.mAnalysis)
                continue;
            const std::string all = b.mRecord->Join(r.mStream.Base());
            const std::size_t width = b.mNumWide * ws;
            for (std::size_t r0 = 0; r0 + width <= all.size(); r0 += width)
                if (w.Int(all.data() + r0) == step.mW5) {
                    raw += b.mEntity;
                    raw.append(all, r0 + ws, width - ws);
                }
            if (raw.empty())
                continue;
        } else {
            if (b.mStep != index)
                continue;
            raw = b.mRecord->Join(r.mStream.Base());
        }
        const std::size_t nwords = raw.size() / ws;
        if (b.mNodal) {
            const std::size_t nw = b.mNumWide;
            if (nwords % nw)
                op2_fail("a " + b.mBase + " record is not a whole number of rows");
            // (name, first word of the value or real part, of the imaginary
            // part, components, part: 0 the value, 1 the real, 2 the imaginary)
            struct Output {
                std::string mName;
                std::size_t mRe, mIm, mCount;
                int mPart;
            };
            std::vector<Output> outputs;
            if (b.mBase == "TEMPERATURE") {
                outputs.push_back({b.mBase + b.mSuffix, 2, 0, 1, 0});
            } else if (b.mComplex) {
                outputs.push_back({b.mBase + "_real", 2, 8, 3, 1});
                outputs.push_back({b.mBase + "_imag", 2, 8, 3, 2});
                outputs.push_back({b.mBase + "_ROT_real", 5, 11, 3, 1});
                outputs.push_back({b.mBase + "_ROT_imag", 5, 11, 3, 2});
            } else {
                outputs.push_back({b.mBase + b.mSuffix, 2, 0, 3, 0});
                outputs.push_back({b.mBase + "_ROT" + b.mSuffix, 5, 0, 3, 0});
            }
            for (const Output& o : outputs) {
                if (!rOpts.WantsArray(o.mName))
                    continue;
                const std::size_t nc = o.mCount;
                auto it = point_arrays.find(o.mName);
                if (it == point_arrays.end())
                    it = point_arrays
                             .emplace(o.mName,
                                      std::make_pair(nc, std::vector<double>(npts * nc, kOp2Nan)))
                             .first;
                std::vector<double>& values = it->second.second;
                for (std::size_t r0 = 0; r0 < nwords / nw; ++r0) {
                    const char* row = raw.data() + r0 * nw * ws;
                    const std::size_t* p = model.mGridIndex.Find(w.Int(row) / 10);
                    if (p == nullptr || !std::isnan(values[*p * nc]))
                        continue;
                    double* dst = values.data() + *p * nc;
                    for (std::size_t c = 0; c < nc; ++c) {
                        const double a = w.Float(row + (o.mRe + c) * ws);
                        if (o.mPart == 0) {
                            dst[c] = a;
                            continue;
                        }
                        const double bb = w.Float(row + (o.mIm + c) * ws);
                        const auto [re, im] = op2_complex(a, bb, b.mMagPhase);
                        dst[c] = o.mPart == 1 ? re : im;
                    }
                    // Results are in the GRID's output system (CD) unless the
                    // table is BOUG*; random ones (spectral densities, RMS ...)
                    // are not vectors and stay there.
                    if (nc == 3 && !b.mBasic && !model.mCd.empty() && b.mSuffix.empty())
                        detail::nastran_rotate_to_basic(model.mSystems, model.mCd[*p],
                                                        basic + 3 * *p, dst, 1);
                }
            }
        } else if (b.mGridForce) {
            // Entries: grid*10+device, element (0 for the totals, applied loads,
            // SPC forces, ...), its 8-character name, F1 F2 F3 M1 M2 M3 in the
            // GRID's output system (CD). Element rows become (cells, nodes) in
            // the cell's node order; the others point data named after the label.
            if (nwords % 10)
                op2_fail("a " + b.mBase + " record is not a whole number of entries");
            static const char* members[6] = {"F1", "F2", "F3", "M1", "M2", "M3"};
            for (std::size_t r0 = 0; r0 < nwords / 10; ++r0) {
                const char* row = raw.data() + r0 * 10 * ws;
                const std::size_t* p = model.mGridIndex.Find(w.Int(row) / 10);
                if (p == nullptr)
                    continue;
                double v[6];
                for (std::size_t c = 0; c < 6; ++c)
                    v[c] = w.Float(row + (4 + c) * ws);
                if (!model.mCd.empty())
                    detail::nastran_rotate_to_basic(model.mSystems, model.mCd[*p], basic + 3 * *p,
                                                    v, 2);
                const std::int64_t eid = w.Int(row + ws);
                if (eid > 0) {
                    const std::size_t* c = model.mCellIndex.Find(eid);
                    if (c == nullptr)
                        continue;
                    const std::size_t pos = node_position(*c, *p);
                    if (pos == kOp2Npos)
                        continue;
                    for (std::size_t k = 0; k < 6; ++k) {
                        const std::string name = b.mBase + ":" + members[k];
                        if (rOpts.WantsArray(name))
                            push(name, *c, pos, v[k]);
                    }
                    continue;
                }
                std::string label;
                for (std::size_t k = 0; k < 2 * ws; ++k) {
                    const char ch = row[2 * ws + k];
                    if (ch != ' ' && ch != '*' && ch != '\0')
                        label += ch;
                }
                for (std::size_t k = 0; k < 6; ++k) {
                    const std::string name = b.mBase + ":" + label + ":" + members[k];
                    if (!rOpts.WantsArray(name))
                        continue;
                    auto it = point_arrays.find(name);
                    if (it == point_arrays.end())
                        it = point_arrays
                                 .emplace(name, std::make_pair(std::size_t{1},
                                                               std::vector<double>(npts, kOp2Nan)))
                                 .first;
                    if (std::isnan(it->second.second[*p]))
                        it->second.second[*p] = v[k];
                }
            }
        } else {
            const std::size_t nw = b.mNumWide;
            if (nwords % nw)
                op2_fail("a " + b.mBase + " record is not a whole number of elements");
            const Op2ElementLayout& lay = b.mLayout;
            // A member's values at pBase: itself (with a random table's suffix),
            // or its real and imaginary parts.
            const auto values = [&](const char* pBase, const Op2Member& rM, const auto& rEmit) {
                const double a = w.Float(pBase + rM.mWord * ws);
                if (rM.mImag == kOp2Npos) {
                    rEmit(rM.mName + b.mSuffix, a);
                    return;
                }
                const auto [re, im] = op2_complex(a, w.Float(pBase + rM.mImag * ws), b.mMagPhase);
                rEmit(rM.mName + "_real", re);
                rEmit(rM.mName + "_imag", im);
            };
            std::unordered_map<std::int64_t, std::size_t> stations;  // CBAR: stations seen
            for (std::size_t r0 = 0; r0 < nwords / nw; ++r0) {
                const char* row = raw.data() + r0 * nw * ws;
                const std::int64_t eid = w.Int(row) / 10;
                const std::size_t* c = model.mCellIndex.Find(eid);
                const std::size_t station = lay.mKind == Op2Values::Station ? stations[eid]++ : 0;
                if (c == nullptr)
                    continue;
                const std::size_t cell = *c;
                if (lay.mKind == Op2Values::Ply || lay.mKind == Op2Values::Station) {
                    const bool ply = lay.mKind == Op2Values::Ply;
                    const std::int64_t ply_id = ply ? w.Int(row + ws) : 1;
                    if (ply_id < 1)
                        continue;
                    const std::size_t col = ply ? static_cast<std::size_t>(ply_id - 1) : station;
                    const std::string suffix = ply ? "@ply" : "@station";
                    for (const Op2Member& m : lay.mMembers)
                        values(row, m, [&](const std::string& rMember, double V) {
                            std::string name = b.mBase;
                            name += ':';
                            name += rMember;
                            name += suffix;
                            if (rOpts.WantsArray(name))
                                push(name, cell, col, V);
                        });
                    continue;
                }
                // Row: the values; Blocks: the first block's (the centre, or end A).
                if (lay.mKind != Op2Values::Blocks || lay.mCentre) {
                    const char* at = row + (lay.mKind == Op2Values::Blocks ? lay.mFirst * ws : 0);
                    for (const Op2Member& m : lay.mMembers)
                        values(at, m, [&](const std::string& rMember, double V) {
                            const std::string name = b.mBase + ":" + rMember;
                            if (!rOpts.WantsArray(name))
                                return;
                            auto it = cell_arrays.find(name);
                            if (it == cell_arrays.end())
                                it = cell_arrays.emplace(name, std::vector<double>(ncells, kOp2Nan))
                                         .first;
                            if (std::isnan(it->second[cell]))
                                it->second[cell] = V;
                        });
                }
                if (lay.mKind != Op2Values::Blocks)
                    continue;
                for (std::size_t k = (lay.mStations || !lay.mCentre) ? 0 : 1; k < lay.mBlocks;
                     ++k) {
                    const char* block = row + (lay.mFirst + k * lay.mBlock) * ws;
                    std::size_t col = k;
                    // A beam station with no GRID and no distance was not output.
                    if (lay.mStations && k > 0 && w.Int(block) == 0 && w.Float(block + ws) == 0.0)
                        continue;
                    if (!lay.mStations) {
                        const std::size_t* g = model.mGridIndex.Find(w.Int(block));
                        if (g == nullptr)
                            continue;
                        col = node_position(cell, *g);
                        if (col == kOp2Npos)
                            continue;
                    }
                    const std::string suffix = lay.mStations ? "@station" : "@corner";
                    for (const Op2Member& m : lay.mMembers)
                        values(block, m, [&](const std::string& rMember, double V) {
                            std::string name = b.mBase;
                            name += ':';
                            name += rMember;
                            name += suffix;
                            if (rOpts.WantsArray(name))
                                push(name, cell, col, V);
                        });
                }
            }
        }
    }
    for (auto& [name, entry] : point_arrays) {
        const auto& [nc, values] = entry;
        NDArray a = nc == 1 ? NDArray(DType::Float64, {npts}) : NDArray(DType::Float64, {npts, nc});
        std::copy(values.begin(), values.end(), a.As<double>());
        mesh.AddPointData(name, std::move(a));
    }
    for (auto& [name, values] : cell_arrays) {
        std::vector<NDArray> per_block;
        for (std::size_t b = 0; b < model.mSizes.size(); ++b) {
            NDArray a(DType::Float64, {model.mSizes[b]});
            std::copy(
                values.begin() + static_cast<std::ptrdiff_t>(model.mOffsets[b]),
                values.begin() + static_cast<std::ptrdiff_t>(model.mOffsets[b] + model.mSizes[b]),
                a.As<double>());
            per_block.push_back(std::move(a));
        }
        mesh.AddCellData(name, std::move(per_block));
    }
    for (const auto& [name, e] : wide) {
        std::size_t width = 0;
        for (std::size_t col : e.mCol)
            width = std::max(width, col + 1);
        // Columns are plies, stations or element nodes: a column index far
        // beyond the values read is a corrupt record, not a width to allocate.
        if (width > e.mValue.size() + 4096)
            op2_fail("a multi-valued element table names column " + std::to_string(width - 1));
        std::vector<NDArray> per_block;
        for (const std::size_t size : model.mSizes) {
            NDArray a(DType::Float64, {size, width});
            std::fill(a.As<double>(), a.As<double>() + a.Size(), kOp2Nan);
            per_block.push_back(std::move(a));
        }
        for (std::size_t i = 0; i < e.mCell.size(); ++i) {
            const std::size_t b = static_cast<std::size_t>(
                std::upper_bound(model.mOffsets.begin(), model.mOffsets.end(), e.mCell[i]) -
                model.mOffsets.begin() - 1);
            double& slot =
                per_block[b].As<double>()[(e.mCell[i] - model.mOffsets[b]) * width + e.mCol[i]];
            if (std::isnan(slot))
                slot = e.mValue[i];
        }
        mesh.AddCellData(name, std::move(per_block));
        NDArray layout(DType::Int64, {std::size_t{2}});
        layout.As<std::int64_t>()[0] = static_cast<std::int64_t>(width);
        layout.As<std::int64_t>()[1] = 1;
        mesh.AddFieldData("nastran:layout:" + name, std::move(layout));
    }
    return std::move(mesh);  // a reference into the local model
}

std::vector<double> nastran_op2_time_values(const std::string& rPath) {
    const Op2Reader r(rPath);
    std::vector<double> out;
    out.reserve(r.mSteps.size());
    for (const Op2Step& s : r.mSteps)
        out.push_back(s.mTime);
    return out;
}

MeshMetadata read_nastran_op2_metadata(const std::string& rPath, const ReadOptions& rOpts) {
    ReadOptions options = rOpts;
    options.mPointsOnly = true;
    options.mTimeStep = 0;
    MeshMetadata meta = metadata_from_mesh(read_nastran_op2(rPath, options));
    meta.mFellBackToFullRead = true;
    meta.mFormat = "nastran_op2";
    meta.mTimeValues = nastran_op2_time_values(rPath);
    return meta;
}

}  // namespace meshioplusplus
