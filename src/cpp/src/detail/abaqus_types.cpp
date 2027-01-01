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
#include <array>
#include <cctype>
#include <cstddef>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/detail/abaqus_types.hpp"
#include "text_utils.hpp"
#include "meshioplusplus/cell_type.hpp"

namespace meshioplusplus::detail {

const std::vector<std::pair<std::string, std::string>>& abaqus_type_table() {
    static const std::vector<std::pair<std::string, std::string>> t = {

        {"T2D2", "line"},
        {"T2D2H", "line"},
        {"T2D3", "line3"},
        {"T2D3H", "line3"},
        {"T3D2", "line"},
        {"T3D2H", "line"},
        {"T3D3", "line3"},
        {"T3D3H", "line3"},
        {"B21", "line"},
        {"B21H", "line"},
        {"B22", "line3"},
        {"B22H", "line3"},
        {"B31", "line"},
        {"B31H", "line"},
        {"B32", "line3"},
        {"B32H", "line3"},
        {"B33", "line"},
        {"B33H", "line"},
        {"FRAME2D", "line"},
        {"FRAME3D", "line"},
        {"CPS4", "quad"},
        {"CPS4R", "quad"},
        {"S4", "quad"},
        {"S4R", "quad"},
        {"S4RS", "quad"},
        {"S4RSW", "quad"},
        {"S4R5", "quad"},
        {"S8R", "quad8"},
        {"S8R5", "quad8"},
        {"S9R5", "quad9"},
        {"CPS3", "triangle"},
        {"STRI3", "triangle"},
        {"S3", "triangle"},
        {"S3R", "triangle"},
        {"S3RS", "triangle"},
        {"R3D3", "triangle"},
        {"STRI65", "triangle6"},
        {"C3D8", "hexahedron"},
        {"C3D8H", "hexahedron"},
        {"C3D8I", "hexahedron"},
        {"C3D8IH", "hexahedron"},
        {"C3D8R", "hexahedron"},
        {"C3D8RH", "hexahedron"},
        {"C3D20", "hexahedron20"},
        {"C3D20H", "hexahedron20"},
        {"C3D20R", "hexahedron20"},
        {"C3D20RH", "hexahedron20"},
        {"C3D4H", "tetra"},
        {"C3D4", "tetra"},
        {"C3D10", "tetra10"},
        {"C3D10H", "tetra10"},
        {"C3D10I", "tetra10"},
        {"C3D10M", "tetra10"},
        {"C3D10MH", "tetra10"},
        {"C3D6", "wedge"},
        {"C3D15", "wedge15"},
        {"CAX4P", "quad"},
        {"CPE6", "triangle6"},
    };
    return t;
}

namespace {

/// Elements whose name starts with @ref mPrefix, and then a digit.
struct AbqFamily {
    std::string_view mPrefix;
    int mShape;           ///< 3 a solid, 2 a surface, 1 a line
    bool mOrder = false;  ///< the digit after the prefix is the order of a line element
};

const AbqFamily* abq_family(std::string_view Name) {
    static const std::array<AbqFamily, 40> families = {{
        {"C3D", 3},         {"DC3D", 3},         {"AC3D", 3},      {"COH3D", 3},
        {"SC", 3},          {"CSS", 3},          {"EC3D", 3},      {"CCL", 3},
        {"CPE", 2},         {"CPS", 2},          {"CAX", 2},       {"CGAX", 2},
        {"CPEG", 2},        {"DC2D", 2},         {"DCAX", 2},      {"AC2D", 2},
        {"ACAX", 2},        {"COH2D", 2},        {"COHAX", 2},     {"M3D", 2},
        {"R3D", 2},         {"SFM3D", 2},        {"S", 2},         {"DS", 2},
        {"STRI", 2},        {"T2D", 1},          {"T3D", 1},       {"R2D", 1},
        {"RAX", 1},         {"RB2D", 1},         {"RB3D", 1},      {"CAXA", 2},
        {"DC1D", 1},        {"B2", 1, true},     {"B3", 1, true},  {"PIPE2", 1, true},
        {"PIPE3", 1, true}, {"ELBOW3", 1, true}, {"SAX", 1, true}, {"DSAX", 1, true},
    }};
    for (const AbqFamily& f : families)
        if (!f.mPrefix.empty() && Name.size() > f.mPrefix.size() && Name.starts_with(f.mPrefix) &&
            std::isdigit(static_cast<unsigned char>(Name[f.mPrefix.size()])))
            return &f;
    return nullptr;
}

}  // namespace

std::string abaqus_cell_type(std::string_view Name, std::size_t NodeCount) {
    static const std::unordered_map<std::string, std::string> table = [] {
        std::unordered_map<std::string, std::string> m;
        for (const auto& [abq, type] : abaqus_type_table())
            m.emplace(abq, type);
        return m;
    }();
    const auto it = table.find(std::string(Name));
    if (it != table.end() &&
        cell_type_num_nodes(cell_type_from_name(it->second)) == static_cast<int>(NodeCount))
        return it->second;

    const AbqFamily* p_family = abq_family(Name);
    if (p_family == nullptr)
        return {};
    if (p_family->mShape == 3) {
        switch (NodeCount) {
            case 4:
                return "tetra";
            case 5:
                return "pyramid";
            case 6:
                return "wedge";
            case 8:
                return "hexahedron";
            case 10:
                return "tetra10";
            case 13:
                return "pyramid13";
            case 15:
                return "wedge15";
            case 20:
                return "hexahedron20";
            default:
                return {};
        }
    }
    if (p_family->mShape == 2) {
        switch (NodeCount) {
            case 3:
                return "triangle";
            case 4:
                return "quad";
            case 6:
                return "triangle6";
            case 8:
                return "quad8";
            case 9:
                return "quad9";
            default:
                return {};
        }
    }
    return NodeCount == 2 ? "line" : NodeCount == 3 ? "line3" : "";
}

std::string abaqus_named_cell_type(std::string_view Name) {
    for (const auto& [abq, type] : abaqus_type_table())
        if (abq == Name)
            return type;
    const AbqFamily* p_family = abq_family(Name);
    if (p_family == nullptr || Name.ends_with('V'))  // a variable number of nodes
        return {};
    std::size_t count = 0, k = p_family->mPrefix.size();
    for (; k < Name.size() && std::isdigit(static_cast<unsigned char>(Name[k])) && count < 100; ++k)
        count = count * 10 + static_cast<std::size_t>(Name[k] - '0');
    if (p_family->mOrder)  // B31, PIPE22, SAX1: the digit is the order, not the node count
        count = count == 1 || count == 3 ? 2 : count == 2 ? 3 : 0;
    return abaqus_cell_type(Name, count);
}

std::string abaqus_written_type(std::string_view CellType, bool Planar) {
    static const std::array<std::array<std::string_view, 3>, 14> names = {{
        // cell type, in space, in a plane: types CalculiX knows too, but for the ones marked
        {"line", "B31", "B21"},
        {"line3", "B32", "B22"},
        {"triangle", "S3", "CPS3"},
        {"triangle6", "STRI65", "CPS6"},  // CalculiX: S6
        {"quad", "S4", "CPS4"},
        {"quad8", "S8R", "CPS8"},
        {"quad9", "S9R5", "S9R5"},  // not in CalculiX
        {"tetra", "C3D4", "C3D4"},
        {"tetra10", "C3D10", "C3D10"},
        {"pyramid", "C3D5", "C3D5"},  // not in CalculiX
        {"wedge", "C3D6", "C3D6"},
        {"wedge15", "C3D15", "C3D15"},
        {"hexahedron", "C3D8", "C3D8"},
        {"hexahedron20", "C3D20", "C3D20"},
    }};
    for (const auto& row : names)
        if (row[0] == CellType)
            return std::string(row[Planar ? 2 : 1]);
    return {};
}

}  // namespace meshioplusplus::detail
