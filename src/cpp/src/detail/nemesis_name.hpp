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
 * @file detail/nemesis_name.hpp
 * @brief Parse Nemesis partitioned Exodus filenames (`<base>.<N>.<p>`).
 *
 * Kept out of `<regex>` because libstdc++'s `std::regex` compiler collides with
 * old COW `std::string` symbols exported by Kitware's ParaView 5.13 `pvpython`.
 */

#include <algorithm>
#include <cstddef>
#include <string_view>

namespace meshioplusplus::detail {

inline bool nemesis_all_digits(std::string_view s) noexcept {
    return !s.empty() &&
           std::all_of(s.begin(), s.end(), [](unsigned char c) { return c >= '0' && c <= '9'; });
}

inline bool nemesis_iequals(std::string_view a, std::string_view b) noexcept {
    if (a.size() != b.size())
        return false;
    for (std::size_t i = 0; i < a.size(); ++i) {
        auto ca = static_cast<unsigned char>(a[i]);
        auto cb = static_cast<unsigned char>(b[i]);
        if (ca >= 'A' && ca <= 'Z')
            ca = static_cast<unsigned char>(ca - 'A' + 'a');
        if (cb >= 'A' && cb <= 'Z')
            cb = static_cast<unsigned char>(cb - 'A' + 'a');
        if (ca != cb)
            return false;
    }
    return true;
}

/// Split `<base>.<N>.<p>` where `<base>` ends with `.e`, `.exo`, `.ex2`, `.g`, or
/// `.gen` (case-insensitive) and `N`, `p` are non-empty ASCII digit sequences.
inline bool parse_nemesis_member(std::string_view name, std::string_view& rBase,
                                 std::string_view& rCount, std::string_view& rPiece) noexcept {
    const std::size_t pos2 = name.rfind('.');
    if (pos2 == std::string_view::npos)
        return false;
    const std::string_view piece = name.substr(pos2 + 1);
    if (!nemesis_all_digits(piece))
        return false;

    const std::string_view prefix1 = name.substr(0, pos2);
    const std::size_t pos1 = prefix1.rfind('.');
    if (pos1 == std::string_view::npos)
        return false;
    const std::string_view count = prefix1.substr(pos1 + 1);
    if (!nemesis_all_digits(count))
        return false;

    const std::string_view base = prefix1.substr(0, pos1);
    const std::size_t ext_dot = base.rfind('.');
    if (ext_dot == std::string_view::npos)
        return false;
    const std::string_view ext = base.substr(ext_dot + 1);
    if (!nemesis_iequals(ext, "e") && !nemesis_iequals(ext, "exo") &&
        !nemesis_iequals(ext, "ex2") && !nemesis_iequals(ext, "g") && !nemesis_iequals(ext, "gen"))
        return false;

    rBase = base;
    rCount = count;
    rPiece = piece;
    return true;
}

inline bool is_nemesis_member(std::string_view name) noexcept {
    std::string_view base;
    std::string_view count;
    std::string_view piece;
    return parse_nemesis_member(name, base, count, piece);
}

}  // namespace meshioplusplus::detail
