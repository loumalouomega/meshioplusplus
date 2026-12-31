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
 * @file detail/utf8.hpp
 * @brief Append one code point to a string as UTF-8, check a text for UTF-8, and make
 * UTF-8 of one that may be Latin-1.
 *
 * A **core-private** header: no installed header names it, and it adds
 * nothing to the API or the ABI.
 */

// System includes
#include <cstddef>
#include <cstdint>
#include <string>
#include <string_view>

namespace meshioplusplus {
namespace detail {

/**
 * @brief Append the UTF-8 encoding of a code point (1 to 4 bytes).
 * @param rOut String to append to.
 * @param Cp The code point; no surrogate or range check is made.
 */
inline void utf8_append(std::string& rOut, std::uint32_t Cp) {
    if (Cp < 0x80) {
        rOut += static_cast<char>(Cp);
    } else if (Cp < 0x800) {
        rOut += static_cast<char>(0xC0 | (Cp >> 6));
        rOut += static_cast<char>(0x80 | (Cp & 0x3F));
    } else if (Cp < 0x10000) {
        rOut += static_cast<char>(0xE0 | (Cp >> 12));
        rOut += static_cast<char>(0x80 | ((Cp >> 6) & 0x3F));
        rOut += static_cast<char>(0x80 | (Cp & 0x3F));
    } else {
        rOut += static_cast<char>(0xF0 | (Cp >> 18));
        rOut += static_cast<char>(0x80 | ((Cp >> 12) & 0x3F));
        rOut += static_cast<char>(0x80 | ((Cp >> 6) & 0x3F));
        rOut += static_cast<char>(0x80 | (Cp & 0x3F));
    }
}

/**
 * @brief Where a text stops being well-formed UTF-8 (overlong forms, surrogates
 * and code points past U+10FFFF included, as Python's strict decoder rejects them).
 * @param Text The bytes.
 * @return The offset of the first offending byte, or `npos`.
 */
inline std::size_t utf8_invalid_at(std::string_view Text) noexcept {
    const auto* p = reinterpret_cast<const unsigned char*>(Text.data());
    const std::size_t n = Text.size();
    for (std::size_t i = 0; i < n;) {
        const unsigned char c = p[i];
        if (c < 0x80) {
            ++i;
            continue;
        }
        std::size_t len = 0;
        unsigned char lo = 0x80, hi = 0xBF;  // the second byte's range
        if (c >= 0xC2 && c <= 0xDF) {
            len = 2;
        } else if (c >= 0xE0 && c <= 0xEF) {
            len = 3;
            if (c == 0xE0)
                lo = 0xA0;  // no overlong forms
            else if (c == 0xED)
                hi = 0x9F;  // no surrogates
        } else if (c >= 0xF0 && c <= 0xF4) {
            len = 4;
            if (c == 0xF0)
                lo = 0x90;
            else if (c == 0xF4)
                hi = 0x8F;  // nothing past U+10FFFF
        } else {
            return i;
        }
        if (i + len > n || p[i + 1] < lo || p[i + 1] > hi)
            return i;
        for (std::size_t k = 2; k < len; ++k)
            if (p[i + k] < 0x80 || p[i + k] > 0xBF)
                return i;
        i += len;
    }
    return std::string_view::npos;
}

/**
 * @brief A text of a file that does not say its encoding: as it is when that is UTF-8,
 * else taken as Latin-1.
 * @param Text The bytes.
 * @return The text as UTF-8.
 */
inline std::string utf8_or_latin1(std::string_view Text) {
    if (utf8_invalid_at(Text) == std::string_view::npos)
        return std::string(Text);
    std::string out;
    for (const char c : Text)
        utf8_append(out, static_cast<unsigned char>(c));
    return out;
}

}  // namespace detail
}  // namespace meshioplusplus
