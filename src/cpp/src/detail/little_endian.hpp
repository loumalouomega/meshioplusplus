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

#pragma once

/**
 * @file detail/little_endian.hpp
 * @brief Little-endian numbers in a byte buffer, whatever the host's order is:
 * `append_le` for the binary writers that build their output in memory, `load_le`
 * and `store_le` for one number at a pointer.
 *
 * A **core-private** header (not installed). Whole arrays go through
 * `detail/byteswap.hpp` instead.
 */

// System includes
#include <algorithm>
#include <array>
#include <bit>
#include <cstring>
#include <string>
#include <type_traits>

namespace meshioplusplus::detail {

/// Append the bytes of @p Value, least significant first.
template <class T>
inline void append_le(std::string& rOut, T Value) {
    static_assert(std::is_arithmetic_v<T>);
    std::array<unsigned char, sizeof(T)> bytes{};
    std::memcpy(bytes.data(), &Value, sizeof(T));
    if constexpr (std::endian::native == std::endian::big)
        std::reverse(bytes.begin(), bytes.end());
    rOut.append(reinterpret_cast<const char*>(bytes.data()), sizeof(T));
}

/// The number whose bytes, least significant first, start at @p pAt (of any alignment).
template <class T>
inline T load_le(const char* pAt) {
    static_assert(std::is_arithmetic_v<T>);
    std::array<char, sizeof(T)> bytes{};
    std::memcpy(bytes.data(), pAt, sizeof(T));
    if constexpr (std::endian::native == std::endian::big)
        std::reverse(bytes.begin(), bytes.end());
    T value;
    std::memcpy(&value, bytes.data(), sizeof(T));
    return value;
}

/// Write the bytes of @p Value at @p pAt, least significant first.
template <class T>
inline void store_le(char* pAt, T Value) {
    static_assert(std::is_arithmetic_v<T>);
    std::memcpy(pAt, &Value, sizeof(T));
    if constexpr (std::endian::native == std::endian::big)
        std::reverse(pAt, pAt + sizeof(T));
}

}  // namespace meshioplusplus::detail
