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
 * @file short_number.hpp
 * @brief The shortest decimal text of a double that reads back as it, optionally in a field of a
 *        given width.
 *
 * Not `std::to_chars`, whose floating-point overload libc++ lacks on some targets. The Python
 * twin is `_common.short_number`.
 */

// System includes
#include <cstddef>
#include <string>

// Project includes
#include "meshioplusplus/detail/fast_number.hpp"

namespace meshioplusplus::detail {

/**
 * @brief The shortest of `%.15g`, `%.16g` and `%.17g` that reads back as @p Value.
 * @param Value The number.
 * @param MaxWidth The most characters the text may have; 0 for no limit. A longer text loses
 *        digits until it fits. At least 8, which holds any double's magnitude.
 */
inline std::string short_number(double Value, std::size_t MaxWidth = 0) {
    char buf[40];
    int precision = 15;
    for (; precision < 17; ++precision) {
        snprintf_c(buf, sizeof(buf), "%.*g", precision, Value);
        if (stod_c(buf) == Value)
            break;
    }
    if (precision == 17)
        snprintf_c(buf, sizeof(buf), "%.17g", Value);
    std::string out = buf;
    while (MaxWidth > 0 && out.size() > MaxWidth && precision > 1) {
        snprintf_c(buf, sizeof(buf), "%.*g", --precision, Value);
        out = buf;
    }
    return out;
}

}  // namespace meshioplusplus::detail
