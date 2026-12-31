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
 * @file detail/read_limits.hpp
 * @brief What a reader may allocate for data the file does not hold byte for byte.
 *
 * A count in a header is checked against the file's size (`detail/parse_guard.hpp`).
 * Compressed data, unwritten HDF5 chunks and virtual datasets have no such bound: a
 * file of a few kilobytes can stand for terabytes. This is their bound, and where
 * another file an HDF5 file names may lie. Python twin: `_read_limits.py`.
 *
 * Core-private (not installed).
 */

// System includes
#include <cstdint>
#include <string>

namespace meshioplusplus::detail {

/// Any stream may expand to this many bytes.
inline constexpr std::uint64_t kReadLimitFloor = std::uint64_t{256} << 20;
/// Past the floor, to this many times its stored size: just over what deflate can
/// reach (1032), so no gzip, zip or zlib data is refused for its ratio.
inline constexpr std::uint64_t kReadLimitRatio = 1100;

/**
 * @brief The most bytes that @p Stored bytes of a file may expand to.
 *
 * `max(kReadLimitFloor, kReadLimitRatio * Stored)`, or what the environment
 * variable `MESHIOPLUSPLUS_MAX_READ_ALLOC_MB` says when it is set to a number of
 * MiB (0 for no limit).
 */
std::uint64_t expansion_limit(std::uint64_t Stored);

/**
 * @brief Throws ReadError when @p Expanded is past `expansion_limit(Stored)`.
 * @param pWhat What expands, for the message.
 */
void check_expansion(std::uint64_t Expanded, std::uint64_t Stored, const std::string& rWhat);

/// The same with the limit at hand, for a loop that grows its output.
void check_expansion_limit(std::uint64_t Expanded, std::uint64_t Limit, const std::string& rWhat);

/**
 * @brief Whether @p rTarget, a file named inside @p rFile, may be opened.
 *
 * True when it lies in the directory of @p rFile or below it, or when
 * `MESHIOPLUSPLUS_ALLOW_EXTERNAL_LINKS=1`. An absolute name that does not exist is
 * allowed too: HDF5 then looks for its last component beside @p rFile.
 */
bool external_file_allowed(const std::string& rFile, const std::string& rTarget);

/// The message of the `ReadError` for a target `external_file_allowed` refuses.
std::string external_file_refusal(const std::string& rFile, const std::string& rTarget);

}  // namespace meshioplusplus::detail
