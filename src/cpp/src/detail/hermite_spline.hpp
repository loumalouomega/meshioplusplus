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
 * @file detail/hermite_spline.hpp
 * @brief Interpolating piecewise-cubic curves through stations at given
 * parameters, for many columns at once (roadmap 16.2): the rail of
 * `sweep_path` and every node's path in `loft`.
 *
 * The curve is kept in Hermite form, one value and one slope per station, so
 * the two kinds differ in their slopes alone:
 *
 *  - `CatmullRom`: the slope of the parabola through a station and its two
 *    neighbours (the chord's slope at an open end), C1 and local;
 *  - `Cubic`: the slopes that make the second derivative continuous (a cubic
 *    B-spline with a simple knot at every station), with a vanishing second
 *    derivative at an open end, C2; a tridiagonal solve, cyclic when closed.
 *
 * A closed curve has `K` stations and `K + 1` parameters, the last where it
 * reaches the first station again. A **core-private** header; serial,
 * deterministic.
 */

// System includes
#include <cstddef>
#include <vector>

namespace meshioplusplus::detail {

enum class HermiteKind { CatmullRom, Cubic };

/**
 * @brief The slopes at the stations.
 * @param rT increasing parameters: `K`, or `K + 1` for a closed curve.
 * @param rY the values, station-major: `K * Columns`.
 * @param Columns values per station.
 */
std::vector<double> hermite_slopes(HermiteKind Kind, const std::vector<double>& rT,
                                   const std::vector<double>& rY, std::size_t Columns, bool Closed);

/// The value at `T` in span `Span` (between stations `Span` and `Span + 1`,
/// the last of a closed curve ending at station 0), and its derivative when
/// @p pD is not null; `Columns` entries each.
void hermite_eval(const std::vector<double>& rT, const std::vector<double>& rY,
                  const std::vector<double>& rSlopes, std::size_t Columns, std::size_t Span,
                  double T, double* pX, double* pD = nullptr);

}  // namespace meshioplusplus::detail
