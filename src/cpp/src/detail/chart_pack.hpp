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
 * @file detail/chart_pack.hpp
 * @brief Packing the charts of a texture atlas against their outlines rather
 * than their boxes: the horizon packing of Levy, Petitjean, Ray and Maillot
 * ("Least squares conformal maps for automatic texture atlas generation",
 * SIGGRAPH 2002), with several orientations per chart (64 of a single one, down
 * to 2 past 4096) and a search over the width and the order.
 *
 * A chart is turned to its smallest box, cut into columns, and dropped where it
 * raises the skyline the least; concave outlines nest. The columns cover the
 * chart conservatively, a gap wider than it is, so two charts are
 * never closer than the gap.
 *
 * A **core-private** header: nothing installed names it. Charts are placed
 * largest first, ties by index, so the result is the same for any number of
 * threads.
 */

// System includes
#include <array>
#include <cstddef>
#include <vector>

namespace meshioplusplus::detail {

/// A chart to pack: its points, moved in place, and the segments of its outline.
struct PackChart {
    std::vector<double>* mpU = nullptr;
    std::vector<double>* mpV = nullptr;
    std::vector<std::array<std::size_t, 2>> mOutline;
};

/// Turn a chart so that its bounding box is the smallest there is, wider than
/// tall, with its lower corner at the origin. Returns the box's two edges.
std::array<double, 2> chart_smallest_box(std::vector<double>& rU, std::vector<double>& rV);

/**
 * @brief Place the charts at least @p Gap apart in the smallest square found.
 * @return the side of that square, which holds every chart from the origin on.
 */
double chart_pack_skyline(std::vector<PackChart>& rCharts, double Gap);

}  // namespace meshioplusplus::detail
