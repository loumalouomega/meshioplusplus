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
 * @file operations/boundary_layer_curved.hpp
 * @brief Boundary layers from a quadratic surface (roadmap 16.1.3): the linear
 * layers of its corners, raised to quadratic cells whose nodes follow the
 * surface's.
 *
 * A **core-private** header: `boundary_layer` calls it, nothing installed names
 * it. The layers grow from the corners as they do from a linear surface. An
 * output edge that is a copy of a surface edge then gets its middle node where
 * the surface's own went, moved by the mean of its ends' moves, so every layer
 * keeps the wall's shape; an edge along the growth stays straight. The wall's
 * nodes are the surface's own. The cells are then checked by
 * `check_curved_jacobian`, and where one is not proved valid the middle nodes
 * off the wall and off the surface's open edges move (`untangle_curved`).
 */

// Project includes
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/operations/boundary_layer.hpp"

namespace meshioplusplus::detail {

/// Whether a face block of @p rSurface is of `triangle6`, `quad8` or `quad9`.
bool boundary_layer_is_curved(const Mesh& rSurface);

/// `boundary_layer` for such a surface.
BoundaryLayerResult boundary_layer_curved(const Mesh& rSurface,
                                          const BoundaryLayerOptions& rOptions);

}  // namespace meshioplusplus::detail
