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

// The meshioplusplus-manifold add-on's extension: importing it registers the
// Manifold provider with the base wheel's shared core (cmake/addon_manifold.cmake).

#include "../../addon_module.hpp"

#include "meshioplusplus/providers.hpp"

#ifndef MESHIOPLUSPLUS_MANIFOLD_VERSION
#define MESHIOPLUSPLUS_MANIFOLD_VERSION "unknown"
#endif

namespace meshioplusplus {
namespace providers {
BooleanProvider make_manifold_provider();
}  // namespace providers
}  // namespace meshioplusplus

static void register_manifold() {
    if (!meshioplusplus::boolean_provider())
        meshioplusplus::register_boolean_provider(
            meshioplusplus::providers::make_manifold_provider());
}

MESHIOPLUSPLUS_ADDON_MODULE(_manifold, "Manifold surface booleans for meshio++", register_manifold,
                            "__manifold_version__", MESHIOPLUSPLUS_MANIFOLD_VERSION)
