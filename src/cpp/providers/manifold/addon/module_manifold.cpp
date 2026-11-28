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

#include <pybind11/pybind11.h>

#include "meshioplusplus/providers.hpp"
#include "meshioplusplus/version.hpp"

#ifndef MESHIOPLUSPLUS_MANIFOLD_VERSION
#define MESHIOPLUSPLUS_MANIFOLD_VERSION "unknown"
#endif

namespace meshioplusplus {
namespace providers {
BooleanProvider make_manifold_provider();
}  // namespace providers
}  // namespace meshioplusplus

PYBIND11_MODULE(_manifold, m) {
    m.doc() = "Manifold surface booleans for meshio++";
    if (!meshioplusplus::boolean_provider())
        meshioplusplus::register_boolean_provider(
            meshioplusplus::providers::make_manifold_provider());
    m.attr("__version__") = MESHIOPLUSPLUS_VERSION_STRING;
    m.attr("__manifold_version__") = MESHIOPLUSPLUS_MANIFOLD_VERSION;
}
