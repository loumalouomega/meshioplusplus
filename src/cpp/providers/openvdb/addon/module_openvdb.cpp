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

// The meshioplusplus-openvdb add-on's extension: importing it registers the
// OpenVDB provider with the base wheel's shared core (cmake/addon_openvdb.cmake).

#include <pybind11/pybind11.h>

#include "meshioplusplus/providers.hpp"
#include "meshioplusplus/version.hpp"

#ifndef MESHIOPLUSPLUS_OPENVDB_VERSION
#define MESHIOPLUSPLUS_OPENVDB_VERSION "unknown"
#endif

namespace meshioplusplus {
namespace providers {
OpenVdbProvider make_openvdb_provider();
}  // namespace providers
}  // namespace meshioplusplus

PYBIND11_MODULE(_openvdb, m) {
    m.doc() = "OpenVDB (.vdb) sparse-volume reader and writer for meshio++";
    if (!meshioplusplus::openvdb_provider())
        meshioplusplus::register_openvdb_provider(
            meshioplusplus::providers::make_openvdb_provider());
    m.attr("__version__") = MESHIOPLUSPLUS_VERSION_STRING;
    m.attr("__openvdb_version__") = MESHIOPLUSPLUS_OPENVDB_VERSION;
}
