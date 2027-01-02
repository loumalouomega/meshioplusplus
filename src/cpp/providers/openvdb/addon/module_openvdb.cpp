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

#include "../../addon_module.hpp"

#include "meshioplusplus/providers.hpp"

#ifndef MESHIOPLUSPLUS_OPENVDB_VERSION
#define MESHIOPLUSPLUS_OPENVDB_VERSION "unknown"
#endif

namespace meshioplusplus {
namespace providers {
OpenVdbProvider make_openvdb_provider();
}  // namespace providers
}  // namespace meshioplusplus

static void register_openvdb() {
    if (!meshioplusplus::openvdb_provider())
        meshioplusplus::register_openvdb_provider(
            meshioplusplus::providers::make_openvdb_provider());
}

MESHIOPLUSPLUS_ADDON_MODULE(_openvdb, "OpenVDB (.vdb) sparse-volume reader and writer for meshio++",
                            register_openvdb, "__openvdb_version__", MESHIOPLUSPLUS_OPENVDB_VERSION)
