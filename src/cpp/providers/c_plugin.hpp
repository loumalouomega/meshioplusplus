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
 * @file providers/c_plugin.hpp
 * @brief A provider written in C++ exported through the C plugin contract
 *        (`plugin_api.h`): the plugin's half, of which detail/c_plugin_host.hpp is
 *        the host's.
 *
 * Each `export_*` keeps the provider for the life of the process and registers
 * callbacks that translate the structs, catch every exception and allocate the
 * results through the host. A plugin is one `plugin/plugin_<name>.cpp` with
 * MESHIOPLUSPLUS_C_PLUGIN, linked with this file and its own copy of the core
 * (cmake/plugins.cmake).
 */

// System includes
#include <cstddef>
#include <cstdint>

// Project includes
#include "meshioplusplus/plugin_api.h"
#include "meshioplusplus/providers.hpp"

namespace meshioplusplus::providers {

/// @param IsDefault Whether it becomes the mesher `backend="auto"` uses.
std::int32_t export_provider(const mio_plugin_host& rHost, TetMesherProvider Provider,
                             bool IsDefault = true);
std::int32_t export_provider(const mio_plugin_host& rHost, QuadRemesherProvider Provider);
std::int32_t export_provider(const mio_plugin_host& rHost, GraphPartitionerProvider Provider);
std::int32_t export_provider(const mio_plugin_host& rHost, BooleanProvider Provider);
std::int32_t export_provider(const mio_plugin_host& rHost, CrsProvider Provider);
std::int32_t export_provider(const mio_plugin_host& rHost, RemesherProvider Provider);
std::int32_t export_provider(const mio_plugin_host& rHost, OpenVdbProvider Provider);
std::int32_t export_provider(const mio_plugin_host& rHost, ViewerProvider Provider);

/// The entry point's body: checks the host and exports what @p pMake returns.
template <class T>
std::int32_t init_c_plugin(const mio_plugin_host* pHost, char* pError, std::size_t ErrorSize,
                           T (*pMake)()) noexcept {
    if (!pHost || pHost->struct_size < sizeof(mio_plugin_host) ||
        pHost->api_version != MIO_PLUGIN_API_VERSION)
        return mio_plugin_set_error(pError, ErrorSize, MIO_PLUGIN_ERR_UNSUPPORTED,
                                    "the host speaks another version of the plugin contract");
    try {
        const std::int32_t status = export_provider(*pHost, pMake());
        if (status != MIO_PLUGIN_OK)
            mio_plugin_set_error(pError, ErrorSize, status, "the host refused the provider");
        return status;
    } catch (...) {
        return mio_plugin_set_error(pError, ErrorSize, MIO_PLUGIN_ERR_INTERNAL,
                                    "the provider could not be made");
    }
}

}  // namespace meshioplusplus::providers

/// Defines a plugin's entry point; `Make` returns the provider.
#define MESHIOPLUSPLUS_C_PLUGIN(Make)                                                         \
    extern "C" MIO_PLUGIN_EXPORT std::int32_t mio_plugin_init_v1(                             \
        const mio_plugin_host* pHost, char* pError, std::size_t ErrorSize) {                  \
        return meshioplusplus::providers::init_c_plugin(pHost, pError, ErrorSize, &(Make));   \
    }
