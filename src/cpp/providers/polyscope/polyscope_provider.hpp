// SPDX-License-Identifier: MIT
/**
 * @file polyscope_provider.hpp
 * @brief Polyscope as the viewer of `view` and `screenshot`.
 *
 * Linked into the native CLI with `-DMESHIOPLUSPLUS_WITH_POLYSCOPE=ON`, or built as
 * the plugin `meshioplusplus_plugin_polyscope`; never part of the core library, so
 * nothing else in the project can acquire an OpenGL dependency through it.
 */
#pragma once

#include "meshioplusplus/providers.hpp"

namespace meshioplusplus::providers {

/// The viewer named `polyscope`. Makes no window and loads no OpenGL by itself.
ViewerProvider make_polyscope_viewer();

}  // namespace meshioplusplus::providers
