// SPDX-License-Identifier: MIT
/**
 * @file viewers.hpp
 * @brief What `view` and `screenshot` draw with: a viewer of the provider registry
 *        (Polyscope, linked in or a plugin), the terminal, or the rasterizer.
 */
#ifndef MESHIOPLUSPLUS_CLI_VIEWERS_HPP
#define MESHIOPLUSPLUS_CLI_VIEWERS_HPP

#include <memory>
#include <string>

#include "meshioplusplus/providers.hpp"

namespace meshioplusplus::cli {

/// The viewer named @p rName, or with an empty name the first there is; null when
/// there is none. Registers the one this build links first.
std::shared_ptr<const ViewerProvider> find_viewer(const std::string& rName = "");

/// Whether a window can plausibly open: not on a Linux without `DISPLAY` and
/// `WAYLAND_DISPLAY`. The twin of `_viewer._has_display`.
bool has_display();

/**
 * @brief What `view --backend @p rBackend` means: a viewer's name, or `terminal`.
 *
 * `auto` is the first viewer when a window can open, else the terminal when there is
 * one, else the first viewer.
 *
 * @throws std::runtime_error when nothing can show the mesh, or for a name that no
 *         viewer has, saying what would bring Polyscope.
 */
std::string view_backend(const std::string& rBackend, bool HasDisplay, bool HasTerminal);

}  // namespace meshioplusplus::cli

#endif  // MESHIOPLUSPLUS_CLI_VIEWERS_HPP
