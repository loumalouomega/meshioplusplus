// SPDX-License-Identifier: MIT
/// @file viewers.cpp
/// @brief Implementation of viewers.hpp.

#include "viewers.hpp"

#include <cstdlib>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef MESHIOPLUSPLUS_HAS_POLYSCOPE
#include "../providers/polyscope/polyscope_provider.hpp"
#endif

namespace meshioplusplus::cli {

std::shared_ptr<const ViewerProvider> find_viewer(const std::string& rName) {
#ifdef MESHIOPLUSPLUS_HAS_POLYSCOPE
    // Once: a test or a plugin may replace it afterwards.
    static const bool s_registered = [] {
        add_viewer(providers::make_polyscope_viewer());
        return true;
    }();
    static_cast<void>(s_registered);
#endif
    if (!rName.empty())
        return viewer(rName);
    const std::vector<std::string> names = viewer_names();
    return names.empty() ? nullptr : viewer(names.front());
}

bool has_display() {
#if defined(_WIN32) || defined(__APPLE__)
    return true;
#else
    for (const char* name : {"DISPLAY", "WAYLAND_DISPLAY"}) {
        const char* const p_value = std::getenv(name);
        if (p_value && *p_value)
            return true;
    }
    return false;
#endif
}

std::string view_backend(const std::string& rBackend, bool HasDisplay, bool HasTerminal) {
    if (rBackend == "terminal")
        return rBackend;
    const bool any = rBackend == "auto";
    const auto p_viewer = find_viewer(any ? "" : rBackend);
    if (any && HasTerminal && !(p_viewer && HasDisplay))
        return "terminal";
    if (p_viewer)
        return p_viewer->mName;
    if (any || rBackend == "polyscope")
        throw std::runtime_error(
            "view: no viewer here; name the folder of the release's "
            "meshioplusplus-cli-plugins in MESHIOPLUSPLUS_PLUGIN_PATH, rebuild with "
            "-DMESHIOPLUSPLUS_WITH_POLYSCOPE=ON (and `git submodule update --init "
            "--recursive`), or draw it in this terminal with `meshioplusplus snapshot "
            "INFILE -`");
    std::string known = "auto, terminal";
    for (const std::string& r_name : viewer_names())
        known += ", " + r_name;
    throw std::runtime_error("view: unknown backend '" + rBackend + "' (expected " + known + ")");
}

}  // namespace meshioplusplus::cli
