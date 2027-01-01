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

// The `_core` binding of the native MCP server. The Python server stays the one
// the package runs; this is how its tests compare the two.
#include <cstdint>
#include <memory>
#include <string>
#include <utility>
#include <vector>

// External includes
#include <pybind11/functional.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

// Project includes
#include "meshioplusplus/mcp.hpp"
#include "_core_internal.hpp"

namespace meshioplusplus_py {

void bind_core_mcp(py::module_& m) {
    using meshioplusplus::McpServer;
    py::class_<McpServer>(m, "McpServer")
        .def(py::init([](const std::string& rRoot, std::int64_t CacheBytes,
                         std::vector<std::string> tools) {
                 meshioplusplus::McpOptions options;
                 options.mRoot = rRoot;
                 options.mCacheBytes = CacheBytes;
                 options.mTools = std::move(tools);
                 return std::make_unique<McpServer>(std::move(options));
             }),
             py::arg("root") = "", py::arg("cache_bytes") = -1,
             py::arg("tools") = std::vector<std::string>{})
        .def("add_tool", &McpServer::AddTool, py::arg("name"), py::arg("description"),
             py::arg("schema"), py::arg("callback"), py::call_guard<py::gil_scoped_release>())
        // A call that waits for the server must let go of the GIL: a callback the
        // server is running on another thread takes it back.
        .def("tool_names", &McpServer::ToolNames, py::call_guard<py::gil_scoped_release>())
        .def(
            "handle",
            [](McpServer& rServer, const std::string& rMessage) {
                return core_nogil([&] { return rServer.HandleMessage(rMessage); });
            },
            py::arg("message"));
}

}  // namespace meshioplusplus_py
