//  License:         MIT License
//                   SPDX-License-Identifier: MIT
//                   meshio++ default license: LICENSE

/**
 * @file fuzz_mcp.cpp
 * @brief libFuzzer harness for the MCP server's message handler
 * (`McpServer::HandleMessage`): any text gets either no reply or one line that is
 * itself JSON, and never an exception.
 *
 * The server sees an empty directory and a few tools that only read, so an input
 * cannot write a file or ask for a large mesh.
 */

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <filesystem>
#include <string>
#include <string_view>

#include "detail/json_value.hpp"
#include "meshioplusplus/mcp.hpp"

namespace {

meshioplusplus::McpServer& fuzz_server() {
    static meshioplusplus::McpServer* p_server = [] {
        const std::filesystem::path root =
            std::filesystem::temp_directory_path() / "meshioplusplus_fuzz_mcp";
        std::filesystem::create_directories(root);
        meshioplusplus::McpOptions options;
        options.mRoot = root.string();
        options.mTools = {"formats", "sniff", "info", "quality", "diff"};
        auto* p_new = new meshioplusplus::McpServer(options);
        p_new->AddTool("echo", "Its arguments.",
                       R"({"type":"object","properties":{"n":{"type":"integer"},)"
                       R"("names":{"type":"array","items":{"type":"string"}},)"
                       R"("at":{"anyOf":[{"type":"number"},{"type":"null"}]}},"required":["n"]})",
                       [](const std::string& rArguments) { return rArguments; });
        return p_new;
    }();
    return *p_server;
}

[[noreturn]] void finding(const char* pWhat, const std::string& rText) {
    std::fprintf(stderr, "meshio++ mcp fuzz finding: %s: %s\n", pWhat, rText.c_str());
    std::abort();
}

}  // namespace

extern "C" int LLVMFuzzerTestOneInput(const uint8_t* pData, size_t Size) {
    if (Size > (1U << 16))
        return 0;
    std::string reply;
    try {
        reply = fuzz_server().HandleMessage(
            std::string_view(reinterpret_cast<const char*>(pData), Size));
    } catch (const std::exception& exc) {
        finding("an exception", exc.what());
    }
    if (reply.empty())
        return 0;
    if (reply.find('\n') != std::string::npos)
        finding("a line break", reply);
    try {
        (void)meshioplusplus::detail::parse_json(reply, "mcp", false);
    } catch (const std::exception& exc) {
        finding("a reply that is not JSON", exc.what());
    }
    return 0;
}
