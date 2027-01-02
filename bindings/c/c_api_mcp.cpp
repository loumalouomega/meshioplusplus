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

// The MCP server entry points: see the section of that name in meshioplusplus.h.

// System includes
#include <cstdint>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

// Project includes
#include "c_api_internal.hpp"
#include "meshioplusplus/mcp.hpp"

using namespace meshioplusplus::capi;

struct mio_mcp_server {
    meshioplusplus::McpServer mServer;
    std::string mReply;
};

struct mio_mcp_reply {
    std::optional<std::string> mJson;
    std::optional<std::string> mError;
};

static_assert(sizeof(mio_mcp_opts) == 88, "mio_mcp_opts is part of the C ABI");

namespace {

std::string capi_mcp_text(const char* pText) {
    return pText ? pText : "";
}

}  // namespace

extern "C" {

void mio_mcp_opts_init(mio_mcp_opts* opts) {
    if (!opts)
        return;
    *opts = mio_mcp_opts{};
    opts->cache_bytes = -1;
}

mio_mcp_server* mio_mcp_server_create(const mio_mcp_opts* opts) {
    return capi_guarded_null<mio_mcp_server>([&]() {
        meshioplusplus::McpOptions options;
        if (opts) {
            options.mRoot = capi_mcp_text(opts->root);
            options.mCacheBytes = opts->cache_bytes;
            options.mName = capi_mcp_text(opts->name);
            options.mVersion = capi_mcp_text(opts->version);
            options.mInstructions = capi_mcp_text(opts->instructions);
            if (opts->tools && opts->num_tools < 1)
                throw std::invalid_argument("meshio++: mcp: 'tools' needs at least one name");
            for (std::int64_t i = 0; opts->tools && i < opts->num_tools; ++i)
                options.mTools.push_back(capi_mcp_text(opts->tools[i]));
        }
        return new mio_mcp_server{meshioplusplus::McpServer(std::move(options)), {}};
    });
}

void mio_mcp_server_free(mio_mcp_server* server) {
    delete server;
}

mio_status mio_mcp_server_handle(mio_mcp_server* server, const char* message, int64_t message_len,
                                 const char** reply, int64_t* reply_len) {
    return guarded([&]() -> mio_status {
        capi_require_arg(server, "server");
        capi_require_arg(message, "message");
        capi_require_arg(reply, "reply");
        const std::string_view text =
            message_len < 0 ? std::string_view(message)
                            : std::string_view(message, static_cast<std::size_t>(message_len));
        // A callback may call this function: only the last reply stays.
        server->mReply = server->mServer.HandleMessage(text);
        *reply = server->mReply.c_str();
        if (reply_len)
            *reply_len = static_cast<std::int64_t>(server->mReply.size());
        return MIO_OK;
    });
}

mio_status mio_mcp_server_add_tool(mio_mcp_server* server, const char* name,
                                   const char* description, const char* schema, mio_mcp_tool_fn fn,
                                   void* user_data) {
    return guarded([&]() -> mio_status {
        capi_require_arg(server, "server");
        capi_require_arg(name, "name");
        capi_require_arg(fn, "fn");
        server->mServer.AddTool(name, capi_mcp_text(description), capi_mcp_text(schema),
                                [fn, user_data](const std::string& rArguments) {
                                    mio_mcp_reply reply;
                                    fn(rArguments.c_str(), user_data, &reply);
                                    if (reply.mError)
                                        throw std::runtime_error(*reply.mError);
                                    if (!reply.mJson)
                                        throw std::runtime_error("the tool gave no result");
                                    return *std::move(reply.mJson);
                                });
        return MIO_OK;
    });
}

void mio_mcp_reply_json(mio_mcp_reply* reply, const char* json) {
    guarded([&]() -> mio_status {
        if (reply && json)
            reply->mJson = json;
        return MIO_OK;
    });
}

void mio_mcp_reply_error(mio_mcp_reply* reply, const char* message) {
    guarded([&]() -> mio_status {
        if (reply)
            reply->mError = capi_mcp_text(message);
        return MIO_OK;
    });
}

mio_status mio_mcp_server_serve_stdio(mio_mcp_server* server) {
    return guarded([&]() -> mio_status {
        capi_require_arg(server, "server");
        server->mServer.ServeStdio();
        return MIO_OK;
    });
}

}  // extern "C"
