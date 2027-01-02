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
 * @file mcp.hpp
 * @brief A Model Context Protocol server for programs that embed meshio++.
 *
 * `McpServer` answers MCP's JSON-RPC 2.0 messages (`initialize`, `tools/list`,
 * `tools/call`, `ping`) with no Python and no transport of its own:
 * `HandleMessage` takes one message and returns the reply, so a host can carry
 * them over whatever it already has, and `ServeStdio` runs the newline-delimited
 * loop MCP clients start a process for.
 *
 * Its tools are the Python server's, by the same names, arguments and
 * descriptions: reading, conversion and inspection, and one per pipeline step,
 * all working on files. `AddTool` adds the host's own.
 *
 * With `McpOptions::mRoot` set, every path a tool is given must resolve inside
 * that directory, symbolic links followed. Without it, a client can read and
 * write whatever the process can. A format whose file names others (an XDMF's
 * heavy data, an include) is followed by its reader, which the root does not
 * confine.
 *
 * See `doc/mcp.md`.
 */

// System includes
#include <cstdint>
#include <functional>
#include <iosfwd>
#include <memory>
#include <string>
#include <string_view>
#include <vector>

// Project includes
#include "meshioplusplus/export.hpp"

namespace meshioplusplus {

/** @brief How an `McpServer` behaves. */
struct McpOptions {
    /// The directory every path must resolve inside, and relative paths start
    /// from; empty for no limit and the working directory.
    std::string mRoot;
    /// Bytes of parsed meshes kept between calls, least recently used dropped
    /// first. 0 keeps none; negative takes `MESHIOPLUSPLUS_MCP_CACHE_MB` from the
    /// environment, or 512 MiB.
    std::int64_t mCacheBytes = -1;
    /// The built-in tools to offer, by name; empty offers all.
    std::vector<std::string> mTools;
    /// What `initialize` reports as the server's name and version; empty for
    /// meshio++'s own.
    std::string mName;
    std::string mVersion;
    /// What `initialize` tells the model about the server; empty for meshio++'s own.
    std::string mInstructions;
};

/**
 * @brief An MCP server (see the file comment).
 *
 * Calls are serialized: any thread may call `HandleMessage`, one message runs at
 * a time. A tool callback runs on the thread that called `HandleMessage`, and may
 * call the server again, but not destroy it.
 */
class MESHIOPLUSPLUS_API McpServer {
public:
    /// Takes the call's arguments and returns its result, both JSON text. An
    /// exception becomes the call's error, which the client sees as its message.
    using ToolCallback = std::function<std::string(const std::string& rArguments)>;

    /// @throws std::invalid_argument when `mTools` names an unknown tool, or
    /// `mRoot` is not a directory.
    explicit McpServer(McpOptions options = {});
    ~McpServer();
    McpServer(const McpServer&) = delete;
    McpServer& operator=(const McpServer&) = delete;

    /**
     * @brief Offer a tool of the host's own.
     * @param rName its name, which no other tool may have.
     * @param rDescription what it does, for the model that chooses it.
     * @param rSchema the JSON Schema of its arguments, an object schema; empty for
     * no arguments. Arguments are checked against its `properties`, `type`,
     * `anyOf`, `items` and `required` before the callback runs.
     * @param callback runs it. An object it returns is also the result's
     * `structuredContent`.
     * @throws std::invalid_argument on a taken or empty name or a bad schema.
     */
    void AddTool(const std::string& rName, const std::string& rDescription,
                 const std::string& rSchema, ToolCallback callback);

    /// The names of the tools on offer, in `tools/list`'s order.
    std::vector<std::string> ToolNames() const;

    /**
     * @brief Answer one JSON-RPC message, or a batch of them.
     * @return the reply, one line of JSON; empty when none is due (a
     * notification). Errors are replies, never exceptions.
     */
    std::string HandleMessage(std::string_view Message);

    /// Answer the messages of @p rInput, one per line, on @p rOutput until it ends.
    void Serve(std::istream& rInput, std::ostream& rOutput);

    /**
     * @brief `Serve` over the process's standard input and output.
     *
     * While it runs, whatever a library prints to standard output goes to standard
     * error instead: the protocol owns the output.
     */
    void ServeStdio();

private:
    struct Impl;
    std::unique_ptr<Impl> mpImpl;
};

}  // namespace meshioplusplus
