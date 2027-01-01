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
 * @file detail/mcp_internal.hpp
 * @brief What the MCP server's units share: the file layer (path sandbox and
 * read cache), the built-in tools and the argument check.
 *
 * Core-private (not installed).
 */

// System includes
#include <cstddef>
#include <cstdint>
#include <list>
#include <memory>
#include <string>

// Project includes
#include "json_value.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/read_options.hpp"

namespace meshioplusplus::detail {

/// The files a server's tools may touch, and the meshes read from them lately.
class McpFiles {
public:
    /// A parsed input. A shared one is the cache's: read it, or clone it.
    struct Loaded {
        std::shared_ptr<Mesh> mpMesh;
        bool mShared = false;
    };

    McpFiles(const std::string& rRoot, std::int64_t CacheBytes);

    /**
     * @brief The absolute path a client's path names, symbolic links followed.
     * @param rPath as the client gave it; a relative one starts at the root.
     * @param MustExist refuse a path with no file or directory.
     * @param ForWrite create its parent directories.
     * @throws std::invalid_argument when it leaves the root.
     */
    std::string Resolve(const std::string& rPath, bool MustExist = false,
                        bool ForWrite = false) const;

    /// Read a resolved path, from the cache when the file has not changed.
    /// An empty format is resolved from the name, then the content.
    Loaded Load(const std::string& rPath, const std::string& rFormat, const ReadOptions& rOptions);

    /// `Load`'s mesh as the caller's own.
    Mesh LoadOwned(const std::string& rPath, const std::string& rFormat,
                   const ReadOptions& rOptions);

    /// Drop what was read from a resolved path.
    void Forget(const std::string& rPath);

private:
    struct Entry {
        std::string mKey;
        std::string mPath;
        std::shared_ptr<Mesh> mpMesh;
        std::size_t mBytes = 0;
    };

    std::string mRoot;
    std::size_t mLimit = 0;
    std::size_t mBytes = 0;
    /// Most recently used first.
    std::list<Entry> mEntries;
};

struct McpToolRow;

/// Every built-in tool, in the Python server's order.
const std::vector<McpToolRow>& mcp_builtin_tools();

/// Run a built-in tool on checked arguments.
JsonValue mcp_run_builtin(const McpToolRow& rTool, const JsonValue& rArguments, McpFiles& rFiles);

/// Check arguments against an object schema (`properties`, `required`, `type`,
/// `anyOf`, `items`), making whole-valued numbers integers where it says so.
/// @throws std::invalid_argument naming the argument.
void mcp_check_arguments(const JsonValue& rSchema, JsonValue& rArguments);

/// Make a report one any JSON parser takes and a model can hold: every NaN and
/// infinity becomes null, and a list of more than 1000 plain values an object with
/// its `size` and its first values as `preview`.
/// @returns how many numbers became null.
std::size_t mcp_make_strict(JsonValue& rValue);

}  // namespace meshioplusplus::detail
