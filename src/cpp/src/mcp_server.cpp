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
// System includes
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <istream>
#include <memory>
#include <mutex>
#include <ostream>
#include <stdexcept>
#include <streambuf>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#if defined(_WIN32)
#include <io.h>
#elif !defined(__EMSCRIPTEN__)
#include <unistd.h>
#endif

// Project includes
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/mcp.hpp"
#include "meshioplusplus/version.hpp"
#include "detail/json_value.hpp"
#include "detail/mcp_internal.hpp"
#include "detail/mcp_tools_table.hpp"

namespace meshioplusplus {

using detail::JsonValue;

namespace {

/// The protocol revisions this server speaks, newest first.
constexpr const char* kMcpProtocols[] = {"2025-11-25", "2025-06-18", "2025-03-26", "2024-11-05"};

// JSON-RPC 2.0's error codes.
constexpr int kMcpParseError = -32700;
constexpr int kMcpInvalidRequest = -32600;
constexpr int kMcpMethodNotFound = -32601;
constexpr int kMcpInvalidParams = -32602;

/// A JSON-RPC error: what went wrong with the request itself, not in a tool.
struct McpError : std::runtime_error {
    int mCode;
    McpError(int Code, const std::string& rWhat) : std::runtime_error(rWhat), mCode(Code) {}
};

std::string mcp_reply(const JsonValue& rId, const char* pMember, JsonValue Body) {
    JsonValue out = JsonValue::Object();
    out.Add("jsonrpc", JsonValue::String("2.0"));
    out.Add("id", rId);
    out.Add(pMember, std::move(Body));
    return detail::write_json(out, 0);
}

std::string mcp_error_reply(const JsonValue& rId, int Code, const std::string& rWhat) {
    JsonValue error = JsonValue::Object();
    error.Add("code", JsonValue::Integer(Code));
    error.Add("message", JsonValue::String(rWhat));
    return mcp_reply(rId, "error", std::move(error));
}

/// A tool's result, or with @p Failed its error: the text, and an object as the
/// structured content too.
JsonValue mcp_tool_result(std::string Text, const JsonValue* pStructured, bool Failed) {
    JsonValue item = JsonValue::Object();
    item.Add("type", JsonValue::String("text"));
    item.Add("text", JsonValue::String(std::move(Text)));
    JsonValue out = JsonValue::Object();
    out.Add("content", JsonValue::Array()).Push(std::move(item));
    if (pStructured && pStructured->IsObject())
        out.Add("structuredContent", *pStructured);
    out.Add("isError", JsonValue::Boolean(Failed));
    return out;
}

/// The message as `"meshio++: mcp: "` errors read, whatever threw it.
std::string mcp_what(const std::exception& rError) {
    const std::string what = rError.what();
    return what.empty() ? "the tool failed" : what;
}

/// A stream buffer over a file descriptor, for the output `ServeStdio` keeps
/// while standard output points elsewhere.
class McpFdBuffer : public std::streambuf {
public:
    explicit McpFdBuffer(int Fd) : mFd(Fd) {}

protected:
    int_type overflow(int_type c) override {
        if (traits_type::eq_int_type(c, traits_type::eof()))
            return traits_type::not_eof(c);
        const char byte = traits_type::to_char_type(c);
        return xsputn(&byte, 1) == 1 ? c : traits_type::eof();
    }

    std::streamsize xsputn(const char* pData, std::streamsize n) override {
        std::streamsize done = 0;
        while (done < n) {
#if defined(_WIN32)
            const auto wrote = ::_write(mFd, pData + done, static_cast<unsigned>(n - done));
#elif defined(__EMSCRIPTEN__)
            const std::streamsize wrote = 0;
#else
            const auto wrote = ::write(mFd, pData + done, static_cast<std::size_t>(n - done));
#endif
            if (wrote <= 0)
                break;
            done += static_cast<std::streamsize>(wrote);
        }
        return done;
    }

private:
    int mFd;
};

}  // namespace

struct McpServer::Impl {
    struct HostTool {
        std::string mName;
        std::string mDescription;
        JsonValue mSchema;
        ToolCallback mCallback;
    };

    McpOptions mOptions;
    detail::McpFiles mFiles;
    std::vector<const detail::McpToolRow*> mBuiltin;
    std::vector<HostTool> mHost;
    mutable std::recursive_mutex mMutex;

    explicit Impl(McpOptions options)
        : mOptions(std::move(options)), mFiles(mOptions.mRoot, mOptions.mCacheBytes) {
        for (const detail::McpToolRow& r_tool : detail::mcp_builtin_tools())
            if (mOptions.mTools.empty() || Wanted(r_tool.mName))
                mBuiltin.push_back(&r_tool);
        for (const std::string& r_name : mOptions.mTools)
            if (!Builtin(r_name))
                throw std::invalid_argument("meshio++: mcp: no tool named '" + r_name + "'");
    }

    bool Wanted(const std::string& rName) const {
        return std::find(mOptions.mTools.begin(), mOptions.mTools.end(), rName) !=
               mOptions.mTools.end();
    }

    const detail::McpToolRow* Builtin(const std::string& rName) const {
        const auto it =
            std::find_if(mBuiltin.begin(), mBuiltin.end(),
                         [&](const detail::McpToolRow* pTool) { return rName == pTool->mName; });
        return it == mBuiltin.end() ? nullptr : *it;
    }

    const HostTool* Host(const std::string& rName) const {
        const auto it = std::find_if(mHost.begin(), mHost.end(),
                                     [&](const HostTool& rTool) { return rName == rTool.mName; });
        return it == mHost.end() ? nullptr : &*it;
    }

    JsonValue Initialize(const JsonValue& rParams) const {
        const JsonValue* p_asked = rParams.Find("protocolVersion");
        std::string version = kMcpProtocols[0];
        for (const char* p_known : kMcpProtocols)
            if (p_asked && p_asked->IsString() && p_asked->mString == p_known)
                version = p_known;
        JsonValue out = JsonValue::Object();
        out.Add("protocolVersion", JsonValue::String(version));
        out.Add("capabilities", JsonValue::Object())
            .Add("tools", JsonValue::Object())
            .Add("listChanged", JsonValue::Boolean(false));
        JsonValue& r_info = out.Add("serverInfo", JsonValue::Object());
        r_info.Add("name",
                   JsonValue::String(mOptions.mName.empty() ? "meshioplusplus" : mOptions.mName));
        r_info.Add("version",
                   JsonValue::String(mOptions.mVersion.empty() ? MESHIOPLUSPLUS_VERSION_STRING
                                                               : mOptions.mVersion));
        out.Add("instructions", JsonValue::String(mOptions.mInstructions.empty()
                                                      ? detail::mcp_default_instructions()
                                                      : mOptions.mInstructions));
        return out;
    }

    JsonValue ListTools() const {
        JsonValue out = JsonValue::Object();
        JsonValue& r_tools = out.Add("tools", JsonValue::Array());
        const auto add = [&](const std::string& rName, const std::string& rDescription,
                             JsonValue Schema) {
            JsonValue& r_tool = r_tools.Push(JsonValue::Object());
            r_tool.Add("name", JsonValue::String(rName));
            r_tool.Add("description", JsonValue::String(rDescription));
            r_tool.Add("inputSchema", std::move(Schema));
        };
        for (const detail::McpToolRow* p_tool : mBuiltin)
            add(p_tool->mName, p_tool->mDescription,
                detail::parse_json(p_tool->mSchema, "mcp", /*Comments=*/false));
        for (const HostTool& r_tool : mHost)
            add(r_tool.mName, r_tool.mDescription, r_tool.mSchema);
        return out;
    }

    JsonValue CallTool(const JsonValue& rParams) {
        const JsonValue* p_name = rParams.Find("name");
        if (!p_name || !p_name->IsString())
            throw McpError(kMcpInvalidParams, "tools/call needs the tool's 'name'");
        const detail::McpToolRow* p_tool = Builtin(p_name->mString);
        const HostTool* p_host = p_tool ? nullptr : Host(p_name->mString);
        if (!p_tool && !p_host)
            throw McpError(kMcpInvalidParams, "Unknown tool: " + p_name->mString);
        const JsonValue* p_given = rParams.Find("arguments");
        JsonValue arguments = p_given && !p_given->IsNull() ? *p_given : JsonValue::Object();
        if (!arguments.IsObject())
            throw McpError(kMcpInvalidParams, "'arguments' must be an object");
        // A tool's failure is its result, which the model reads and can act on.
        try {
            if (p_tool) {
                detail::mcp_check_arguments(
                    detail::parse_json(p_tool->mSchema, "mcp", /*Comments=*/false), arguments);
                JsonValue report = detail::mcp_run_builtin(*p_tool, arguments, mFiles);
                const std::size_t replaced = detail::mcp_make_strict(report);
                if (replaced > 0)
                    report.Add("non_finite_replaced",
                               JsonValue::Integer(static_cast<std::int64_t>(replaced)));
                return mcp_tool_result(detail::write_json(report, 0), &report, false);
            }
            detail::mcp_check_arguments(p_host->mSchema, arguments);
            // A copy: the callback may add tools, which can move the list.
            const ToolCallback callback = p_host->mCallback;
            std::string text = callback(detail::write_json(arguments, 0));
            JsonValue result;
            try {
                result = detail::parse_json(text, "mcp", /*Comments=*/false);
            } catch (const ReadError&) {
                throw std::runtime_error("meshio++: mcp: tool '" + p_name->mString +
                                         "' did not return JSON");
            }
            return mcp_tool_result(std::move(text), &result, false);
        } catch (const std::exception& e) {
            return mcp_tool_result(mcp_what(e), nullptr, true);
        } catch (...) {
            return mcp_tool_result("the tool failed", nullptr, true);
        }
    }

    /// The reply to one message of a batch or on its own; empty when none is due.
    std::string HandleOne(const JsonValue& rMessage) {
        if (!rMessage.IsObject())
            return mcp_error_reply(JsonValue::Null(), kMcpInvalidRequest,
                                   "a message must be an object");
        const JsonValue* p_id = rMessage.Find("id");
        const JsonValue* p_method = rMessage.Find("method");
        const JsonValue* p_version = rMessage.Find("jsonrpc");
        const bool good_id = !p_id || p_id->IsString() || p_id->IsNumber();
        const JsonValue id = p_id && good_id ? *p_id : JsonValue::Null();
        // A reply to a request this server never sends.
        if (!p_method && p_id && (rMessage.Find("result") || rMessage.Find("error")))
            return "";
        if (!good_id || !p_method || !p_method->IsString() || !p_version ||
            !p_version->IsString() || p_version->mString != "2.0")
            return mcp_error_reply(id, kMcpInvalidRequest, "not a JSON-RPC 2.0 request");
        if (!p_id)
            return "";  // a notification
        const JsonValue* p_params = rMessage.Find("params");
        const JsonValue params = p_params ? *p_params : JsonValue::Object();
        const std::string& r_method = p_method->mString;
        try {
            if (!params.IsObject())
                throw McpError(kMcpInvalidParams, "'params' must be an object");
            if (r_method == "initialize")
                return mcp_reply(id, "result", Initialize(params));
            if (r_method == "ping")
                return mcp_reply(id, "result", JsonValue::Object());
            if (r_method == "tools/list")
                return mcp_reply(id, "result", ListTools());
            if (r_method == "tools/call")
                return mcp_reply(id, "result", CallTool(params));
            throw McpError(kMcpMethodNotFound, "Method not found: " + r_method);
        } catch (const McpError& e) {
            return mcp_error_reply(id, e.mCode, e.what());
        }
    }
};

McpServer::McpServer(McpOptions options) : mpImpl(std::make_unique<Impl>(std::move(options))) {}

McpServer::~McpServer() = default;

void McpServer::AddTool(const std::string& rName, const std::string& rDescription,
                        const std::string& rSchema, ToolCallback callback) {
    const std::lock_guard<std::recursive_mutex> lock(mpImpl->mMutex);
    if (rName.empty())
        throw std::invalid_argument("meshio++: mcp: a tool needs a name");
    if (mpImpl->Builtin(rName) || mpImpl->Host(rName))
        throw std::invalid_argument("meshio++: mcp: there is a tool named '" + rName + "' already");
    if (!callback)
        throw std::invalid_argument("meshio++: mcp: tool '" + rName + "' has no callback");
    JsonValue schema;
    try {
        schema = detail::parse_json(
            rSchema.empty() ? R"({"type":"object","properties":{}})" : std::string_view(rSchema),
            "mcp", /*Comments=*/false);
    } catch (const ReadError& e) {
        throw std::invalid_argument("meshio++: mcp: the schema of tool '" + rName +
                                    "' is not JSON: " + e.what());
    }
    const JsonValue* p_type = schema.Find("type");
    if (!p_type || !p_type->IsString() || p_type->mString != "object")
        throw std::invalid_argument("meshio++: mcp: the schema of tool '" + rName +
                                    "' must describe an object");
    mpImpl->mHost.push_back({rName, rDescription, std::move(schema), std::move(callback)});
}

std::vector<std::string> McpServer::ToolNames() const {
    const std::lock_guard<std::recursive_mutex> lock(mpImpl->mMutex);
    std::vector<std::string> names;
    names.reserve(mpImpl->mBuiltin.size() + mpImpl->mHost.size());
    for (const detail::McpToolRow* p_tool : mpImpl->mBuiltin)
        names.emplace_back(p_tool->mName);
    for (const Impl::HostTool& r_tool : mpImpl->mHost)
        names.push_back(r_tool.mName);
    return names;
}

std::string McpServer::HandleMessage(std::string_view Message) {
    const std::lock_guard<std::recursive_mutex> lock(mpImpl->mMutex);
    JsonValue message;
    try {
        message = detail::parse_json(Message, "mcp", /*Comments=*/false);
    } catch (const ReadError& e) {
        return mcp_error_reply(JsonValue::Null(), kMcpParseError, e.what());
    }
    if (!message.IsArray())
        return mpImpl->HandleOne(message);
    if (message.mItems.empty())
        return mcp_error_reply(JsonValue::Null(), kMcpInvalidRequest, "an empty batch");
    std::string out;
    for (const JsonValue& r_item : message.mItems) {
        const std::string reply = mpImpl->HandleOne(r_item);
        if (!reply.empty())
            out += (out.empty() ? "[" : ",") + reply;
    }
    return out.empty() ? out : out + "]";
}

void McpServer::Serve(std::istream& rInput, std::ostream& rOutput) {
    std::string line;
    while (std::getline(rInput, line)) {
        if (!line.empty() && line.back() == '\r')
            line.pop_back();
        if (line.empty())
            continue;
        const std::string reply = HandleMessage(line);
        if (reply.empty())
            continue;
        rOutput.write(reply.data(), static_cast<std::streamsize>(reply.size()));
        rOutput.put('\n');
        rOutput.flush();
        if (!rOutput)
            break;  // the client has gone
    }
}

void McpServer::ServeStdio() {
#if defined(__EMSCRIPTEN__)
    Serve(std::cin, std::cout);
#else
    std::cout.flush();
    (void)std::fflush(stdout);
#if defined(_WIN32)
    const int kept = ::_dup(1);
    const bool moved = kept >= 0 && ::_dup2(2, 1) == 0;
#else
    const int kept = ::dup(1);
    const bool moved = kept >= 0 && ::dup2(2, 1) >= 0;
#endif
    if (moved) {
        McpFdBuffer buffer(kept);
        std::ostream output(&buffer);
        Serve(std::cin, output);
        std::cout.flush();
        (void)std::fflush(stdout);
    } else {
        Serve(std::cin, std::cout);
    }
    if (kept >= 0) {
#if defined(_WIN32)
        ::_dup2(kept, 1);
        ::_close(kept);
#else
        ::dup2(kept, 1);
        ::close(kept);
#endif
    }
#endif
}

}  // namespace meshioplusplus
