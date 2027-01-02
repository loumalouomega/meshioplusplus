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

// The native MCP server: protocol, tools, path sandbox, read cache, host tools.
#include <chrono>
#include <cstdint>
#include <filesystem>
#include <sstream>
#include <stdexcept>
#include <string>
#include <system_error>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "meshioplusplus/mcp.hpp"
#include "meshioplusplus/operations/primitives.hpp"
#include "meshioplusplus/write_options.hpp"
#include "../../src/cpp/src/detail/json_value.hpp"

namespace fs = std::filesystem;

namespace {

using meshioplusplus::McpOptions;
using meshioplusplus::McpServer;
using meshioplusplus::detail::JsonValue;

class McpServerTest : public ::testing::Test {
protected:
    void SetUp() override {
        const auto* p_info = ::testing::UnitTest::GetInstance()->current_test_info();
        mBase = fs::temp_directory_path() /
                ("mio_mcp_" + std::string(p_info->name()) + "_" +
                 std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
        mRoot = mBase / "root";
        fs::create_directories(mRoot);
        WriteSphere(mRoot / "s.vtu", 1);
        WriteSphere(mBase / "outside.vtu", 1);
    }
    void TearDown() override {
        std::error_code error;
        fs::remove_all(mBase, error);
    }

    static void WriteSphere(const fs::path& rPath, int Subdivisions) {
        meshioplusplus::registry_write_ex(rPath.string(),
                                          meshioplusplus::icosa_sphere(1.0, Subdivisions), "", {});
    }

    McpServer Make(std::vector<std::string> tools = {}) const {
        McpOptions options;
        options.mRoot = mRoot.string();
        options.mTools = std::move(tools);
        return McpServer(std::move(options));
    }

    static JsonValue Send(McpServer& rServer, const std::string& rMessage) {
        const std::string reply = rServer.HandleMessage(rMessage);
        EXPECT_EQ(reply.find('\n'), std::string::npos);
        return reply.empty() ? JsonValue::Null()
                             : meshioplusplus::detail::parse_json(reply, "test");
    }

    /// The result of one tool call, its arguments as JSON.
    static JsonValue Call(McpServer& rServer, const std::string& rName,
                          const std::string& rArguments) {
        const JsonValue reply =
            Send(rServer, R"({"jsonrpc":"2.0","id":7,"method":"tools/call","params":{"name":")" +
                              rName + R"(","arguments":)" + rArguments + "}}");
        const JsonValue* p_result = reply.Find("result");
        EXPECT_NE(p_result, nullptr);
        return p_result ? *p_result : JsonValue::Null();
    }

    static bool Failed(const JsonValue& rResult) { return rResult.Find("isError")->mBool; }
    static std::string Text(const JsonValue& rResult) {
        return rResult.Find("content")->mItems.at(0).Find("text")->mString;
    }
    static std::int64_t Error(const JsonValue& rReply) {
        return rReply.Find("error")->Find("code")->mInteger;
    }
    static std::int64_t Points(const JsonValue& rResult) {
        return rResult.Find("structuredContent")->Find("num_points")->mInteger;
    }

    static std::string Quoted(const fs::path& rPath) {
        return meshioplusplus::detail::write_json(JsonValue::String(rPath.string()), 0);
    }

    fs::path mBase;
    fs::path mRoot;
};

TEST_F(McpServerTest, InitializeNegotiatesTheProtocol) {
    McpServer server = Make();
    const auto version = [&](const std::string& rAsked) {
        const JsonValue reply =
            Send(server, R"({"jsonrpc":"2.0","id":"a","method":"initialize","params":)"
                         R"({"protocolVersion":")" +
                             rAsked + R"("}})");
        EXPECT_EQ(reply.Find("id")->mString, "a");
        EXPECT_NE(reply.Find("result")->Find("capabilities")->Find("tools"), nullptr);
        EXPECT_FALSE(reply.Find("result")->Find("instructions")->mString.empty());
        return reply.Find("result")->Find("protocolVersion")->mString;
    };
    EXPECT_EQ(version("2024-11-05"), "2024-11-05");
    EXPECT_EQ(version("2025-06-18"), "2025-06-18");
    EXPECT_EQ(version("1999-01-01"), "2025-11-25");
    EXPECT_TRUE(
        server.HandleMessage(R"({"jsonrpc":"2.0","method":"notifications/initialized"})").empty());
    EXPECT_NE(Send(server, R"({"jsonrpc":"2.0","id":2,"method":"ping"})").Find("result"), nullptr);
}

TEST_F(McpServerTest, MalformedRequestsGetJsonRpcErrors) {
    McpServer server = Make();
    EXPECT_EQ(Error(Send(server, "{nope")), -32700);
    EXPECT_EQ(Error(Send(server, "[]")), -32600);
    EXPECT_EQ(Error(Send(server, "3")), -32600);
    EXPECT_EQ(Error(Send(server, R"({"id":1,"method":"ping"})")), -32600);
    EXPECT_EQ(Error(Send(server, R"({"jsonrpc":"2.0","id":[1],"method":"ping"})")), -32600);
    EXPECT_EQ(Error(Send(server, R"({"jsonrpc":"2.0","id":1,"method":"resources/list"})")), -32601);
    for (const char* p_params :
         {R"([1])", R"({})", R"({"name":"no_such_tool"})", R"({"name":"info","arguments":[]})"})
        EXPECT_EQ(Error(Send(server, std::string(R"({"jsonrpc":"2.0","id":1,)"
                                                 R"("method":"tools/call","params":)") +
                                         p_params + "}")),
                  -32602)
            << p_params;
    // Nesting past the parser's limit is an error, not a stack overflow.
    EXPECT_EQ(Error(Send(server, std::string(200000, '['))), -32700);
}

TEST_F(McpServerTest, ABatchIsAnsweredWithoutItsNotifications) {
    McpServer server = Make();
    const JsonValue reply = Send(server, R"([{"jsonrpc":"2.0","id":1,"method":"ping"},)"
                                         R"({"jsonrpc":"2.0","method":"notifications/cancelled"},)"
                                         R"({"jsonrpc":"2.0","id":2,"method":"ping"}])");
    ASSERT_EQ(reply.mItems.size(), 2U);
    EXPECT_EQ(reply.mItems[1].Find("id")->mInteger, 2);
    EXPECT_TRUE(server.HandleMessage(R"([{"jsonrpc":"2.0","method":"x"}])").empty());
}

TEST_F(McpServerTest, EveryListedToolHasAnObjectSchema) {
    McpServer server = Make();
    const JsonValue reply = Send(server, R"({"jsonrpc":"2.0","id":1,"method":"tools/list"})");
    const JsonValue& r_tools = *reply.Find("result")->Find("tools");
    ASSERT_EQ(r_tools.mItems.size(), server.ToolNames().size());
    EXPECT_GT(r_tools.mItems.size(), 150U);
    for (const JsonValue& r_tool : r_tools.mItems) {
        EXPECT_EQ(r_tool.Find("inputSchema")->Find("type")->mString, "object");
        EXPECT_FALSE(r_tool.Find("description")->mString.empty());
    }
}

TEST_F(McpServerTest, StepToolsWriteAndReport) {
    McpServer server = Make();
    const JsonValue result =
        Call(server, "refine", R"({"input_path":"s.vtu","output_path":"new/dir/r.vtu"})");
    ASSERT_FALSE(Failed(result)) << Text(result);
    EXPECT_EQ(Points(result), 162);
    EXPECT_TRUE(fs::exists(mRoot / "new" / "dir" / "r.vtu"));
    EXPECT_EQ(Points(Call(server, "info", R"({"input_path":"new/dir/r.vtu"})")), 162);
}

TEST_F(McpServerTest, ArgumentsAreCheckedAgainstTheSchema) {
    McpServer server = Make();
    const auto refused = [&](const std::string& rArguments, const std::string& rWhat) {
        const JsonValue result = Call(server, "refine", rArguments);
        EXPECT_TRUE(Failed(result));
        EXPECT_NE(Text(result).find(rWhat), std::string::npos) << Text(result);
    };
    refused(R"({"input_path":"s.vtu"})", "'output_path' is required");
    refused(R"({"input_path":"s.vtu","output_path":"r.vtu","level":1})", "unknown argument");
    refused(R"({"input_path":"s.vtu","output_path":"r.vtu","levels":"1"})", "must be integer");
    refused(R"({"input_path":"s.vtu","output_path":"r.vtu","levels":1.5})", "must be integer");
    refused(R"({"input_path":3,"output_path":"r.vtu"})", "must be string");
    // A whole number written as a float is an integer.
    EXPECT_FALSE(Failed(
        Call(server, "refine", R"({"input_path":"s.vtu","output_path":"r.vtu","levels":1.0})")));
}

TEST_F(McpServerTest, NoPathLeavesTheRoot) {
    McpServer server = Make();
    const auto reads = [&](const std::string& rPath) {
        const JsonValue result = Call(server, "info", R"({"input_path":)" + rPath + "}");
        if (Failed(result)) {
            EXPECT_NE(Text(result).find("outside the configured root"), std::string::npos)
                << Text(result);
        }
        return !Failed(result);
    };
    EXPECT_TRUE(reads(Quoted("s.vtu")));
    EXPECT_TRUE(reads(Quoted(mRoot / "s.vtu")));
    EXPECT_TRUE(reads(Quoted("none/../s.vtu")));
    EXPECT_FALSE(reads(Quoted("../outside.vtu")));
    EXPECT_FALSE(reads(Quoted(mBase / "outside.vtu")));
    // A sibling whose name starts with the root's.
    fs::create_directories(mBase / "root2");
    WriteSphere(mBase / "root2" / "s.vtu", 1);
    EXPECT_FALSE(reads(Quoted("../root2/s.vtu")));

    const JsonValue written =
        Call(server, "refine", R"({"input_path":"s.vtu","output_path":"../made/escape.vtu"})");
    EXPECT_TRUE(Failed(written));
    EXPECT_FALSE(fs::exists(mBase / "made"));
    // A zero byte would cut the name the system sees.
    const JsonValue cut = Call(server, "info", R"({"input_path":"s.vtu\u0000.stl"})");
    EXPECT_TRUE(Failed(cut));
    EXPECT_NE(Text(cut).find("zero byte"), std::string::npos);
}

TEST_F(McpServerTest, SymbolicLinksDoNotLeaveTheRoot) {
    std::error_code error;
    fs::create_symlink(mBase / "outside.vtu", mRoot / "link.vtu", error);
    if (error)
        GTEST_SKIP() << "no symbolic links here";
    fs::create_directory_symlink("..", mRoot / "up");
    fs::create_symlink(mBase / "not_yet.vtu", mRoot / "dangling.vtu");
    fs::create_symlink("s.vtu", mRoot / "inside.vtu");
    fs::create_symlink("loop.vtu", mRoot / "loop.vtu");
    McpServer server = Make();
    for (const char* p_path : {"link.vtu", "up/outside.vtu", "loop.vtu"})
        EXPECT_TRUE(Failed(Call(server, "info", R"({"input_path":)" + Quoted(p_path) + "}")))
            << p_path;
    EXPECT_FALSE(Failed(Call(server, "info", R"({"input_path":"inside.vtu"})")));
    for (const char* p_path : {"link.vtu", "up/new.vtu", "dangling.vtu"}) {
        const JsonValue result = Call(
            server, "smooth", R"({"input_path":"s.vtu","output_path":)" + Quoted(p_path) + "}");
        ASSERT_TRUE(Failed(result)) << p_path;
        EXPECT_NE(Text(result).find("outside the configured root"), std::string::npos);
    }
    EXPECT_FALSE(fs::exists(mBase / "not_yet.vtu"));
    EXPECT_FALSE(fs::exists(mBase / "new.vtu"));
}

TEST_F(McpServerTest, ARootReachedThroughALinkWorks) {
    std::error_code error;
    fs::create_directory_symlink(mRoot, mBase / "alias", error);
    if (error)
        GTEST_SKIP() << "no symbolic links here";
    McpOptions options;
    options.mRoot = (mBase / "alias").string() + "/";
    McpServer server(options);
    EXPECT_EQ(Points(Call(server, "info", R"({"input_path":"s.vtu"})")), 42);
    EXPECT_FALSE(Failed(
        Call(server, "info", R"({"input_path":)" + Quoted(mBase / "alias" / "s.vtu") + "}")));
}

TEST_F(McpServerTest, AChangedFileIsReadAgain) {
    McpServer server = Make();
    const auto points = [&] { return Points(Call(server, "stats", R"({"input_path":"s.vtu"})")); };
    EXPECT_EQ(points(), 42);
    EXPECT_EQ(points(), 42);
    WriteSphere(mRoot / "s.vtu", 2);
    EXPECT_EQ(points(), 162);
    // Another file renamed over it, its modification time the same.
    const auto time = fs::last_write_time(mRoot / "s.vtu");
    WriteSphere(mRoot / "t.vtu", 0);
    fs::last_write_time(mRoot / "t.vtu", time);
    fs::rename(mRoot / "t.vtu", mRoot / "s.vtu");
    EXPECT_EQ(points(), 12);
    // A step works on its own copy: the cached mesh stays as it was read.
    Call(server, "transform",
         R"({"input_path":"s.vtu","output_path":"moved.vtu","translate":[5,0,0]})");
    const JsonValue stats = Call(server, "stats", R"({"input_path":"s.vtu"})");
    EXPECT_LT(stats.Find("structuredContent")->Find("bbox_max")->mItems[0].mNumber, 2.0);
}

TEST_F(McpServerTest, OptionsNarrowAndRefuse) {
    McpServer server = Make({"info", "convert"});
    EXPECT_EQ(server.ToolNames().size(), 2U);
    EXPECT_EQ(Error(Send(server, R"({"jsonrpc":"2.0","id":1,"method":"tools/call",)"
                                 R"("params":{"name":"refine","arguments":{}}})")),
              -32602);
    EXPECT_THROW(Make({"no_such_tool"}), std::invalid_argument);
    McpOptions options;
    options.mRoot = (mRoot / "s.vtu").string();
    EXPECT_THROW(McpServer{options}, std::invalid_argument);
}

TEST_F(McpServerTest, AHostsOwnTools) {
    McpServer server = Make({"info"});
    const std::string schema =
        R"({"type":"object","properties":{"name":{"type":"string"}},"required":["name"]})";
    server.AddTool("boundary", "Set a boundary condition.", schema, [](const std::string& rArgs) {
        return R"({"set":)" +
               meshioplusplus::detail::parse_json(rArgs, "test").Find("name")->mString + "}";
    });
    server.AddTool("broken", "", "", [](const std::string&) { return std::string("not json"); });
    server.AddTool("throws", "", "", [](const std::string&) -> std::string {
        throw std::runtime_error("no licence");
    });
    server.AddTool("grows", "", "", [&](const std::string&) {
        for (int i = 0; i < 50; ++i)
            server.AddTool("t" + std::to_string(i), "", "",
                           [](const std::string&) { return std::string("1"); });
        return std::string("[1,2]");
    });
    const JsonValue set = Call(server, "boundary", R"({"name":"12"})");
    EXPECT_EQ(set.Find("structuredContent")->Find("set")->mInteger, 12);
    EXPECT_TRUE(Failed(Call(server, "boundary", "{}")));
    EXPECT_NE(Text(Call(server, "broken", "{}")).find("did not return JSON"), std::string::npos);
    EXPECT_EQ(Text(Call(server, "throws", "{}")), "no licence");
    EXPECT_EQ(Text(Call(server, "grows", "{}")), "[1,2]");
    EXPECT_EQ(server.ToolNames().size(), 55U);
    const auto none = [](const std::string&) { return std::string("1"); };
    EXPECT_THROW(server.AddTool("info", "", "", none), std::invalid_argument);
    EXPECT_THROW(server.AddTool("", "", "", none), std::invalid_argument);
    EXPECT_THROW(server.AddTool("bad", "", "{", none), std::invalid_argument);
    EXPECT_THROW(server.AddTool("bad", "", R"({"type":"array"})", none), std::invalid_argument);
    EXPECT_THROW(server.AddTool("bad", "", "", nullptr), std::invalid_argument);
}

TEST_F(McpServerTest, ServeAnswersLineByLine) {
    McpServer server = Make();
    std::istringstream in(
        "{\"jsonrpc\":\"2.0\",\"id\":1,\"method\":\"ping\"}\r\n\n"
        "{\"jsonrpc\":\"2.0\",\"method\":\"notifications/initialized\"}\n"
        "junk\n{\"jsonrpc\":\"2.0\",\"id\":2,\"method\":\"ping\"}");
    std::ostringstream out;
    server.Serve(in, out);
    std::istringstream lines(out.str());
    std::vector<std::string> replies;
    for (std::string line; std::getline(lines, line);)
        replies.push_back(line);
    ASSERT_EQ(replies.size(), 3U);
    EXPECT_EQ(replies[0], R"({"jsonrpc":"2.0","id":1,"result":{}})");
    EXPECT_NE(replies[1].find("-32700"), std::string::npos);
}

}  // namespace
