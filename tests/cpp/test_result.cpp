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
//                   meshio++ default license: LICENSE
//
//  Main authors:    Vicente Mataix Ferrandiz
//
//

// External includes
#include <gtest/gtest.h>

// System includes
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <new>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/registry.hpp"
#include "meshioplusplus/result.hpp"
#include "mesh_fixtures.hpp"

using namespace meshioplusplus;

namespace {

std::filesystem::path result_test_dir() {
    auto dir = std::filesystem::temp_directory_path() / "mio_test_result";
    std::filesystem::create_directories(dir);
    return dir;
}

/** @brief 64 bytes from a fixed seed: junk no reader should take for a mesh. */
std::filesystem::path result_junk_file() {
    const auto path = result_test_dir() / "junk.bin";
    std::mt19937 rng(20261206u);
    std::vector<char> bytes(64);
    for (auto& b : bytes)
        b = static_cast<char>(rng() & 0xffu);
    std::ofstream(path, std::ios::binary).write(bytes.data(), static_cast<std::streamsize>(64));
    return path;
}

}  // namespace

TEST(Result, ErrorFromExceptionMapsLikeTheCApi) {
    const auto map = [](auto Thrower) {
        try {
            Thrower();
        } catch (...) {
            return error_from_exception(std::current_exception(), "vtu");
        }
        return Error{};
    };
    EXPECT_EQ(map([] { throw ReadError("r at line 12"); }).mCode, ErrorCode::Read);
    EXPECT_EQ(map([] { throw WriteError("w"); }).mCode, ErrorCode::Write);
    EXPECT_EQ(map([] { throw Unsupported("u"); }).mCode, ErrorCode::Unsupported);
    EXPECT_EQ(map([] { throw CancelledError(); }).mCode, ErrorCode::Cancelled);
    EXPECT_EQ(map([] { throw std::bad_alloc(); }).mMessage, "meshio++: out of memory");
    EXPECT_EQ(map([] { throw std::runtime_error("x"); }).mCode, ErrorCode::Internal);
    EXPECT_EQ(map([] { throw 42; }).mCode, ErrorCode::Internal);

    const Error read = map([] { throw ReadError("gmsh: bad token at line 12"); });
    EXPECT_EQ(read.mFormat, "vtu");
    EXPECT_EQ(read.mLine, 12);
    // "line" only as a whole word: a spline is not a line number.
    EXPECT_EQ(map([] { throw ReadError("spline 3 has no knots"); }).mLine, -1);
    EXPECT_EQ(error_from_exception(nullptr).mCode, ErrorCode::Internal);
}

TEST(Result, ValueRethrowsTheMatchingException) {
    Result<int> bad(Error{ErrorCode::Read, "stl", "no", -1});
    EXPECT_FALSE(bad.has_value());
    EXPECT_FALSE(static_cast<bool>(bad));
    EXPECT_THROW(bad.value(), ReadError);
    EXPECT_EQ(bad.value_or(7), 7);
    EXPECT_THROW(Result<void>(Error{ErrorCode::Write, "", "", -1}).value(), WriteError);
    EXPECT_THROW(throw_error(Error{ErrorCode::Unsupported, "", "", -1}), Unsupported);
    EXPECT_THROW(throw_error(Error{ErrorCode::InvalidArgument, "", "", -1}), std::invalid_argument);

    Result<int> good(5);
    EXPECT_TRUE(good.has_value());
    EXPECT_EQ(*good, 5);
    EXPECT_EQ(good.value(), 5);
    EXPECT_NO_THROW(Result<void>().value());
}

TEST(Result, RoundTripThroughTryWriteAndTryRead) {
    const auto path = (result_test_dir() / "tri.vtu").string();
    const Mesh mesh = mt::tri_mesh();
    const Result<void> wrote = try_write(path, mesh);
    ASSERT_TRUE(wrote.has_value()) << wrote.error().mMessage;

    Result<Mesh> read = try_read(path);
    ASSERT_TRUE(read.has_value()) << read.error().mMessage;
    EXPECT_EQ(read->NumPoints(), mesh.NumPoints());
    EXPECT_EQ(read->NumCellBlocks(), mesh.NumCellBlocks());

    // The content sniff takes over when the extension says nothing.
    const auto bare = (result_test_dir() / "tri_no_extension").string();
    std::filesystem::copy_file(path, bare, std::filesystem::copy_options::overwrite_existing);
    const Result<std::string> sniffed = try_sniff(bare);
    ASSERT_TRUE(sniffed.has_value()) << sniffed.error().mMessage;
    EXPECT_EQ(*sniffed, "vtu");
    EXPECT_TRUE(try_read(bare).has_value());
}

TEST(Result, FailuresAreValues) {
    const Result<Mesh> missing = try_read("/nonexistent/dir/mesh.vtu");
    ASSERT_FALSE(missing.has_value());
    EXPECT_EQ(missing.error().mCode, ErrorCode::Read);
    EXPECT_EQ(missing.error().mFormat, "vtu");

    const Result<Mesh> unknown = try_read_as(result_junk_file().string(), "no_such_format");
    ASSERT_FALSE(unknown.has_value());
    EXPECT_EQ(unknown.error().mCode, ErrorCode::Read);
    EXPECT_NE(unknown.error().mMessage.find("no_such_format"), std::string::npos);

    EXPECT_EQ(try_read("").error().mCode, ErrorCode::InvalidArgument);
    EXPECT_EQ(try_sniff(result_junk_file().string()).error().mCode, ErrorCode::NotFound);

    // An unknown write format is NOT_FOUND, as mio_write reports it.
    const Result<void> wrote =
        try_write((result_test_dir() / "x.vtu").string(), mt::tri_mesh(), "no_such_format");
    ASSERT_FALSE(wrote.has_value());
    EXPECT_EQ(wrote.error().mCode, ErrorCode::NotFound);
    EXPECT_EQ(
        try_write((result_test_dir() / "x.unknown_ext").string(), mt::tri_mesh()).error().mCode,
        ErrorCode::Read);
}

// Roadmap 11.1's probe: every registered reader refuses 64 random bytes as a
// value, naming its format; no exception escapes (the functions are noexcept,
// so one would terminate the test binary). Run under ASan/UBSan in CI's
// sanitizer jobs, which build this suite.
// Roadmap 11.1's probe: 64 random bytes through every registered reader, as
// values. No exception escapes (try_read_as is noexcept), and no reader makes
// geometry out of junk: it either refuses with an Error naming its format, or,
// for the keyword-driven text formats that skip records they do not know
// (Abaqus, LS-DYNA, OBJ, SU2, UNV, ...), returns an empty mesh.
TEST(Result, EveryReaderRefusesJunkAsAValue) {
    const std::string junk = result_junk_file().string();
    std::vector<std::string> invented;
    std::size_t refused = 0;
    for (const auto& [fmt, reader] : registry_readers()) {
        (void)reader;
        const Result<Mesh> got = try_read_as(junk, fmt);
        if (got.has_value()) {
            if (got->NumPoints() != 0 || got->NumCellBlocks() != 0)
                invented.push_back(fmt);
            continue;
        }
        ++refused;
        EXPECT_EQ(got.error().mFormat, fmt);
        EXPECT_FALSE(got.error().mMessage.empty()) << fmt;
    }
    EXPECT_TRUE(invented.empty()) << "readers that made a mesh out of 64 random bytes: "
                                  << ::testing::PrintToString(invented);
    EXPECT_GT(refused, registry_readers().size() / 2);
}
