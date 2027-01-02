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

// detail/stack_thread.hpp: the core's own threads have the stack it says they
// have, which matters where the platform's default is small (128 KiB on musl,
// 512 KiB on macOS).

// System includes
#include <array>
#include <atomic>
#include <chrono>
#include <cstddef>
#include <memory>
#include <system_error>
#include <thread>
#include <utility>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "../../src/cpp/src/detail/stack_thread.hpp"
#include "meshioplusplus/parallel.hpp"

namespace {

namespace mio = meshioplusplus;

/// Uses `Frames` times 2 KiB of stack and returns `Frames`. Every frame is
/// touched (a larger one could step over the guard page), and each call gets the
/// address of its caller's, so that no optimizer turns the recursion into a loop.
std::size_t stt_descend(std::size_t Frames, const volatile char* pAbove = nullptr) {
    volatile char page[2 * 1024];
    page[0] = 1;
    page[sizeof(page) - 1] = pAbove ? pAbove[0] : page[0];
    const std::size_t below = Frames > 1 ? stt_descend(Frames - 1, page) : 0;
    return below + static_cast<std::size_t>(page[sizeof(page) - 1]);
}

/// 2 MiB: under the default of glibc and over musl's and macOS's.
constexpr std::size_t kSttFrames = 1024;

}  // namespace

TEST(StackThread, ABodyMayUseMegabytesOfStack) {
#if defined(_WIN32) || defined(__EMSCRIPTEN__)
    GTEST_SKIP() << "the platform's own default stack";
#endif
    std::size_t depth = 0;
    mio::detail::StackThread thread([&depth] { depth = stt_descend(kSttFrames); });
    thread.join();
    EXPECT_EQ(depth, kSttFrames);
}

TEST(StackThread, TheWorkersOfParallelForMayToo) {
#if !defined(MESHIOPLUSPLUS_PARALLEL_THREADS) || defined(_WIN32) || defined(__EMSCRIPTEN__)
    GTEST_SKIP() << "needs the THREADS backend's own workers";
#else
    mio::detail::threads_set_concurrency(2);
    std::array<std::size_t, 2> depth{};
    std::atomic<int> arrived{0};
    mio::parallel_for(
        depth.size(),
        [&](std::size_t i) {
            // The caller runs iterations too: hold the first participant until
            // the second is there, so that one of the two is a worker.
            ++arrived;
            const auto until = std::chrono::steady_clock::now() + std::chrono::seconds(10);
            while (arrived < 2 && std::chrono::steady_clock::now() < until)
                std::this_thread::yield();
            depth[i] = stt_descend(kSttFrames);
        },
        1);
    mio::detail::threads_set_concurrency(0);
    EXPECT_EQ(depth[0], kSttFrames);
    EXPECT_EQ(depth[1], kSttFrames);
#endif
}

TEST(StackThread, MovesAndJoinsLikeAThread) {
    std::atomic<int> ran{0};
    // A body that can only be moved.
    auto p_value = std::make_unique<int>(3);
    mio::detail::StackThread thread([&ran, p = std::move(p_value)] { ran += *p; });
    EXPECT_TRUE(thread.joinable());
    mio::detail::StackThread other(std::move(thread));
    EXPECT_FALSE(thread.joinable());  // NOLINT(bugprone-use-after-move): what a move leaves
    thread = std::move(other);
    ASSERT_TRUE(thread.joinable());
    thread.join();
    EXPECT_FALSE(thread.joinable());
    EXPECT_EQ(ran.load(), 3);
    EXPECT_THROW(thread.join(), std::system_error);
}
