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
 * @file detail/stack_thread.hpp
 * @brief A thread with a stack of a known size. A **core-private** header: the
 * core starts its own threads through it, never with `std::thread`.
 *
 * `std::thread` takes the platform's default stack, which is 8 MiB on glibc
 * but 512 KiB on macOS and 128 KiB on musl (Alpine): code that recurses, or
 * keeps a large array on the stack, works on the main thread and crashes on a
 * worker there.
 */

// System includes
#include <cstddef>
#include <exception>
#include <memory>
#include <system_error>
#include <thread>
#include <type_traits>
#include <utility>

// `std::thread` stays where a stack is no free address space (WebAssembly,
// whose stacks come out of the heap) and on Windows, where the default is the
// program's own.
#if !defined(_WIN32) && !defined(__EMSCRIPTEN__)
#define MESHIOPLUSPLUS_STACK_THREAD_POSIX
#include <pthread.h>
#endif

namespace meshioplusplus::detail {

#if defined(MESHIOPLUSPLUS_STACK_THREAD_POSIX)

/// The stack of every thread the core starts: glibc's usual default.
inline constexpr std::size_t kThreadStackBytes = std::size_t{8} << 20;

/**
 * The part of `std::thread` the core uses: started by the constructor, joined
 * by the owner. As there, destroying or replacing a thread nobody joined
 * terminates the program, and a start the system refuses throws
 * `std::system_error`.
 */
class StackThread {
public:
    StackThread() = default;

    template <class TBody>
        requires(!std::is_same_v<std::remove_cvref_t<TBody>, StackThread>)
    explicit StackThread(TBody&& rrBody) {
        using Body = std::decay_t<TBody>;
        auto p_body = std::make_unique<Body>(std::forward<TBody>(rrBody));
        pthread_attr_t attributes;
        int error = pthread_attr_init(&attributes);
        if (error == 0) {
            error = pthread_attr_setstacksize(&attributes, kThreadStackBytes);
            if (error == 0)
                error = pthread_create(&mHandle, &attributes, &Run<Body>, p_body.get());
            pthread_attr_destroy(&attributes);
        }
        if (error != 0)
            throw std::system_error(error, std::generic_category(), "cannot start a thread");
        // The thread owns its body from here on.
        static_cast<void>(p_body.release());
        mJoinable = true;
    }

    StackThread(StackThread&& rOther) noexcept
        : mHandle(rOther.mHandle), mJoinable(std::exchange(rOther.mJoinable, false)) {}

    StackThread& operator=(StackThread&& rOther) noexcept {
        if (mJoinable)
            std::terminate();
        mHandle = rOther.mHandle;
        mJoinable = std::exchange(rOther.mJoinable, false);
        return *this;
    }

    ~StackThread() {
        if (mJoinable)
            std::terminate();
    }

    [[nodiscard]] bool joinable() const noexcept { return mJoinable; }

    void join() {
        if (!mJoinable)
            throw std::system_error(std::make_error_code(std::errc::invalid_argument));
        pthread_join(mHandle, nullptr);
        mJoinable = false;
    }

private:
    template <class TBody>
    static void* Run(void* pBody) noexcept {
        const std::unique_ptr<TBody> p_body(static_cast<TBody*>(pBody));
        (*p_body)();
        return nullptr;
    }

    pthread_t mHandle{};
    bool mJoinable = false;
};

#else

using StackThread = std::thread;

#endif

}  // namespace meshioplusplus::detail
