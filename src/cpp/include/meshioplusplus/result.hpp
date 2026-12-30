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
 * @file result.hpp
 * @brief Errors as values: `Result<T>`, `Error`, and the non-throwing
 *        `try_read`, `try_read_as`, `try_write` and `try_sniff`
 *        (roadmap 11.1).
 *
 * Every reader reports failure by throwing `ReadError` (`exceptions.hpp`), and
 * the throwing entry points (`registry_read`, `registry_write_ex`, the
 * per-format `read_*`/`write_*`) stay exactly as they are. These functions are
 * a pure addition beside them, for a caller who branches on failure, above all
 * on "this file is not this format", and would otherwise pay for an exception
 * per probe in its own code: each runs the same registry call and converts the
 * exception at the boundary, so no exception escapes them.
 *
 * `Result<T>` is the project's own type rather than `std::expected` (C++23): the
 * library's floor is C++20, and a type of its own needs no feature test and
 * reads the same with every standard library. Its spelling follows
 * `std::expected` (`has_value`, `value`, `error`, `value_or`, `operator*`), so a
 * caller can move to `std::expected` with a type alias later.
 *
 * `Error::mCode` is the C API's `mio_status`, one to one (`ErrorCode::Read` is
 * `MIO_ERR_READ`, and so on), and the C API's exception guard is built on
 * `error_from_exception`, so the two cannot drift.
 */

// System includes
#include <cstdint>
#include <exception>
#include <optional>
#include <string>
#include <type_traits>
#include <utility>
#include <variant>

// Project includes
#include "meshioplusplus/exceptions.hpp"  // IWYU pragma: export (value() throws them)
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"  // IWYU pragma: export
#include "meshioplusplus/read_options.hpp"
#include "meshioplusplus/write_options.hpp"

namespace meshioplusplus {

/**
 * @brief What kind of failure an `Error` is; the values are the C API's
 *        `mio_status` codes (`MIO_ERR_READ` = 1 ... `MIO_ERR_CANCELLED` = 7).
 */
enum class ErrorCode : std::uint8_t {
    Read = 1,             ///< `ReadError`: the input could not be parsed, or no reader takes it
    Write = 2,            ///< `WriteError`: the mesh could not be serialized
    InvalidArgument = 3,  ///< a bad argument (an empty path)
    NotFound = 4,         ///< nothing found: `try_sniff` on content no signature matches
    Unsupported = 5,      ///< `Unsupported`: valid, but deliberately not handled
    Internal = 6,         ///< any other exception, out-of-memory included
    Cancelled = 7         ///< `CancelledError`: cancelled through a progress context
};

/**
 * @brief A failure as a value.
 *
 * `mFormat` is the format the call resolved to (empty when it failed before
 * one was known). `mLine` is the 1-based line the reader named, or -1: readers
 * do not report positions structurally, so it is taken from a message that says
 * `line <n>` (the line-oriented readers do), and most messages do not.
 */
struct Error {
    ErrorCode mCode = ErrorCode::Internal;
    std::string mFormat;
    std::string mMessage;
    std::int64_t mLine = -1;

    /** @brief The message, as `what()` would have given it. */
    const std::string& Message() const noexcept { return mMessage; }
};

/**
 * @brief Convert an in-flight exception into an `Error`.
 *
 * The mapping is the C API's: `ReadError`, `WriteError`, `Unsupported` and
 * `CancelledError` to their own codes, `std::bad_alloc` and every other
 * exception to `Internal` (out-of-memory with the message
 * `"meshio++: out of memory"`). A null pointer gives `Internal` too.
 * @param pException typically `std::current_exception()` inside a `catch (...)`.
 * @param rFormat stored in `Error::mFormat`.
 */
MESHIOPLUSPLUS_API Error error_from_exception(const std::exception_ptr& pException,
                                              const std::string& rFormat = {});

/**
 * @brief Throw the exception an `Error` stands for (`ReadError` for `Read`,
 *        and so on; `std::runtime_error` for `Internal` and the codes with no
 *        exception of their own). What `Result::value()` does on an error.
 */
[[noreturn]] MESHIOPLUSPLUS_API void throw_error(const Error& rError);

/**
 * @brief A value of type @p T, or the `Error` that prevented it.
 *
 * Copyable and movable when @p T is. `value()` on an error throws the
 * exception the error stands for (`throw_error`), so a caller who wants the
 * throwing behaviour back gets it, with the same type and message.
 */
template <class T>
class Result {
    static_assert(!std::is_reference_v<T>, "Result<T&> is not supported");

public:
    /** @brief A success. */
    Result(T Value) : mStorage(std::in_place_index<0>, std::move(Value)) {}
    /** @brief A failure. */
    Result(Error Failure) : mStorage(std::in_place_index<1>, std::move(Failure)) {}

    bool has_value() const noexcept { return mStorage.index() == 0; }
    explicit operator bool() const noexcept { return has_value(); }

    /** @throws the exception the error stands for, when this holds one. */
    T& value() & {
        if (!has_value())
            throw_error(std::get<1>(mStorage));
        return std::get<0>(mStorage);
    }
    const T& value() const& {
        if (!has_value())
            throw_error(std::get<1>(mStorage));
        return std::get<0>(mStorage);
    }
    T&& value() && {
        if (!has_value())
            throw_error(std::get<1>(mStorage));
        return std::get<0>(std::move(mStorage));
    }

    /** @brief The error. Precondition: `!has_value()`. */
    const Error& error() const& { return std::get<1>(mStorage); }
    Error&& error() && { return std::get<1>(std::move(mStorage)); }

    /** @brief The value, or @p Fallback on an error. */
    template <class U>
    T value_or(U&& Fallback) const& {
        return has_value() ? std::get<0>(mStorage) : static_cast<T>(std::forward<U>(Fallback));
    }
    template <class U>
    T value_or(U&& Fallback) && {
        return has_value() ? std::get<0>(std::move(mStorage))
                           : static_cast<T>(std::forward<U>(Fallback));
    }

    /** @brief Unchecked access. Precondition: `has_value()`. */
    T& operator*() & { return std::get<0>(mStorage); }
    const T& operator*() const& { return std::get<0>(mStorage); }
    T* operator->() { return &std::get<0>(mStorage); }
    const T* operator->() const { return &std::get<0>(mStorage); }

private:
    std::variant<T, Error> mStorage;
};

/** @brief `Result<void>`: success carries nothing. */
template <>
class Result<void> {
public:
    /** @brief A success. */
    Result() = default;
    /** @brief A failure. */
    Result(Error Failure) : mError(std::move(Failure)) {}

    bool has_value() const noexcept { return !mError.has_value(); }
    explicit operator bool() const noexcept { return has_value(); }

    /** @throws the exception the error stands for, when this holds one. */
    void value() const {
        if (mError)
            throw_error(*mError);
    }

    /** @brief The error. Precondition: `!has_value()`. */
    // NOLINTNEXTLINE(bugprone-unchecked-optional-access): a precondition, as std::expected
    const Error& error() const& { return *mError; }

private:
    std::optional<Error> mError;
};

/**
 * @brief Read @p rPath, resolving its format from the extension (and, when the
 *        extension says nothing, from its content, as `mio_read` does).
 *
 * The non-throwing twin of `registry_read(rPath, resolve_format(rPath, ""),
 * rOptions)` with `mio_read`'s sniff fallback. Never throws: every failure,
 * an unknown extension included, comes back as an `Error`.
 */
MESHIOPLUSPLUS_API Result<Mesh> try_read(const std::string& rPath,
                                         const ReadOptions& rOptions = {}) noexcept;

/**
 * @brief Read @p rPath as format @p rFormat (an empty name resolves as
 *        `try_read` does). An unknown or compiled-out format is an `Error`
 *        with code `Read`, as `mio_read` reports it.
 */
MESHIOPLUSPLUS_API Result<Mesh> try_read_as(const std::string& rPath, const std::string& rFormat,
                                            const ReadOptions& rOptions = {}) noexcept;

/**
 * @brief Write @p rMesh to @p rPath, the non-throwing twin of
 *        `registry_write_ex` (an empty @p rFormat resolves from the extension).
 */
MESHIOPLUSPLUS_API Result<void> try_write(const std::string& rPath, const Mesh& rMesh,
                                          const std::string& rFormat = {},
                                          const WriteOptions& rOptions = {}) noexcept;

/**
 * @brief The format `sniff_format` recognises in @p rPath's content, or an
 *        `Error` with code `NotFound` when no signature matches (or the file
 *        cannot be opened, which `sniff_format` does not tell apart).
 */
MESHIOPLUSPLUS_API Result<std::string> try_sniff(const std::string& rPath) noexcept;

}  // namespace meshioplusplus
