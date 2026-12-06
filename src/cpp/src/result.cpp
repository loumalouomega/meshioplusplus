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

// System includes
#include <cctype>
#include <cstdint>
#include <exception>
#include <new>
#include <stdexcept>
#include <string>
#include <string_view>

// Project includes
#include "meshioplusplus/result.hpp"

#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/operations/sniff.hpp"
#include "meshioplusplus/registry.hpp"

namespace meshioplusplus {

namespace {

/** @brief The first `line <n>` a message names (1-based), or -1. */
std::int64_t result_line_in_message(const std::string& rMessage) {
    constexpr std::string_view word = "line ";
    for (std::size_t at = rMessage.find(word); at != std::string::npos;
         at = rMessage.find(word, at + 1)) {
        // A whole word: "line", not the tail of "spline" or "outline".
        if (at > 0 && std::isalpha(static_cast<unsigned char>(rMessage[at - 1])))
            continue;
        std::size_t pos = at + word.size();
        std::int64_t value = 0;
        std::size_t digits = 0;
        while (pos < rMessage.size() && std::isdigit(static_cast<unsigned char>(rMessage[pos])) &&
               digits < 18) {
            value = value * 10 + (rMessage[pos] - '0');
            ++pos;
            ++digits;
        }
        if (digits > 0)
            return value;
    }
    return -1;
}

Error result_make(ErrorCode Code, const std::string& rFormat, const char* pMessage) {
    Error out;
    out.mCode = Code;
    out.mFormat = rFormat;
    out.mMessage = pMessage ? pMessage : "";
    out.mLine = result_line_in_message(out.mMessage);
    return out;
}

/** @brief `error_from_exception` for the current exception, never throwing. */
Error result_current(const std::string& rFormat) noexcept {
    try {
        return error_from_exception(std::current_exception(), rFormat);
    } catch (...) {
        // Building the Error itself failed (out of memory): an empty message
        // allocates nothing.
        Error out;
        out.mCode = ErrorCode::Internal;
        return out;
    }
}

/** @brief `rFormat`, or the extension default, or a content sniff. */
std::string result_resolve_read(const std::string& rPath, const std::string& rFormat) {
    try {
        return resolve_format(rPath, rFormat);
    } catch (const ReadError&) {
        if (!rFormat.empty())
            throw;
        std::string sniffed = sniff_format(rPath);
        if (sniffed.empty())
            throw;
        return sniffed;
    }
}

}  // namespace

Error error_from_exception(const std::exception_ptr& pException, const std::string& rFormat) {
    if (!pException)
        return result_make(ErrorCode::Internal, rFormat, "meshio++: unknown error");
    try {
        std::rethrow_exception(pException);
    } catch (const ReadError& e) {
        return result_make(ErrorCode::Read, rFormat, e.what());
    } catch (const WriteError& e) {
        return result_make(ErrorCode::Write, rFormat, e.what());
    } catch (const Unsupported& e) {
        return result_make(ErrorCode::Unsupported, rFormat, e.what());
    } catch (const CancelledError& e) {
        return result_make(ErrorCode::Cancelled, rFormat, e.what());
    } catch (const std::bad_alloc&) {
        return result_make(ErrorCode::Internal, rFormat, "meshio++: out of memory");
    } catch (const std::exception& e) {
        return result_make(ErrorCode::Internal, rFormat, e.what());
    } catch (...) {
        return result_make(ErrorCode::Internal, rFormat, "meshio++: unknown error");
    }
}

void throw_error(const Error& rError) {
    switch (rError.mCode) {
        case ErrorCode::Read:
            throw ReadError(rError.mMessage);
        case ErrorCode::Write:
            throw WriteError(rError.mMessage);
        case ErrorCode::Unsupported:
            throw Unsupported(rError.mMessage);
        case ErrorCode::Cancelled:
            throw CancelledError(rError.mMessage);
        case ErrorCode::InvalidArgument:
            throw std::invalid_argument(rError.mMessage);
        case ErrorCode::NotFound:
        case ErrorCode::Internal:
        default:
            throw std::runtime_error(rError.mMessage);
    }
}

Result<Mesh> try_read(const std::string& rPath, const ReadOptions& rOptions) noexcept {
    return try_read_as(rPath, std::string(), rOptions);
}

Result<Mesh> try_read_as(const std::string& rPath, const std::string& rFormat,
                         const ReadOptions& rOptions) noexcept {
    std::string fmt;
    try {
        if (rPath.empty())
            return result_make(ErrorCode::InvalidArgument, rFormat, "meshio++: path is empty");
        fmt = result_resolve_read(rPath, rFormat);
        if (!registry_readers().count(fmt) && !registry_reader_supports_options(fmt))
            return result_make(ErrorCode::Read, fmt,
                               registry_unknown_format_message(fmt, /*ForWrite=*/false).c_str());
        return registry_read(rPath, fmt, rOptions);
    } catch (...) {
        return result_current(fmt.empty() ? rFormat : fmt);
    }
}

Result<void> try_write(const std::string& rPath, const Mesh& rMesh, const std::string& rFormat,
                       const WriteOptions& rOptions) noexcept {
    std::string fmt;
    try {
        if (rPath.empty())
            return result_make(ErrorCode::InvalidArgument, rFormat, "meshio++: path is empty");
        fmt = resolve_write_format(rPath, rFormat);
        if (!registry_writers().count(fmt))
            return result_make(ErrorCode::NotFound, fmt,
                               registry_unknown_format_message(fmt, /*ForWrite=*/true).c_str());
        registry_write_ex(rPath, rMesh, fmt, rOptions);
        return {};
    } catch (...) {
        return result_current(fmt.empty() ? rFormat : fmt);
    }
}

Result<std::string> try_sniff(const std::string& rPath) noexcept {
    try {
        if (rPath.empty())
            return result_make(ErrorCode::InvalidArgument, {}, "meshio++: path is empty");
        std::string fmt = sniff_format(rPath);
        if (fmt.empty())
            return result_make(ErrorCode::NotFound, {},
                               ("meshio++: no format signature matches '" + rPath + "'").c_str());
        return fmt;
    } catch (...) {
        return result_current({});
    }
}

}  // namespace meshioplusplus
