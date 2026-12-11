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
 * @file detail/subprocess.hpp
 * @brief Run an installed program as a separate process (roadmap 7.7.2, the
 * external tetrahedral meshers): find it on `PATH`, run it with an argument
 * vector (no shell), its output sent to a log file, and wait for it.
 *
 * Core-internal. Compiled out under Emscripten, where `subprocess_available()`
 * is false and running throws `Unsupported`.
 */

// System includes
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

namespace meshioplusplus::detail {

/// Options for `run_process_ex`.
struct ProcessOptions {
    /// Maximum runtime in milliseconds; at most 0 waits indefinitely.
    std::int32_t mTimeoutMs = 0;
    /// Environment variables set in the child process only (name, value).
    std::vector<std::pair<std::string, std::string>> mEnvOverrides;
};

/// Result of `run_process_ex`.
struct ProcessResult {
    /// Process exit code, or -1 if terminated by signal / timeout.
    int mExitCode = -1;
    /// True if the child was killed because `mTimeoutMs` elapsed.
    bool mTimedOut = false;
};

/// Whether this build can start processes.
bool subprocess_available() noexcept;

/// The full path of the program @p rName: the environment variable
/// @p pOverride when it is set (and names a file), else the first match on
/// `PATH` (with `.exe` on Windows); empty when there is none.
std::string find_executable(const std::string& rName, const char* pOverride = nullptr);

/// Runs @p rArgv (`rArgv[0]` the program's full path) in @p rWorkDir, standard
/// output and error appended to @p rLogPath, and waits. Returns the exit code
/// (-1 when the process ended by a signal). Throws `std::runtime_error` when it
/// cannot start.
int run_process(const std::vector<std::string>& rArgv, const std::string& rWorkDir,
                const std::string& rLogPath);

/// Runs @p rArgv with timeout and optional child-only environment overrides.
ProcessResult run_process_ex(const std::vector<std::string>& rArgv, const std::string& rWorkDir,
                             const std::string& rLogPath, const ProcessOptions& rOptions = {});

/// A fresh, empty directory under the system temporary directory, named after
/// @p rTag; the caller removes it.
std::string make_temp_dir(const std::string& rTag);

}  // namespace meshioplusplus::detail
