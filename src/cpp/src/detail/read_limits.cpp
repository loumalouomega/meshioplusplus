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
// The bounds on what a file may expand to. See detail/read_limits.hpp.

// System includes
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <limits>
#include <string>
#include <system_error>

// Project includes
#include "read_limits.hpp"
#include "meshioplusplus/exceptions.hpp"

namespace meshioplusplus::detail {

namespace {

constexpr const char* kRlimAllocVariable = "MESHIOPLUSPLUS_MAX_READ_ALLOC_MB";
constexpr const char* kRlimLinksVariable = "MESHIOPLUSPLUS_ALLOW_EXTERNAL_LINKS";

}  // namespace

std::uint64_t expansion_limit(std::uint64_t Stored) {
    constexpr std::uint64_t most = std::numeric_limits<std::uint64_t>::max();
    // Read each time: a test or a host sets it while the library is loaded.
    if (const char* p_value = std::getenv(kRlimAllocVariable)) {
        char* p_end = nullptr;
        const unsigned long long mb = std::strtoull(p_value, &p_end, 10);
        if (p_end != p_value && *p_end == '\0')
            return mb == 0 || mb > (most >> 20) ? most : static_cast<std::uint64_t>(mb) << 20;
    }
    const std::uint64_t scaled = Stored > most / kReadLimitRatio ? most : Stored * kReadLimitRatio;
    return std::max(kReadLimitFloor, scaled);
}

void check_expansion_limit(std::uint64_t Expanded, std::uint64_t Limit, const std::string& rWhat) {
    if (Expanded > Limit)
        throw ReadError("meshio++: " + rWhat + " expands past the " + std::to_string(Limit >> 20) +
                        " MiB allowed for its stored size; set " + kRlimAllocVariable +
                        " to a larger number of MiB to read it anyway");
}

void check_expansion(std::uint64_t Expanded, std::uint64_t Stored, const std::string& rWhat) {
    check_expansion_limit(Expanded, expansion_limit(Stored), rWhat);
}

bool external_file_allowed(const std::string& rFile, const std::string& rTarget) {
    namespace fs = std::filesystem;
    if (const char* p_value = std::getenv(kRlimLinksVariable);
        p_value && std::string(p_value) == "1")
        return true;
    std::error_code ec;
    const fs::path target(rTarget);
    if (target.is_absolute() && !fs::exists(target, ec))
        return true;
    const fs::path base = fs::weakly_canonical(fs::path(rFile), ec).parent_path();
    if (ec)
        return false;
    const fs::path full = fs::weakly_canonical(target.is_absolute() ? target : base / target, ec);
    if (ec)
        return false;
    const fs::path relative = full.lexically_relative(base);
    return !relative.empty() && *relative.begin() != "..";
}

std::string external_file_refusal(const std::string& rFile, const std::string& rTarget) {
    return "meshio++: '" + rFile + "' refers to '" + rTarget +
           "', outside its own directory; set " + kRlimLinksVariable + "=1 to follow it";
}

}  // namespace meshioplusplus::detail
