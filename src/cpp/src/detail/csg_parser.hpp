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
 * @file detail/csg_parser.hpp
 * @brief Pure C++ parser for OpenSCAD `.csg` evaluated CSG trees (OCCT-free).
 *
 * OpenSCAD's `.csg` export is the fully evaluated model -- loops unrolled,
 * modules inlined, variables literalized, `if` branches collapsed, every
 * transform an explicit node -- so there is no scripting language to
 * implement. This module parses `.csg` text into a `CsgNode` AST and provides
 * `csg_resolve_segments` (OpenSCAD's `$fn`/`$fa`/`$fs` faceting rule) and
 * `-D` parameter validation helpers (`scad_is_valid_name`, `scad_parse_parameters`).
 */

// System includes
#include <cstddef>
#include <cstdint>
#include <map>
#include <optional>
#include <string>
#include <string_view>
#include <variant>
#include <vector>

// Project includes
#include "meshioplusplus/export.hpp"

namespace meshioplusplus::detail {

/// Default `use_max_fn` threshold (FreeCAD / CAD-Preview convention): cylinders
/// resolving to at most this many segments become faceted N-gon prisms; above
/// it they become analytic cylinders.
inline constexpr std::int32_t kCsgDefaultUseMaxFn = 16;
inline constexpr double kCsgDefaultFaDeg = 12.0;
inline constexpr double kCsgDefaultFs = 2.0;
/// Maximum accepted `.csg` byte size (10 MiB).
inline constexpr std::size_t kCsgMaxBytes = std::size_t{10} * 1024 * 1024;

/// A parameter value in a `.csg` node.
/// Nested numeric vectors are stored flattened in `std::vector<double>` for
/// `points`/`m`/`size`, while `polyhedron` face index lists are preserved
/// unflattened on `CsgNode::mFaces`.
struct CsgValue {
    std::variant<std::monostate, double, bool, std::string, std::vector<double>> mData;

    bool IsNull() const noexcept { return std::holds_alternative<std::monostate>(mData); }
    bool IsNumber() const noexcept { return std::holds_alternative<double>(mData); }
    bool IsBool() const noexcept { return std::holds_alternative<bool>(mData); }
    bool IsString() const noexcept { return std::holds_alternative<std::string>(mData); }
    bool IsVector() const noexcept { return std::holds_alternative<std::vector<double>>(mData); }

    std::optional<double> AsNumber() const noexcept {
        if (const auto* p = std::get_if<double>(&mData))
            return *p;
        return std::nullopt;
    }
    bool AsBool(bool Default = false) const noexcept {
        if (const auto* p = std::get_if<bool>(&mData))
            return *p;
        return Default;
    }
    const std::string* AsString() const noexcept { return std::get_if<std::string>(&mData); }
    const std::vector<double>* AsVector() const noexcept {
        return std::get_if<std::vector<double>>(&mData);
    }
};

/// One statement node in an evaluated `.csg` tree.
struct CsgNode {
    std::string mName;
    /// Debug modifier prefix: `'%'`, `'#'`, `'!'`, `'*'`, or `'\0'` for none.
    char mModifier = '\0';
    std::map<std::string, CsgValue> mParams;
    std::vector<CsgNode> mChildren;
    /// Unflattened index rows for `polyhedron(faces=[[...], ...])`
    /// (also accepts `triangles=` and `polygons=`).
    std::vector<std::vector<std::int64_t>> mFaces;
};

/// Result of parsing a `.csg` document.
struct CsgParseResult {
    std::vector<CsgNode> mRoots;
    std::vector<std::string> mWarnings;
};

/// OpenSCAD's `get_fragments_from_r`: `$fn > 0` wins, else
/// `max(5, ceil(360 / $fa), ceil(2 * pi * r / $fs))`.
MESHIOPLUSPLUS_API std::int32_t csg_resolve_segments(double Radius, std::optional<double> Fn,
                                                     std::optional<double> Fa,
                                                     std::optional<double> Fs) noexcept;

/// Parses `.csg` text into an AST. Throws `ReadError` if the input exceeds
/// `kCsgMaxBytes`, is empty, or yields no statements.
MESHIOPLUSPLUS_API CsgParseResult parse_csg(std::string_view rText);

/// Returns true iff @p rName is a valid OpenSCAD identifier for `-D name=value`.
MESHIOPLUSPLUS_API bool scad_is_valid_name(std::string_view rName) noexcept;

/// Structured diagnostic parsed from one `openscad` stderr line.
struct ScadDiagnostic {
    /// 0 = error, 1 = warning, 2 = deprecated, 3 = echo.
    int mSeverity = 1;
    std::string mSeverityName = "warning";
    std::string mMessage;
};

/// Parses `openscad` stderr into severity-capped diagnostics (errors first,
/// then warnings, deprecations, echo), keeping file order among survivors.
MESHIOPLUSPLUS_API std::vector<ScadDiagnostic> scad_parse_stderr(std::string_view rStderr,
                                                                 std::size_t Cap,
                                                                 std::size_t& rDroppedCount);

}  // namespace meshioplusplus::detail
