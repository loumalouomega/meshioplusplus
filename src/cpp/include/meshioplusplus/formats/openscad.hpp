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
 * @file formats/openscad.hpp
 * @brief OpenSCAD (`.scad`, `.csg`) CAD reader through OpenCASCADE.
 *
 * Two-stage architecture (following FreeCAD and CAD-Preview):
 *  1. A `.scad` script is evaluated to an OpenSCAD `.csg` tree by invoking a
 *     user-installed `openscad` binary as a separate process (never linked,
 *     preserving meshio++'s MIT license). A `.csg` input skips this stage
 *     completely and works without `openscad` installed (including in full
 *     WebAssembly builds).
 *  2. The `.csg` tree is parsed by meshio++'s pure C++ parser and built into an
 *     OpenCASCADE B-rep `TopoDS_Shape`, then converted to NURBS and
 *     triangulated via the exact same pipeline as `read_step` and `read_iges`.
 *
 * Read-only. Both `.scad` and `.csg` require the OpenCASCADE backend
 * (`MESHIOPLUSPLUS_WITH_OCCT` / `meshioplusplus-occt`). See
 * `doc/formats/openscad.md`.
 */

// System includes
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/brep.hpp"
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"

namespace meshioplusplus {

/// Options for `read_openscad`.
struct OpenScadReadOptions {
    /// Tessellation and optional healing options (same as `read_step`/`read_iges`).
    CadReadOptions mCad;
    /// Faceting threshold (`use_max_fn`, FreeCAD/CAD-Preview default 16): a
    /// cylinder resolving to at most this many segments builds a faceted N-gon
    /// prism; above it builds an analytic cylinder.
    std::int32_t mUseMaxFn = 16;
    /// Explicit path to the `openscad` executable; empty checks
    /// `OPENSCAD_BINARY`, then `MESHIOPLUSPLUS_OPENSCAD`, then `openscad` on `PATH`.
    std::string mBinary;
    /// OpenSCAD geometry backend (`""`/`"auto"`, `"cgal"`, `"manifold"`).
    /// Empty falls back to `OPENSCAD_BACKEND`.
    std::string mBackend;
    /// Library search paths prepended to `OPENSCADPATH` for the child process.
    std::vector<std::string> mLibraryPaths;
    /// Parameter overrides passed as `-D name=expr` to `openscad` (`.scad` only).
    std::vector<std::pair<std::string, std::string>> mDefines;
    /// Timeout for `openscad` evaluation in milliseconds (default 120 s; <= 0 disables).
    std::int32_t mTimeoutMs = 120000;
};

/// Whether a usable `openscad` executable can be found (`.csg` files do not need it).
MESHIOPLUSPLUS_API bool openscad_available(const std::string& rBinary = "") noexcept;

/// Read an OpenSCAD `.scad` or `.csg` file as its triangulated CAD mesh.
/// @throws Unsupported when OpenCASCADE is unavailable, or when reading `.scad`
///         without an installed `openscad` binary (or in WebAssembly).
/// @throws ReadError on evaluation failure, timeout, or malformed `.csg`.
MESHIOPLUSPLUS_API Mesh read_openscad(const std::string& rPath);

/// Read an OpenSCAD `.scad` or `.csg` file as its triangulated mesh and B-rep.
MESHIOPLUSPLUS_API Mesh read_openscad(const std::string& rPath, BrepInfo& rInfo,
                                      const OpenScadReadOptions& rOptions = {});

}  // namespace meshioplusplus
