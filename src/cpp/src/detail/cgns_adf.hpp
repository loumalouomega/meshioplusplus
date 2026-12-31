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
 * @file detail/cgns_adf.hpp
 * @brief CGNS files in the ADF container, read through an HDF5 copy (roadmap 2.3.1).
 *
 * A **core-private** header. `.cgns` has two on-disk containers with one node tree, HDF5 and
 * ADF. The reader of formats/cgns.cpp speaks HDF5; the optional cgnslib copies an ADF file's
 * tree into an HDF5 file node by node (what its `cgnsconvert -h` does), so that one reader
 * serves both.
 */

// System includes
#include <string>

namespace meshioplusplus::detail {

/// Whether the file at @p rPath starts as an ADF container does; `false` when it cannot be
/// read.
bool cgns_is_adf(const std::string& rPath);

/// An HDF5 copy of an ADF file in a private temporary directory, removed with this object.
class CgnsHdf5Copy {
public:
    /// @throws ReadError when the build has no cgnslib, naming the CMake flag, or when cgnslib
    /// cannot read the file.
    explicit CgnsHdf5Copy(const std::string& rPath);
    ~CgnsHdf5Copy();
    CgnsHdf5Copy(const CgnsHdf5Copy&) = delete;
    CgnsHdf5Copy& operator=(const CgnsHdf5Copy&) = delete;

    /// The path of the copy.
    const std::string& Path() const { return mPath; }

private:
    std::string mDirectory, mPath;
};

}  // namespace meshioplusplus::detail
