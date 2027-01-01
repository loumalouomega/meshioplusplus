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
 * @file detail/plugin_mesh.hpp
 * @brief A mesh and errors as the C structs of `plugin_api.h`, and back.
 *
 * Core-private, and used by both sides of the plugin boundary: the host
 * (c_plugin_host.cpp) and the plugins written in C++ (providers/c_plugin.hpp),
 * which carry their own copy of the core.
 */

// System includes
#include <cstdint>
#include <deque>
#include <functional>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/plugin_api.h"

namespace meshioplusplus::detail {

using PluginAllocFn = void* (*)(std::size_t);
using PluginFreeFn = void (*)(void*);

/**
 * @brief A mesh as a `mio_plugin_mesh` that borrows from it.
 *
 * Arrays of another type than the contract's (points that are not doubles, indices
 * that are not int64) are converted and held here; the rest points into the mesh,
 * which must outlive the view.
 */
class PluginMeshView {
public:
    /// @throws Unsupported for polygons of several sizes and polyhedra.
    explicit PluginMeshView(const Mesh& rMesh);
    PluginMeshView(const PluginMeshView&) = delete;
    PluginMeshView& operator=(const PluginMeshView&) = delete;

    const mio_plugin_mesh* Get() const { return &mMesh; }

private:
    void AddArray(const std::string& rName, std::int32_t Location, std::size_t Block,
                  const NDArray& rArray);

    mio_plugin_mesh mMesh{};
    std::vector<double> mPoints;
    std::vector<mio_plugin_cell_block> mBlocks;
    std::vector<mio_plugin_array> mArrays;
    std::vector<mio_plugin_region> mRegions;
    // Each a deque: the elements stay in place while the structs above point at them.
    std::deque<std::string> mStrings;
    std::deque<std::vector<std::int64_t>> mIndices;
};

/// The mesh a plugin's struct describes, copied.
/// @throws std::runtime_error naming the first thing that is not consistent.
Mesh mesh_from_plugin(const mio_plugin_mesh& rMesh);

/// Copies @p rMesh into @p rOut with @p pAlloc, for a result. Whatever was
/// allocated before an exception is in @p rOut, so the host frees it.
void mesh_to_plugin(const Mesh& rMesh, PluginAllocFn pAlloc, mio_plugin_mesh& rOut);

/// Frees everything a result mesh points to.
void free_plugin_mesh(mio_plugin_mesh& rMesh, PluginFreeFn pFree) noexcept;

/// A copy of @p rValues or @p rText made with @p pAlloc.
/// @throws std::bad_alloc
template <class T>
T* plugin_copy(const T* pValues, std::size_t Count, PluginAllocFn pAlloc);
char* plugin_copy(const std::string& rText, PluginAllocFn pAlloc);

/// The status and message of an exception thrown by @p rCall, or MIO_PLUGIN_OK.
std::int32_t plugin_call(char* pError, std::size_t ErrorSize,
                         const std::function<void()>& rCall) noexcept;

/// Throws the exception a status stands for (nothing for MIO_PLUGIN_OK).
void throw_plugin_status(std::int32_t Status, const std::string& rMessage);

}  // namespace meshioplusplus::detail
