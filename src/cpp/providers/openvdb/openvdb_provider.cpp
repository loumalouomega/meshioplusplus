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

/**
 * @file providers/openvdb/openvdb_provider.cpp
 * @brief Optional OpenVDB (.vdb) sparse-volume I/O provider (Apache-2.0 since
 * OpenVDB 12.0.0; roadmap 2.4.7). Built only when MESHIOPLUSPLUS_WITH_OPENVDB=ON
 * or as the `meshioplusplus-openvdb` add-on / plugin.
 */

#ifdef MESHIOPLUSPLUS_HAS_OPENVDB

#include <openvdb/openvdb.h>
#include <openvdb/io/File.h>
#include <openvdb/math/Transform.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <mutex>
#include <string>
#include <vector>

#include "meshioplusplus/abi_version.hpp"
#include "meshioplusplus/detail/grid_lattice.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/ndarray.hpp"
#include "meshioplusplus/providers.hpp"

namespace meshioplusplus {
namespace providers {

namespace {

void openvdb_ensure_init() {
    static std::once_flag s_init;
    std::call_once(s_init, [] { openvdb::initialize(); });
}

template <typename GridT>
void openvdb_sample_scalar_grid(const typename GridT::ConstPtr& rGrid,
                                const openvdb::CoordBBox& rBBox, Mesh& rMesh,
                                const std::string& rName, DType OutType,
                                std::vector<std::int8_t>& rActiveMask) {
    const auto dims = rBBox.dim();
    const auto nx = static_cast<std::size_t>(dims.x());
    const auto ny = static_cast<std::size_t>(dims.y());
    const auto nz = static_cast<std::size_t>(dims.z());
    const std::size_t ncells = nx * ny * nz;
    NDArray arr(OutType, {ncells});
    auto acc = rGrid->getConstAccessor();
    const openvdb::Coord lo = rBBox.min();
    for (std::size_t k = 0; k < nz; ++k)
        for (std::size_t j = 0; j < ny; ++j)
            for (std::size_t i = 0; i < nx; ++i) {
                const openvdb::Coord c(lo.x() + static_cast<int>(i),
                                       lo.y() + static_cast<int>(j),
                                       lo.z() + static_cast<int>(k));
                const std::size_t idx = i + nx * (j + ny * k);
                typename GridT::ValueType val{};
                if (acc.probeValue(c, val))
                    rActiveMask[idx] = 1;
                switch (OutType) {
                    case DType::Float32:
                        arr.As<float>()[idx] = static_cast<float>(val);
                        break;
                    case DType::Float64:
                        arr.As<double>()[idx] = static_cast<double>(val);
                        break;
                    case DType::Int32:
                        arr.As<std::int32_t>()[idx] = static_cast<std::int32_t>(val);
                        break;
                    case DType::Int64:
                        arr.As<std::int64_t>()[idx] = static_cast<std::int64_t>(val);
                        break;
                    case DType::UInt8:
                        arr.As<std::uint8_t>()[idx] = static_cast<std::uint8_t>(val ? 1 : 0);
                        break;
                    default:
                        break;
                }
            }
    rMesh.AddCellData(rName, std::vector<NDArray>{std::move(arr)});
}

template <typename GridT>
void openvdb_sample_vec3_grid(const typename GridT::ConstPtr& rGrid,
                              const openvdb::CoordBBox& rBBox, Mesh& rMesh,
                              const std::string& rName, DType OutType,
                              std::vector<std::int8_t>& rActiveMask) {
    const auto dims = rBBox.dim();
    const auto nx = static_cast<std::size_t>(dims.x());
    const auto ny = static_cast<std::size_t>(dims.y());
    const auto nz = static_cast<std::size_t>(dims.z());
    const std::size_t ncells = nx * ny * nz;
    NDArray arr(OutType, {ncells, std::size_t{3}});
    auto acc = rGrid->getConstAccessor();
    const openvdb::Coord lo = rBBox.min();
    for (std::size_t k = 0; k < nz; ++k)
        for (std::size_t j = 0; j < ny; ++j)
            for (std::size_t i = 0; i < nx; ++i) {
                const openvdb::Coord c(lo.x() + static_cast<int>(i),
                                       lo.y() + static_cast<int>(j),
                                       lo.z() + static_cast<int>(k));
                const std::size_t idx = i + nx * (j + ny * k);
                typename GridT::ValueType val{};
                if (acc.probeValue(c, val))
                    rActiveMask[idx] = 1;
                if (OutType == DType::Float32) {
                    arr.As<float>()[3 * idx + 0] = static_cast<float>(val[0]);
                    arr.As<float>()[3 * idx + 1] = static_cast<float>(val[1]);
                    arr.As<float>()[3 * idx + 2] = static_cast<float>(val[2]);
                } else {
                    arr.As<double>()[3 * idx + 0] = static_cast<double>(val[0]);
                    arr.As<double>()[3 * idx + 1] = static_cast<double>(val[1]);
                    arr.As<double>()[3 * idx + 2] = static_cast<double>(val[2]);
                }
            }
    rMesh.AddCellData(rName, std::vector<NDArray>{std::move(arr)});
}

Mesh openvdb_read_impl(const std::string& rPath) {
    openvdb_ensure_init();
    openvdb::GridPtrVecPtr grids;
    try {
        openvdb::io::File file(rPath);
        file.open();
        grids = file.getGrids();
        file.close();
    } catch (const openvdb::Exception& rE) {
        throw ReadError("OpenVDB: failed to read '" + rPath + "': " + rE.what());
    }
    if (!grids || grids->empty())
        throw ReadError("OpenVDB: '" + rPath + "' contains no grids");

    openvdb::CoordBBox bbox;
    bool have_bbox = false;
    openvdb::GridBase::ConstPtr primary;
    for (const auto& g : *grids) {
        if (!g)
            continue;
        if (!primary)
            primary = g;
        const openvdb::CoordBBox gb = g->evalActiveVoxelBoundingBox();
        if (!gb.empty()) {
            if (!have_bbox) {
                bbox = gb;
                have_bbox = true;
            } else {
                bbox.expand(gb);
            }
        }
    }
    if (!primary)
        throw ReadError("OpenVDB: '" + rPath + "' contains no valid grids");
    if (!have_bbox) {
        Mesh empty;
        empty.AssignPoints(NDArray(DType::Float64, {std::size_t{0}, std::size_t{3}}));
        return empty;
    }

    const openvdb::Vec3d vs = primary->voxelSize();
    const openvdb::Coord lo = bbox.min();
    const openvdb::Vec3d lo_center = primary->indexToWorld(lo);
    const openvdb::Coord dims = bbox.dim();

    detail::LatticeSpec spec;
    spec.mSpacing = {vs.x(), vs.y(), vs.z()};
    spec.mOrigin = {lo_center.x() - 0.5 * vs.x(), lo_center.y() - 0.5 * vs.y(),
                    lo_center.z() - 0.5 * vs.z()};
    spec.mDims = {static_cast<std::int64_t>(dims.x()), static_cast<std::int64_t>(dims.y()),
                  static_cast<std::int64_t>(dims.z())};

    Mesh mesh = detail::lattice_build_mesh(spec);
    const auto ncells = static_cast<std::size_t>(detail::lattice_num_cells(spec));
    std::vector<std::int8_t> active_mask(ncells, 0);

    std::size_t anon_idx = 0;
    for (const auto& g : *grids) {
        if (!g)
            continue;
        std::string name = g->getName();
        if (name.empty())
            name = anon_idx == 0 ? "value" : ("value_" + std::to_string(anon_idx));
        ++anon_idx;

        if (auto fg = openvdb::gridConstPtrCast<openvdb::FloatGrid>(g)) {
            openvdb_sample_scalar_grid<openvdb::FloatGrid>(fg, bbox, mesh, name, DType::Float32,
                                                           active_mask);
        } else if (auto dg = openvdb::gridConstPtrCast<openvdb::DoubleGrid>(g)) {
            openvdb_sample_scalar_grid<openvdb::DoubleGrid>(dg, bbox, mesh, name, DType::Float64,
                                                            active_mask);
        } else if (auto ig = openvdb::gridConstPtrCast<openvdb::Int32Grid>(g)) {
            openvdb_sample_scalar_grid<openvdb::Int32Grid>(ig, bbox, mesh, name, DType::Int32,
                                                           active_mask);
        } else if (auto lg = openvdb::gridConstPtrCast<openvdb::Int64Grid>(g)) {
            openvdb_sample_scalar_grid<openvdb::Int64Grid>(lg, bbox, mesh, name, DType::Int64,
                                                           active_mask);
        } else if (auto bg = openvdb::gridConstPtrCast<openvdb::BoolGrid>(g)) {
            openvdb_sample_scalar_grid<openvdb::BoolGrid>(bg, bbox, mesh, name, DType::UInt8,
                                                          active_mask);
        } else if (auto v3f = openvdb::gridConstPtrCast<openvdb::Vec3SGrid>(g)) {
            openvdb_sample_vec3_grid<openvdb::Vec3SGrid>(v3f, bbox, mesh, name, DType::Float32,
                                                         active_mask);
        } else if (auto v3d = openvdb::gridConstPtrCast<openvdb::Vec3DGrid>(g)) {
            openvdb_sample_vec3_grid<openvdb::Vec3DGrid>(v3d, bbox, mesh, name, DType::Float64,
                                                         active_mask);
        } else {
            log::warn("OpenVDB: skipping unsupported grid '{}' of type '{}'", name, g->type());
            continue;
        }
    }

    NDArray active(DType::UInt8, {ncells});
    for (std::size_t i = 0; i < ncells; ++i)
        active.As<std::uint8_t>()[i] = static_cast<std::uint8_t>(active_mask[i]);
    mesh.AddCellData("openvdb:active", std::vector<NDArray>{std::move(active)});

    NDArray vs_arr(DType::Float64, {std::size_t{3}});
    vs_arr.As<double>()[0] = vs.x();
    vs_arr.As<double>()[1] = vs.y();
    vs_arr.As<double>()[2] = vs.z();
    mesh.AddFieldData("openvdb:voxel_size", std::move(vs_arr));
    return mesh;
}

double openvdb_read_elem(const NDArray& rArr, std::size_t Idx) {
    switch (rArr.Dtype()) {
        case DType::Float32:
            return static_cast<double>(rArr.As<float>()[Idx]);
        case DType::Float64:
            return rArr.As<double>()[Idx];
        case DType::Int32:
            return static_cast<double>(rArr.As<std::int32_t>()[Idx]);
        case DType::Int64:
            return static_cast<double>(rArr.As<std::int64_t>()[Idx]);
        case DType::UInt8:
            return static_cast<double>(rArr.As<std::uint8_t>()[Idx]);
        case DType::Int8:
            return static_cast<double>(rArr.As<std::int8_t>()[Idx]);
        case DType::UInt16:
            return static_cast<double>(rArr.As<std::uint16_t>()[Idx]);
        case DType::Int16:
            return static_cast<double>(rArr.As<std::int16_t>()[Idx]);
        case DType::UInt32:
            return static_cast<double>(rArr.As<std::uint32_t>()[Idx]);
        case DType::UInt64:
            return static_cast<double>(rArr.As<std::uint64_t>()[Idx]);
        default:
            return 0.0;
    }
}

void openvdb_write_impl(const std::string& rPath, const Mesh& rMesh) {
    openvdb_ensure_init();
    detail::LatticeSpec spec;
    if (!detail::lattice_from_mesh(rMesh, spec) || spec.mDims[0] <= 0 || spec.mDims[1] <= 0 ||
        spec.mDims[2] <= 0) {
        throw WriteError(
            "OpenVDB (.vdb) writer requires a non-empty uniform 3D hexahedral lattice "
            "(such as voxelize or sdf output)");
    }

    const auto nx = static_cast<std::size_t>(spec.mDims[0]);
    const auto ny = static_cast<std::size_t>(spec.mDims[1]);
    const auto nz = static_cast<std::size_t>(spec.mDims[2]);

    const openvdb::Vec3d spacing(spec.mSpacing[0], spec.mSpacing[1], spec.mSpacing[2]);
    const openvdb::Vec3d origin_center(spec.mOrigin[0] + 0.5 * spec.mSpacing[0],
                                       spec.mOrigin[1] + 0.5 * spec.mSpacing[1],
                                       spec.mOrigin[2] + 0.5 * spec.mSpacing[2]);
    auto xform = openvdb::math::Transform::createLinearTransform();
    xform->preScale(spacing);
    xform->postTranslate(origin_center);

    const NDArray* p_active = nullptr;
    if (rMesh.HasCellData("openvdb:active"))
        p_active = &rMesh.CellData("openvdb:active", 0);

    openvdb::GridPtrVec grids;
    for (const std::string& name : rMesh.CellDataNames()) {
        if (name == "openvdb:active" || !rMesh.HasCellData(name))
            continue;
        const NDArray& arr = rMesh.CellData(name, 0);
        const std::size_t ncomp = arr.Shape().size() == 2 ? arr.Shape()[1] : 1;
        if (ncomp != 1 && ncomp != 3) {
            log::warn("OpenVDB: skipping cell_data '{}' with {} components", name, ncomp);
            continue;
        }
        const bool is_sdf = name == "sdf:distance";
        if (ncomp == 1) {
            if (arr.Dtype() == DType::Float64 && !is_sdf) {
                auto grid = openvdb::DoubleGrid::create(0.0);
                grid->setName(name);
                grid->setTransform(xform->copy());
                auto acc = grid->getAccessor();
                for (std::size_t k = 0; k < nz; ++k)
                    for (std::size_t j = 0; j < ny; ++j)
                        for (std::size_t i = 0; i < nx; ++i) {
                            const std::size_t idx = i + nx * (j + ny * k);
                            if (p_active && openvdb_read_elem(*p_active, idx) == 0.0)
                                continue;
                            acc.setValue(openvdb::Coord(static_cast<int>(i), static_cast<int>(j),
                                                        static_cast<int>(k)),
                                         openvdb_read_elem(arr, idx));
                        }
                grid->pruneGrid();
                grids.push_back(grid);
            } else if (arr.Dtype() == DType::Int32) {
                auto grid = openvdb::Int32Grid::create(0);
                grid->setName(name);
                grid->setTransform(xform->copy());
                auto acc = grid->getAccessor();
                for (std::size_t k = 0; k < nz; ++k)
                    for (std::size_t j = 0; j < ny; ++j)
                        for (std::size_t i = 0; i < nx; ++i) {
                            const std::size_t idx = i + nx * (j + ny * k);
                            if (p_active && openvdb_read_elem(*p_active, idx) == 0.0)
                                continue;
                            acc.setValue(openvdb::Coord(static_cast<int>(i), static_cast<int>(j),
                                                        static_cast<int>(k)),
                                         arr.As<std::int32_t>()[idx]);
                        }
                grid->pruneGrid();
                grids.push_back(grid);
            } else if (arr.Dtype() == DType::Int64) {
                auto grid = openvdb::Int64Grid::create(0);
                grid->setName(name);
                grid->setTransform(xform->copy());
                auto acc = grid->getAccessor();
                for (std::size_t k = 0; k < nz; ++k)
                    for (std::size_t j = 0; j < ny; ++j)
                        for (std::size_t i = 0; i < nx; ++i) {
                            const std::size_t idx = i + nx * (j + ny * k);
                            if (p_active && openvdb_read_elem(*p_active, idx) == 0.0)
                                continue;
                            acc.setValue(openvdb::Coord(static_cast<int>(i), static_cast<int>(j),
                                                        static_cast<int>(k)),
                                         arr.As<std::int64_t>()[idx]);
                        }
                grid->pruneGrid();
                grids.push_back(grid);
            } else {
                auto grid = openvdb::FloatGrid::create(0.0f);
                grid->setName(name);
                grid->setTransform(xform->copy());
                if (is_sdf)
                    grid->setGridClass(openvdb::GRID_LEVEL_SET);
                auto acc = grid->getAccessor();
                for (std::size_t k = 0; k < nz; ++k)
                    for (std::size_t j = 0; j < ny; ++j)
                        for (std::size_t i = 0; i < nx; ++i) {
                            const std::size_t idx = i + nx * (j + ny * k);
                            if (p_active && openvdb_read_elem(*p_active, idx) == 0.0)
                                continue;
                            acc.setValue(openvdb::Coord(static_cast<int>(i), static_cast<int>(j),
                                                        static_cast<int>(k)),
                                         static_cast<float>(openvdb_read_elem(arr, idx)));
                        }
                grid->pruneGrid();
                grids.push_back(grid);
            }
        } else {
            if (arr.Dtype() == DType::Float64) {
                auto grid = openvdb::Vec3DGrid::create(openvdb::Vec3d(0.0));
                grid->setName(name);
                grid->setTransform(xform->copy());
                auto acc = grid->getAccessor();
                for (std::size_t k = 0; k < nz; ++k)
                    for (std::size_t j = 0; j < ny; ++j)
                        for (std::size_t i = 0; i < nx; ++i) {
                            const std::size_t idx = i + nx * (j + ny * k);
                            if (p_active && openvdb_read_elem(*p_active, idx) == 0.0)
                                continue;
                            acc.setValue(openvdb::Coord(static_cast<int>(i), static_cast<int>(j),
                                                        static_cast<int>(k)),
                                         openvdb::Vec3d(openvdb_read_elem(arr, 3 * idx + 0),
                                                        openvdb_read_elem(arr, 3 * idx + 1),
                                                        openvdb_read_elem(arr, 3 * idx + 2)));
                        }
                grid->pruneGrid();
                grids.push_back(grid);
            } else {
                auto grid = openvdb::Vec3SGrid::create(openvdb::Vec3s(0.0f));
                grid->setName(name);
                grid->setTransform(xform->copy());
                auto acc = grid->getAccessor();
                for (std::size_t k = 0; k < nz; ++k)
                    for (std::size_t j = 0; j < ny; ++j)
                        for (std::size_t i = 0; i < nx; ++i) {
                            const std::size_t idx = i + nx * (j + ny * k);
                            if (p_active && openvdb_read_elem(*p_active, idx) == 0.0)
                                continue;
                            acc.setValue(
                                openvdb::Coord(static_cast<int>(i), static_cast<int>(j),
                                               static_cast<int>(k)),
                                openvdb::Vec3s(
                                    static_cast<float>(openvdb_read_elem(arr, 3 * idx + 0)),
                                    static_cast<float>(openvdb_read_elem(arr, 3 * idx + 1)),
                                    static_cast<float>(openvdb_read_elem(arr, 3 * idx + 2))));
                        }
                grid->pruneGrid();
                grids.push_back(grid);
            }
        }
    }

    if (grids.empty()) {
        // Geometry-only lattice: emit a constant occupancy FloatGrid ("density").
        auto grid = openvdb::FloatGrid::create(0.0f);
        grid->setName("density");
        grid->setTransform(xform->copy());
        auto acc = grid->getAccessor();
        for (std::size_t k = 0; k < nz; ++k)
            for (std::size_t j = 0; j < ny; ++j)
                for (std::size_t i = 0; i < nx; ++i)
                    acc.setValue(openvdb::Coord(static_cast<int>(i), static_cast<int>(j),
                                                static_cast<int>(k)),
                                 1.0f);
        grid->pruneGrid();
        grids.push_back(grid);
    }

    try {
        openvdb::io::File file(rPath);
        file.write(grids);
        file.close();
    } catch (const openvdb::Exception& rE) {
        throw WriteError("OpenVDB: failed to write '" + rPath + "': " + rE.what());
    }
}

}  // namespace

OpenVdbProvider make_openvdb_provider() {
    OpenVdbProvider p;
    p.mName = "openvdb";
    p.mVersion = std::to_string(OPENVDB_LIBRARY_MAJOR_VERSION_NUMBER) + "." +
                 std::to_string(OPENVDB_LIBRARY_MINOR_VERSION_NUMBER) + "." +
                 std::to_string(OPENVDB_LIBRARY_PATCH_VERSION_NUMBER);
    p.mRead = &openvdb_read_impl;
    p.mWrite = &openvdb_write_impl;
    return p;
}

}  // namespace providers
}  // namespace meshioplusplus

#ifdef MESHIOPLUSPLUS_OPENVDB_PLUGIN
extern "C" int meshioplusplus_plugin_abi_version(void) {
    return MESHIOPLUSPLUS_ABI_VERSION;
}
extern "C" void meshioplusplus_register_plugin(void) {
    meshioplusplus::register_openvdb_provider(meshioplusplus::providers::make_openvdb_provider());
}
#endif

#endif  // MESHIOPLUSPLUS_HAS_OPENVDB
