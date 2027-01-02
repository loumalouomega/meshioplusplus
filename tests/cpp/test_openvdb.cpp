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

#include <gtest/gtest.h>

#include <cmath>
#include <cstdint>
#include <filesystem>
#include <string>

#include "mesh_fixtures.hpp"
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/grid_lattice.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/openvdb.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/providers.hpp"
#include "meshioplusplus/registry.hpp"

using meshioplusplus::CellType;
using meshioplusplus::DType;
using meshioplusplus::Mesh;
using meshioplusplus::NDArray;
using meshioplusplus::ReadError;
using meshioplusplus::Unsupported;
using meshioplusplus::WriteError;

TEST(OpenVdb, MissingProviderThrowsUnsupported) {
    auto saved = meshioplusplus::openvdb_provider();
    meshioplusplus::unregister_openvdb_provider();
    const std::string path = mt::temp_path("_no_vdb.vdb");
    Mesh empty;
    EXPECT_THROW(meshioplusplus::read_openvdb(path), Unsupported);
    EXPECT_THROW(meshioplusplus::write_openvdb(path, empty), Unsupported);
    if (saved)
        meshioplusplus::register_openvdb_provider(*saved);
}

#ifdef MESHIOPLUSPLUS_HAS_OPENVDB
TEST(OpenVdb, LatticeRoundTripAndNonLatticeRefusal) {
    ASSERT_NE(meshioplusplus::openvdb_provider(), nullptr);

    meshioplusplus::detail::LatticeSpec spec;
    spec.mOrigin = {1.0, -2.0, 0.5};
    spec.mSpacing = {0.25, 0.25, 0.25};
    spec.mDims = {4, 3, 2};
    Mesh mesh = meshioplusplus::detail::lattice_build_mesh(spec);
    const std::size_t ncells = 4u * 3u * 2u;

    NDArray sdf(DType::Float32, {ncells});
    NDArray temp(DType::Float64, {ncells});
    NDArray vel(DType::Float32, {ncells, std::size_t{3}});
    for (std::size_t i = 0; i < ncells; ++i) {
        sdf.As<float>()[i] = static_cast<float>(i) - 10.0f;
        temp.As<double>()[i] = 300.0 + 0.5 * static_cast<double>(i);
        vel.As<float>()[3 * i + 0] = static_cast<float>(i);
        vel.As<float>()[3 * i + 1] = -static_cast<float>(i);
        vel.As<float>()[3 * i + 2] = 1.5f;
    }
    mesh.AddCellData("sdf:distance", std::vector<NDArray>{std::move(sdf)});
    mesh.AddCellData("temperature", std::vector<NDArray>{std::move(temp)});
    mesh.AddCellData("velocity", std::vector<NDArray>{std::move(vel)});

    const std::string path = mt::temp_path("_roundtrip.vdb");
    meshioplusplus::write_openvdb(path, mesh);
    const Mesh back = meshioplusplus::registry_read(path, "openvdb", meshioplusplus::ReadOptions{});

    EXPECT_EQ(back.NumPoints(), mesh.NumPoints());
    ASSERT_EQ(back.NumCellBlocks(), 1u);
    EXPECT_EQ(back.Cells(0).NumCells(), ncells);
    ASSERT_TRUE(back.HasCellData("sdf:distance"));
    ASSERT_TRUE(back.HasCellData("temperature"));
    ASSERT_TRUE(back.HasCellData("velocity"));
    ASSERT_TRUE(back.HasCellData("openvdb:active"));
    ASSERT_TRUE(back.HasFieldData("openvdb:voxel_size"));

    for (std::size_t i = 0; i < ncells; ++i) {
        EXPECT_NEAR(back.CellData("sdf:distance", 0).As<float>()[i], static_cast<float>(i) - 10.0f,
                    1e-5f);
        EXPECT_NEAR(back.CellData("temperature", 0).As<double>()[i],
                    300.0 + 0.5 * static_cast<double>(i), 1e-12);
        EXPECT_NEAR(back.CellData("velocity", 0).As<float>()[3 * i + 2], 1.5f, 1e-5f);
    }

    // Non-lattice mesh must be refused with WriteError.
    Mesh tri;
    NDArray pts(DType::Float64, {std::size_t{3}, std::size_t{3}});
    pts.As<double>()[3] = 1.0;
    pts.As<double>()[7] = 1.0;
    tri.AssignPoints(std::move(pts));
    NDArray conn(DType::Int64, {std::size_t{1}, std::size_t{3}});
    conn.As<std::int64_t>()[0] = 0;
    conn.As<std::int64_t>()[1] = 1;
    conn.As<std::int64_t>()[2] = 2;
    tri.AddCellBlock("triangle", std::move(conn));
    EXPECT_THROW(meshioplusplus::write_openvdb(path, tri), WriteError);

    std::filesystem::remove(path);
}

// A narrow band stores the distances of its own cells alone: past it a reader takes
// the background, +width outside and -width inside, never zero (a surface).
TEST(OpenVdb, ANarrowBandKeepsItsSidesBeyondIt) {
    ASSERT_NE(meshioplusplus::openvdb_provider(), nullptr);

    meshioplusplus::detail::LatticeSpec spec;
    spec.mSpacing = {0.5, 0.5, 0.5};
    spec.mDims = {11, 2, 2};
    Mesh mesh = meshioplusplus::detail::lattice_build_mesh(spec);
    const std::size_t ncells = 11u * 2u * 2u;
    NDArray sdf(DType::Float32, {ncells});
    NDArray band(DType::UInt8, {ncells});
    // A slab from column 1 to 9: its middle, columns 3 to 7, is outside the band.
    const auto distance = [](std::size_t Cell) {
        return 0.5f * static_cast<float>(std::abs(static_cast<int>(Cell % 11) - 5) - 4);
    };
    for (std::size_t i = 0; i < ncells; ++i) {
        sdf.As<float>()[i] = distance(i);
        band.As<std::uint8_t>()[i] = std::abs(distance(i)) <= 0.5f ? 1 : 0;
    }
    mesh.AddCellData("sdf:distance", std::vector<NDArray>{std::move(sdf)});
    mesh.AddCellData("openvdb:active", std::vector<NDArray>{std::move(band)});

    const std::string path = mt::temp_path("_band.vdb");
    meshioplusplus::write_openvdb(path, mesh);
    const Mesh back = meshioplusplus::read_openvdb(path);
    meshioplusplus::write_openvdb(path, back);
    const Mesh again = meshioplusplus::read_openvdb(path);
    std::filesystem::remove(path);
    for (const Mesh* p_mesh : {&back, &again}) {
        ASSERT_EQ(p_mesh->Cells(0).NumCells(), ncells);
        const float* p_sdf = p_mesh->CellData("sdf:distance", 0).As<float>();
        const std::uint8_t* p_active = p_mesh->CellData("openvdb:active", 0).As<std::uint8_t>();
        for (std::size_t i = 0; i < ncells; ++i) {
            const bool in_band = std::abs(distance(i)) <= 0.5f;
            EXPECT_EQ(p_active[i], in_band ? 1 : 0) << i;
            EXPECT_FLOAT_EQ(p_sdf[i], in_band ? distance(i) : -1.0f) << i;
        }
    }
}
#endif
