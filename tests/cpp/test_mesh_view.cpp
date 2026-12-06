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
//                   meshio++ default license: LICENSE
//
//  Main authors:    Vicente Mataix Ferrandiz
//
//

// External includes
#include <gtest/gtest.h>

// System includes
#include <array>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/mesh_view.hpp"
#include "meshioplusplus/registry.hpp"
#include "mesh_fixtures.hpp"

using namespace meshioplusplus;

namespace {

/** @brief The smallest type `MeshLike` accepts: two triangles in a unit square. */
struct MeshViewUserMesh {
    std::vector<double> mXyz{0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0};
    std::vector<std::int64_t> mTris{0, 1, 2, 0, 2, 3};

    std::size_t NumPoints() const { return mXyz.size() / 3; }
    std::size_t PointDim() const { return 3; }
    const double* PointsData() const { return mXyz.data(); }
    std::size_t NumCellBlocks() const { return 1; }
    const char* CellBlockType(std::size_t) const { return "triangle"; }
    std::size_t NumCells(std::size_t) const { return mTris.size() / 3; }
    std::size_t NodesPerCell(std::size_t) const { return 3; }
    const std::int64_t* ConnectivityData(std::size_t) const { return mTris.data(); }
};

struct MeshViewNotAMesh {
    std::size_t NumPoints() const { return 0; }
};

static_assert(MeshLike<MeshViewUserMesh>);
static_assert(MeshLike<MeshView>);
static_assert(!MeshLike<MeshViewNotAMesh>);
static_assert(!MeshLike<Mesh>);  // a Mesh is written through registry_write_ex

}  // namespace

// Roadmap 11.2's probe: a solver-shaped loop over the points and cells, through
// spans, reading the mesh's own buffers.
TEST(MeshView, SolverLoopReadsTheMeshBuffersWithoutCopying) {
    const Mesh mesh = mt::tet_mesh();
    const MeshView view(mesh);
    ASSERT_EQ(view.NumPoints(), mesh.NumPoints());
    ASSERT_EQ(view.PointDim(), mesh.PointDim());

    const Strided2D<double> pts = view.Points();
    // The same memory as the mesh's own array: no copy was made.
    EXPECT_EQ(static_cast<const void*>(pts.Data()), static_cast<const void*>(mesh.Points().Data()));
    EXPECT_EQ(pts.Flat().size(), view.NumPoints() * view.PointDim());

    double centroid_sum = 0.0;
    std::size_t visited = 0;
    for (const CellBlockView block : view.Blocks()) {
        const Strided2D<std::int64_t> conn = block.Conn<std::int64_t>();
        EXPECT_EQ(conn.Rows(), block.NumCells());
        EXPECT_EQ(conn.Cols(), block.NodesPerCell());
        EXPECT_EQ(block.TypeId(), cell_type_from_name(block.Type()));
        for (std::size_t c = 0; c < conn.Rows(); ++c) {
            for (const std::int64_t node : conn.Row(c)) {
                centroid_sum += pts(static_cast<std::size_t>(node), 0);
                ++visited;
            }
        }
    }
    EXPECT_GT(visited, 0u);
    EXPECT_TRUE(std::isfinite(centroid_sum));
}

TEST(MeshView, WrongElementTypeIsUnsupported) {
    const Mesh mesh = mt::tri_mesh();
    const MeshView view(mesh);
    EXPECT_THROW((void)view.PointsAs<float>(), Unsupported);
    EXPECT_THROW((void)view.Block(0).Conn<std::int16_t>(), Unsupported);
}

TEST(MeshView, DataArraysAreViews) {
    Mesh mesh = mt::tri_mesh();
    NDArray temperature(DType::Float64, {mesh.NumPoints()});
    for (std::size_t i = 0; i < mesh.NumPoints(); ++i)
        temperature.As<double>()[i] = static_cast<double>(i);
    mesh.AddPointData("T", std::move(temperature));
    const MeshView view(mesh);
    const ArrayView t = view.PointData("T");
    ASSERT_TRUE(t.Is<double>());
    EXPECT_EQ(t.Rows(), mesh.NumPoints());
    EXPECT_EQ(t.Cols(), 1u);
    EXPECT_EQ(t.As<double>()(2, 0), 2.0);
}

// Roadmap 11.3's probe: a deliberately minimal user type written, unconverted.
TEST(MeshView, WritesAUserTypeThroughTheConcept) {
    const auto dir = std::filesystem::temp_directory_path() / "mio_test_mesh_view";
    std::filesystem::create_directories(dir);
    const MeshViewUserMesh user;
    const std::string path = (dir / "user.vtu").string();
    write(path, user);

    const Mesh back = registry_read(path, "vtu", {});
    ASSERT_EQ(back.NumPoints(), 4u);
    ASSERT_EQ(back.NumCellBlocks(), 1u);
    EXPECT_EQ(back.Cells(0).Type(), "triangle");
    EXPECT_EQ(back.Cells(0).NumCells(), 2u);

    // A MeshView is MeshLike too: writing a view of a mesh writes the mesh.
    const MeshView view(back);
    const std::string again = (dir / "again.stl").string();
    write(again, view, "stl");
    const Mesh stl = registry_read(again, "stl", {});
    EXPECT_EQ(stl.Cells(0).NumCells(), 2u);
}
