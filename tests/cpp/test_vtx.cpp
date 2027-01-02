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

// DOLFINx VTX (.bp) reader: synthetic files written through ADIOS2's C++ API in
// VTXWriter's layout (the real DOLFINx runs are the Python tests' fixtures).
#ifdef MESHIOPLUSPLUS_HAS_ADIOS2

// System includes
#include <array>
#include <atomic>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <string>
#include <vector>

// External includes
#include <adios2.h>
#include <gtest/gtest.h>

// Project includes
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/vtx.hpp"
#include "meshioplusplus/operations/sequence.hpp"
#include "meshioplusplus/operations/sniff.hpp"
#include "meshioplusplus/registry.hpp"

namespace {

using meshioplusplus::GhostPolicy;
using meshioplusplus::Mesh;
using meshioplusplus::ReadError;
using meshioplusplus::ReadOptions;

class VtxTempDir {
public:
    VtxTempDir() {
        static std::atomic<unsigned> counter{0};
        mPath = std::filesystem::temp_directory_path() /
                ("meshio_vtx_" + std::to_string(counter++) + "_" +
                 std::to_string(::testing::UnitTest::GetInstance()->random_seed()));
        std::filesystem::create_directories(mPath);
    }
    ~VtxTempDir() {
        std::error_code ec;
        std::filesystem::remove_all(mPath, ec);
    }
    VtxTempDir(const VtxTempDir&) = delete;
    VtxTempDir& operator=(const VtxTempDir&) = delete;
    std::string operator/(const std::string& rName) const { return (mPath / rName).string(); }
    const std::filesystem::path& Path() const { return mPath; }

private:
    std::filesystem::path mPath;
};

const char* const kSchema = R"(<VTKFile type="UnstructuredGrid" version="0.1">
  <UnstructuredGrid>
    <Piece NumberOfPoints="NumberOfNodes" NumberOfCells="NumberOfCells">
      <Points><DataArray Name="geometry" /></Points>
      <Cells>
        <DataArray Name="connectivity" />
        <DataArray Name="types" />
      </Cells>
      <PointData>
        <DataArray Name="TIME">step</DataArray>
        <DataArray Name="vtkOriginalPointIds" />
        <DataArray Name="vtkGhostType" />
        <DataArray Name="u" />
      </PointData>
      <CellData><DataArray Name="rank" /></CellData>
    </Piece>
  </UnstructuredGrid>
</VTKFile>)";

// One "rank": a local block. Two unit tetrahedra of degree 2 split over two
// ranks that share the face (1, 2, 3): each rank holds its tetrahedron's ten
// nodes, the shared face's six as ghosts on rank 1.
struct Rank {
    std::vector<double> mX;            // n x 3
    std::vector<std::int64_t> mConn;   // 1 x 11, count-prefixed
    std::vector<std::int64_t> mIds;    // global node ids
    std::vector<std::uint8_t> mGhost;  // 1 = ghost
};

// The ten P2 nodes of the tetrahedron (a, b, c, d) in VTK order: corners, then
// the edge midpoints (ab, bc, ca, ad, bd, cd).
std::vector<std::array<double, 3>> vtx_p2_nodes(const std::array<std::array<double, 3>, 4>& rV) {
    auto mid = [&](int i, int j) {
        return std::array<double, 3>{(rV[i][0] + rV[j][0]) / 2, (rV[i][1] + rV[j][1]) / 2,
                                     (rV[i][2] + rV[j][2]) / 2};
    };
    return {rV[0],     rV[1],     rV[2],     rV[3],     mid(0, 1),
            mid(1, 2), mid(2, 0), mid(0, 3), mid(1, 3), mid(2, 3)};
}

std::vector<Rank> vtx_two_ranks() {
    const std::array<double, 3> p0{0, 0, 0}, p1{1, 0, 0}, p2{0, 1, 0}, p3{0, 0, 1}, p4{1, 1, 1};
    const auto a = vtx_p2_nodes({p0, p1, p2, p3});
    const auto b = vtx_p2_nodes({p4, p1, p2, p3});
    // Global ids: the first tetrahedron's nodes 0..9; the second's corner p4 is
    // 10, its edges (p4,p1) 11, (p1,p2) 5, (p2,p4) 12, (p4,p3) 13, (p1,p3) 8,
    // (p2,p3) 9 -- node k of the second tetrahedron in VTK order:
    const std::vector<std::int64_t> ids_b = {10, 1, 2, 3, 11, 5, 12, 13, 8, 9};
    const std::vector<std::uint8_t> ghost_b = {0, 1, 1, 1, 0, 1, 0, 0, 1, 1};
    Rank r0, r1;
    for (int k = 0; k < 10; ++k) {
        r0.mX.insert(r0.mX.end(), a[k].begin(), a[k].end());
        r1.mX.insert(r1.mX.end(), b[k].begin(), b[k].end());
        r0.mIds.push_back(k);
        r0.mGhost.push_back(0);
    }
    r1.mIds = ids_b;
    r1.mGhost = ghost_b;
    r0.mConn.push_back(10);
    r1.mConn.push_back(10);
    for (int k = 0; k < 10; ++k) {
        r0.mConn.push_back(k);
        r1.mConn.push_back(k);
    }
    return {r0, r1};
}

// Writes a VTX file: the mesh in step 0 only (VTXMeshPolicy.reuse), `u` (the
// global id plus 100 * step) and the ghost arrays every step. With
// `StrayBlock`, step 0's `vtkGhostType` gets a trailing one-value block.
void vtx_write(const std::string& rPath, int Steps, bool Schema = true, bool StrayBlock = false) {
    adios2::ADIOS adios;
    adios2::IO io = adios.DeclareIO("vtx_test_writer");
    io.SetEngine("BP5");
    adios2::Engine engine = io.Open(rPath, adios2::Mode::Write);
    if (Schema)
        io.DefineAttribute<std::string>("vtk.xml", kSchema);
    const std::vector<Rank> ranks = vtx_two_ranks();
    auto step_var = io.DefineVariable<double>("step");
    auto geometry = io.DefineVariable<double>("geometry", {}, {}, {10, 3});
    auto conn = io.DefineVariable<std::int64_t>("connectivity", {}, {}, {1, 11});
    auto types = io.DefineVariable<std::uint32_t>("types");
    auto ids = io.DefineVariable<std::int64_t>("vtkOriginalPointIds", {}, {}, {10});
    auto ghost = io.DefineVariable<std::uint8_t>("vtkGhostType", {}, {}, {10});
    auto u = io.DefineVariable<double>("u", {}, {}, {10});
    auto rank_var = io.DefineVariable<double>("rank", {}, {}, {1});
    for (int s = 0; s < Steps; ++s) {
        engine.BeginStep();
        engine.Put(step_var, 0.5 * s);
        if (s == 0)
            engine.Put(types, std::uint32_t{71});
        for (std::size_t r = 0; r < ranks.size(); ++r) {
            const Rank& rR = ranks[r];
            if (s == 0) {
                engine.Put(geometry, rR.mX.data(), adios2::Mode::Sync);
                engine.Put(conn, rR.mConn.data(), adios2::Mode::Sync);
                const double rv = static_cast<double>(r);
                engine.Put(rank_var, &rv, adios2::Mode::Sync);
            }
            engine.Put(ids, rR.mIds.data(), adios2::Mode::Sync);
            engine.Put(ghost, rR.mGhost.data(), adios2::Mode::Sync);
            std::vector<double> values;
            for (std::int64_t id : rR.mIds)
                values.push_back(static_cast<double>(id) + 100.0 * s);
            engine.Put(u, values.data(), adios2::Mode::Sync);
        }
        if (StrayBlock && s == 0) {
            ghost.SetSelection({{}, {1}});
            const std::uint8_t one = 1;
            engine.Put(ghost, &one, adios2::Mode::Sync);
            ghost.SetSelection({{}, {10}});
        }
        engine.EndStep();
    }
    engine.Close();
}

TEST(Vtx, ConcatenatesRankBlocksAndLowersLagrangeCells) {
    VtxTempDir dir;
    const std::string path = dir / "run.bp";
    vtx_write(path, 3);
    const Mesh mesh = meshioplusplus::read_vtx(path);
    ASSERT_EQ(mesh.NumPoints(), 20u);
    ASSERT_EQ(mesh.NumCellBlocks(), 1u);
    const auto cells = mesh.Cells(0);
    EXPECT_EQ(cells.Type(), "tetra10");
    ASSERT_EQ(cells.NumCells(), 2u);
    const auto* c = cells.Conn().As<std::int64_t>();
    EXPECT_EQ(c[0], 0);
    EXPECT_EQ(c[10], 10);  // the second rank's numbering is offset
    EXPECT_EQ(c[19], 19);
    const auto* rank = mesh.CellData("rank", 0).As<double>();
    EXPECT_EQ(rank[0], 0.0);
    EXPECT_EQ(rank[1], 1.0);
    EXPECT_EQ(mesh.FieldData("meshio:time").As<double>()[0], 0.0);
}

TEST(Vtx, ReusePolicyCarriesTheMeshForward) {
    VtxTempDir dir;
    const std::string path = dir / "run.bp";
    vtx_write(path, 3);
    ReadOptions opts;
    opts.mTimeStep = 2;
    const Mesh mesh = meshioplusplus::read_vtx(path, opts);
    EXPECT_EQ(mesh.NumPoints(), 20u);
    EXPECT_EQ(mesh.FieldData("meshio:time").As<double>()[0], 1.0);
    const auto* u = mesh.PointData("u").As<double>();
    EXPECT_EQ(u[0], 200.0);
    EXPECT_EQ(u[10], 210.0);
    EXPECT_EQ(meshioplusplus::vtx_time_values(path), (std::vector<double>{0.0, 0.5, 1.0}));
    opts.mTimeStep = 3;
    EXPECT_THROW(meshioplusplus::read_vtx(path, opts), ReadError);
}

TEST(Vtx, DropGhostsWeldsOntoOwners) {
    VtxTempDir dir;
    const std::string path = dir / "run.bp";
    vtx_write(path, 1);
    ReadOptions opts;
    opts.mGhosts = GhostPolicy::Drop;
    const Mesh mesh = meshioplusplus::read_vtx(path, opts);
    EXPECT_EQ(mesh.NumPoints(), 14u);  // 20 minus the shared face's six ghosts
    EXPECT_FALSE(mesh.HasPointData("vtkGhostType"));
    EXPECT_FALSE(mesh.HasPointData("vtkOriginalPointIds"));
    const auto* c = mesh.Cells(0).Conn().As<std::int64_t>();
    const auto* u = mesh.PointData("u").As<double>();
    // The second tetrahedron's corner 1 is the first one's corner 1 (id 1).
    EXPECT_EQ(c[11], c[1]);
    EXPECT_EQ(u[c[10]], 10.0);
}

TEST(Vtx, SkipsBlocksMatchingNoRank) {
    VtxTempDir dir;
    const std::string path = dir / "run.bp";
    vtx_write(path, 2, true, true);
    const Mesh mesh = meshioplusplus::read_vtx(path);
    ASSERT_TRUE(mesh.HasPointData("vtkGhostType"));
    EXPECT_EQ(mesh.PointData("vtkGhostType").Shape()[0], 20u);
}

TEST(Vtx, RefusesAFileWithoutSchema) {
    VtxTempDir dir;
    const std::string path = dir / "plain.bp";
    vtx_write(path, 1, false);
    try {
        meshioplusplus::read_vtx(path);
        FAIL() << "expected a ReadError";
    } catch (const ReadError& rE) {
        EXPECT_NE(std::string(rE.what()).find("adios4dolfinx"), std::string::npos);
    }
    EXPECT_THROW(meshioplusplus::read_vtx(dir / "missing.bp"), ReadError);
}

TEST(Vtx, MetadataFromTheBlockLists) {
    VtxTempDir dir;
    const std::string path = dir / "run.bp";
    vtx_write(path, 3);
    const auto meta = meshioplusplus::read_vtx_metadata(path, {});
    EXPECT_FALSE(meta.mFellBackToFullRead);
    EXPECT_EQ(meta.mNumPoints, 20u);
    ASSERT_EQ(meta.mCellBlocks.size(), 1u);
    EXPECT_EQ(meta.mCellBlocks[0].mType, "tetra10");
    EXPECT_EQ(meta.mCellBlocks[0].mNumCells, 2u);
    EXPECT_EQ(meta.mTimeValues, (std::vector<double>{0.0, 0.5, 1.0}));
    EXPECT_EQ(meta.mPointDataNames,
              (std::vector<std::string>{"u", "vtkGhostType", "vtkOriginalPointIds"}));
    EXPECT_EQ(meta.mCellDataNames, (std::vector<std::string>{"rank"}));
}

TEST(Vtx, RegistrySniffAndSequenceGlob) {
    VtxTempDir dir;
    vtx_write(dir / "run_0.bp", 1);
    vtx_write(dir / "run_1.bp", 2);
    EXPECT_EQ(meshioplusplus::resolve_format(dir / "run_0.bp", ""), "vtx");
    std::filesystem::rename(dir / "run_1.bp", dir / "noext");
    EXPECT_EQ(meshioplusplus::sniff_format(dir / "noext"), "vtx");
    std::filesystem::rename(dir / "noext", dir / "run_1.bp");
    EXPECT_TRUE(meshioplusplus::seq_format_may_have_steps("vtx"));
    meshioplusplus::SequenceInput in;
    in.mPattern = dir / "run_*.bp";
    const auto entries = meshioplusplus::sequence_expand(in);
    ASSERT_EQ(entries.size(), 3u);  // one step, then two
    EXPECT_EQ(std::filesystem::path(entries[0].mPath).filename(), "run_0.bp");
    EXPECT_EQ(std::filesystem::path(entries[2].mPath).filename(), "run_1.bp");
}

}  // namespace

TEST(VtxWriter, StepsRoundTripAndAnEmptyMeshIsRefused) {
    VtxTempDir dir;
    meshioplusplus::Mesh mesh;
    {
        // Two P2 triangles' worth of nodes: one triangle6 with a vector and a cell array.
        meshioplusplus::NDArray pts(meshioplusplus::DType::Float64,
                                    {std::size_t{6}, std::size_t{3}});
        const double x[6][3] = {{0, 0, 0},   {1, 0, 0},     {0, 1, 0},
                                {0.5, 0, 0}, {0.5, 0.5, 0}, {0, 0.5, 0}};
        std::memcpy(pts.As<double>(), x, sizeof(x));
        mesh.AssignPoints(std::move(pts));
        meshioplusplus::NDArray conn(meshioplusplus::DType::Int64,
                                     {std::size_t{1}, std::size_t{6}});
        for (int k = 0; k < 6; ++k)
            conn.As<std::int64_t>()[k] = k;
        mesh.AddCellBlock("triangle6", std::move(conn));
        meshioplusplus::NDArray u(meshioplusplus::DType::Float64, {std::size_t{6}});
        for (int k = 0; k < 6; ++k)
            u.As<double>()[k] = k;
        mesh.AddPointData("u", std::move(u));
        meshioplusplus::NDArray rho(meshioplusplus::DType::Float64, {std::size_t{1}});
        rho.As<double>()[0] = 2.5;
        mesh.AddCellData("rho", {std::move(rho)});
    }
    const std::string path = dir / "w.bp";
    meshioplusplus::VtxSeriesWriter writer(path);
    writer.Write(0.0, mesh);
    writer.Write(0.5, mesh);
    writer.Finalize();
    EXPECT_EQ(writer.NumSteps(), 2u);
    EXPECT_EQ(meshioplusplus::vtx_time_values(path), (std::vector<double>{0.0, 0.5}));
    ReadOptions opts;
    opts.mTimeStep = 1;
    const Mesh back = meshioplusplus::read_vtx(path, opts);
    ASSERT_EQ(back.NumCellBlocks(), 1u);
    EXPECT_EQ(back.Cells(0).Type(), "triangle6");
    EXPECT_EQ(back.NumPoints(), 6u);
    EXPECT_EQ(back.PointData("u").As<double>()[5], 5.0);
    EXPECT_EQ(back.CellData("rho", 0).As<double>()[0], 2.5);
    EXPECT_EQ(back.FieldData("meshio:time").As<double>()[0], 0.5);

    const std::string one = dir / "one.bp";
    meshioplusplus::write_vtx(one, mesh);
    EXPECT_EQ(meshioplusplus::read_vtx(one).Cells(0).Type(), "triangle6");

    // A mesh with no cells has nothing to write.
    Mesh empty;
    empty.AssignPoints(
        meshioplusplus::NDArray(meshioplusplus::DType::Float64, {std::size_t{2}, std::size_t{3}}));
    EXPECT_THROW(meshioplusplus::write_vtx(dir / "empty.bp", empty), meshioplusplus::WriteError);
}

namespace {

Mesh mixed_mesh(double U0 = 0.0, double X0 = 0.0) {
    Mesh mesh;
    meshioplusplus::NDArray pts(meshioplusplus::DType::Float64, {std::size_t{7}, std::size_t{3}});
    const double x[7][3] = {{X0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0},
                            {2, 0, 0},  {2, 1, 0}, {5, 5, 5}};
    std::memcpy(pts.As<double>(), x, sizeof(x));
    mesh.AssignPoints(std::move(pts));
    const auto block = [&](const char* type, std::vector<std::int64_t> nodes) {
        meshioplusplus::NDArray c(meshioplusplus::DType::Int64, {std::size_t{1}, nodes.size()});
        std::copy(nodes.begin(), nodes.end(), c.As<std::int64_t>());
        mesh.AddCellBlock(type, std::move(c));
    };
    block("triangle", {0, 1, 2});
    block("quad", {1, 4, 5, 2});
    block("triangle", {0, 2, 3});
    meshioplusplus::NDArray u(meshioplusplus::DType::Float64, {std::size_t{7}});
    for (int k = 0; k < 7; ++k)
        u.As<double>()[k] = k;
    u.As<double>()[0] = U0;
    mesh.AddPointData("u", std::move(u));
    std::vector<meshioplusplus::NDArray> rho;
    for (int k = 0; k < 3; ++k) {
        meshioplusplus::NDArray a(meshioplusplus::DType::Float64, {std::size_t{1}});
        a.As<double>()[0] = k + 1;
        rho.push_back(std::move(a));
    }
    mesh.AddCellData("rho", std::move(rho));
    return mesh;
}

}  // namespace

namespace {

// A mesh of a tetrahedron and a triangle with a vector, a scalar and a cell array.
Mesh fides_mesh(bool OneType) {
    Mesh mesh;
    meshioplusplus::NDArray pts(meshioplusplus::DType::Float64, {std::size_t{5}, std::size_t{3}});
    const double x[5][3] = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}, {0, 0, 1}};
    std::memcpy(pts.As<double>(), x, sizeof(x));
    mesh.AssignPoints(std::move(pts));
    auto block = [&](const char* pType, std::size_t Nodes, std::initializer_list<int> Ids) {
        meshioplusplus::NDArray conn(meshioplusplus::DType::Int64, {std::size_t{1}, Nodes});
        std::size_t k = 0;
        for (const int id : Ids)
            conn.As<std::int64_t>()[k++] = id;
        mesh.AddCellBlock(pType, std::move(conn));
    };
    if (OneType) {
        block("triangle", 3, {0, 1, 2});
        block("triangle", 3, {0, 2, 3});
    } else {
        block("tetra", 4, {0, 1, 2, 4});
        block("triangle", 3, {0, 1, 2});
    }
    meshioplusplus::NDArray vec(meshioplusplus::DType::Float64, {std::size_t{5}, std::size_t{3}});
    for (int k = 0; k < 15; ++k)
        vec.As<double>()[k] = k;
    mesh.AddPointData("vec", std::move(vec));
    std::vector<meshioplusplus::NDArray> ci;
    for (int b = 0; b < 2; ++b) {
        meshioplusplus::NDArray a(meshioplusplus::DType::Int32, {std::size_t{1}});
        a.As<std::int32_t>()[0] = 7 + b;
        ci.push_back(std::move(a));
    }
    mesh.AddCellData("ci", std::move(ci));
    return mesh;
}

}  // namespace

TEST(VtxFides, MixedAndSingleCellMeshesRoundTripWithTheFidesAttributes) {
    VtxTempDir dir;
    for (const bool one : {false, true}) {
        const Mesh mesh = fides_mesh(one);
        const std::string path = dir / (one ? "single.bp" : "mixed.bp");
        meshioplusplus::write_fides(path, mesh);
        const Mesh back = meshioplusplus::read_vtx(path);
        ASSERT_EQ(back.NumPoints(), 5u);
        ASSERT_EQ(back.NumCellBlocks(), one ? 1u : 2u);
        EXPECT_EQ(back.Cells(0).Type(), one ? "triangle" : "tetra");
        EXPECT_EQ(back.PointData("vec").Shape(), (std::vector<std::size_t>{5, 3}));
        EXPECT_EQ(back.PointData("vec").As<double>()[14], 14.0);
        EXPECT_EQ(back.CellData("ci", 0).As<std::int32_t>()[0], 7);
        EXPECT_EQ(back.CellDataNumBlocks("ci"), back.NumCellBlocks());

        adios2::ADIOS adios;
        adios2::IO io = adios.DeclareIO("fides_check");
        adios2::Engine engine = io.Open(path, adios2::Mode::Read);
        // ASSERT_TRUE, not ASSERT_EQ: gtest would print the enum through adios2_core.
        ASSERT_TRUE(engine.BeginStep() == adios2::StepStatus::OK);
        EXPECT_EQ(io.InquireAttribute<std::string>("Fides_Data_Model").Data().front(),
                  one ? "unstructured_single" : "unstructured");
        EXPECT_EQ(static_cast<bool>(io.InquireVariable<std::uint8_t>("cell_types")), !one);
        engine.EndStep();
        engine.Close();
    }
}

TEST(VtxFides, SeriesKeepsTheTimesAndRefusesAChangedMesh) {
    VtxTempDir dir;
    const std::string path = dir / "series.bp";
    meshioplusplus::FidesSeriesWriter writer(path);
    writer.Write(0.5, fides_mesh(false));
    writer.Write(1.5, fides_mesh(false));
    EXPECT_THROW(writer.Write(2.5, fides_mesh(true)), meshioplusplus::WriteError);
    writer.Finalize();
    EXPECT_EQ(writer.NumSteps(), 2u);
    EXPECT_EQ(meshioplusplus::vtx_time_values(path), (std::vector<double>{0.5, 1.5}));
    ReadOptions opts;
    opts.mTimeStep = 1;
    const Mesh back = meshioplusplus::read_vtx(path, opts);
    EXPECT_EQ(back.FieldData(meshioplusplus::kSequenceTimeKey).As<double>()[0], 1.5);
    opts.mTimeStep = 2;
    EXPECT_THROW(meshioplusplus::read_vtx(path, opts), ReadError);
}

TEST(VtxFides, UniformAndRectilinearGridsReadAsTheirHexahedra) {
    VtxTempDir dir;
    {
        adios2::ADIOS adios;
        adios2::IO io = adios.DeclareIO("fides_uniform");
        io.SetEngine("BP5");
        adios2::Engine engine = io.Open(dir / "u.bp", adios2::Mode::Write);
        io.DefineAttribute<std::string>("Fides_Data_Model", "uniform");
        io.DefineAttribute<std::string>("Fides_Dimensions", "dims");
        io.DefineAttribute<std::string>("Fides_Origin", "origin");
        io.DefineAttribute<std::string>("Fides_Spacing", "spacing");
        const std::string names[1] = {"p"};
        io.DefineAttribute<std::string>("Fides_Variable_List", names, 1);
        const std::string where[1] = {"points"};
        io.DefineAttribute<std::string>("Fides_Variable_Associations", where, 1);
        engine.BeginStep();
        const std::uint64_t dims[3] = {3, 2, 2};
        const double origin[3] = {1, 2, 3}, spacing[3] = {0.5, 2, 1.5};
        std::vector<double> p(12);
        for (int k = 0; k < 12; ++k)
            p[k] = k;
        auto put = [&](const char* pName, auto* pData, std::size_t N) {
            using T = std::remove_cv_t<std::remove_pointer_t<decltype(pData)>>;
            auto v = io.DefineVariable<T>(pName, {N}, {0}, {N});
            engine.Put(v, pData, adios2::Mode::Sync);
        };
        put("dims", dims, 3);
        put("origin", origin, 3);
        put("spacing", spacing, 3);
        put("p", p.data(), 12);
        engine.EndStep();
        engine.Close();
    }
    const Mesh grid = meshioplusplus::read_vtx(dir / "u.bp");
    ASSERT_EQ(grid.NumPoints(), 12u);
    ASSERT_EQ(grid.NumCellBlocks(), 1u);
    EXPECT_EQ(grid.Cells(0).Type(), "hexahedron");
    EXPECT_EQ(grid.Cells(0).NumCells(), 2u);
    EXPECT_EQ(grid.Points().As<double>()[3], 1.5);             // x of point 1
    EXPECT_EQ(grid.Points().As<double>()[3 * 11 + 2], 4.5);    // z of the last point
    EXPECT_EQ(grid.Cells(0).Conn().As<std::int64_t>()[2], 4);  // (1, 1, 0)
}

TEST(VtxWriter, SeveralCellTypesAreOneBlockEachAndReadBackWelded) {
    VtxTempDir dir;
    const Mesh mesh = mixed_mesh();
    const std::string path = dir / "mixed.bp";
    meshioplusplus::write_vtx(path, mesh);
    const Mesh back = meshioplusplus::read_vtx(path);
    // The shared points are one mesh again, in the mesh's order, the unused one included.
    ASSERT_EQ(back.NumPoints(), 7u);
    EXPECT_EQ(back.Points().As<double>()[6 * 3], 5.0);
    ASSERT_EQ(back.NumCellBlocks(), 3u);
    EXPECT_EQ(back.Cells(0).Type(), "triangle");
    EXPECT_EQ(back.Cells(1).Type(), "quad");
    EXPECT_EQ(back.Cells(2).Type(), "triangle");
    const std::int64_t* quad = back.Cells(1).Conn().As<std::int64_t>();
    EXPECT_EQ(quad[0], 1);
    EXPECT_EQ(quad[1], 4);
    EXPECT_EQ(quad[2], 5);
    EXPECT_EQ(quad[3], 2);
    for (int k = 0; k < 7; ++k)
        EXPECT_EQ(back.PointData("u").As<double>()[k], k);
    for (std::size_t b = 0; b < 3; ++b)
        EXPECT_EQ(back.CellData("rho", b).As<double>()[0], static_cast<double>(b + 1));
    EXPECT_FALSE(back.HasPointData("vtkGhostType"));
    EXPECT_FALSE(back.HasPointData("vtkOriginalPointIds"));
}

TEST(VtxWriter, PartsAreOneBlockEach) {
    VtxTempDir dir;
    Mesh mesh = mixed_mesh();
    std::vector<meshioplusplus::NDArray> part;
    for (int k = 0; k < 3; ++k) {
        meshioplusplus::NDArray a(meshioplusplus::DType::Int32, {std::size_t{1}});
        a.As<std::int32_t>()[0] = k == 1 ? 1 : 0;
        part.push_back(std::move(a));
    }
    mesh.AddCellData("partition:part", std::move(part));
    const std::string path = dir / "parts.bp";
    meshioplusplus::write_vtx(path, mesh);
    // Part 0 holds the two triangles, part 1 the quad: the cells come back grouped by part.
    const Mesh back = meshioplusplus::read_vtx(path);
    ASSERT_EQ(back.NumPoints(), 7u);
    ASSERT_EQ(back.NumCellBlocks(), 2u);
    EXPECT_EQ(back.Cells(0).Type(), "triangle");
    EXPECT_EQ(back.Cells(0).NumCells(), 2u);
    EXPECT_EQ(back.Cells(1).Type(), "quad");
    EXPECT_EQ(back.CellData("partition:part", 0).As<std::int32_t>()[1], 0);
    EXPECT_EQ(back.CellData("partition:part", 1).As<std::int32_t>()[0], 1);
}

TEST(VtxWriter, PartsOfOneCellTypeShareOneTypesValue) {
    // ParaView's reader shows no cells where `types` is an array, even of equal values.
    VtxTempDir dir;
    Mesh mesh;
    meshioplusplus::NDArray points(meshioplusplus::DType::Float64, {4, 3});
    const double xyz[12] = {0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0};
    std::copy(xyz, xyz + 12, points.As<double>());
    mesh.AssignPoints(std::move(points));
    meshioplusplus::NDArray conn(meshioplusplus::DType::Int64, {2, 3});
    const std::int64_t nodes[6] = {0, 1, 2, 0, 2, 3};
    std::copy(nodes, nodes + 6, conn.As<std::int64_t>());
    mesh.AddCellBlock("triangle", std::move(conn));
    std::vector<meshioplusplus::NDArray> part;
    part.emplace_back(meshioplusplus::DType::Int64, std::vector<std::size_t>{2});
    part[0].As<std::int64_t>()[0] = 0;
    part[0].As<std::int64_t>()[1] = 1;
    mesh.AddCellData("partition:part", std::move(part));
    meshioplusplus::write_vtx(dir / "parts.bp", mesh);
    meshioplusplus::write_vtx(dir / "mixed.bp", mixed_mesh());
    for (const bool parts : {true, false}) {
        adios2::ADIOS adios;
        adios2::IO io = adios.DeclareIO("read");
        adios2::Engine engine = io.Open(dir / (parts ? "parts.bp" : "mixed.bp"),
                                        adios2::Mode::ReadRandomAccess);
        EXPECT_EQ(io.AvailableVariables().at("types").at("SingleValue"), parts ? "true" : "false");
        engine.Close();
    }
    const Mesh back = meshioplusplus::read_vtx(dir / "parts.bp");
    EXPECT_EQ(back.NumPoints(), 4u);
    EXPECT_EQ(back.Cells(0).NumCells(), 2u);
}

TEST(VtxWriter, TheReusePolicyWritesTheMeshOnce) {
    VtxTempDir dir;
    const std::string path = dir / "reuse.bp";
    {
        meshioplusplus::VtxSeriesWriter writer(path, meshioplusplus::VtxMeshPolicy::Reuse);
        writer.Write(0.0, mixed_mesh());
        writer.Write(1.0, mixed_mesh(42.0));
        // A moved point cannot be written: the mesh is not written again.
        EXPECT_THROW(writer.Write(2.0, mixed_mesh(0.0, 9.0)), meshioplusplus::WriteError);
        writer.Finalize();
    }
    ReadOptions opts;
    opts.mTimeStep = 1;
    const Mesh back = meshioplusplus::read_vtx(path, opts);
    ASSERT_EQ(back.NumPoints(), 7u);
    ASSERT_EQ(back.NumCellBlocks(), 3u);
    EXPECT_EQ(back.PointData("u").As<double>()[0], 42.0);
    EXPECT_EQ(back.FieldData("meshio:time").As<double>()[0], 1.0);
}

#endif  // MESHIOPLUSPLUS_HAS_ADIOS2
