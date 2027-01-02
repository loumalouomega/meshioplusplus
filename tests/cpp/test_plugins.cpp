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
 * @file test_plugins.cpp
 * @brief Provider plugins (providers.hpp, "plugins"): a shared library loaded at
 *        run time registers a provider through its two entry points, resolving
 *        the core's functions from this executable; one built for another ABI
 *        version is refused, and a plugin never replaces a provider that is
 *        already registered. And the plugins of the C contract (plugin_api.h):
 *        a pure C99 library registers a provider of every kind, its results are
 *        checked, and its errors arrive as the exceptions they stand for.
 */

// External includes
#include <gtest/gtest.h>

// System includes
#include <algorithm>
#include <array>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

// Project includes
#include "../../src/cpp/cli/viewers.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/step.hpp"
#include "meshioplusplus/operations/fit_cad.hpp"
#include "meshioplusplus/operations/mmg.hpp"
#include "meshioplusplus/providers.hpp"

// Project includes (tests)
#include "mesh_fixtures.hpp"

namespace {

using namespace meshioplusplus;

/// Loads the C99 plugin into empty slots, and puts back what was there.
class CPluginTest : public ::testing::Test {
protected:
    void SetUp() override {
        mBoolean = boolean_provider();
        mCrs = crs_provider();
        mRemesher = remesher();
        mOpenVdb = openvdb_provider();
        Clear();
        std::string error;
        ASSERT_TRUE(load_plugin(MESHIOPLUSPLUS_TEST_C_PLUGIN, &error)) << error;
    }
    void TearDown() override {
        Clear();
        if (mBoolean)
            register_boolean_provider(*mBoolean);
        if (mCrs)
            register_crs_provider(*mCrs);
        if (mRemesher)
            register_remesher(*mRemesher);
        if (mOpenVdb)
            register_openvdb_provider(*mOpenVdb);
    }

private:
    static void Clear() {
        unregister_boolean_provider();
        unregister_crs_provider();
        unregister_remesher();
        unregister_openvdb_provider();
        remove_tet_mesher("c-tet");
        remove_quad_remesher("c-quad");
        remove_graph_partitioner("c-parts");
        remove_viewer("c-viewer");
    }

    std::shared_ptr<const BooleanProvider> mBoolean;
    std::shared_ptr<const CrsProvider> mCrs;
    std::shared_ptr<const RemesherProvider> mRemesher;
    std::shared_ptr<const OpenVdbProvider> mOpenVdb;
};

/// The message of the exception of type @p TError that @p rCall throws.
template <class TError, class F>
std::string message_of(F&& rCall) {
    try {
        rCall();
    } catch (const TError& rError) {
        return rError.what();
    } catch (const std::exception& rError) {
        return std::string("another exception: ") + rError.what();
    }
    return "no exception";
}

const std::vector<std::array<double, 3>> kCorner = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
const std::vector<std::array<std::int64_t, 3>> kCornerFaces = {
    {0, 2, 1}, {0, 1, 3}, {0, 3, 2}, {1, 2, 3}};

/// Two tetrahedra and a triangle with data of several types and every kind of region.
Mesh decorated_mesh() {
    const auto ints = [](DType Type, std::vector<std::size_t> Shape,
                         const std::vector<std::int64_t>& rValues) {
        NDArray out(Type, std::move(Shape));
        for (std::size_t i = 0; i < rValues.size(); ++i)
            detail::write_int(out, i, rValues[i]);
        return out;
    };
    Mesh mesh;
    NDArray points(DType::Float32, {5, 3});  // converted: the contract has doubles
    const float xyz[15] = {0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 1, 1, 1};
    std::copy(xyz, xyz + 15, points.As<float>());
    mesh.AssignPoints(std::move(points));
    mesh.AddCellBlock("tetra", ints(DType::Int32, {2, 4}, {0, 1, 2, 3, 1, 2, 3, 4}));
    mesh.AddCellBlock("triangle", ints(DType::Int64, {1, 3}, {0, 1, 2}));
    mesh.AddPointData("t", ints(DType::Int16, {5}, {1, 2, 3, 4, 5}));
    std::vector<NDArray> cell;
    cell.push_back(ints(DType::UInt8, {2, 2}, {1, 2, 3, 4}));
    cell.push_back(ints(DType::UInt8, {1, 2}, {5, 6}));
    mesh.AddCellData("c", std::move(cell));
    mesh.AddFieldData("scalar", ints(DType::Int64, {}, {42}));
    mesh.AddRegion(Region("p", RegionKind::Point, 0, 7, ints(DType::Int64, {2}, {1, 4})));
    mesh.AddRegion(Region("empty", RegionKind::Cell, 3, -1, ints(DType::Int64, {0}, {})));
    mesh.AddRegion(Region("s", RegionKind::Side, 2, 9, ints(DType::Int64, {1, 2}, {1, 3})));
    return mesh;
}

TEST_F(CPluginTest, ATetMesherMeshesAndItsErrorIsAnException) {
    const auto p_mesher = tet_mesher("c-tet");
    ASSERT_NE(p_mesher, nullptr);
    EXPECT_EQ(p_mesher->mVersion, "1.0");
    EXPECT_TRUE(p_mesher->mKeepsBoundary);
    TetMeshRegionRequest request;
    request.mPoints = kCorner;
    request.mTriangles = kCornerFaces;
    const TetMeshRegionResult result = p_mesher->mMeshRegion(request);
    ASSERT_EQ(result.mPoints.size(), 5u);
    EXPECT_EQ(result.mPoints[4], (std::array<double, 3>{0.25, 0.25, 0.25}));
    ASSERT_EQ(result.mTets.size(), 4u);
    EXPECT_EQ(result.mTets[0], (std::array<std::int64_t, 4>{0, 1, 2, 4}));
    request.mGrading = 0.95;
    EXPECT_EQ(message_of<std::runtime_error>([&] { p_mesher->mMeshRegion(request); }),
              "c-tet: no grading of 0.95");
}

TEST_F(CPluginTest, ArraysAreCheckedBeforeTheyAreUsed) {
    QuadRemeshRequest quads;
    quads.mPoints = kCorner;
    quads.mTriangles = kCornerFaces;
    const auto p_quad = quad_remesher("c-quad");
    ASSERT_NE(p_quad, nullptr);
    EXPECT_EQ(p_quad->mRemesh(quads).mQuads[3], (std::array<std::int64_t, 4>{1, 2, 3, 3}));
    quads.mSeed = 13;
    EXPECT_NE(message_of<std::runtime_error>([&] {
                  p_quad->mRemesh(quads);
              }).find("names a point it does not have"),
              std::string::npos);

    const std::array<std::int64_t, 5> offsets{0, 1, 3, 5, 6};
    const std::array<std::int64_t, 6> neighbours{1, 0, 2, 1, 3, 2};
    GraphPartitionerRequest graph;
    graph.mpXadj = offsets.data();
    graph.mpAdjncy = neighbours.data();
    graph.mNumVertices = 4;
    graph.mNParts = 3;
    const auto p_parts = graph_partitioner("c-parts");
    ASSERT_NE(p_parts, nullptr);
    EXPECT_EQ(p_parts->mPartition(graph), (std::vector<std::int64_t>{0, 1, 2, 0}));
    graph.mSeed = 13;
    EXPECT_NE(
        message_of<std::runtime_error>([&] { p_parts->mPartition(graph); }).find("not asked for"),
        std::string::npos);
    graph.mMode = 2;
    EXPECT_EQ(message_of<Unsupported>([&] { p_parts->mPartition(graph); }),
              "c-parts is not strong");
}

TEST_F(CPluginTest, BooleansAndCoordinatesGoThrough) {
    ASSERT_NE(boolean_provider(), nullptr);
    BooleanRequest request;
    request.mPointsA = request.mPointsB = kCorner;
    request.mTrianglesA = request.mTrianglesB = kCornerFaces;
    const BooleanReply reply = boolean_provider()->mBoolean(request);
    EXPECT_EQ(reply.mPoints.size(), 8u);
    ASSERT_EQ(reply.mTriangles.size(), 8u);
    EXPECT_EQ(reply.mTriangles[7], (std::array<std::int64_t, 3>{5, 6, 7}));
    request.mOp = 1;
    EXPECT_EQ(message_of<std::invalid_argument>([&] { boolean_provider()->mBoolean(request); }),
              "c-boolean only joins");

    ASSERT_NE(crs_provider(), nullptr);
    CrsRequest crs{"EPSG:2", "EPSG:1", kCorner};
    EXPECT_EQ(crs_provider()->mTransform(crs)[1], (std::array<double, 3>{1001, 0, 0}));
    crs.mTargetCrs = "EPSG:2";  // refused without a message
    EXPECT_EQ(message_of<std::invalid_argument>([&] { crs_provider()->mTransform(crs); }),
              "c-crs failed with status 3");
}

TEST_F(CPluginTest, AMeshCrossesWithAllItsDataAndRegions) {
    const Mesh mesh = decorated_mesh();
    AdaptOptions options;
    options.mHsiz = 1.0;
    options.mSize = "t";
    options.mParameters.mFrozen = {1, 0, 0, 0, 0};
    options.mParameters.mRequired = {"p"};
    options.mParameters.mLocal = {{"s", -1.0, 0.5, -1.0}};
    const AdaptResult result = adapt(mesh, options);
    EXPECT_EQ(result.mReport.mLibrary, "c99");
    EXPECT_EQ(result.mReport.mStatus, MmgStatus::LowFailure);
    EXPECT_EQ(result.mReport.mNumElementsIn, 7);
    EXPECT_EQ(result.mReport.mNumPointsOut, 5);
    EXPECT_EQ(result.mReport.mWarnings,
              (std::vector<std::string>{"size=t frozen=5 required=p local=s:0.5", "second"}));
    const Mesh& r_out = result.mMesh;
    ASSERT_EQ(r_out.NumPoints(), 5u);
    for (std::size_t i = 0; i < 15; ++i)
        EXPECT_EQ(detail::read_double(r_out.Points(), i), detail::read_double(mesh.Points(), i));
    ASSERT_EQ(r_out.NumCellBlocks(), 2u);
    EXPECT_EQ(r_out.Cells(0).Type(), "tetra");
    EXPECT_EQ(detail::read_int(r_out.Cells(0).Conn(), 7), 4);
    EXPECT_EQ(r_out.PointData("t").Dtype(), DType::Int16);
    EXPECT_EQ(r_out.CellData("c", 0).Shape(), (std::vector<std::size_t>{2, 2}));
    EXPECT_EQ(detail::read_int(r_out.CellData("c", 1), 1), 6);
    EXPECT_TRUE(r_out.FieldData("scalar").Shape().empty());
    EXPECT_EQ(detail::read_int(r_out.FieldData("scalar"), 0), 42);
    ASSERT_EQ(r_out.NumRegions(), mesh.NumRegions());
    for (std::size_t r = 0; r < mesh.NumRegions(); ++r)
        EXPECT_TRUE(regions_equal(r_out.Region(r), mesh.Region(r))) << mesh.Region(r).mName;
}

TEST_F(CPluginTest, ABadMeshAndAMissingOperationAreRefused) {
    Mesh mesh = decorated_mesh();
    AdaptOptions options;
    options.mHsiz = 13.0;  // fails after it has filled the result
    EXPECT_EQ(message_of<Unsupported>([&] { adapt(mesh, options); }), "13 is unlucky");
    EXPECT_NE(message_of<Unsupported>([&] {
                  move(mesh, MoveOptions());
              }).find("'c-remesher' was built without move"),
              std::string::npos);
    while (mesh.NumRegions() > 0)
        mesh.RemoveRegion(0);
    NDArray one(DType::Int64, {1});
    mesh.AddRegion(Region("r", RegionKind::Point, std::move(one)));
    options.mHsiz = 14.0;
    EXPECT_NE(message_of<std::runtime_error>([&] {
                  adapt(mesh, options);
              }).find("a region 'r' that names what it does not have"),
              std::string::npos);
}

TEST_F(CPluginTest, AViewerShowsAndDraws) {
    const auto p_viewer = viewer("c-viewer");
    ASSERT_NE(p_viewer, nullptr);
    EXPECT_EQ(p_viewer->mVersion, "1.0");
    const Mesh mesh = mt::tri_mesh();
    ViewerOptions options;
    options.mName = "plate";
    options.mKind = "surface";
    options.mColorBy = "u";
    options.mWidth = 64;
    options.mHeight = 48;
    options.mTransparent = true;
    const std::string path = mt::temp_path("c_viewer.txt");
    p_viewer->mScreenshot(mesh, options, path);
    std::string line;
    std::ifstream file(path);
    std::getline(file, line);
    EXPECT_EQ(line, "plate: 4 points, kind surface, by 'u', 64x48, transparent");
    // Rows of many lengths arrive as triangles.
    Mesh ragged;
    ragged.AssignPoints(mt::tri_mesh().Points());
    ragged.AddPolygonBlock("polygon", {{0, 1, 2}, {0, 1, 2, 3}});
    EXPECT_NO_THROW(p_viewer->mScreenshot(ragged, options, path));
    options.mColorBy = "missing";
    EXPECT_EQ(message_of<std::invalid_argument>([&] { p_viewer->mView(mesh, options); }),
              "c-viewer: nothing to show");
}

// `view --backend`: cli/viewers.hpp, compiled into the tests.
TEST_F(CPluginTest, TheCliFindsAViewer) {
    EXPECT_EQ(cli::find_viewer()->mName, "c-viewer");
    EXPECT_EQ(cli::view_backend("auto", true, true), "c-viewer");
    EXPECT_EQ(cli::view_backend("auto", false, true), "terminal");  // no window can open
    EXPECT_EQ(cli::view_backend("auto", false, false), "c-viewer");
    EXPECT_EQ(cli::view_backend("c-viewer", false, true), "c-viewer");
    EXPECT_EQ(cli::view_backend("terminal", true, true), "terminal");
    EXPECT_NE(message_of<std::runtime_error>([] {
                  cli::view_backend("vtk", true, true);
              }).find("expected auto, terminal, c-viewer"),
              std::string::npos);
    remove_viewer("c-viewer");
    EXPECT_EQ(cli::find_viewer(), nullptr);
    EXPECT_EQ(cli::view_backend("auto", true, true), "terminal");
    EXPECT_NE(message_of<std::runtime_error>([] {
                  cli::view_backend("auto", true, false);
              }).find("MESHIOPLUSPLUS_PLUGIN_PATH"),
              std::string::npos);
}

TEST(Providers, AViewerIsFoundByName) {
    ViewerProvider shown;
    shown.mName = "test-viewer";
    int calls = 0;
    shown.mView = [&calls](const Mesh&, const ViewerOptions&) { ++calls; };
    add_viewer(shown);
    const auto names = viewer_names();
    EXPECT_NE(std::find(names.begin(), names.end(), "test-viewer"), names.end());
    viewer("test-viewer")->mView(mt::tri_mesh(), {});
    EXPECT_EQ(calls, 1);
    remove_viewer("test-viewer");
    EXPECT_EQ(viewer("test-viewer"), nullptr);
}

TEST_F(CPluginTest, FilesAreReadAndRefused) {
    ASSERT_NE(openvdb_provider(), nullptr);
    const Mesh mesh = openvdb_provider()->mRead("any.vdb");
    EXPECT_EQ(mesh.NumPoints(), 4u);
    EXPECT_EQ(message_of<ReadError>([] { openvdb_provider()->mRead("missing.vdb"); }),
              "c-vdb: no such file");
    EXPECT_EQ(message_of<WriteError>([&] { openvdb_provider()->mWrite("any.vdb", mesh); }),
              "c-vdb: read-only");
}

TEST_F(CPluginTest, NeverReplacesARegisteredProvider) {
    CrsProvider own;
    own.mName = "already-here";
    register_crs_provider(std::move(own));
    EXPECT_TRUE(load_plugin(MESHIOPLUSPLUS_TEST_C_PLUGIN));
    EXPECT_EQ(crs_provider()->mName, "already-here");
}

TEST(CPlugins, ARegistrationThatFailsSaysWhy) {
    std::string error;
    EXPECT_FALSE(load_plugin(MESHIOPLUSPLUS_TEST_C_PLUGIN_REFUSES, &error));
    EXPECT_EQ(error, "no licence for this machine");
}

}  // namespace

#if defined(MESHIOPLUSPLUS_TEST_PLUGIN)

namespace {

using namespace meshioplusplus;

/// Restores whatever CAD kernel was registered when the test started.
class PluginKernelGuard {
public:
    PluginKernelGuard() : mSaved(cad_kernel()) {}
    ~PluginKernelGuard() {
        unregister_cad_kernel();
        if (mSaved)
            register_cad_kernel(*mSaved);
    }

private:
    std::shared_ptr<const CadKernelProvider> mSaved;
};

}  // namespace

TEST(Plugins, ALoadedPluginFillsAnEmptySlot) {
    PluginKernelGuard guard;
    unregister_cad_kernel();
    std::string error;
    ASSERT_TRUE(load_plugin(MESHIOPLUSPLUS_TEST_PLUGIN, &error)) << error;
    ASSERT_NE(cad_kernel(), nullptr);
    EXPECT_EQ(cad_kernel()->mName, "plugin-fake");
    EXPECT_TRUE(cad_read_has_occt());
    EXPECT_TRUE(fit_cad_has_occt());  // what mio_has_occt() reports
    EXPECT_STREQ(fit_cad_occt_version(), "7.7.7");
    // The plugin's code runs: its reader throws its own message.
    try {
        read_step("any.step");
        FAIL() << "expected the plugin's ReadError";
    } catch (const ReadError& rErr) {
        EXPECT_NE(std::string(rErr.what()).find("from the plugin"), std::string::npos);
    }
}

TEST(Plugins, AnotherAbiVersionIsRefused) {
    PluginKernelGuard guard;
    unregister_cad_kernel();
    std::string error;
    EXPECT_FALSE(load_plugin(MESHIOPLUSPLUS_TEST_PLUGIN_BAD_ABI, &error));
    EXPECT_NE(error.find("ABI version 1"), std::string::npos) << error;
    EXPECT_EQ(cad_kernel(), nullptr);
}

TEST(Plugins, NeverReplacesARegisteredProvider) {
    PluginKernelGuard guard;
    CadKernelProvider own;
    own.mName = "already-here";
    own.mVersion = "1";
    register_cad_kernel(std::move(own));
    EXPECT_TRUE(load_plugin(MESHIOPLUSPLUS_TEST_PLUGIN));
    EXPECT_EQ(cad_kernel()->mName, "already-here");
}

TEST(Plugins, MissingFilesAndLibrariesWithoutEntryPointsAreReported) {
    std::string error;
    EXPECT_FALSE(load_plugin("/no/such/meshioplusplus_plugin_x.so", &error));
    EXPECT_FALSE(error.empty());
    // The test executable exports no plugin entry points.
    error.clear();
    EXPECT_FALSE(load_plugin(MESHIOPLUSPLUS_TEST_PLUGIN_BAD_ABI "x", &error));
    EXPECT_FALSE(error.empty());
}

TEST(Plugins, ADirectoryAndAPathListAreSearched) {
    PluginKernelGuard guard;
    unregister_cad_kernel();
    EXPECT_EQ(load_plugins(MESHIOPLUSPLUS_TEST_PLUGIN_DIR), 1);
    EXPECT_EQ(cad_kernel()->mName, "plugin-fake");

    unregister_cad_kernel();
    const std::string list = std::string("/no/such/dir:") + MESHIOPLUSPLUS_TEST_PLUGIN_DIR + ":";
    EXPECT_EQ(load_plugins(list), 1);
    EXPECT_EQ(load_plugins(""), 0);
}

#else

TEST(Plugins, NotBuiltOnThisPlatform) {
    GTEST_SKIP() << "plugins need a platform where a library resolves its host's symbols";
}

#endif
