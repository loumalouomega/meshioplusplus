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

// External includes
#include <gtest/gtest.h>

// System includes
#include <cmath>
#include <filesystem>
#include <fstream>
#include <sstream>

// Project includes
#include "mesh_fixtures.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/abaqus.hpp"
#include "meshioplusplus/formats/avsucd.hpp"
#include "meshioplusplus/formats/medit.hpp"
#include "meshioplusplus/formats/nastran.hpp"
#include "meshioplusplus/formats/netgen.hpp"
#include "meshioplusplus/formats/permas.hpp"
#include "meshioplusplus/formats/tecplot.hpp"
#include "meshioplusplus/formats/ugrid.hpp"
#include "meshioplusplus/operations/sequence.hpp"

// Generic helper for `void write_X(path, mesh)` / `Mesh read_X(path)`.
#define SIMPLE_RT(WRITER, READER, MESH, SUFFIX, ATOL)                            \
    mt::roundtrip([](const std::string& p, const mt::Mesh& m) { WRITER(p, m); }, \
                  [](const std::string& p) { return READER(p); }, MESH, SUFFIX, ATOL)

TEST(Medit, Basic) {
    SIMPLE_RT(meshioplusplus::write_medit_ascii, meshioplusplus::read_medit_ascii, mt::tri_mesh(),
              ".mesh", 1e-12);
    SIMPLE_RT(meshioplusplus::write_medit_ascii, meshioplusplus::read_medit_ascii, mt::tet_mesh(),
              ".mesh", 1e-12);
    SIMPLE_RT(meshioplusplus::write_medit_ascii, meshioplusplus::read_medit_ascii, mt::hex_mesh(),
              ".mesh", 1e-12);
    SIMPLE_RT(meshioplusplus::write_medit_ascii, meshioplusplus::read_medit_ascii, mt::quad_mesh(),
              ".mesh", 1e-12);
}

TEST(Nastran, Basic) {
    // The C++ reader is sentinel-gated to meshio-written files, so a self
    // round-trip is the supported path.
    SIMPLE_RT(meshioplusplus::write_nastran, meshioplusplus::read_nastran, mt::tri_mesh(), ".bdf",
              1e-10);
    SIMPLE_RT(meshioplusplus::write_nastran, meshioplusplus::read_nastran, mt::tet_mesh(), ".bdf",
              1e-10);
    SIMPLE_RT(meshioplusplus::write_nastran, meshioplusplus::read_nastran, mt::hex_mesh(), ".bdf",
              1e-10);
}

TEST(Abaqus, Basic) {
    SIMPLE_RT(meshioplusplus::write_abaqus, meshioplusplus::read_abaqus, mt::tri_mesh(), ".inp",
              1e-12);
    SIMPLE_RT(meshioplusplus::write_abaqus, meshioplusplus::read_abaqus, mt::tet_mesh(), ".inp",
              1e-12);
    SIMPLE_RT(meshioplusplus::write_abaqus, meshioplusplus::read_abaqus, mt::hex_mesh(), ".inp",
              1e-12);
}

TEST(Avsucd, Basic) {
    SIMPLE_RT(meshioplusplus::write_avsucd, meshioplusplus::read_avsucd, mt::tri_mesh(), ".avs",
              1e-12);
    SIMPLE_RT(meshioplusplus::write_avsucd, meshioplusplus::read_avsucd, mt::tet_mesh(), ".avs",
              1e-12);
    SIMPLE_RT(meshioplusplus::write_avsucd, meshioplusplus::read_avsucd, mt::hex_mesh(), ".avs",
              1e-12);
}

TEST(Avsucd, WarnsWhenDemotingAnExtraIntegerCellDataArray) {
    // AVS-UCD has exactly one integer "material id" column; a second integer
    // cell_data array is not dropped (it still lands in the generic
    // cell-data section, demoted to real-valued) but that demotion used to
    // happen with no diagnostic at all.
    mt::Mesh m = mt::tri_mesh();
    const std::size_t nc = m.Cells(0).NumCells();
    meshioplusplus::NDArray a(meshioplusplus::DType::Int32, {nc});
    meshioplusplus::NDArray b(meshioplusplus::DType::Int32, {nc});
    for (std::size_t i = 0; i < nc; ++i) {
        a.As<std::int32_t>()[i] = static_cast<std::int32_t>(i);
        b.As<std::int32_t>()[i] = static_cast<std::int32_t>(2 * i);
    }
    m.AppendCellData("first_material", std::move(a));
    m.AppendCellData("second_material", std::move(b));

    const std::string p = mt::temp_path(".avs");
    testing::internal::CaptureStderr();
    meshioplusplus::write_avsucd(p, m);
    const std::string err = testing::internal::GetCapturedStderr();
    EXPECT_NE(err.find("first_material"), std::string::npos) << err;
    EXPECT_NE(err.find("second_material"), std::string::npos) << err;

    std::error_code ec;
    std::filesystem::remove(p, ec);
}

TEST(Permas, Basic) {
    SIMPLE_RT(meshioplusplus::write_permas, meshioplusplus::read_permas, mt::tri_mesh(), ".post",
              1e-12);
    SIMPLE_RT(meshioplusplus::write_permas, meshioplusplus::read_permas, mt::tri_quad_mesh(),
              ".post", 1e-12);
    SIMPLE_RT(meshioplusplus::write_permas, meshioplusplus::read_permas, mt::hex_mesh(), ".post",
              1e-12);
}

TEST(Tecplot, SingleType) {
    SIMPLE_RT(meshioplusplus::write_tecplot, meshioplusplus::read_tecplot, mt::tri_mesh(), ".dat",
              1e-12);
    SIMPLE_RT(meshioplusplus::write_tecplot, meshioplusplus::read_tecplot, mt::quad_mesh(), ".dat",
              1e-12);
    SIMPLE_RT(meshioplusplus::write_tecplot, meshioplusplus::read_tecplot, mt::tet_mesh(), ".dat",
              1e-12);
    SIMPLE_RT(meshioplusplus::write_tecplot, meshioplusplus::read_tecplot, mt::hex_mesh(), ".dat",
              1e-12);
}

TEST(Ugrid, Basic) {
    SIMPLE_RT(meshioplusplus::write_ugrid, meshioplusplus::read_ugrid, mt::tri_mesh(), ".ugrid",
              1e-12);
    SIMPLE_RT(meshioplusplus::write_ugrid, meshioplusplus::read_ugrid, mt::tet_mesh(), ".ugrid",
              1e-12);
    SIMPLE_RT(meshioplusplus::write_ugrid, meshioplusplus::read_ugrid, mt::hex_mesh(), ".ugrid",
              1e-12);
}

TEST(Ugrid, BinaryFlavours) {
    // The flavour (endianness, float/int width, Fortran record markers) is
    // decoded from the penultimate filename suffix, so round-trip through each
    // to exercise the byte-swap, width, and Fortran-record branches that the
    // ASCII ".ugrid" path never touches.
    for (const char* suffix :
         {".b8.ugrid", ".b4.ugrid", ".lb8.ugrid", ".lb4.ugrid", ".r8.ugrid", ".lr8.ugrid"}) {
        SIMPLE_RT(meshioplusplus::write_ugrid, meshioplusplus::read_ugrid, mt::tet_mesh(), suffix,
                  1e-12);
        SIMPLE_RT(meshioplusplus::write_ugrid, meshioplusplus::read_ugrid, mt::hex_mesh(), suffix,
                  1e-12);
    }
}

TEST(Ugrid, ReadRejectsTruncatedBinary) {
    // A binary-flavour file shorter than its fixed count header must raise
    // rather than read past EOF.
    std::string path = mt::temp_path(".lb8.ugrid");
    {
        std::ofstream f(path, std::ios::binary);
        const char partial[4] = {0, 0, 0, 0};
        f.write(partial, sizeof(partial));
    }
    EXPECT_THROW(meshioplusplus::read_ugrid(path), meshioplusplus::ReadError);
    std::error_code ec;
    std::filesystem::remove(path, ec);
}

TEST(Netgen, Basic) {
    auto w = [](const std::string& p, const mt::Mesh& m) {
        meshioplusplus::write_netgen(p, m, ".16e");
    };
    auto r = [](const std::string& p) { return meshioplusplus::read_netgen(p); };
    mt::roundtrip(w, r, mt::tri_mesh(), ".vol");
    mt::roundtrip(w, r, mt::tet_mesh(), ".vol");
    mt::roundtrip(w, r, mt::hex_mesh(), ".vol");
}

TEST(Netgen, NativeExtrasAndOptionalGzip) {
    using namespace meshioplusplus;
    Mesh mesh = mt::tri_mesh();
    auto names = mt::int_data_array({2, 2});
    mesh.AddFieldData("wall", std::move(names));
    NDArray pairs(DType::Int64, {1, 3});
    pairs.As<std::int64_t>()[0] = 1;
    pairs.As<std::int64_t>()[1] = 2;
    pairs.As<std::int64_t>()[2] = 1;
    mesh.AddFieldData("netgen:identifications", std::move(pairs));
    NDArray types(DType::Int64, {1, 1});
    types.As<std::int64_t>()[0] = 2;
    mesh.AddFieldData("netgen:identificationtypes", std::move(types));
    for (const auto suffix : {".vol", ".vol.gz"}) {
        const auto path = mt::temp_path(suffix);
#ifndef MESHIOPLUSPLUS_HAS_ZLIB
        if (std::string(suffix) == ".vol.gz") {
            EXPECT_THROW(write_netgen(path, mesh, ".16e"), WriteError);
            continue;
        }
#endif
        write_netgen(path, mesh, ".16e");
        auto back = read_netgen(path);
        ASSERT_TRUE(back.HasFieldData("netgen:identifications"));
        EXPECT_EQ(detail::read_int(back.FieldData("netgen:identifications"), 1), 2);
        EXPECT_EQ(detail::read_int(back.FieldData("netgen:identificationtypes"), 0), 2);
        ASSERT_TRUE(back.HasFieldData("wall"));
        EXPECT_EQ(detail::read_int(back.FieldData("wall"), 0), 2);
        std::filesystem::remove(path);
    }
}

// --- Malformed-input reject paths ---
// These drive the readers' explicit `throw ReadError` branches that self
// round-trips never reach (medit.cpp:230, tecplot.cpp:185, nastran.cpp:265,
// netgen.cpp:233).

namespace {
std::string write_temp(const std::string& suffix, const std::string& contents) {
    std::string path = mt::temp_path(suffix);
    std::ofstream f(path);
    f << contents;
    return path;
}
}  // namespace

TEST(Medit, ReadRejectsMissingVertices) {
    std::string path = write_temp(".mesh", "MeshVersionFormatted 2\nDimension 3\n");
    EXPECT_THROW(meshioplusplus::read_medit_ascii(path), meshioplusplus::ReadError);
    std::error_code ec;
    std::filesystem::remove(path, ec);
}

TEST(Tecplot, TransientReadSelectsOneZoneBySolutionTime) {
    // roadmap §1 tier B1: two FEBLOCK zones sharing STRANDID=1, distinct
    // SOLUTIONTIME. Hand-written text -- Tecplot ASCII needs no external
    // tool, unlike MED/CGNS/cgnslib.
    const std::string contents =
        "VARIABLES = \"X\" \"Y\" \"u\"\n"
        "ZONE N=3 E=1 DATAPACKING=BLOCK ZONETYPE=FETRIANGLE SOLUTIONTIME=0.0 STRANDID=1\n"
        "0.0 1.0 0.0\n"
        "0.0 0.0 1.0\n"
        "10.0 20.0 30.0\n"
        "1 2 3\n"
        "ZONE N=3 E=1 DATAPACKING=BLOCK ZONETYPE=FETRIANGLE SOLUTIONTIME=2.5 STRANDID=1\n"
        "0.0 1.0 0.0\n"
        "0.0 0.0 1.0\n"
        "11.0 21.0 31.0\n"
        "1 2 3\n";
    std::string path = write_temp(".dat", contents);

    meshioplusplus::ReadOptions opts;
    const meshioplusplus::MeshMetadata meta = meshioplusplus::read_tecplot_metadata(path, opts);
    ASSERT_EQ(meta.mTimeValues.size(), 2u);
    EXPECT_DOUBLE_EQ(meta.mTimeValues[0], 0.0);
    EXPECT_DOUBLE_EQ(meta.mTimeValues[1], 2.5);
    EXPECT_EQ(meta.mNumPoints, 3u);
    ASSERT_EQ(meta.mCellBlocks.size(), 1u);
    EXPECT_EQ(meta.mCellBlocks[0].mType, "triangle");
    EXPECT_EQ(meta.mCellBlocks[0].mNumCells, 1u);

    meshioplusplus::ReadOptions first;
    first.mTimeStep = 0;
    const mt::Mesh out0 = meshioplusplus::read_tecplot(path, first);
    EXPECT_DOUBLE_EQ(meshioplusplus::detail::read_double(out0.PointData("u"), 0), 10.0);

    meshioplusplus::ReadOptions second;
    second.mTimeStep = 1;
    const mt::Mesh out1 = meshioplusplus::read_tecplot(path, second);
    EXPECT_DOUBLE_EQ(meshioplusplus::detail::read_double(out1.PointData("u"), 0), 11.0);

    meshioplusplus::ReadOptions last;
    last.mTimeStep = -1;
    const mt::Mesh out_last = meshioplusplus::read_tecplot(path, last);
    EXPECT_DOUBLE_EQ(meshioplusplus::detail::read_double(out_last.PointData("u"), 0), 11.0);

    meshioplusplus::ReadOptions too_far;
    too_far.mTimeStep = 5;
    EXPECT_THROW(meshioplusplus::read_tecplot(path, too_far), meshioplusplus::ReadError);

    EXPECT_TRUE(meshioplusplus::seq_format_may_have_steps("tecplot"));
    EXPECT_EQ(meshioplusplus::sequence_num_steps(path, "tecplot"), 2u);

    std::error_code ec;
    std::filesystem::remove(path, ec);
}

TEST(Tecplot, NonTransientMultiZoneConcatenatesAllZones) {
    // No SOLUTIONTIME anywhere: the "several static zones" case is not a
    // timeline, so every zone becomes one step with one cell block (and one
    // Cell region) per zone, points offset (not welded).
    const std::string contents =
        "VARIABLES = \"X\" \"Y\"\n"
        "ZONE N=3 E=1 DATAPACKING=BLOCK ZONETYPE=FETRIANGLE\n"
        "0.0 1.0 0.0\n"
        "0.0 0.0 1.0\n"
        "1 2 3\n"
        "ZONE N=3 E=1 DATAPACKING=BLOCK ZONETYPE=FETRIANGLE\n"
        "2.0 3.0 2.0\n"
        "2.0 2.0 3.0\n"
        "1 2 3\n";
    std::string path = write_temp(".dat", contents);

    const mt::Mesh out = meshioplusplus::read_tecplot(path);
    EXPECT_EQ(out.NumPoints(), 6u);
    std::size_t num_blocks = 0;
    for ([[maybe_unused]] const auto cb : out.CellRange())
        ++num_blocks;
    EXPECT_EQ(num_blocks, 2u);
    EXPECT_DOUBLE_EQ(meshioplusplus::detail::read_double(out.Points(), 0), 0.0);
    EXPECT_DOUBLE_EQ(meshioplusplus::detail::read_double(out.Points(), 3 * 2), 2.0);
    ASSERT_TRUE(out.HasCellData("tecplot:zone"));
    EXPECT_EQ(out.CellData("tecplot:zone", 0).As<std::int64_t>()[0], 0);
    EXPECT_EQ(out.CellData("tecplot:zone", 1).As<std::int64_t>()[0], 1);
    ASSERT_EQ(out.NumRegions(), 2u);
    EXPECT_EQ(out.Region(0).mName, "zone_0");
    EXPECT_EQ(out.Region(1).mName, "zone_1");

    meshioplusplus::ReadOptions opts;
    const meshioplusplus::MeshMetadata meta = meshioplusplus::read_tecplot_metadata(path, opts);
    EXPECT_TRUE(meta.mTimeValues.empty());
    EXPECT_EQ(meta.mNumPoints, 6u);
    EXPECT_EQ(meta.mCellBlocks.size(), 2u);

    std::error_code ec;
    std::filesystem::remove(path, ec);
}

TEST(Tecplot, MultiTypeWriteRoundTrips) {
    // write_tecplot no longer restricts to one cell type: one zone per
    // block, sharing points/nodal fields through VARSHARELIST.
    SIMPLE_RT(meshioplusplus::write_tecplot, meshioplusplus::read_tecplot, mt::tri_quad_mesh(),
              ".dat", 1e-12);
}

TEST(Tecplot, MultiTypeWriteSharesPointsAndTagsEachZoneWithARegion) {
    mt::Mesh in = mt::tri_quad_mesh();
    std::string path = mt::temp_path(".dat");
    meshioplusplus::write_tecplot(path, in);

    // Every zone after the first must VARSHARELIST its coordinates rather
    // than duplicating NumPoints() per zone in the raw text.
    std::ifstream f(path);
    std::stringstream ss;
    ss << f.rdbuf();
    const std::string text = ss.str();
    EXPECT_NE(text.find("VARSHARELIST"), std::string::npos);

    const mt::Mesh out = meshioplusplus::read_tecplot(path);
    EXPECT_EQ(out.NumPoints(), in.NumPoints());  // not duplicated per zone
    ASSERT_EQ(out.NumCellBlocks(), 3u);
    EXPECT_EQ(out.NumRegions(), 3u);
    std::error_code ec;
    std::filesystem::remove(path, ec);
}

TEST(Tecplot, MultiTypeWritePutsCellDataOnItsOwningZoneAndPassivesElsewhere) {
    // Only the first (triangle) block gets "material": CellDataNumBlocks()
    // stays below NumCellBlocks(), so the other two zones must declare it
    // PASSIVEVARLIST rather than inventing values for cells that have none.
    mt::Mesh in = mt::tri_quad_mesh();
    std::vector<meshioplusplus::NDArray> mat;
    mat.push_back(mt::data_array({10.0, 11.0}));
    in.AddCellData("material", std::move(mat));

    std::string path = mt::temp_path(".dat");
    meshioplusplus::write_tecplot(path, in);
    std::ifstream f(path);
    std::stringstream ss;
    ss << f.rdbuf();
    EXPECT_NE(ss.str().find("PASSIVEVARLIST"), std::string::npos);

    const mt::Mesh out = meshioplusplus::read_tecplot(path);
    ASSERT_TRUE(out.HasCellData("material"));
    EXPECT_DOUBLE_EQ(out.CellData("material", 0).As<double>()[0], 10.0);
    EXPECT_DOUBLE_EQ(out.CellData("material", 0).As<double>()[1], 11.0);
    // The other two zones declared "material" PASSIVEVARLIST: they read back
    // as NaN rather than inventing (or dropping) values for those cells.
    EXPECT_TRUE(std::isnan(out.CellData("material", 1).As<double>()[0]));
    EXPECT_TRUE(std::isnan(out.CellData("material", 2).As<double>()[0]));
    std::error_code ec;
    std::filesystem::remove(path, ec);
}

TEST(Tecplot, ConnectivityShareZoneReusesAnEarlierZonesConnectivity) {
    // Two zones with identical connectivity: the second points its
    // CONNECTIVITYSHAREZONE back at the first instead of repeating it.
    const std::string contents =
        "VARIABLES = \"X\" \"Y\" \"u\" \"v\"\n"
        "ZONE T=\"a\" N=3 E=1 DATAPACKING=BLOCK ZONETYPE=FETRIANGLE "
        "VARLOCATION=([4]=CELLCENTERED)\n"
        "0.0 1.0 0.0\n"
        "0.0 0.0 1.0\n"
        "1.0 2.0 3.0\n"
        "5.0\n"
        "1 2 3\n"
        "ZONE T=\"b\" N=3 E=1 DATAPACKING=BLOCK ZONETYPE=FETRIANGLE "
        "VARSHARELIST=([1-3]=1) CONNECTIVITYSHAREZONE=1 VARLOCATION=([4]=CELLCENTERED)\n"
        "6.0\n";
    std::string path = write_temp(".dat", contents);

    const mt::Mesh out = meshioplusplus::read_tecplot(path);
    EXPECT_EQ(out.NumPoints(), 3u);  // shared, not duplicated
    ASSERT_EQ(out.NumCellBlocks(), 2u);
    EXPECT_EQ(out.Cells(0).NumCells(), 1u);
    EXPECT_EQ(out.Cells(1).NumCells(), 1u);
    ASSERT_TRUE(out.HasCellData("v"));
    EXPECT_DOUBLE_EQ(out.CellData("v", 0).As<double>()[0], 5.0);
    EXPECT_DOUBLE_EQ(out.CellData("v", 1).As<double>()[0], 6.0);
    // Both blocks reference the same 3 shared points, 0-based.
    EXPECT_EQ(out.Cells(0).Conn().As<std::int64_t>()[0],
              out.Cells(1).Conn().As<std::int64_t>()[0]);

    std::error_code ec;
    std::filesystem::remove(path, ec);
}

TEST(Tecplot, ReadRejectsMissingVariables) {
    std::string path = write_temp(".dat", "ZONE N=1 E=1\n");
    EXPECT_THROW(meshioplusplus::read_tecplot(path), meshioplusplus::ReadError);
    std::error_code ec;
    std::filesystem::remove(path, ec);
}

// A face count near INT64_MAX: the running sum of the face node counts
// overflowed a signed integer (UBSan, found by the fuzzer; the input is
// tests/fuzz/regressions/tecplot/face-node-count-overflows-sum). The reader
// returns a mesh or throws ReadError; undefined behaviour is neither.
TEST(Tecplot, AFaceNodeCountThatOverflowsTheRunningSumIsAReadError) {
    const std::filesystem::path input = std::filesystem::path(__FILE__).parent_path() / ".." /
                                        "fuzz" / "regressions" / "tecplot" /
                                        "face-node-count-overflows-sum";
    ASSERT_TRUE(std::filesystem::exists(input)) << input;
    EXPECT_THROW(meshioplusplus::read_tecplot(input.string()), meshioplusplus::ReadError);
}

// The fuzzer's crash (regressions/tecplot/ascii-connectivity-id-overflows-offset):
// an id near INT64_MAX, saturated by the lenient parse, whose point offset
// overflowed (UBSan). It is refused before any offset is added.
TEST(Tecplot, AConnectivityIdNearInt64MaxIsAReadError) {
    const std::filesystem::path input = std::filesystem::path(__FILE__).parent_path() / ".." /
                                        "fuzz" / "regressions" / "tecplot" /
                                        "ascii-connectivity-id-overflows-offset";
    ASSERT_TRUE(std::filesystem::exists(input)) << input;
    EXPECT_THROW(meshioplusplus::read_tecplot(input.string()), meshioplusplus::ReadError);
}

// The node count is the bound: id 3 is a 3-node zone's last node, id 4 is past it.
TEST(Tecplot, AConnectivityIdPastTheNodeCountIsAReadError) {
    const std::string header =
        "VARIABLES = \"X\" \"Y\"\n"
        "ZONE N=3 E=1 DATAPACKING=POINT ZONETYPE=FETRIANGLE\n"
        "0.0 0.0\n"
        "1.0 0.0\n"
        "0.0 1.0\n";
    EXPECT_NO_THROW(meshioplusplus::read_tecplot(write_temp(".dat", header + "1 2 3\n")));
    EXPECT_THROW(meshioplusplus::read_tecplot(write_temp(".dat", header + "1 2 4\n")),
                 meshioplusplus::ReadError);
}

// An ordered zone with a zero dimension next to two factors of 2^32+1: their
// product wraps, and the cell count (2^32 times 2^32) wraps to zero. The zero
// must not hide the wrap from the overflow check.
TEST(Tecplot, AZeroDimensionDoesNotHideAWrappingOrderedProduct) {
    std::string path = write_temp(
        ".dat", "VARIABLES=\"X\" \"Y\"\nZONE I=0 J=4294967297 K=4294967297 F=POINT\n0 0\n");
    EXPECT_THROW(meshioplusplus::read_tecplot(path), meshioplusplus::ReadError);
    std::error_code ec;
    std::filesystem::remove(path, ec);
}

TEST(Nastran, ReadRejectsForeignFile) {
    // The C++ reader is sentinel-gated to meshio++-written files.
    std::string path = write_temp(".bdf", "$ some other tool's bulk data\nGRID,1,,0.,0.,0.\n");
    EXPECT_THROW(meshioplusplus::read_nastran(path), meshioplusplus::ReadError);
    std::error_code ec;
    std::filesystem::remove(path, ec);
}

TEST(Netgen, ReadRejectsInvalidFile) {
    std::string path = write_temp(".vol", "this is not a netgen mesh\n");
    EXPECT_THROW(meshioplusplus::read_netgen(path), meshioplusplus::ReadError);
    std::error_code ec;
    std::filesystem::remove(path, ec);
}
