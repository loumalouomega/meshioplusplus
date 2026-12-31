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
// PLOT3D (roadmap 2.4.2): the writer's unformatted form read back, and the ASCII
// and raw variants sized from their bytes.

#include <cstdio>
#include <cstring>
#include <fstream>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "mesh_fixtures.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/plot3d.hpp"
#include "meshioplusplus/registry.hpp"

namespace {

/// A 3x2x2 lattice block with its plot3d:dims.
meshioplusplus::Mesh plot3d_test_block() {
    using namespace meshioplusplus;
    Mesh m;
    NDArray pts(DType::Float64, {12, 3});
    std::size_t p = 0;
    for (int k = 0; k < 2; ++k)
        for (int j = 0; j < 2; ++j)
            for (int i = 0; i < 3; ++i, ++p) {
                pts.As<double>()[p * 3 + 0] = i;
                pts.As<double>()[p * 3 + 1] = 0.5 * j;
                pts.As<double>()[p * 3 + 2] = 0.25 * k;
            }
    m.AssignPoints(std::move(pts));
    NDArray dims(DType::Int64, {1, 3});
    dims.As<std::int64_t>()[0] = 3;
    dims.As<std::int64_t>()[1] = 2;
    dims.As<std::int64_t>()[2] = 2;
    m.AddFieldData("plot3d:dims", std::move(dims));
    return m;
}

void plot3d_test_write(const std::string& rPath, const std::string& rBytes) {
    std::ofstream(rPath, std::ios::binary) << rBytes;
}

}  // namespace

TEST(Plot3d, TheUnformattedFormRoundTrips) {
    const std::string p = mt::temp_path("_plot3d.x");
    const auto mesh = plot3d_test_block();
    meshioplusplus::write_plot3d(p, mesh);
    const auto back = meshioplusplus::read_plot3d(p);
    ASSERT_EQ(back.NumPoints(), 12u);
    ASSERT_EQ(back.NumCellBlocks(), 1u);
    EXPECT_EQ(std::string(back.Cells(0).Type()), "hexahedron");
    EXPECT_EQ(back.Cells(0).NumCells(), 2u);
    for (std::size_t k = 0; k < 36; ++k)
        EXPECT_DOUBLE_EQ(meshioplusplus::detail::read_double(back.Points(), k),
                         meshioplusplus::detail::read_double(mesh.Points(), k));
    EXPECT_EQ(back.NumRegions(), 1u);
    // The registry reaches it by extension too.
    EXPECT_EQ(
        meshioplusplus::registry_read(p, meshioplusplus::resolve_format(p, ""), {}).NumPoints(),
        12u);
    std::remove(p.c_str());
}

TEST(Plot3d, AsciiAndRawVariantsAreSized) {
    // A 2-D single block, ASCII: dims then x then y.
    const std::string a = mt::temp_path("_plot3d_ascii.p3d");
    plot3d_test_write(a, "2 2\n0 1 0 1\n0 0 1 1\n");
    const auto ascii = meshioplusplus::read_plot3d(a);
    ASSERT_EQ(ascii.NumPoints(), 4u);
    EXPECT_EQ(std::string(ascii.Cells(0).Type()), "quad");
    // The same, raw little-endian float32 with a block count: 4 + 8 + 4*2*4 bytes.
    std::string raw;
    const std::int32_t ints[] = {1, 2, 2};
    raw.append(reinterpret_cast<const char*>(ints), sizeof(ints));
    const float xy[] = {0, 1, 0, 1, 0, 0, 1, 1};
    raw.append(reinterpret_cast<const char*>(xy), sizeof(xy));
    const std::string r = mt::temp_path("_plot3d_raw.x");
    plot3d_test_write(r, raw);
    meshioplusplus::Plot3dReadOptions o;
    o.mPrecision = 4;
    const auto rawmesh = meshioplusplus::read_plot3d(r, o);
    EXPECT_EQ(rawmesh.NumPoints(), 4u);
    EXPECT_DOUBLE_EQ(meshioplusplus::detail::read_double(rawmesh.Points(), 3), 1.0);
    std::remove(a.c_str());
    std::remove(r.c_str());
}

TEST(Plot3d, GarbageAndNonLatticesAreRefused) {
    const std::string g = mt::temp_path("_plot3d_bad.x");
    plot3d_test_write(g, std::string("\x01\x02\x03", 3));
    EXPECT_THROW(meshioplusplus::read_plot3d(g), meshioplusplus::ReadError);
    EXPECT_THROW(meshioplusplus::write_plot3d(g, mt::tri_mesh()), meshioplusplus::WriteError);
    std::remove(g.c_str());
}

// OVERFLOW ends the dimensions with nq and nqc, and gives each block 13 + max(2, nqc)
// reference values with an integer after the seventh.
TEST(Plot3d, AnOverflowSolutionIsRead) {
    using meshioplusplus::DType;
    const std::string grid = mt::temp_path("_plot3d_of.x");
    const std::string solution = mt::temp_path("_plot3d_of.q");
    meshioplusplus::write_plot3d(grid, plot3d_test_block());

    const auto record = [](const std::string& rPayload) {
        const auto n = static_cast<std::int32_t>(rPayload.size());
        std::string marker(4, '\0');
        std::memcpy(marker.data(), &n, 4);
        return marker + rPayload + marker;
    };
    const auto pack = [](const auto& rValues) {
        std::string out(rValues.size() * sizeof(rValues[0]), '\0');
        std::memcpy(out.data(), rValues.data(), out.size());
        return out;
    };
    const std::size_t nq = 9, nqc = 2, npoints = 12;
    std::vector<double> references(15);
    for (std::size_t i = 0; i < references.size(); ++i)
        references[i] = static_cast<double>(i);
    std::string reference = pack(references);
    reference.insert(7 * sizeof(double), pack(std::vector<std::int32_t>{42}));
    std::vector<double> values(nq * npoints);
    for (std::size_t i = 0; i < values.size(); ++i)
        values[i] = static_cast<double>(i);
    plot3d_test_write(solution, record(pack(std::vector<std::int32_t>{1})) +
                                    record(pack(std::vector<std::int32_t>{3, 2, 2, 9, 2})) +
                                    record(reference) + record(pack(values)));

    meshioplusplus::Plot3dReadOptions options;
    options.mSolution = solution;
    const meshioplusplus::Mesh mesh = meshioplusplus::read_plot3d(grid, options);
    const auto column = [&](const char* pName, std::size_t Components, std::size_t Column,
                            std::size_t Variable) {
        const auto& r_array = mesh.PointData(pName);
        for (std::size_t p = 0; p < npoints; ++p)
            EXPECT_EQ(r_array.template As<double>()[p * Components + Column],
                      static_cast<double>(Variable * npoints + p))
                << pName;
    };
    column("density", 1, 0, 0);
    for (std::size_t c = 0; c < 3; ++c)
        column("momentum", 3, c, 1 + c);
    column("energy", 1, 0, 4);
    column("gamma", 1, 0, 5);
    column("plot3d:species", nqc, 0, 6);
    column("plot3d:species", nqc, 1, 7);
    column("plot3d:turbulence", 1, 0, 8);
    const auto& r_more = mesh.FieldData("plot3d:overflow_reference");
    ASSERT_EQ(r_more.Shape(), (std::vector<std::size_t>{1, 12}));
    const std::vector<double> expected = {4, 5, 6, 42, 7, 8, 9, 10, 11, 12, 13, 14};
    for (std::size_t i = 0; i < expected.size(); ++i)
        EXPECT_EQ(r_more.As<double>()[i], expected[i]);
    std::remove(grid.c_str());
    std::remove(solution.c_str());
}
