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

// Project includes
#include "mesh_fixtures.hpp"
#include "meshioplusplus/detail/polyhedron.hpp"

#ifdef MESHIOPLUSPLUS_HAS_HDF5

#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <vector>

#include <hdf5.h>

#include "meshioplusplus/detail/cell_subdivision.hpp"
#include "meshioplusplus/detail/hdf5_util.hpp"
#include "meshioplusplus/detail/length_unit.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/cgns.hpp"
#ifdef MESHIOPLUSPLUS_HAS_CGNSLIB
#include <cgnslib.h>
#endif
#include "meshioplusplus/operations/sequence.hpp"
#include "meshioplusplus/operations/stats.hpp"

using meshioplusplus::detail::read_double;  // NOLINT
namespace h5 = meshioplusplus::h5;

namespace {

// A fixed-length, NULLTERM-padded string attribute -- cgnslib's own
// ADFH_Get_Label/open_node read "name"/"label"/"type" as exactly this shape
// (33/33/3 bytes) and, empirically, crash on a variable-length one (the
// h5py-style attribute `h5::write_attr_string` writes), rather than erroring
// gracefully. Mirrors cgns.cpp's own file-private cgns_write_attr_str, which
// is why hand-built CGNS fixtures in this file use this instead of the
// shared h5:: helper.
void cgns_write_fixed_attr_str(hid_t loc, const std::string& rName, const std::string& rValue,
                               std::size_t size) {
    h5::Hid t(H5Tcopy(H5T_C_S1), H5Tclose);
    H5Tset_size(t, size);
    H5Tset_strpad(t, H5T_STR_NULLTERM);
    h5::Hid space(H5Screate(H5S_SCALAR), H5Sclose);
    h5::Hid a(H5Acreate2(loc, rName.c_str(), t, space, H5P_DEFAULT, H5P_DEFAULT), H5Aclose);
    std::string buf(size, '\0');
    std::memcpy(buf.data(), rValue.data(), std::min(rValue.size(), size));
    H5Awrite(a, t, buf.data());
}

void cgns_write_node_flags(hid_t loc) {
    hsize_t dim = 1;
    h5::Hid space(H5Screate_simple(1, &dim, nullptr), H5Sclose);
    h5::Hid a(H5Acreate2(loc, "flags", H5T_STD_I32LE, space, H5P_DEFAULT, H5P_DEFAULT), H5Aclose);
    std::int32_t v = 1;
    H5Awrite(a, H5T_NATIVE_INT32, &v);
}

// The three CGNS node-identity attributes at once -- name/label/type.
void cgns_write_test_node_attrs(hid_t loc, const std::string& rName, const std::string& rLabel,
                                const std::string& rType) {
    cgns_write_fixed_attr_str(loc, "name", rName, 33);
    cgns_write_fixed_attr_str(loc, "label", rLabel, 33);
    cgns_write_fixed_attr_str(loc, "type", rType, 3);
    cgns_write_node_flags(loc);
}

using P3 = std::array<double, 3>;

P3 cgns_mid(const P3& a, const P3& b) {
    return {(a[0] + b[0]) / 2, (a[1] + b[1]) / 2, (a[2] + b[2]) / 2};
}

P3 cgns_avg(const std::vector<P3>& rPts) {
    P3 c{0, 0, 0};
    for (const P3& p : rPts)
        for (int k = 0; k < 3; ++k)
            c[k] += p[k];
    for (int k = 0; k < 3; ++k)
        c[k] /= static_cast<double>(rPts.size());
    return c;
}

meshioplusplus::NDArray cgns_points_from(const std::vector<P3>& rPts) {
    meshioplusplus::NDArray out(meshioplusplus::DType::Float64, {rPts.size(), 3});
    double* d = out.As<double>();
    for (std::size_t i = 0; i < rPts.size(); ++i)
        for (int k = 0; k < 3; ++k)
            d[i * 3 + k] = rPts[i][k];
    return out;
}

}  // namespace

TEST(Cgns, RoundTripLinear) {
    for (int gzip : {-1, 4}) {
        auto w = [=](const std::string& p, const mt::Mesh& m) {
            meshioplusplus::write_cgns(p, m, gzip);
        };
        auto r = [](const std::string& p) { return meshioplusplus::read_cgns(p); };
        mt::roundtrip(w, r, mt::line_mesh(), ".cgns");
        mt::roundtrip(w, r, mt::tri_mesh(), ".cgns");
        mt::roundtrip(w, r, mt::quad_mesh(), ".cgns");
        mt::roundtrip(w, r, mt::tet_mesh(), ".cgns");
        mt::roundtrip(w, r, mt::hex_mesh(), ".cgns");
        mt::roundtrip(w, r, mt::wedge_mesh(), ".cgns");
    }
}

TEST(Cgns, RoundTripQuadratic) {
    auto w = [](const std::string& p, const mt::Mesh& m) { meshioplusplus::write_cgns(p, m, -1); };
    auto r = [](const std::string& p) { return meshioplusplus::read_cgns(p); };
    mt::roundtrip(w, r, mt::triangle6_mesh(), ".cgns");
    mt::roundtrip(w, r, mt::quad8_mesh(), ".cgns");
    mt::roundtrip(w, r, mt::tet10_mesh(), ".cgns");
    mt::roundtrip(w, r, mt::hex20_mesh(), ".cgns");  // the permutation canary
}

TEST(Cgns, RoundTripMultiBlock) {
    // Unlike MED, CGNS keeps same-type blocks as separate sections -- but
    // block count and order must still round-trip exactly.
    std::string p = mt::temp_path(".cgns");
    meshioplusplus::Mesh m = mt::tri_quad_mesh();  // triangle(2), quad(1), triangle(1)
    meshioplusplus::write_cgns(p, m, -1);
    meshioplusplus::Mesh out = meshioplusplus::read_cgns(p);

    ASSERT_EQ(out.NumCellBlocks(), 3u);
    EXPECT_EQ(out.Cells(0).Type(), "triangle");
    EXPECT_EQ(out.Cells(0).NumCells(), 2u);
    EXPECT_EQ(out.Cells(1).Type(), "quad");
    EXPECT_EQ(out.Cells(1).NumCells(), 1u);
    EXPECT_EQ(out.Cells(2).Type(), "triangle");
    EXPECT_EQ(out.Cells(2).NumCells(), 1u);

    std::error_code ec;
    std::filesystem::remove(p, ec);
}

TEST(Cgns, TwoDimensionalPoints) {
    std::string p = mt::temp_path(".cgns");
    meshioplusplus::Mesh m = mt::tri_mesh_2d();  // genuinely (n,2) points
    meshioplusplus::write_cgns(p, m, -1);

    {
        h5::SilenceErrors silence;
        h5::Hid f(H5Fopen(p.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT), H5Fclose);
        h5::Hid base = h5::open_group(f, "Base");
        meshioplusplus::NDArray basedata = h5::read_dataset(base, " data");
        ASSERT_EQ(basedata.Size(), 2u);
        EXPECT_EQ(meshioplusplus::detail::read_int(basedata, 0), 2);  // CellDim
        EXPECT_EQ(meshioplusplus::detail::read_int(basedata, 1), 2);  // PhysDim
        h5::Hid coords = h5::open_group(f, "Base/Zone1/GridCoordinates");
        EXPECT_FALSE(h5::exists(coords, "CoordinateZ"));
        EXPECT_TRUE(h5::exists(coords, "CoordinateX"));
        EXPECT_TRUE(h5::exists(coords, "CoordinateY"));
    }

    meshioplusplus::Mesh out = meshioplusplus::read_cgns(p);
    EXPECT_EQ(out.PointDim(), 2u);
    EXPECT_EQ(out.NumPoints(), m.NumPoints());

    std::error_code ec;
    std::filesystem::remove(p, ec);
}

TEST(Cgns, NodeLayout) {
    std::string p = mt::temp_path(".cgns");
    meshioplusplus::write_cgns(p, mt::tet_mesh(), -1);

    h5::SilenceErrors silence;
    h5::Hid f(H5Fopen(p.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT), H5Fclose);

    // Root node attributes + reserved datasets.
    EXPECT_EQ(h5::read_attr_string(f, "name"), "HDF5 MotherNode");
    EXPECT_EQ(h5::read_attr_string(f, "label"), "Root Node of HDF5 File");
    EXPECT_EQ(h5::read_attr_string(f, "type"), "MT");
    EXPECT_TRUE(h5::exists(f, " format"));
    EXPECT_TRUE(h5::exists(f, " hdf5version"));
    {
        meshioplusplus::NDArray hv = h5::read_dataset(f, " hdf5version");
        EXPECT_EQ(hv.Size(), 33u);
    }

    // CGNSLibraryVersion.
    h5::Hid cgver = h5::open_group(f, "CGNSLibraryVersion");
    EXPECT_EQ(h5::read_attr_string(cgver, "label"), "CGNSLibraryVersion_t");
    EXPECT_EQ(h5::read_attr_string(cgver, "type"), "R4");
    EXPECT_EQ(h5::read_attr_int(cgver, "flags"), 1);

    // Base.
    h5::Hid base = h5::open_group(f, "Base");
    EXPECT_EQ(h5::read_attr_string(base, "label"), "CGNSBase_t");
    meshioplusplus::NDArray basedata = h5::read_dataset(base, " data");
    ASSERT_EQ(basedata.Size(), 2u);
    EXPECT_EQ(meshioplusplus::detail::read_int(basedata, 0), 3);  // CellDim
    EXPECT_EQ(meshioplusplus::detail::read_int(basedata, 1), 3);  // PhysDim

    // Zone1: shape (3,1) = {NVertex, NCell, 0}.
    h5::Hid zone = h5::open_group(base, "Zone1");
    EXPECT_EQ(h5::read_attr_string(zone, "label"), "Zone_t");
    meshioplusplus::NDArray zdata = h5::read_dataset(zone, " data");
    ASSERT_EQ(zdata.Shape().size(), 2u);
    EXPECT_EQ(zdata.Shape()[0], 3u);
    EXPECT_EQ(zdata.Shape()[1], 1u);
    EXPECT_EQ(meshioplusplus::detail::read_int(zdata, 0), 5);  // tet_mesh: 5 points
    EXPECT_EQ(meshioplusplus::detail::read_int(zdata, 1), 2);  // 2 tetra
    EXPECT_EQ(meshioplusplus::detail::read_int(zdata, 2), 0);

    // ZoneType: 12 bytes, no NUL.
    h5::Hid zt = h5::open_group(zone, "ZoneType");
    meshioplusplus::NDArray ztdata = h5::read_dataset(zt, " data");
    EXPECT_EQ(ztdata.Size(), 12u);

    // A section's "name"/"flags" attributes and a NBR-free structural check.
    h5::Hid sect = h5::open_group(zone, "TETRA_4_1");
    EXPECT_EQ(h5::read_attr_string(sect, "name"), "TETRA_4_1");
    EXPECT_EQ(h5::read_attr_string(sect, "label"), "Elements_t");
    EXPECT_EQ(h5::read_attr_int(sect, "flags"), 1);
    meshioplusplus::NDArray sdata = h5::read_dataset(sect, " data");
    ASSERT_EQ(sdata.Size(), 2u);
    EXPECT_EQ(meshioplusplus::detail::read_int(sdata, 0), 10);  // TETRA_4 code
    h5::Hid rng = h5::open_group(sect, "ElementRange");
    meshioplusplus::NDArray range = h5::read_dataset(rng, " data");
    EXPECT_EQ(meshioplusplus::detail::read_int(range, 0), 1);
    EXPECT_EQ(meshioplusplus::detail::read_int(range, 1), 2);

    std::error_code ec;
    std::filesystem::remove(p, ec);
}

TEST(Cgns, FlowSolutionRoundTrip) {
    // point_data at "Vertex", cell_data at "CellCenter" (v9.9.0). A k>1 array
    // becomes k sibling DataArray_t nodes -- CGNS has no NumberOfComponents --
    // and is re-joined on read.
    std::string p = mt::temp_path(".cgns");
    meshioplusplus::Mesh m = mt::tri_mesh();
    const std::size_t np = m.NumPoints();
    const std::size_t nc = m.Cells(0).NumCells();

    meshioplusplus::NDArray temp(meshioplusplus::DType::Float64, {np});
    for (std::size_t i = 0; i < np; ++i)
        temp.As<double>()[i] = static_cast<double>(i) + 0.5;
    m.AddPointData("temperature", std::move(temp));

    meshioplusplus::NDArray vel(meshioplusplus::DType::Float64, {np, 3});
    for (std::size_t i = 0; i < np * 3; ++i)
        vel.As<double>()[i] = static_cast<double>(i) * 2.0;
    m.AddPointData("velocity", std::move(vel));

    meshioplusplus::NDArray mat(meshioplusplus::DType::Float64, {nc});
    for (std::size_t i = 0; i < nc; ++i)
        mat.As<double>()[i] = 7.0 + static_cast<double>(i);
    m.AddCellData("material", {std::move(mat)});

    meshioplusplus::write_cgns(p, m, -1);

    // Raw node layout: the split component nodes really are DataArray_t under
    // a FlowSolution_t whose GridLocation says Vertex/CellCenter.
    {
        h5::SilenceErrors silence;
        h5::Hid f(H5Fopen(p.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT), H5Fclose);
        h5::Hid sol = h5::open_group(f, "Base/Zone1/FlowSolution");
        EXPECT_EQ(h5::read_attr_string(sol, "label"), "FlowSolution_t");
        h5::Hid gl = h5::open_group(sol, "GridLocation");
        EXPECT_EQ(h5::read_attr_string(gl, "label"), "GridLocation_t");
        meshioplusplus::NDArray loc = h5::read_dataset(gl, " data");
        ASSERT_EQ(loc.Size(), 6u);  // "Vertex", no trailing NUL
        for (const char* name : {"velocity_0", "velocity_1", "velocity_2", "temperature"}) {
            ASSERT_TRUE(h5::exists(sol, name)) << name;
            h5::Hid g = h5::open_group(sol, name);
            EXPECT_EQ(h5::read_attr_string(g, "label"), "DataArray_t") << name;
            EXPECT_EQ(h5::read_dataset(g, " data").Size(), np) << name;
        }
        EXPECT_FALSE(h5::exists(sol, "velocity"));  // split, not interleaved

        h5::Hid csol = h5::open_group(f, "Base/Zone1/FlowSolutionCells");
        h5::Hid cgl = h5::open_group(csol, "GridLocation");
        EXPECT_EQ(h5::read_dataset(cgl, " data").Size(), 10u);  // "CellCenter"
        EXPECT_TRUE(h5::exists(csol, "material"));
    }

    meshioplusplus::Mesh out = meshioplusplus::read_cgns(p);
    ASSERT_TRUE(out.HasPointData("velocity"));
    const meshioplusplus::NDArray& v = out.PointData("velocity");
    ASSERT_EQ(v.Shape().size(), 2u);
    EXPECT_EQ(v.Shape()[0], np);
    EXPECT_EQ(v.Shape()[1], 3u);
    for (std::size_t i = 0; i < np * 3; ++i)
        EXPECT_DOUBLE_EQ(read_double(v, i), static_cast<double>(i) * 2.0);

    ASSERT_TRUE(out.HasPointData("temperature"));
    EXPECT_EQ(out.PointData("temperature").Shape().size(), 1u);  // stays 1-D
    ASSERT_TRUE(out.HasCellData("material"));
    ASSERT_EQ(out.CellDataNumBlocks("material"), 1u);
    for (std::size_t i = 0; i < nc; ++i)
        EXPECT_DOUBLE_EQ(read_double(out.CellData("material", 0), i), 7.0 + static_cast<double>(i));

    std::error_code ec;
    std::filesystem::remove(p, ec);
}

TEST(Cgns, CellDataSplitsBackAcrossBlocks) {
    // A zone-wide CellCenter array is concatenated block-major on write and
    // split back by each section's cell count on read.
    std::string p = mt::temp_path(".cgns");
    meshioplusplus::Mesh m = mt::tri_quad_mesh();  // triangle(2), quad(1), triangle(1)
    std::vector<meshioplusplus::NDArray> blocks;
    double v = 0.0;
    for (std::size_t b = 0; b < m.NumCellBlocks(); ++b) {
        meshioplusplus::NDArray d(meshioplusplus::DType::Float64, {m.Cells(b).NumCells()});
        for (std::size_t c = 0; c < m.Cells(b).NumCells(); ++c)
            d.As<double>()[c] = v++;
        blocks.push_back(std::move(d));
    }
    m.AddCellData("tag", std::move(blocks));

    meshioplusplus::write_cgns(p, m, -1);
    meshioplusplus::Mesh out = meshioplusplus::read_cgns(p);

    ASSERT_EQ(out.NumCellBlocks(), 3u);
    ASSERT_EQ(out.CellDataNumBlocks("tag"), 3u);
    double expect = 0.0;
    for (std::size_t b = 0; b < out.NumCellBlocks(); ++b) {
        const meshioplusplus::NDArray& d = out.CellData("tag", b);
        ASSERT_EQ(d.Size(), out.Cells(b).NumCells()) << b;
        for (std::size_t c = 0; c < d.Size(); ++c)
            EXPECT_DOUBLE_EQ(read_double(d, c), expect++);
    }

    std::error_code ec;
    std::filesystem::remove(p, ec);
}

TEST(Cgns, LegacyRead) {
    // The pre-v9.8.0 layout: no node attributes at all, structurally
    // distinguished from the spec layout by the absence of a "label"
    // attribute equal to "CGNSBase_t" anywhere under the root.
    std::string p = mt::temp_path(".cgns");
    {
        h5::SilenceErrors silence;
        h5::Hid f = h5::create_file(p);
        h5::Hid base = h5::create_group(f, "Base");
        h5::Hid zone = h5::create_group(base, "Zone1");
        h5::Hid coords = h5::create_group(zone, "GridCoordinates");
        const std::vector<std::vector<double>> xyz = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
        for (int c = 0; c < 3; ++c) {
            h5::Hid g = h5::create_group(coords, c == 0   ? "CoordinateX"
                                                 : c == 1 ? "CoordinateY"
                                                          : "CoordinateZ");
            meshioplusplus::NDArray col(meshioplusplus::DType::Float64, {xyz.size()});
            for (std::size_t i = 0; i < xyz.size(); ++i)
                col.As<double>()[i] = xyz[i][static_cast<std::size_t>(c)];
            h5::write_dataset(g, " data", col);
        }
        h5::Hid elems = h5::create_group(zone, "GridElements");
        h5::Hid rng = h5::create_group(elems, "ElementRange");
        h5::Hid conn = h5::create_group(elems, "ElementConnectivity");
        meshioplusplus::NDArray range(meshioplusplus::DType::Int64, {2});
        range.As<std::int64_t>()[0] = 1;
        range.As<std::int64_t>()[1] = 1;
        h5::write_dataset(rng, " data", range);
        meshioplusplus::NDArray flat(meshioplusplus::DType::Int64, {4});
        std::int64_t ids[4] = {1, 2, 3, 4};
        for (int i = 0; i < 4; ++i)
            flat.As<std::int64_t>()[i] = ids[i];
        h5::write_dataset(conn, " data", flat);
    }

    meshioplusplus::Mesh out = meshioplusplus::read_cgns(p);
    EXPECT_EQ(out.NumPoints(), 4u);
    ASSERT_EQ(out.NumCellBlocks(), 1u);
    EXPECT_EQ(out.Cells(0).Type(), "tetra");
    EXPECT_EQ(out.Cells(0).NumCells(), 1u);

    std::error_code ec;
    std::filesystem::remove(p, ec);
}

TEST(Cgns, TransientReadSelectsOneStepByFlowSolutionPointers) {
    // roadmap §1 tier B1: the raw-HDF5 reader's own BaseIterativeData_t/
    // ZoneIterativeData_t parsing, hand-built via h5:: calls rather than
    // cgnslib (see CgnsMll's twin test for the MLL path against real cgnslib
    // bytes, which this fixture -- close enough to satisfy this reader, not
    // close enough to satisfy cgnslib's own stricter internal validation --
    // does not reach). When cgnslib IS linked in, read_cgns/read_cgns_metadata
    // try it FIRST, so this test -- which exists to pin the raw path
    // specifically -- skips rather than asserting on the MLL's (already
    // separately covered) behaviour on a fixture not built to its exact
    // requirements.
    if (meshioplusplus::cgns_has_cgnslib())
        GTEST_SKIP() << "raw-HDF5-path-specific fixture; see CgnsMll's own transient test for "
                        "the cgnslib path";

    meshioplusplus::Mesh m;
    m.AssignPoints(mt::points_from({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}));
    m.AddCellBlock("tetra", mt::conn_from({{0, 1, 2, 3}}));
    {
        meshioplusplus::NDArray press(meshioplusplus::DType::Float64, {4});
        const double v[4] = {10, 20, 30, 40};
        for (int i = 0; i < 4; ++i)
            press.As<double>()[i] = v[i];
        m.AddPointData("Pressure", std::move(press));
    }
    const std::string path = mt::temp_path("_transient.cgns");
    meshioplusplus::write_cgns(path, m, -1);

    {
        h5::SilenceErrors silence;
        h5::Hid f(H5Fopen(path.c_str(), H5F_ACC_RDWR, H5P_DEFAULT), H5Fclose);
        h5::Hid base = h5::open_group(f, "Base");
        h5::Hid zone = h5::open_group(base, "Zone1");

        // A second FlowSolution_t, matching "FlowSolution"'s own shape, with
        // distinguishable values.
        h5::Hid sol2 = h5::create_group(zone, "FlowSolution2");
        cgns_write_test_node_attrs(sol2, "FlowSolution2", "FlowSolution_t", "MT");
        h5::Hid gl = h5::create_group(sol2, "GridLocation");
        cgns_write_test_node_attrs(gl, "GridLocation", "GridLocation_t", "C1");
        {
            meshioplusplus::NDArray loc(meshioplusplus::DType::Int8, {6});
            const std::string s = "Vertex";
            for (std::size_t i = 0; i < s.size(); ++i)
                loc.As<std::int8_t>()[i] = static_cast<std::int8_t>(s[i]);
            h5::write_dataset(gl, " data", loc);
        }
        h5::Hid press = h5::create_group(sol2, "Pressure");
        cgns_write_test_node_attrs(press, "Pressure", "DataArray_t", "R8");
        {
            meshioplusplus::NDArray vals(meshioplusplus::DType::Float64, {4});
            const double v[4] = {11, 21, 31, 41};
            for (int i = 0; i < 4; ++i)
                vals.As<double>()[i] = v[i];
            h5::write_dataset(press, " data", vals);
        }

        // SimulationType_t: cgnslib's cg_biter_read requires this to
        // recognize the base as carrying time-dependent data at all, even
        // though this reader's own BaseIterativeData_t lookup does not.
        h5::Hid simtype = h5::create_group(base, "SimulationType");
        cgns_write_test_node_attrs(simtype, "SimulationType", "SimulationType_t", "C1");
        {
            const std::string s = "TimeAccurate";
            meshioplusplus::NDArray sim(meshioplusplus::DType::Int8, {s.size()});
            for (std::size_t i = 0; i < s.size(); ++i)
                sim.As<std::int8_t>()[i] = static_cast<std::int8_t>(s[i]);
            h5::write_dataset(simtype, " data", sim);
        }

        // BaseIterativeData_t/TimeValues.
        h5::Hid biter = h5::create_group(base, "TimeIterValues");
        cgns_write_test_node_attrs(biter, "TimeIterValues", "BaseIterativeData_t", "I4");
        {
            meshioplusplus::NDArray nsteps(meshioplusplus::DType::Int32, {1});
            nsteps.As<std::int32_t>()[0] = 2;
            h5::write_dataset(biter, " data", nsteps);
        }
        h5::Hid tv = h5::create_group(biter, "TimeValues");
        cgns_write_test_node_attrs(tv, "TimeValues", "DataArray_t", "R8");
        {
            meshioplusplus::NDArray times(meshioplusplus::DType::Float64, {2});
            times.As<double>()[0] = 0.0;
            times.As<double>()[1] = 2.5;
            h5::write_dataset(tv, " data", times);
        }

        // ZoneIterativeData_t/FlowSolutionPointers: (2, 32) Int8, one
        // fixed-width space-padded name per row -- the HDF5-mapping row-major
        // shape of the ADF/Fortran {32, N} dims (see cgns.cpp's own comment).
        h5::Hid ziter = h5::create_group(zone, "ZoneIterativeData");
        cgns_write_test_node_attrs(ziter, "ZoneIterativeData", "ZoneIterativeData_t", "MT");
        h5::Hid fp = h5::create_group(ziter, "FlowSolutionPointers");
        cgns_write_test_node_attrs(fp, "FlowSolutionPointers", "DataArray_t", "C1");
        {
            meshioplusplus::NDArray ptrs(meshioplusplus::DType::Int8, {2, 32});
            std::int8_t* d = ptrs.As<std::int8_t>();
            for (std::size_t i = 0; i < 64; ++i)
                d[i] = ' ';
            const std::string n1 = "FlowSolution", n2 = "FlowSolution2";
            for (std::size_t i = 0; i < n1.size(); ++i)
                d[i] = static_cast<std::int8_t>(n1[i]);
            for (std::size_t i = 0; i < n2.size(); ++i)
                d[32 + i] = static_cast<std::int8_t>(n2[i]);
            h5::write_dataset(fp, " data", ptrs);
        }
    }

    meshioplusplus::ReadOptions opts;
    const meshioplusplus::MeshMetadata meta = meshioplusplus::read_cgns_metadata(path, opts);
    ASSERT_EQ(meta.mTimeValues.size(), 2u);
    EXPECT_DOUBLE_EQ(meta.mTimeValues[0], 0.0);
    EXPECT_DOUBLE_EQ(meta.mTimeValues[1], 2.5);

    meshioplusplus::ReadOptions first;
    first.mTimeStep = 0;
    const mt::Mesh out0 = meshioplusplus::read_cgns(path, first);
    EXPECT_DOUBLE_EQ(read_double(out0.PointData("Pressure"), 0), 10.0);

    meshioplusplus::ReadOptions second;
    second.mTimeStep = 1;
    const mt::Mesh out1 = meshioplusplus::read_cgns(path, second);
    EXPECT_DOUBLE_EQ(read_double(out1.PointData("Pressure"), 0), 11.0);

    meshioplusplus::ReadOptions too_far;
    too_far.mTimeStep = 5;
    EXPECT_THROW(meshioplusplus::read_cgns(path, too_far), meshioplusplus::ReadError);

    std::remove(path.c_str());
}

// A jagged polygon block used to be refused outright; since v9.21.0 it is an
// NGON_n section -- which is what this step used to assert the opposite of.
TEST(Cgns, PolygonBlockRoundTripsAsNgon) {
    meshioplusplus::Mesh m;
    m.AssignPoints(mt::points_from({{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}, {2, 0, 0}}));
    m.AddPolygonBlock("polygon", {{0, 1, 2, 3}, {1, 4, 2}});
    std::string p = mt::temp_path(".cgns");
    meshioplusplus::write_cgns(p, m, -1);

    meshioplusplus::Mesh out = meshioplusplus::read_cgns(p);
    EXPECT_EQ(out.NumPoints(), 5u);
    // Grouped by node count, so the quad and the triangle land in two blocks.
    std::size_t n3 = 0, n4 = 0;
    for (const auto cb : out.CellRange()) {
        if (cb.Type() == "polygon3")
            n3 += cb.NumCells();
        if (cb.Type() == "polygon4")
            n4 += cb.NumCells();
    }
    EXPECT_EQ(n3, 1u);
    EXPECT_EQ(n4, 1u);
    std::error_code ec;
    std::filesystem::remove(p, ec);
}

TEST(Cgns, UnverifiedOrderingTypeThrows) {
    // tetra20 is a known CGNS type (TETRA_20) but its interior-node order
    // has no verified text source -- must refuse, not guess.
    meshioplusplus::Mesh m;
    m.AssignPoints(mt::points_from(std::vector<std::vector<double>>(20, {0, 0, 0})));
    meshioplusplus::NDArray conn(meshioplusplus::DType::Int64, {1, 20});
    for (int i = 0; i < 20; ++i)
        conn.As<std::int64_t>()[i] = i;
    m.AddCellBlock("tetra20", std::move(conn));
    std::string p = mt::temp_path(".cgns");
    EXPECT_THROW(meshioplusplus::write_cgns(p, m, -1), meshioplusplus::WriteError);
    std::error_code ec;
    std::filesystem::remove(p, ec);
}

TEST(Cgns, UnsupportedZoneTypeThrows) {
    std::string p = mt::temp_path(".cgns");
    meshioplusplus::write_cgns(p, mt::tet_mesh(), -1);
    {
        h5::SilenceErrors silence;
        h5::Hid f = h5::open_file_rw(p);
        h5::Hid zt = h5::open_group(f, "Base/Zone1/ZoneType");
        // Overwrite " data" with "UserDefined" (11 bytes, same convention): a structured
        // zone is expanded to its lattice, so the zone type that still throws is another.
        H5Ldelete(zt, " data", H5P_DEFAULT);
        meshioplusplus::NDArray sdata(meshioplusplus::DType::Int8, {11});
        const char* s = "UserDefined";
        for (int i = 0; i < 11; ++i)
            sdata.As<std::int8_t>()[i] = static_cast<std::int8_t>(s[i]);
        h5::write_dataset(zt, " data", sdata);
    }
    EXPECT_THROW(meshioplusplus::read_cgns(p), meshioplusplus::ReadError);
    std::error_code ec;
    std::filesystem::remove(p, ec);
}

TEST(Cgns, MixedSectionThrows) {
    std::string p = mt::temp_path(".cgns");
    meshioplusplus::write_cgns(p, mt::tet_mesh(), -1);
    {
        h5::SilenceErrors silence;
        h5::Hid f = h5::open_file_rw(p);
        h5::Hid sect = h5::open_group(f, "Base/Zone1/TETRA_4_1");
        H5Ldelete(sect, " data", H5P_DEFAULT);
        meshioplusplus::NDArray sdata(meshioplusplus::DType::Int32, {2});
        sdata.As<std::int32_t>()[0] = 20;  // MIXED
        sdata.As<std::int32_t>()[1] = 0;
        h5::write_dataset(sect, " data", sdata);
    }
    EXPECT_THROW(meshioplusplus::read_cgns(p), meshioplusplus::ReadError);
    std::error_code ec;
    std::filesystem::remove(p, ec);
}

TEST(Cgns, BadConnectivitySizeThrows) {
    std::string p = mt::temp_path(".cgns");
    meshioplusplus::write_cgns(p, mt::tet_mesh(), -1);
    {
        h5::SilenceErrors silence;
        h5::Hid f = h5::open_file_rw(p);
        h5::Hid conn = h5::open_group(f, "Base/Zone1/TETRA_4_1/ElementConnectivity");
        H5Ldelete(conn, " data", H5P_DEFAULT);
        meshioplusplus::NDArray flat(meshioplusplus::DType::Int64, {3});  // too short
        for (int i = 0; i < 3; ++i)
            flat.As<std::int64_t>()[i] = i + 1;
        h5::write_dataset(conn, " data", flat);
    }
    EXPECT_THROW(meshioplusplus::read_cgns(p), meshioplusplus::ReadError);
    std::error_code ec;
    std::filesystem::remove(p, ec);
}

TEST(Cgns, MismatchedCoordinateLengthsThrow) {
    // Fuzzing found a null dereference when GridCoordinates axes had
    // different lengths (one axis reshaped to a 2-D empty shape).
    std::string p = mt::temp_path(".cgns");
    meshioplusplus::write_cgns(p, mt::tet_mesh(), -1);
    {
        h5::SilenceErrors silence;
        h5::Hid f = h5::open_file_rw(p);
        h5::Hid cy = h5::open_group(f, "Base/Zone1/GridCoordinates/CoordinateY");
        H5Ldelete(cy, " data", H5P_DEFAULT);
        meshioplusplus::NDArray short_y(meshioplusplus::DType::Float64, {2});
        short_y.As<double>()[0] = 0.0;
        short_y.As<double>()[1] = 1.0;
        h5::write_dataset(cy, " data", short_y);
    }
    EXPECT_THROW(meshioplusplus::read_cgns(p), meshioplusplus::ReadError);
    std::error_code ec;
    std::filesystem::remove(p, ec);
}

namespace {

// A two-zone file: `rMesh` written by write_cgns as Zone1 (with a point
// FlowSolution), then Zone1 copied under the name Zone2 -- two zones with the
// same geometry, which every reader must concatenate zone after zone.
std::string cgns_two_zone_file(const mt::Mesh& rMesh) {
    const std::string p = mt::temp_path("_two_zone.cgns");
    meshioplusplus::write_cgns(p, rMesh, -1);
    h5::SilenceErrors silence;
    h5::Hid f = h5::open_file_rw(p);
    h5::Hid base = h5::open_group(f, "Base");
    EXPECT_GE(H5Ocopy(base, "Zone1", base, "Zone2", H5P_DEFAULT, H5P_DEFAULT), 0);
    h5::Hid zone2 = h5::open_group(base, "Zone2");
    H5Adelete(zone2, "name");
    cgns_write_fixed_attr_str(zone2, "name", "Zone2", 33);
    return p;
}

// `rOut` is `rOne` (the single-zone read) twice: its points stacked, its blocks
// repeated with the second copy's node ids shifted by its point count, and its
// FlowSolution arrays stacked.
void cgns_expect_two_copies(const mt::Mesh& rOne, const mt::Mesh& rOut) {
    const std::size_t np = rOne.NumPoints();
    const std::size_t nb = rOne.NumCellBlocks();
    ASSERT_EQ(rOut.NumPoints(), 2 * np);
    ASSERT_EQ(rOut.PointDim(), rOne.PointDim());
    const std::size_t dim = rOne.PointDim();
    for (std::size_t i = 0; i < np * dim; ++i) {
        EXPECT_DOUBLE_EQ(meshioplusplus::detail::read_double(rOut.Points(), i),
                         meshioplusplus::detail::read_double(rOne.Points(), i));
        EXPECT_DOUBLE_EQ(meshioplusplus::detail::read_double(rOut.Points(), np * dim + i),
                         meshioplusplus::detail::read_double(rOne.Points(), i));
    }
    ASSERT_EQ(rOut.NumCellBlocks(), 2 * nb);
    for (std::size_t copy = 0; copy < 2; ++copy) {
        for (std::size_t b = 0; b < nb; ++b) {
            const auto want = rOne.Cells(b);
            const auto got = rOut.Cells(copy * nb + b);
            ASSERT_EQ(std::string(got.Type()), std::string(want.Type()));
            ASSERT_EQ(got.Conn().Size(), want.Conn().Size());
            for (std::size_t i = 0; i < want.Conn().Size(); ++i)
                EXPECT_EQ(meshioplusplus::detail::read_int(got.Conn(), i),
                          meshioplusplus::detail::read_int(want.Conn(), i) +
                              static_cast<std::int64_t>(copy * np));
        }
    }
    // FlowSolution is concatenated across zones too (roadmap 2.3.1.1): one array per name.
    EXPECT_EQ(rOut.NumPointData(), rOne.NumPointData());
    for (const auto& name : rOne.PointDataNames())
        EXPECT_EQ(rOut.PointData(name).Size(), 2 * rOne.PointData(name).Size()) << name;
}

}  // namespace

TEST(Cgns, EveryZoneIsReadAndConcatenated) {
    // roadmap 2.3.1.1 (CgnsMll.ReadsEveryZoneAsTheRawReaderDoes is the cgnslib half).
    mt::Mesh m = mt::tri_quad_mesh();
    m.AddPointData("p", mt::data_array({0, 1, 2, 3, 4, 5, 6}));
    const std::string one = mt::temp_path("_one_zone.cgns");
    meshioplusplus::write_cgns(one, m, -1);
    const mt::Mesh single = meshioplusplus::read_cgns(one);
    ASSERT_TRUE(single.HasPointData("p"));

    const std::string two = cgns_two_zone_file(m);
    cgns_expect_two_copies(single, meshioplusplus::read_cgns(two));

    const meshioplusplus::MeshMetadata meta =
        meshioplusplus::read_cgns_metadata(two, meshioplusplus::ReadOptions{});
    EXPECT_EQ(meta.mNumPoints, 2 * single.NumPoints());
    EXPECT_EQ(meta.mCellBlocks.size(), 2 * single.NumCellBlocks());

    std::remove(one.c_str());
    std::remove(two.c_str());
}

// ---- geometric ordering verification --------------------------------------
//
// A round trip through OUR OWN reader and writer cannot prove the CGNS
// ordering is genuinely SIDS-correct -- the self-inverse permutation makes
// read(write(m)) == m even if the permutation itself is wrong. These tests
// instead inspect the RAW file bytes against coordinates placed at their
// true geometric positions, so a wrong permutation shows up as a mismatch
// against an independently-computed expectation.

TEST(CgnsOrdering, Hexahedron27FaceCentresMatchSidsGeometry) {
    const std::vector<P3> corners = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0},
                                     {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}};
    const std::vector<std::array<int, 2>> edges = {{0, 1}, {1, 2}, {2, 3}, {3, 0}, {4, 5}, {5, 6},
                                                   {6, 7}, {7, 4}, {0, 4}, {1, 5}, {2, 6}, {3, 7}};
    // meshio/VTK hexahedron27 mid-face order (vtkTriQuadraticHexahedron):
    // 20=(0,4,7,3), 21=(1,2,6,5), 22=(0,1,5,4), 23=(3,7,6,2), 24=bottom, 25=top.
    const std::vector<std::vector<int>> faces = {{0, 4, 7, 3}, {1, 2, 6, 5}, {0, 1, 5, 4},
                                                 {3, 7, 6, 2}, {0, 3, 2, 1}, {4, 5, 6, 7}};

    std::vector<P3> pts = corners;
    for (const auto& e : edges)
        pts.push_back(cgns_mid(corners[e[0]], corners[e[1]]));
    for (const auto& fc : faces) {
        std::vector<P3> fp;
        for (int i : fc)
            fp.push_back(corners[i]);
        pts.push_back(cgns_avg(fp));
    }
    pts.push_back(cgns_avg(corners));  // body center, meshio node 26

    meshioplusplus::Mesh m;
    m.AssignPoints(cgns_points_from(pts));
    meshioplusplus::NDArray conn(meshioplusplus::DType::Int64, {1, 27});
    for (int i = 0; i < 27; ++i)
        conn.As<std::int64_t>()[i] = i;
    m.AddCellBlock("hexahedron27", std::move(conn));

    std::string p = mt::temp_path(".cgns");
    meshioplusplus::write_cgns(p, m, -1);

    h5::SilenceErrors silence;
    h5::Hid f(H5Fopen(p.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT), H5Fclose);
    h5::Hid conn_grp = h5::open_group(f, "Base/Zone1/HEXA_27_1/ElementConnectivity");
    meshioplusplus::NDArray raw = h5::read_dataset(conn_grp, " data");
    ASSERT_EQ(raw.Size(), 27u);

    // SIDS face order F1..F6 = (0,3,2,1)(0,1,5,4)(1,2,6,5)(2,3,7,6)(0,4,7,3)
    // (4,5,6,7) => CGNS mid-face column c (0-based, c=20..25) must hold
    // meshio (VTK) node `expect_meshio_index[c-20] + 1` (1-based).
    const std::vector<int> perm = {0,  1,  2,  3,  4,  5,  6,  7,  8,  9,  10, 11, 16, 17,
                                   18, 19, 12, 13, 14, 15, 24, 22, 21, 23, 20, 25, 26};
    for (int c = 0; c < 27; ++c)
        EXPECT_EQ(meshioplusplus::detail::read_int(raw, static_cast<std::size_t>(c)),
                  perm[static_cast<std::size_t>(c)] + 1)
            << "CGNS column " << c;

    std::error_code ec;
    std::filesystem::remove(p, ec);
}

TEST(CgnsOrdering, Hexahedron20EdgeMidpointsMatchSidsGeometry) {
    // SIDS HEXA_20 mid-edge order is bottom ring, VERTICALS, top ring;
    // meshio's own order (detail::cell_refine_edges) is bottom ring, top
    // ring, verticals -- the two differ, which is exactly what the
    // hexahedron20 permutation table exists to bridge. Build the
    // connectivity in meshio's own order, then check the raw file's mid-edge
    // columns against the true SIDS edge midpoints geometrically (not by
    // array index), independent of cgns.cpp's own permutation table.
    const std::vector<P3> corners = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0},
                                     {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}};
    const std::vector<std::array<int, 2>> sids_edges = {
        {0, 1}, {1, 2}, {2, 3}, {3, 0},  // bottom ring -> CGNS columns 8-11
        {0, 4}, {1, 5}, {2, 6}, {3, 7},  // verticals   -> CGNS columns 12-15
        {4, 5}, {5, 6}, {6, 7}, {7, 4},  // top ring    -> CGNS columns 16-19
    };

    std::vector<P3> meshio_pts = corners;
    for (const auto& e :
         meshioplusplus::detail::cell_refine_edges(meshioplusplus::CellType::Hexahedron))
        meshio_pts.push_back(cgns_mid(corners[e[0]], corners[e[1]]));
    ASSERT_EQ(meshio_pts.size(), 20u);

    meshioplusplus::Mesh m;
    m.AssignPoints(cgns_points_from(meshio_pts));
    meshioplusplus::NDArray conn(meshioplusplus::DType::Int64, {1, 20});
    for (int i = 0; i < 20; ++i)
        conn.As<std::int64_t>()[i] = i;
    m.AddCellBlock("hexahedron20", std::move(conn));

    std::string p = mt::temp_path(".cgns");
    meshioplusplus::write_cgns(p, m, -1);

    h5::SilenceErrors silence;
    h5::Hid f(H5Fopen(p.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT), H5Fclose);
    h5::Hid conn_grp = h5::open_group(f, "Base/Zone1/HEXA_20_1/ElementConnectivity");
    meshioplusplus::NDArray raw = h5::read_dataset(conn_grp, " data");
    ASSERT_EQ(raw.Size(), 20u);

    for (int c = 0; c < 8; ++c)  // corners are always identity
        EXPECT_EQ(meshioplusplus::detail::read_int(raw, static_cast<std::size_t>(c)), c + 1);

    for (std::size_t k = 0; k < sids_edges.size(); ++k) {
        const P3 expect = cgns_mid(corners[sids_edges[k][0]], corners[sids_edges[k][1]]);
        const std::int64_t node1based = meshioplusplus::detail::read_int(raw, 8 + k);
        ASSERT_GE(node1based, 1);
        const P3& got = meshio_pts[static_cast<std::size_t>(node1based - 1)];
        EXPECT_NEAR(got[0], expect[0], 1e-12) << "CGNS column " << (8 + k);
        EXPECT_NEAR(got[1], expect[1], 1e-12) << "CGNS column " << (8 + k);
        EXPECT_NEAR(got[2], expect[2], 1e-12) << "CGNS column " << (8 + k);
    }

    std::error_code ec;
    std::filesystem::remove(p, ec);
}

// ---- pure computation: table sanity ----------------------------------------

TEST(CgnsOrdering, PermutationsAreInvolutions) {
    // Every table entry in cgns.cpp's cell type table must be self-inverse,
    // since read_cgns applies the exact same array to undo write_cgns's
    // permutation (shift -1 instead of +1). Extract each permutation as
    // observed in a freshly WRITTEN file (write side only -- this does not
    // exercise read_cgns at all) and check p[p[c]] == c mathematically,
    // which is a necessary (though not sufficient) correctness precondition
    // for reusing one array both ways.
    for (const auto& [type, npc] : std::vector<std::pair<std::string, int>>{
             {"wedge15", 15}, {"wedge18", 18}, {"hexahedron20", 20}, {"hexahedron27", 27}}) {
        meshioplusplus::Mesh m;
        std::vector<std::vector<double>> pts(static_cast<std::size_t>(npc),
                                             std::vector<double>{0, 0, 0});
        m.AssignPoints(mt::points_from(pts));
        meshioplusplus::NDArray conn(meshioplusplus::DType::Int64,
                                     {1, static_cast<std::size_t>(npc)});
        for (int i = 0; i < npc; ++i)
            conn.As<std::int64_t>()[i] = i;  // identity labels: meshio node i has value i
        m.AddCellBlock(type, std::move(conn));

        std::string p = mt::temp_path(".cgns");
        meshioplusplus::write_cgns(p, m, -1);

        h5::SilenceErrors silence;
        h5::Hid f(H5Fopen(p.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT), H5Fclose);
        h5::Hid zone = h5::open_group(f, "Base/Zone1");
        std::string section_name;
        for (const auto& child : h5::group_links(zone)) {
            if (!child.empty() && child[0] == ' ')
                continue;  // Zone1's own " data" payload
            h5::Hid g = h5::open_group(zone, child);
            if (h5::has_attr(g, "label") && h5::read_attr_string(g, "label") == "Elements_t") {
                section_name = child;
                break;
            }
        }
        ASSERT_FALSE(section_name.empty()) << type;
        h5::Hid conn_grp = h5::open_group(f, "Base/Zone1/" + section_name + "/ElementConnectivity");
        meshioplusplus::NDArray raw = h5::read_dataset(conn_grp, " data");
        ASSERT_EQ(static_cast<int>(raw.Size()), npc) << type;

        // perm[c] = the meshio node placed at CGNS column c (0-based; file
        // values are 1-based).
        std::vector<int> perm(static_cast<std::size_t>(npc));
        for (int c = 0; c < npc; ++c)
            perm[static_cast<std::size_t>(c)] = static_cast<int>(
                meshioplusplus::detail::read_int(raw, static_cast<std::size_t>(c)) - 1);
        for (int c = 0; c < npc; ++c)
            EXPECT_EQ(perm[static_cast<std::size_t>(perm[static_cast<std::size_t>(c)])], c)
                << type << " index " << c << " is not an involution";

        std::error_code ec;
        std::filesystem::remove(p, ec);
    }
}

// --- the cgnslib (MLL) backend ----------------------------------------------
//
// Two capabilities justify the optional dependency, and both are things the
// raw-HDF5 reader in cgns.cpp fundamentally cannot have. Everything else about
// the backend is covered for free by the suite above, which runs through it
// whenever the flag is on.

TEST(CgnsMll, ReportsWhetherTheBackendIsBuilt) {
    // The predicate must agree with the macro, or every skip below is a lie.
#ifdef MESHIOPLUSPLUS_HAS_CGNSLIB
    EXPECT_TRUE(meshioplusplus::cgns_has_cgnslib());
#else
    EXPECT_FALSE(meshioplusplus::cgns_has_cgnslib());
    // Compiled out, the entry point still exists and throws NAMING the flag --
    // the partition_kahip_parts contract. A link error would break the
    // Python-fallback shim; a silent downgrade would answer a different
    // question than the caller asked.
    EXPECT_THROW(meshioplusplus::read_cgns_mll("nonexistent.cgns"), meshioplusplus::ReadError);
    try {
        meshioplusplus::read_cgns_mll("nonexistent.cgns");
    } catch (const meshioplusplus::ReadError& e) {
        EXPECT_NE(std::string(e.what()).find("MESHIOPLUSPLUS_WITH_CGNSLIB"), std::string::npos);
    }
#endif
}

#ifdef MESHIOPLUSPLUS_HAS_CGNSLIB

TEST(CgnsMll, ReadsAnAdfContainerTheRawHdf5ReaderCannotOpen) {
    // `.cgns` has two on-disk containers. cgns.cpp speaks HDF5 directly, so an
    // ADF file is not merely unimplemented there -- it is unreachable by
    // construction. This is the strongest single argument for the backend, and
    // it is what makes the CGNS project's own example meshes usable.
    if (!std::system("command -v cgnsconvert > /dev/null 2>&1") == 0)
        GTEST_SKIP() << "cgnsconvert not on PATH";

    const mt::Mesh m =
        mt::make_mesh({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}, "tetra", {{0, 1, 2, 3}});
    const std::string hdf5 = mt::temp_path("_mll_hdf5.cgns");
    const std::string adf = mt::temp_path("_mll_adf.cgns");
    meshioplusplus::write_cgns(hdf5, m, -1);

    // `-a` rewrites into the ADF container through cgnslib's own API.
    const std::string cmd = "cgnsconvert -a '" + hdf5 + "' '" + adf + "' > /dev/null 2>&1";
    if (std::system(cmd.c_str()) != 0) {
        std::remove(hdf5.c_str());
        GTEST_SKIP() << "cgnsconvert -a failed (this cgnslib may be built without ADF)";
    }

    // The MLL reads it...
    const mt::Mesh via_mll = meshioplusplus::read_cgns_mll(adf);
    EXPECT_EQ(via_mll.NumPoints(), 4u);
    ASSERT_EQ(via_mll.NumCellBlocks(), 1u);
    EXPECT_EQ(std::string(via_mll.Cells(0).Type()), "tetra");

    std::remove(hdf5.c_str());
    std::remove(adf.c_str());
}

TEST(CgnsMll, ReadsNgonNfacePolyhedralSections) {
    // The other capability: NGON_n lists faces, NFACE_n lists each cell as
    // SIGNED face ids (negative = traverse that face reversed, which is how
    // CGNS orients a shared face outward from each of the two cells using it).
    // Written here through cgnslib's own API, so the bytes are the MLL's and
    // the test is not merely reading back our own idea of the encoding.
    const std::string path = mt::temp_path("_mll_ngon.cgns");
    std::remove(path.c_str());

    int fn = 0, B = 0, Z = 0, S = 0;
    ASSERT_EQ(cg_open(path.c_str(), CG_MODE_WRITE, &fn), CG_OK) << cg_get_error();
    ASSERT_EQ(cg_base_write(fn, "Base", 3, 3, &B), CG_OK);

    // A unit cube: 8 points, 6 quad faces, 1 cell.
    cgsize_t zsize[3] = {8, 1, 0};
    ASSERT_EQ(cg_zone_write(fn, B, "Zone", zsize, CGNS_ENUMV(Unstructured), &Z), CG_OK);
    const double x[8] = {0, 1, 1, 0, 0, 1, 1, 0};
    const double y[8] = {0, 0, 1, 1, 0, 0, 1, 1};
    const double z[8] = {0, 0, 0, 0, 1, 1, 1, 1};
    int c = 0;
    ASSERT_EQ(cg_coord_write(fn, B, Z, CGNS_ENUMV(RealDouble), "CoordinateX", x, &c), CG_OK);
    ASSERT_EQ(cg_coord_write(fn, B, Z, CGNS_ENUMV(RealDouble), "CoordinateY", y, &c), CG_OK);
    ASSERT_EQ(cg_coord_write(fn, B, Z, CGNS_ENUMV(RealDouble), "CoordinateZ", z, &c), CG_OK);

    // NGON_n: the cube's six quads, 1-based, outward.
    const cgsize_t faces[24] = {1, 4, 3, 2, 5, 6, 7, 8, 1, 2, 6, 5,
                                3, 4, 8, 7, 1, 5, 8, 4, 2, 3, 7, 6};
    cgsize_t face_off[7] = {0, 4, 8, 12, 16, 20, 24};
    ASSERT_EQ(
        cg_poly_section_write(fn, B, Z, "Faces", CGNS_ENUMV(NGON_n), 1, 6, 0, faces, face_off, &S),
        CG_OK)
        << cg_get_error();

    // NFACE_n: one cell referencing all six faces (ids 1..6).
    const cgsize_t cells[6] = {1, 2, 3, 4, 5, 6};
    cgsize_t cell_off[2] = {0, 6};
    ASSERT_EQ(
        cg_poly_section_write(fn, B, Z, "Cells", CGNS_ENUMV(NFACE_n), 7, 7, 0, cells, cell_off, &S),
        CG_OK)
        << cg_get_error();
    ASSERT_EQ(cg_close(fn), CG_OK);

    const mt::Mesh got = meshioplusplus::read_cgns_mll(path);
    EXPECT_EQ(got.NumPoints(), 8u);
    ASSERT_EQ(got.NumCellBlocks(), 1u);
    const auto cb = got.Cells(0);
    EXPECT_TRUE(cb.IsPolyhedron());
    EXPECT_EQ(std::string(cb.Type()), "polyhedron8");
    ASSERT_EQ(cb.NumCells(), 1u);
    EXPECT_EQ(cb.NumFaces(0), 6u);

    // The geometry must actually be the unit cube -- reading six faces of the
    // right arity proves nothing about whether the node ids landed correctly.
    EXPECT_NEAR(meshioplusplus::compute_stats(got).mUnsignedVolume, 1.0, 1e-12);

    std::remove(path.c_str());
}

TEST(CgnsMll, LengthUnitsAgreeWithCgnslib) {
    // Both directions of DimensionalUnits_t against cgnslib itself: a file
    // cgnslib writes (the base in centimetres, then a zone overriding it in
    // millimetres) reads with that unit through the MLL, and the unit
    // meshio++'s writer puts under the base is what cg_units_read returns.
    const std::string path = mt::temp_path("_mll_units.cgns");
    for (const bool zone_override : {false, true}) {
        std::remove(path.c_str());
        int fn = 0, B = 0, Z = 0, S = 0, c = 0;
        ASSERT_EQ(cg_open(path.c_str(), CG_MODE_WRITE, &fn), CG_OK) << cg_get_error();
        ASSERT_EQ(cg_base_write(fn, "Base", 3, 3, &B), CG_OK);
        ASSERT_EQ(cg_goto(fn, B, "end"), CG_OK);
        ASSERT_EQ(cg_units_write(CGNS_ENUMV(Kilogram), CGNS_ENUMV(Centimeter), CGNS_ENUMV(Second),
                                 CGNS_ENUMV(Kelvin), CGNS_ENUMV(Degree)),
                  CG_OK);
        cgsize_t zsize[3] = {4, 1, 0};
        ASSERT_EQ(cg_zone_write(fn, B, "Zone", zsize, CGNS_ENUMV(Unstructured), &Z), CG_OK);
        const double x[4] = {0, 1, 0, 0}, y[4] = {0, 0, 1, 0}, z[4] = {0, 0, 0, 1};
        ASSERT_EQ(cg_coord_write(fn, B, Z, CGNS_ENUMV(RealDouble), "CoordinateX", x, &c), CG_OK);
        ASSERT_EQ(cg_coord_write(fn, B, Z, CGNS_ENUMV(RealDouble), "CoordinateY", y, &c), CG_OK);
        ASSERT_EQ(cg_coord_write(fn, B, Z, CGNS_ENUMV(RealDouble), "CoordinateZ", z, &c), CG_OK);
        const cgsize_t tet[4] = {1, 2, 3, 4};
        ASSERT_EQ(cg_section_write(fn, B, Z, "Tets", CGNS_ENUMV(TETRA_4), 1, 1, 0, tet, &S), CG_OK);
        if (zone_override) {
            ASSERT_EQ(cg_goto(fn, B, "Zone_t", Z, "end"), CG_OK);
            ASSERT_EQ(cg_units_write(CGNS_ENUMV(Kilogram), CGNS_ENUMV(Millimeter),
                                     CGNS_ENUMV(Second), CGNS_ENUMV(Kelvin), CGNS_ENUMV(Degree)),
                      CG_OK);
        }
        ASSERT_EQ(cg_close(fn), CG_OK);
        const double want = zone_override ? 1e-3 : 1e-2;
        EXPECT_DOUBLE_EQ(
            meshioplusplus::detail::mesh_length_unit(meshioplusplus::read_cgns_mll(path)), want);
    }

    mt::Mesh m =
        mt::make_mesh({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}, "tetra", {{0, 1, 2, 3}});
    meshioplusplus::detail::set_mesh_length_unit(m, 0.0254);
    std::remove(path.c_str());
    meshioplusplus::write_cgns(path, m, -1);
    int fn = 0;
    ASSERT_EQ(cg_open(path.c_str(), CG_MODE_READ, &fn), CG_OK) << cg_get_error();
    ASSERT_EQ(cg_goto(fn, 1, "end"), CG_OK);
    CGNS_ENUMT(MassUnits_t) mass;
    CGNS_ENUMT(LengthUnits_t) length;
    CGNS_ENUMT(TimeUnits_t) time;
    CGNS_ENUMT(TemperatureUnits_t) temperature;
    CGNS_ENUMT(AngleUnits_t) angle;
    ASSERT_EQ(cg_units_read(&mass, &length, &time, &temperature, &angle), CG_OK) << cg_get_error();
    EXPECT_EQ(length, CGNS_ENUMV(Inch));
    ASSERT_EQ(cg_close(fn), CG_OK);
    EXPECT_DOUBLE_EQ(meshioplusplus::detail::mesh_length_unit(meshioplusplus::read_cgns_mll(path)),
                     0.0254);
    std::remove(path.c_str());
}

TEST(CgnsMll, TransientReadSelectsOneStepByFlowSolutionPointers) {
    // roadmap §1 tier B1: BaseIterativeData_t/TimeValues + ZoneIterativeData_t/
    // FlowSolutionPointers, written through cgnslib's own API so the bytes are
    // the MLL's -- not this repo's idea of the encoding.
    const std::string path = mt::temp_path("_mll_transient.cgns");
    std::remove(path.c_str());

    int fn = 0, B = 0, Z = 0, S = 0;
    ASSERT_EQ(cg_open(path.c_str(), CG_MODE_WRITE, &fn), CG_OK) << cg_get_error();
    ASSERT_EQ(cg_base_write(fn, "Base", 3, 3, &B), CG_OK);
    cgsize_t zsize[3] = {4, 1, 0};
    ASSERT_EQ(cg_zone_write(fn, B, "Zone", zsize, CGNS_ENUMV(Unstructured), &Z), CG_OK);
    const double x[4] = {0, 1, 0, 0}, y[4] = {0, 0, 1, 0}, z[4] = {0, 0, 0, 1};
    int c = 0;
    ASSERT_EQ(cg_coord_write(fn, B, Z, CGNS_ENUMV(RealDouble), "CoordinateX", x, &c), CG_OK);
    ASSERT_EQ(cg_coord_write(fn, B, Z, CGNS_ENUMV(RealDouble), "CoordinateY", y, &c), CG_OK);
    ASSERT_EQ(cg_coord_write(fn, B, Z, CGNS_ENUMV(RealDouble), "CoordinateZ", z, &c), CG_OK);
    const cgsize_t conn[4] = {1, 2, 3, 4};
    ASSERT_EQ(cg_section_write(fn, B, Z, "Tet", CGNS_ENUMV(TETRA_4), 1, 1, 0, conn, &S), CG_OK);

    int S1 = 0, S2 = 0, F = 0;
    ASSERT_EQ(cg_sol_write(fn, B, Z, "FlowSolution1", CGNS_ENUMV(Vertex), &S1), CG_OK);
    const double p1[4] = {10, 20, 30, 40};
    ASSERT_EQ(cg_field_write(fn, B, Z, S1, CGNS_ENUMV(RealDouble), "Pressure", p1, &F), CG_OK);
    ASSERT_EQ(cg_sol_write(fn, B, Z, "FlowSolution2", CGNS_ENUMV(Vertex), &S2), CG_OK);
    const double p2[4] = {11, 21, 31, 41};
    ASSERT_EQ(cg_field_write(fn, B, Z, S2, CGNS_ENUMV(RealDouble), "Pressure", p2, &F), CG_OK);

    ASSERT_EQ(cg_biter_write(fn, B, "TimeIterValues", 2), CG_OK);
    ASSERT_EQ(cg_goto(fn, B, "BaseIterativeData_t", 1, "end"), CG_OK);
    const double times[2] = {0.0, 2.5};
    cgsize_t dim1[1] = {2};
    ASSERT_EQ(cg_array_write("TimeValues", CGNS_ENUMV(RealDouble), 1, dim1, times), CG_OK);

    ASSERT_EQ(cg_ziter_write(fn, B, Z, "ZoneIterativeData"), CG_OK);
    ASSERT_EQ(cg_goto(fn, B, "Zone_t", Z, "ZoneIterativeData_t", 1, "end"), CG_OK);
    std::string ptrs(64, ' ');
    ptrs.replace(0, 13, "FlowSolution1");
    ptrs.replace(32, 13, "FlowSolution2");
    cgsize_t dim2[2] = {32, 2};
    ASSERT_EQ(cg_array_write("FlowSolutionPointers", CGNS_ENUMV(Character), 2, dim2, ptrs.data()),
              CG_OK);
    ASSERT_EQ(cg_close(fn), CG_OK);

    // Metadata: two steps, native (no full read), no point/cell decode needed.
    meshioplusplus::ReadOptions opts;
    const meshioplusplus::MeshMetadata meta = meshioplusplus::read_cgns_mll_metadata(path, opts);
    EXPECT_FALSE(meta.mFellBackToFullRead);
    ASSERT_EQ(meta.mTimeValues.size(), 2u);
    EXPECT_DOUBLE_EQ(meta.mTimeValues[0], 0.0);
    EXPECT_DOUBLE_EQ(meta.mTimeValues[1], 2.5);
    EXPECT_EQ(meta.mNumPoints, 4u);

    // Step 0 -> FlowSolution1; step 1 (and -1) -> FlowSolution2.
    meshioplusplus::ReadOptions first;
    first.mTimeStep = 0;
    const mt::Mesh out0 = meshioplusplus::read_cgns_mll(path, first);
    ASSERT_TRUE(out0.HasPointData("Pressure"));
    EXPECT_DOUBLE_EQ(meshioplusplus::detail::read_double(out0.PointData("Pressure"), 0), 10.0);

    meshioplusplus::ReadOptions second;
    second.mTimeStep = 1;
    const mt::Mesh out1 = meshioplusplus::read_cgns_mll(path, second);
    EXPECT_DOUBLE_EQ(meshioplusplus::detail::read_double(out1.PointData("Pressure"), 0), 11.0);

    meshioplusplus::ReadOptions last;
    last.mTimeStep = -1;
    const mt::Mesh out_last = meshioplusplus::read_cgns_mll(path, last);
    EXPECT_DOUBLE_EQ(meshioplusplus::detail::read_double(out_last.PointData("Pressure"), 0), 11.0);

    // Out of range names the count, not a silent clamp.
    meshioplusplus::ReadOptions too_far;
    too_far.mTimeStep = 5;
    EXPECT_THROW(meshioplusplus::read_cgns_mll(path, too_far), meshioplusplus::ReadError);

    // The registry-driven read_cgns overload (and the sequence layer behind
    // it) resolve identically through read_cgns.
    const mt::Mesh via_registry = meshioplusplus::read_cgns(path, second);
    EXPECT_DOUBLE_EQ(meshioplusplus::detail::read_double(via_registry.PointData("Pressure"), 0),
                     11.0);
    EXPECT_TRUE(meshioplusplus::seq_format_may_have_steps("cgns"));
    EXPECT_EQ(meshioplusplus::sequence_num_steps(path, "cgns"), 2u);

    std::remove(path.c_str());
}

TEST(CgnsMll, ReadsEveryZoneAsTheRawReaderDoes) {
    // roadmap 2.3.1.1: the cgnslib path read zone 1 only, so building with
    // cgnslib narrowed what a multi-zone file read to.
    mt::Mesh m = mt::tri_quad_mesh();
    m.AddPointData("p", mt::data_array({0, 1, 2, 3, 4, 5, 6}));
    const std::string one = mt::temp_path("_mll_one_zone.cgns");
    meshioplusplus::write_cgns(one, m, -1);
    const mt::Mesh single = meshioplusplus::read_cgns_mll(one);

    const std::string two = cgns_two_zone_file(m);
    cgns_expect_two_copies(single, meshioplusplus::read_cgns_mll(two));
    const meshioplusplus::MeshMetadata meta =
        meshioplusplus::read_cgns_mll_metadata(two, meshioplusplus::ReadOptions{});
    EXPECT_EQ(meta.mNumPoints, 2 * single.NumPoints());
    EXPECT_EQ(meta.mCellBlocks.size(), 2 * single.NumCellBlocks());

    std::remove(one.c_str());
    std::remove(two.c_str());
}

TEST(CgnsMll, ZonesAreReadInNameOrderWhateverTheirCreationOrder) {
    // The raw reader walks zones in HDF5 name order; written through cgnslib
    // as "B" (a triangle) then "A" (a tetra), both readers start with "A".
    const std::string path = mt::temp_path("_mll_zone_order.cgns");
    std::remove(path.c_str());
    int fn = 0, B = 0, Z = 0, S = 0, c = 0;
    ASSERT_EQ(cg_open(path.c_str(), CG_MODE_WRITE, &fn), CG_OK) << cg_get_error();
    ASSERT_EQ(cg_base_write(fn, "Base", 3, 3, &B), CG_OK);
    const double x[4] = {0, 1, 0, 0}, y[4] = {0, 0, 1, 0}, z[4] = {0, 0, 0, 1};
    {
        cgsize_t zsize[3] = {3, 1, 0};
        ASSERT_EQ(cg_zone_write(fn, B, "B", zsize, CGNS_ENUMV(Unstructured), &Z), CG_OK);
        ASSERT_EQ(cg_coord_write(fn, B, Z, CGNS_ENUMV(RealDouble), "CoordinateX", x, &c), CG_OK);
        ASSERT_EQ(cg_coord_write(fn, B, Z, CGNS_ENUMV(RealDouble), "CoordinateY", y, &c), CG_OK);
        ASSERT_EQ(cg_coord_write(fn, B, Z, CGNS_ENUMV(RealDouble), "CoordinateZ", z, &c), CG_OK);
        const cgsize_t conn[3] = {1, 2, 3};
        ASSERT_EQ(cg_section_write(fn, B, Z, "Tri", CGNS_ENUMV(TRI_3), 1, 1, 0, conn, &S), CG_OK);
    }
    {
        cgsize_t zsize[3] = {4, 1, 0};
        ASSERT_EQ(cg_zone_write(fn, B, "A", zsize, CGNS_ENUMV(Unstructured), &Z), CG_OK);
        ASSERT_EQ(cg_coord_write(fn, B, Z, CGNS_ENUMV(RealDouble), "CoordinateX", x, &c), CG_OK);
        ASSERT_EQ(cg_coord_write(fn, B, Z, CGNS_ENUMV(RealDouble), "CoordinateY", y, &c), CG_OK);
        ASSERT_EQ(cg_coord_write(fn, B, Z, CGNS_ENUMV(RealDouble), "CoordinateZ", z, &c), CG_OK);
        const cgsize_t conn[4] = {1, 2, 3, 4};
        ASSERT_EQ(cg_section_write(fn, B, Z, "Tet", CGNS_ENUMV(TETRA_4), 1, 1, 0, conn, &S), CG_OK);
    }
    ASSERT_EQ(cg_close(fn), CG_OK);

    const mt::Mesh out = meshioplusplus::read_cgns_mll(path);
    ASSERT_EQ(out.NumPoints(), 7u);
    ASSERT_EQ(out.NumCellBlocks(), 2u);
    EXPECT_EQ(std::string(out.Cells(0).Type()), "tetra");
    EXPECT_EQ(std::string(out.Cells(1).Type()), "triangle");
    // The triangle's nodes follow the tetra's four points.
    EXPECT_EQ(meshioplusplus::detail::read_int(out.Cells(1).Conn(), 0), 4);
    std::remove(path.c_str());
}

// One NFACE_n section holding a tetrahedron, a wedge and a tetrahedron, as polyhedra, with
// a boundary triangle after it: a block per node count, and each cell keeps its own value.
// The triangle is no cell of the zone, so the array has three rows (SIDS).
TEST(CgnsMll, CellCenterValuesFollowRegroupedPolyhedra) {
    const std::string path = mt::temp_path(".cgns");
    int fn = 0, B = 0, Z = 0, S = 0, sol = 0, field = 0, c = 0;
    ASSERT_EQ(cg_open(path.c_str(), CG_MODE_WRITE, &fn), CG_OK) << cg_get_error();
    ASSERT_EQ(cg_base_write(fn, "Base", 3, 3, &B), CG_OK);
    // The wedge 1 2 3 | 4 5 6, a tetrahedron below it (apex 7) and one above (apex 8).
    cgsize_t zsize[3] = {8, 3, 0};
    ASSERT_EQ(cg_zone_write(fn, B, "Zone", zsize, CGNS_ENUMV(Unstructured), &Z), CG_OK);
    const double x[8] = {0, 1, 0, 0, 1, 0, 0, 0};
    const double y[8] = {0, 0, 1, 0, 0, 1, 0, 0};
    const double z[8] = {0, 0, 0, 1, 1, 1, -3, 3};
    ASSERT_EQ(cg_coord_write(fn, B, Z, CGNS_ENUMV(RealDouble), "CoordinateX", x, &c), CG_OK);
    ASSERT_EQ(cg_coord_write(fn, B, Z, CGNS_ENUMV(RealDouble), "CoordinateY", y, &c), CG_OK);
    ASSERT_EQ(cg_coord_write(fn, B, Z, CGNS_ENUMV(RealDouble), "CoordinateZ", z, &c), CG_OK);
    const cgsize_t faces[] = {1, 2, 3,           // 1: wedge bottom, normal up
                              4, 5, 6,           // 2: wedge top, normal up
                              1, 2, 5, 4,        // 3
                              2, 3, 6, 5,        // 4
                              3, 1, 4, 6,        // 5
                              7, 2, 1, 7, 3, 2,  // 6, 7
                              7, 1, 3, 4, 5, 8,  // 8, 9
                              5, 6, 8, 6, 4, 8};
    cgsize_t face_off[] = {0, 3, 6, 10, 14, 18, 21, 24, 27, 30, 33, 36};
    ASSERT_EQ(
        cg_poly_section_write(fn, B, Z, "Faces", CGNS_ENUMV(NGON_n), 1, 11, 0, faces, face_off, &S),
        CG_OK)
        << cg_get_error();
    const cgsize_t cells[] = {1, 6, 7, 8, -1, 2, 3, 4, 5, -2, 9, 10, 11};
    cgsize_t cell_off[] = {0, 4, 9, 13};
    ASSERT_EQ(cg_poly_section_write(fn, B, Z, "Cells", CGNS_ENUMV(NFACE_n), 12, 14, 0, cells,
                                    cell_off, &S),
              CG_OK)
        << cg_get_error();
    const cgsize_t boundary[3] = {4, 5, 8};
    ASSERT_EQ(cg_section_write(fn, B, Z, "Wall", CGNS_ENUMV(TRI_3), 15, 15, 0, boundary, &S),
              CG_OK);
    ASSERT_EQ(cg_sol_write(fn, B, Z, "Solution", CGNS_ENUMV(CellCenter), &sol), CG_OK);
    const double values[3] = {10, 20, 30};
    ASSERT_EQ(cg_field_write(fn, B, Z, sol, CGNS_ENUMV(RealDouble), "Label", values, &field), CG_OK)
        << cg_get_error();
    ASSERT_EQ(cg_close(fn), CG_OK);

    for (const mt::Mesh& got :
         {meshioplusplus::read_cgns_mll(path), meshioplusplus::read_cgns(path)}) {
        ASSERT_EQ(got.NumCellBlocks(), 3u);
        EXPECT_EQ(std::string(got.Cells(0).Type()), "polyhedron4");
        EXPECT_EQ(std::string(got.Cells(1).Type()), "polyhedron6");
        EXPECT_EQ(std::string(got.Cells(2).Type()), "triangle");
        ASSERT_TRUE(got.HasCellData("Label"));
        const auto value = [&](std::size_t Block, std::size_t Row) {
            return meshioplusplus::detail::read_double(got.CellData("Label", Block), Row);
        };
        EXPECT_EQ(value(0, 0), 10.0);
        EXPECT_EQ(value(0, 1), 30.0);
        EXPECT_EQ(value(1, 0), 20.0);
        EXPECT_TRUE(std::isnan(value(2, 0)));
        EXPECT_NEAR(meshioplusplus::compute_stats(got).mUnsignedVolume, 0.5 + 0.5 + 1.0 / 3.0,
                    1e-12);
    }
    std::remove(path.c_str());
}

// The face-based sections are written ahead of the fixed-size ones, and the CellCenter rows
// follow the element numbers: both readers give each block its own values back.
TEST(CgnsMll, CellDataOfAHexahedronBesideAPolyhedron) {
    mt::Mesh m;
    m.AssignPoints(mt::points_from({{0, 0, 0},
                                    {1, 0, 0},
                                    {1, 1, 0},
                                    {0, 1, 0},
                                    {0, 0, 1},
                                    {1, 0, 1},
                                    {1, 1, 1},
                                    {0, 1, 1},
                                    {0, 0, 5}}));
    m.AddCellBlock("hexahedron", mt::conn_from({{0, 1, 2, 3, 4, 5, 6, 7}}));
    m.AddPolyhedronBlock("polyhedron4", {{{{4, 6, 5}, {4, 5, 8}, {5, 6, 8}, {6, 4, 8}}}});
    std::vector<meshioplusplus::NDArray> ids;
    for (const double v : {1.0, 2.0}) {
        ids.emplace_back(meshioplusplus::DType::Float64, std::vector<std::size_t>{1});
        ids.back().As<double>()[0] = v;
    }
    m.AddCellData("id", std::move(ids));
    const std::string path = mt::temp_path(".cgns");
    meshioplusplus::write_cgns(path, m, -1);
    for (const mt::Mesh& got :
         {meshioplusplus::read_cgns_mll(path), meshioplusplus::read_cgns(path)}) {
        ASSERT_EQ(got.NumCellBlocks(), 2u);
        for (std::size_t b = 0; b < 2; ++b)
            EXPECT_EQ(meshioplusplus::detail::read_double(got.CellData("id", b), 0),
                      got.Cells(b).IsPolyhedron() ? 2.0 : 1.0);
    }
    std::remove(path.c_str());
}

#endif  // MESHIOPLUSPLUS_HAS_CGNSLIB

// --------------------------------------------------------------------------
// NGON_n / NFACE_n -- polyhedral cells, hand-rolled in both directions
// --------------------------------------------------------------------------

namespace {

// Unit cube as a polyhedron block, faces wound outward.
meshioplusplus::Mesh cgns_poly_cube() {
    meshioplusplus::Mesh m;
    m.AssignPoints(mt::points_from(
        {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}, {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}}));
    m.AddPolyhedronBlock("polyhedron8", {{{
                                            {0, 3, 2, 1},
                                            {4, 5, 6, 7},
                                            {0, 1, 5, 4},
                                            {2, 3, 7, 6},
                                            {1, 2, 6, 5},
                                            {0, 4, 7, 3},
                                        }}});
    return m;
}

// Total volume via the geometric kernel -- the oracle that a face list came
// back with the right node ids AND the right winding. Cell counts cannot see
// either.
double cgns_total_volume(const meshioplusplus::Mesh& rM) {
    double v = 0.0;
    meshioplusplus::detail::CellRings rings;
    std::vector<meshioplusplus::detail::Vec3> coords;
    for (const auto cb : rM.CellRange()) {
        for (std::size_t i = 0; i < cb.NumCells(); ++i) {
            if (!meshioplusplus::detail::cell_rings(cb, i, rM.Points(), rM.PointDim(), rings,
                                                    coords))
                continue;
            meshioplusplus::detail::orient_rings(rings, coords.data());
            v += meshioplusplus::detail::poly_measure(rings, coords.data()).mVolume;
        }
    }
    return v;
}

}  // namespace

TEST(CgnsPoly, APolyhedronRoundTripsThroughNgonAndNface) {
    const meshioplusplus::Mesh m = cgns_poly_cube();
    std::string p = mt::temp_path(".cgns");
    meshioplusplus::write_cgns(p, m, -1);

    const meshioplusplus::Mesh out = meshioplusplus::read_cgns(p);
    EXPECT_EQ(out.NumPoints(), 8u);
    ASSERT_EQ(out.NumCellBlocks(), 1u);
    EXPECT_EQ(out.Cells(0).Type(), "polyhedron8");
    EXPECT_EQ(out.Cells(0).NumCells(), 1u);
    EXPECT_EQ(out.Cells(0).NumFaces(0), 6u);
    // The oracle: right ids, right winding.
    EXPECT_NEAR(cgns_total_volume(out), 1.0, 1e-12);

    std::error_code ec;
    std::filesystem::remove(p, ec);
}

// The face pool must NOT come back as cells of its own -- that would double
// every polyhedron's geometry while leaving the cell count looking plausible.
TEST(CgnsPoly, TheSharedNgonFacePoolIsNotEmittedAsCells) {
    meshioplusplus::Mesh m;
    m.AssignPoints(mt::points_from({{0, 0, 0},
                                    {1, 0, 0},
                                    {1, 1, 0},
                                    {0, 1, 0},
                                    {0, 0, 1},
                                    {1, 0, 1},
                                    {1, 1, 1},
                                    {0, 1, 1},
                                    {2, 0, 0},
                                    {2, 1, 0},
                                    {2, 1, 1},
                                    {2, 0, 1}}));
    // Two cubes sharing the plane x = 1, so one face is genuinely internal.
    m.AddPolyhedronBlock("polyhedron8", {{
                                            {
                                                {0, 3, 2, 1},
                                                {4, 5, 6, 7},
                                                {0, 1, 5, 4},
                                                {2, 3, 7, 6},
                                                {1, 2, 6, 5},
                                                {0, 4, 7, 3},
                                            },
                                            {
                                                {1, 2, 9, 8},
                                                {5, 11, 10, 6},
                                                {1, 8, 11, 5},
                                                {2, 6, 10, 9},
                                                {8, 9, 10, 11},
                                                {1, 5, 6, 2},
                                            },
                                        }});
    std::string p = mt::temp_path(".cgns");
    meshioplusplus::write_cgns(p, m, -1);

    const meshioplusplus::Mesh out = meshioplusplus::read_cgns(p);
    std::size_t ncells = 0, npoly2d = 0;
    for (const auto cb : out.CellRange()) {
        if (std::string(cb.Type()).rfind("polyhedron", 0) == 0)
            ncells += cb.NumCells();
        if (std::string(cb.Type()).rfind("polygon", 0) == 0)
            npoly2d += cb.NumCells();
    }
    EXPECT_EQ(ncells, 2u);
    EXPECT_EQ(npoly2d, 0u) << "the NGON_n face pool was emitted as polygon cells too";
    EXPECT_NEAR(cgns_total_volume(out), 2.0, 1e-12);

    std::error_code ec;
    std::filesystem::remove(p, ec);
}

// Mixing is the case that makes the block-filtered face table necessary: a
// hexahedron keeps its HEXA_8 section, and its faces must NOT land in the
// NGON_n pool as elements nothing references.
TEST(CgnsPoly, AHexahedronAndAPolyhedronCoexistInOneFile) {
    meshioplusplus::Mesh m;
    m.AssignPoints(mt::points_from({{0, 0, 0},
                                    {1, 0, 0},
                                    {1, 1, 0},
                                    {0, 1, 0},
                                    {0, 0, 1},
                                    {1, 0, 1},
                                    {1, 1, 1},
                                    {0, 1, 1},
                                    {2, 0, 0},
                                    {2, 1, 0},
                                    {2, 1, 1},
                                    {2, 0, 1}}));
    m.AddCellBlock("hexahedron", mt::conn_from({{0, 1, 2, 3, 4, 5, 6, 7}}));
    m.AddPolyhedronBlock("polyhedron8", {{{
                                            {1, 2, 9, 8},
                                            {5, 11, 10, 6},
                                            {1, 8, 11, 5},
                                            {2, 6, 10, 9},
                                            {8, 9, 10, 11},
                                            {1, 5, 6, 2},
                                        }}});
    std::string p = mt::temp_path(".cgns");
    meshioplusplus::write_cgns(p, m, -1);

    const meshioplusplus::Mesh out = meshioplusplus::read_cgns(p);
    bool has_hex = false, has_poly = false;
    for (const auto cb : out.CellRange()) {
        has_hex = has_hex || cb.Type() == "hexahedron";
        has_poly = has_poly || std::string(cb.Type()).rfind("polyhedron", 0) == 0;
    }
    EXPECT_TRUE(has_hex) << "the hexahedron was not kept as a HEXA_8 section";
    EXPECT_TRUE(has_poly);
    EXPECT_NEAR(cgns_total_volume(out), 2.0, 1e-12);

    std::error_code ec;
    std::filesystem::remove(p, ec);
}

// The CGNS 3.x inline-length layout must be refused BY NAME, pointing at the
// cgnslib backend, rather than misread as the 4.0 one. With that backend built
// in the file goes to it, whose empty offsets for the section are refused too
// (roadmap 7.1.4: the first run with cgnslib live read it as an empty mesh).
TEST(CgnsPoly, A3xLayoutSectionIsRefusedByName) {
    const meshioplusplus::Mesh m = cgns_poly_cube();
    std::string p = mt::temp_path(".cgns");
    meshioplusplus::write_cgns(p, m, -1);

    // Delete ElementStartOffset from the NGON section -> a 3.x-shaped file.
    {
        h5::Hid f = h5::open_file_rw(p);
        H5Ldelete(f, "/Base/Zone1/NGON_n_1/ElementStartOffset", H5P_DEFAULT);
    }
    try {
        meshioplusplus::read_cgns(p);
        ADD_FAILURE() << "a 3.x-layout section was read rather than refused";
    } catch (const meshioplusplus::ReadError& e) {
        const std::string msg = e.what();
        EXPECT_NE(msg.find("ElementStartOffset"), std::string::npos) << msg;
#ifndef MESHIOPLUSPLUS_HAS_CGNSLIB
        EXPECT_NE(msg.find("CGNSLIB"), std::string::npos) << msg;
#endif
    }
    std::error_code ec;
    std::filesystem::remove(p, ec);
}

// The declared CGNSLibraryVersion is load-bearing for a face-based file, not
// cosmetic: BELOW 4.0 cgnslib reads NGON_n/NFACE_n with the 3.x inline-length
// layout, so a file declaring 3.1 while writing ElementStartOffset arrays makes
// cgnslib splice the offsets into the connectivity and then corrupt its own
// heap. cgnscheck aborted rather than diagnosing it, so nothing but this test
// stands between a regression here and silently unreadable files.
TEST(CgnsPoly, AFaceBasedFileDeclaresCgns40) {
    auto version_of = [](const meshioplusplus::Mesh& m) {
        std::string p = mt::temp_path(".cgns");
        meshioplusplus::write_cgns(p, m, -1);
        float v = 0.0f;
        {
            h5::SilenceErrors silence;
            h5::Hid f(H5Fopen(p.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT), H5Fclose);
            h5::Hid g = h5::open_group(f, "CGNSLibraryVersion");
            meshioplusplus::NDArray d = h5::read_dataset(g, " data");
            v = static_cast<float>(read_double(d, 0));
        }
        std::error_code ec;
        std::filesystem::remove(p, ec);
        return v;
    };
    EXPECT_GE(version_of(cgns_poly_cube()), 4.0f);
    // A file with no face-based section reads identically under either number,
    // so its bytes are deliberately left alone.
    EXPECT_LT(version_of(mt::tet_mesh()), 4.0f);
}

TEST(Cgns, BoundaryConditionsAreWrittenBackAsBcT) {
    meshioplusplus::Mesh mesh =
        mt::make_mesh({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}, "tetra", {{0, 1, 2, 3}});
    mesh.AddCellBlock("triangle", mt::conn_from({{0, 2, 1}}));
    meshioplusplus::NDArray cells(meshioplusplus::DType::Int64, {1});
    cells.As<std::int64_t>()[0] = 1;
    mesh.AddRegion(
        meshioplusplus::Region("inlet", meshioplusplus::RegionKind::Cell, 2, -1, std::move(cells)));
    const std::string type = "BCInflow";
    meshioplusplus::NDArray chars(meshioplusplus::DType::UInt8, {type.size()});
    std::memcpy(chars.Data(), type.data(), type.size());
    mesh.AddFieldData("cgns:bc_type:inlet", std::move(chars));
    const std::string path = mt::temp_path(".cgns");
    meshioplusplus::write_cgns(path, mesh, 4);
    {
        namespace h5 = meshioplusplus::h5;
        h5::Hid f = h5::open_file_read(path);
        EXPECT_TRUE(h5::exists(f, "Base/Zone1/ZoneBC/inlet"));
    }
    const meshioplusplus::Mesh back = meshioplusplus::read_cgns(path);
    ASSERT_TRUE(back.HasFieldData("cgns:bc_type:inlet"));
    EXPECT_EQ(back.FieldData("cgns:bc_type:inlet").Size(), type.size());
    ASSERT_TRUE(back.HasRegion("inlet"));
    std::filesystem::remove(path);
}

// A region's ZoneSubRegion value is a valid RegionCellDimension (cgnscheck rejects -1), its
// tag and own dimension sit in a `meshio` UserDefinedData_t, and a FamilySpecified BC names
// its family (cgnscheck warns without one).
TEST(Cgns, RegionMetadataAndFamilySpecifiedBcsAreValidCgns) {
    using meshioplusplus::NDArray;
    using meshioplusplus::Region;
    using meshioplusplus::RegionKind;
    meshioplusplus::Mesh mesh =
        mt::make_mesh({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}, "tetra", {{0, 1, 2, 3}});
    mesh.AddCellBlock("triangle", mt::conn_from({{0, 2, 1}}));
    auto ids = [](std::initializer_list<std::int64_t> rValues) {
        NDArray a(meshioplusplus::DType::Int64, {rValues.size()});
        std::copy(rValues.begin(), rValues.end(), a.As<std::int64_t>());
        return a;
    };
    mesh.AddRegion(Region("vol", RegionKind::Cell, -1, -1, ids({0})));
    mesh.AddRegion(Region("pts", RegionKind::Point, 0, 3, ids({0, 1})));
    mesh.AddRegion(Region("farfield", RegionKind::Cell, 2, -1, ids({1})));
    const std::string type = "FamilySpecified";
    NDArray chars(meshioplusplus::DType::UInt8, {type.size()});
    std::memcpy(chars.Data(), type.data(), type.size());
    mesh.AddFieldData("cgns:bc_type:farfield", std::move(chars));
    const std::string path = mt::temp_path(".cgns");
    meshioplusplus::write_cgns(path, mesh, 4);
    {
        namespace h5 = meshioplusplus::h5;
        h5::Hid f = h5::open_file_read(path);
        auto first_int = [&](const char* pPath) {
            h5::Hid g = h5::open_group(f, pPath);
            const NDArray v = h5::read_dataset(g, " data");
            return meshioplusplus::detail::read_int(v, 0);
        };
        EXPECT_EQ(first_int("Base/Zone1/vol"), 3);  // the tetra's dimension
        EXPECT_EQ(first_int("Base/Zone1/pts"), 3);  // a point region takes the zone's
        EXPECT_EQ(first_int("Base/Zone1/pts/meshio/RegionDim"), 0);
        EXPECT_EQ(first_int("Base/Zone1/pts/meshio/RegionTag"), 3);
        EXPECT_EQ(first_int("Base/Zone1/vol/meshio/RegionDim"), -1);
        EXPECT_FALSE(h5::exists(f, "Base/Zone1/pts/RegionTag"));
        EXPECT_TRUE(h5::exists(f, "Base/Zone1/ZoneBC/farfield/FamilyName"));
        EXPECT_TRUE(h5::exists(f, "Base/farfield"));
    }
    const meshioplusplus::Mesh back = meshioplusplus::read_cgns(path);
    bool saw_pts = false, saw_vol = false;
    for (std::size_t r = 0; r < back.NumRegions(); ++r) {
        const Region& region = back.Region(r);
        if (region.mName == "pts") {
            saw_pts = true;
            EXPECT_EQ(region.mDim, 0);
            EXPECT_EQ(region.mTag, 3);
        } else if (region.mName == "vol") {
            saw_vol = true;
            EXPECT_EQ(region.mDim, -1);
        }
    }
    EXPECT_TRUE(saw_pts);
    EXPECT_TRUE(saw_vol);
    EXPECT_TRUE(back.HasRegion("farfield"));
    std::filesystem::remove(path);
}

// Roadmap 8.5: families written by cgnslib 3.4 (tests/python/meshes/cgns/README.md): the zone
// in Fluid, two BCs in Walls (merged), one in Inflow, and Unused, a family nothing is in.
TEST(Cgns, FamiliesWrittenByCgnslibAreRegions) {
    const std::filesystem::path input = std::filesystem::path(__FILE__).parent_path() / ".." /
                                        "python" / "meshes" / "cgns" / "families_cgnslib.cgns";
    if (!std::filesystem::exists(input) || std::filesystem::file_size(input) < 1024)
        GTEST_SKIP() << "fixture missing or a Git LFS pointer";
    const meshioplusplus::Mesh mesh = meshioplusplus::read_cgns(input.string());
    auto entries = [&](const std::string& rName) {
        std::vector<std::int64_t> out;
        for (std::size_t r = 0; r < mesh.NumRegions(); ++r)
            if (mesh.Region(r).mName == rName)
                out.assign(mesh.Region(r).Entries(),
                           mesh.Region(r).Entries() + mesh.Region(r).NumEntries());
        return out;
    };
    EXPECT_EQ(entries("Fluid"), (std::vector<std::int64_t>{0, 1, 2, 3, 4, 5}));
    EXPECT_EQ(entries("Walls"), (std::vector<std::int64_t>{2, 3, 4}));
    EXPECT_EQ(entries("Inflow"), (std::vector<std::int64_t>{5}));
    ASSERT_TRUE(mesh.HasFieldData("meshio:tree"));
}

// Roadmap 8.4: a FaceCenter FlowSolution over a PointList and a BCDataSet_t, as cgnslib 3.4
// wrote them (tests/python/meshes/cgns/README.md), land on their faces, which carry
// meshio:side_of.
TEST(Cgns, FacetDataWrittenByCgnslibLandsOnItsFaces) {
    const std::filesystem::path input = std::filesystem::path(__FILE__).parent_path() / ".." /
                                        "python" / "meshes" / "cgns" / "facet_data_cgnslib.cgns";
    if (!std::filesystem::exists(input) || std::filesystem::file_size(input) < 1024)
        GTEST_SKIP() << "fixture missing or a Git LFS pointer";
    const meshioplusplus::Mesh mesh = meshioplusplus::read_cgns(input.string());
    ASSERT_EQ(mesh.NumCellBlocks(), 2u);
    ASSERT_EQ(std::string(mesh.Cells(1).Type()), "quad");
    const meshioplusplus::NDArray& heat = mesh.CellData("HeatFlux", 1);
    const meshioplusplus::NDArray& temp = mesh.CellData("Temperature", 1);
    EXPECT_TRUE(std::isnan(read_double(heat, 0)));
    EXPECT_DOUBLE_EQ(read_double(heat, 2), 50.0);
    EXPECT_DOUBLE_EQ(read_double(heat, 3), 60.0);
    EXPECT_DOUBLE_EQ(read_double(temp, 0), 300.0);
    EXPECT_DOUBLE_EQ(read_double(temp, 1), 310.0);
    EXPECT_TRUE(std::isnan(read_double(temp, 2)));
    const meshioplusplus::NDArray& side_of = mesh.CellData("meshio:side_of", 1);
    const std::int64_t expect[8] = {0, 4, 1, 4, 0, 5, 1, 5};
    for (std::size_t i = 0; i < 8; ++i)
        EXPECT_EQ(meshioplusplus::detail::read_int(side_of, i), expect[i]) << i;
    EXPECT_EQ(meshioplusplus::detail::read_int(mesh.CellData("meshio:side_of", 0), 0), -1);
}

#endif  // MESHIOPLUSPLUS_HAS_HDF5
