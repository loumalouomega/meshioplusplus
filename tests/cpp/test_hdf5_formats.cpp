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

#ifdef MESHIOPLUSPLUS_HAS_HDF5

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <vector>

#include <hdf5.h>
#ifdef MESHIOPLUSPLUS_HAS_ZLIB
#include <zlib.h>
#endif

#include "meshioplusplus/detail/hdf5_util.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/h5m.hpp"
#include "meshioplusplus/formats/hmf.hpp"
#include "meshioplusplus/formats/med.hpp"
#include "meshioplusplus/operations/sequence.hpp"
#include "meshioplusplus/operations/stats.hpp"
#include "meshioplusplus/registry.hpp"
#include "meshioplusplus/region.hpp"

using meshioplusplus::detail::read_double;  // NOLINT
namespace h5 = meshioplusplus::h5;

TEST(H5m, LineTriangleTetra) {
    for (int gzip : {-1, 4}) {
        auto w = [=](const std::string& p, const mt::Mesh& m) {
            meshioplusplus::write_h5m(p, m, true, gzip);
        };
        auto r = [](const std::string& p) { return meshioplusplus::read_h5m(p); };
        mt::roundtrip(w, r, mt::line_mesh(), ".h5m");
        mt::roundtrip(w, r, mt::tri_mesh(), ".h5m");
        mt::roundtrip(w, r, mt::tet_mesh(), ".h5m");
        mt::roundtrip(w, r, mt::quad_mesh(), ".h5m");
        mt::roundtrip(w, r, mt::hex_mesh(), ".h5m");
        mt::roundtrip(w, r, mt::wedge_mesh(), ".h5m");
        mt::roundtrip(w, r, mt::triangle6_mesh(), ".h5m");
        mt::roundtrip(w, r, mt::quad8_mesh(), ".h5m");
        mt::roundtrip(w, r, mt::tet10_mesh(), ".h5m");
        mt::roundtrip(w, r, mt::hex20_mesh(), ".h5m");
        mt::roundtrip(w, r, mt::wedge15_mesh(), ".h5m");
        mt::roundtrip(w, r, mt::pyramid13_mesh(), ".h5m");
    }
}

TEST(H5m, CellDataAreElementTagsAndHex20IsInMoabOrder) {
    const std::string path = mt::temp_path(".h5m");
    // Cell data per block, in block order (the groups are read by start_id).
    meshioplusplus::write_h5m(path, mt::data_mesh(), true, 4);
    const mt::Mesh back = meshioplusplus::read_h5m(path);
    ASSERT_EQ(back.NumCellBlocks(), 2U);
    EXPECT_EQ(std::string(back.Cells(0).Type()), "triangle");
    EXPECT_EQ(std::string(back.Cells(1).Type()), "quad");
    ASSERT_TRUE(back.HasCellData("mat"));
    EXPECT_EQ(back.CellData("mat", 0).As<double>()[1], 2.0);
    EXPECT_EQ(back.CellData("mat", 1).As<double>()[0], 3.0);
    ASSERT_TRUE(back.HasCellData("tag"));
    {
        h5::Hid f = h5::open_file_read(path);
        h5::Hid reg = h5::open_group(f, "tstt/tags/mat");
        EXPECT_EQ(h5::read_attr_int(reg, "class"), 2);
    }
    // MOAB lists the vertical mid-edges of a Hex20 before the top ring.
    meshioplusplus::write_h5m(path, mt::hex20_mesh(), false, -1);
    h5::Hid f = h5::open_file_read(path);
    h5::Hid g = h5::open_group(f, "tstt/elements/Hex20");
    const meshioplusplus::NDArray conn = h5::read_dataset(g, "connectivity");
    const std::vector<std::int64_t> want = {0,  1,  2,  3,  4,  5,  6,  7,  8,  9,
                                            10, 11, 16, 17, 18, 19, 12, 13, 14, 15};
    const mt::Mesh hex = mt::hex20_mesh();
    const auto src = hex.Cells(0).Conn();
    for (std::size_t j = 0; j < 20; ++j)
        EXPECT_EQ(meshioplusplus::detail::read_int(conn, j) - 1,
                  meshioplusplus::detail::read_int(src, static_cast<std::size_t>(want[j])))
            << j;
}

TEST(H5m, RegionsAreMoabSets) {
    using meshioplusplus::RegionKind;
    mt::Mesh mesh;
    meshioplusplus::NDArray points(meshioplusplus::DType::Float64, {4, 3});
    const double xyz[12] = {0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1};
    std::copy(xyz, xyz + 12, points.As<double>());
    mesh.AssignPoints(std::move(points));
    meshioplusplus::NDArray conn(meshioplusplus::DType::Int64, {4, 3});
    const std::int64_t faces[12] = {0, 2, 1, 0, 1, 3, 0, 3, 2, 1, 2, 3};
    std::copy(faces, faces + 12, conn.As<std::int64_t>());
    mesh.AddCellBlock("triangle", std::move(conn));
    const auto ints = [](std::vector<std::int64_t> values, std::vector<std::size_t> shape) {
        meshioplusplus::NDArray a(meshioplusplus::DType::Int64, std::move(shape));
        std::copy(values.begin(), values.end(), a.As<std::int64_t>());
        return a;
    };
    mesh.AddRegion({"dagmc:surface:4", RegionKind::Cell, 2, 4, ints({0, 1, 2, 3}, {4})});
    mesh.AddRegion({"dagmc:volume:9", RegionKind::Cell, 3, 9, ints({0, 1, 2, 3}, {4})});
    mesh.AddRegion({"mat:steel", RegionKind::Cell, -1, 2, ints({0, 1, 2, 3}, {4})});
    mesh.AddRegion({"probe", RegionKind::Point, -1, -1, ints({1, 3}, {2})});
    mesh.AddFieldData("dagmc:surface_sense", ints({4, 9, -1}, {1, 3}));
    const std::string path = mt::temp_path(".h5m");
    meshioplusplus::write_h5m(path, mesh, true, 4);
    const mt::Mesh back = meshioplusplus::read_h5m(path);
    ASSERT_EQ(back.NumRegions(), mesh.NumRegions());
    for (std::size_t r = 0; r < mesh.NumRegions(); ++r) {
        const meshioplusplus::Region& a = mesh.Region(r);
        const meshioplusplus::Region& b = back.Region(r);
        EXPECT_EQ(a.mName, b.mName);
        EXPECT_EQ(a.mKind, b.mKind);
        EXPECT_EQ(a.mDim, b.mDim);
        EXPECT_EQ(a.mTag, b.mTag);
        ASSERT_EQ(a.NumEntries(), b.NumEntries()) << a.mName;
        EXPECT_TRUE(std::equal(a.Entries(), a.Entries() + a.NumEntries(), b.Entries()));
    }
    // The group was worked out to hold the volume.
    ASSERT_TRUE(back.HasFieldData("dagmc:group_members"));
    const std::int64_t* members = back.FieldData("dagmc:group_members").As<std::int64_t>();
    EXPECT_EQ(std::vector<std::int64_t>(members, members + 3),
              (std::vector<std::int64_t>{2, 3, 9}));
    ASSERT_TRUE(back.HasFieldData("dagmc:surface_sense"));
    EXPECT_EQ(back.FieldData("dagmc:surface_sense").As<std::int64_t>()[1], 9);
    h5::Hid f = h5::open_file_read(path);
    h5::Hid sense = h5::open_group(f, "tstt/tags/GEOM_SENSE_2");
    EXPECT_EQ(h5::read_attr_int(sense, "is_handle"), 1);
}

TEST(Hmf, Basic) {
    for (int gzip : {-1, 4}) {
        auto w = [=](const std::string& p, const mt::Mesh& m) {
            meshioplusplus::write_hmf(p, m, gzip);
        };
        auto r = [](const std::string& p) { return meshioplusplus::read_hmf(p); };
        mt::roundtrip(w, r, mt::tri_mesh(), ".hmf");
        mt::roundtrip(w, r, mt::tet_mesh(), ".hmf");
        mt::roundtrip(w, r, mt::hex_mesh(), ".hmf");
    }
}

TEST(Med, Basic) {
    auto w = [](const std::string& p, const mt::Mesh& m) {
        meshioplusplus::write_med(p, m, meshioplusplus::MedInfo{});
    };
    auto r = [](const std::string& p) {
        meshioplusplus::MedInfo info;
        return meshioplusplus::read_med(p, info);
    };
    mt::roundtrip(w, r, mt::tri_mesh(), ".med");
    mt::roundtrip(w, r, mt::tet_mesh(), ".med");  // exercises node perm
    mt::roundtrip(w, r, mt::hex_mesh(), ".med");  // exercises node perm
    // Quadratic 3D types (roadmap §1 "MED quadratic 3-D node ordering is not
    // converted"): a round trip alone cannot catch a wrong-but-consistently-
    // inverse permutation (the geometric probe pinning the actual node
    // ordering against MEDCoupling's CellModel.cxx lives in
    // tests/python/test_med.py), but it does exercise the node-count/shape
    // path for each quadratic type through the C++ writer and reader.
    mt::roundtrip(w, r, mt::tet10_mesh(), ".med");      // exercises node perm
    mt::roundtrip(w, r, mt::hex20_mesh(), ".med");      // exercises node perm
    mt::roundtrip(w, r, mt::pyramid13_mesh(), ".med");  // exercises node perm
    mt::roundtrip(w, r, mt::wedge15_mesh(), ".med");    // exercises node perm
}

TEST(Med, MetadataAndFamilies) {
    std::string p = mt::temp_path(".med");
    meshioplusplus::MedInfo win;
    win.mMeshName = "mymesh";
    win.mDescription = "hello";
    win.mUnitCoords = "mm";
    win.mCellTags[-1] = {"top"};
    win.mCellTagGroups[-1] = "FAM_-1_top";

    meshioplusplus::Mesh m = mt::tri_mesh();
    // one cell_tags block matching the single triangle block
    const std::size_t ntri = m.Cells(0).NumCells();
    meshioplusplus::NDArray tag(meshioplusplus::DType::Int64, {ntri});
    for (std::size_t i = 0; i < ntri; ++i)
        tag.As<std::int64_t>()[i] = -1;
    m.AddCellData("cell_tags", {std::move(tag)});

    meshioplusplus::write_med(p, m, win);
    meshioplusplus::MedInfo rout;
    meshioplusplus::Mesh out = meshioplusplus::read_med(p, rout);
    EXPECT_EQ(rout.mMeshName, "mymesh");
    EXPECT_EQ(rout.mDescription, "hello");
    EXPECT_EQ(rout.mUnitCoords, "mm");
    ASSERT_TRUE(rout.mCellTags.count(-1));
    EXPECT_EQ(rout.mCellTags[-1], (std::vector<std::string>{"top"}));
    std::error_code ec;
    std::filesystem::remove(p, ec);
}

TEST(Med, NamedMeshesAndCollidingFields) {
    auto first = mt::tri_mesh();
    auto second = mt::tet_mesh();
    for (auto* mesh : {&first, &second}) {
        meshioplusplus::NDArray field(meshioplusplus::DType::Float64, {mesh->NumPoints()});
        std::fill_n(field.As<double>(), field.Size(), mesh == &first ? 2.0 : 7.0);
        mesh->AddPointData("pressure", std::move(field));
    }
    meshioplusplus::MedInfo a, b, info;
    a.mMeshName = "z_surface";
    b.mMeshName = "a_volume";
    a.mDescription = "surface";
    const auto path = mt::temp_path(".med");
    meshioplusplus::write_med_multi(path, {&first, &second}, {a, b});
    EXPECT_EQ(meshioplusplus::med_mesh_names(path),
              (std::vector<std::string>{"z_surface", "a_volume"}));
    auto out = meshioplusplus::read_med_named(path, a.mMeshName, info);
    EXPECT_EQ(out.NumPoints(), first.NumPoints());
    EXPECT_EQ(info.mDescription, "surface");
    EXPECT_DOUBLE_EQ(read_double(out.PointData("pressure"), 0), 2.0);
    auto volume = meshioplusplus::read_med_named(path, b.mMeshName, info);
    EXPECT_DOUBLE_EQ(read_double(volume.PointData("pressure"), 0), 7.0);
    EXPECT_THROW(meshioplusplus::read_med(path, info), meshioplusplus::ReadError);
    EXPECT_THROW(meshioplusplus::read_med_named(path, "missing", info), meshioplusplus::ReadError);
    EXPECT_THROW(meshioplusplus::write_med_multi(path, {&first, &second}, {a, a}),
                 meshioplusplus::WriteError);
    EXPECT_EQ(meshioplusplus::med_mesh_names(path).size(), 2u);  // invalid write did not clobber
    std::filesystem::remove(path);
}

TEST(Med, NamedNodalProfileExpansionAndBounds) {
    auto mesh = mt::tri_mesh();
    meshioplusplus::NDArray field(meshioplusplus::DType::Float64, {mesh.NumPoints(), 2});
    mesh.AddPointData("velocity", std::move(field));
    const auto path = mt::temp_path(".med");
    meshioplusplus::write_med(path, mesh, meshioplusplus::MedInfo{});
    {
        h5::Hid file(H5Fopen(path.c_str(), H5F_ACC_RDWR, H5P_DEFAULT), H5Fclose);
        auto fields = h5::open_group(file, "CHA/velocity");
        auto step = h5::open_group(fields, h5::group_links(fields).front());
        auto support = h5::open_group(step, "NOE");
        ASSERT_GE(H5Lmove(support, "MED_NO_PROFILE_INTERNAL", support, "subset", H5P_DEFAULT,
                          H5P_DEFAULT),
                  0);
        ASSERT_GE(H5Adelete(support, "PFL"), 0);
        h5::write_attr_string(support, "PFL", "subset");
        auto profile = h5::open_group(support, "subset");
        ASSERT_GE(H5Ldelete(profile, "CO", H5P_DEFAULT), 0);
        meshioplusplus::NDArray values(meshioplusplus::DType::Float64, {2});
        values.As<double>()[0] = 5.0;
        values.As<double>()[1] = 8.0;
        h5::write_dataset(profile, "CO", values);
        auto profiles = h5::create_group(file, "PROFILS");
        auto definition = h5::create_group(profiles, "subset");
        meshioplusplus::NDArray index(meshioplusplus::DType::Int64, {1});
        index.As<std::int64_t>()[0] = 2;
        h5::write_dataset(definition, "PFL", index);
        h5::write_attr_int(definition, "NBR", 1);
    }
    meshioplusplus::MedInfo info;
    auto out = meshioplusplus::read_med(path, info);
    const auto& values = out.PointData("velocity");
    EXPECT_TRUE(std::isnan(read_double(values, 0)));
    EXPECT_DOUBLE_EQ(read_double(values, 2), 5.0);
    EXPECT_DOUBLE_EQ(read_double(values, 3), 8.0);
    {
        h5::Hid file(H5Fopen(path.c_str(), H5F_ACC_RDWR, H5P_DEFAULT), H5Fclose);
        h5::Hid dataset(H5Dopen2(file, "PROFILS/subset/PFL", H5P_DEFAULT), H5Dclose);
        const std::int64_t bad = 0;
        ASSERT_GE(H5Dwrite(dataset, H5T_NATIVE_INT64, H5S_ALL, H5S_ALL, H5P_DEFAULT, &bad), 0);
    }
    EXPECT_THROW(meshioplusplus::read_med(path, info), meshioplusplus::ReadError);
    std::filesystem::remove(path);
}

TEST(Med, RaggedPolygons) {
    std::string p = mt::temp_path(".med");
    meshioplusplus::Mesh m;
    m.AssignPoints(
        mt::points_from({{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {2, 0, 0}, {2, 1, 0}, {0, 1, 0}}));
    m.AddPolygonBlock("polygon", {{0, 1, 2}, {1, 3, 4, 2, 5}});  // a tri and a 5-gon

    meshioplusplus::write_med(p, m, meshioplusplus::MedInfo{});
    meshioplusplus::MedInfo info;
    meshioplusplus::Mesh out = meshioplusplus::read_med(p, info);
    ASSERT_EQ(out.NumCellBlocks(), 1u);
    const auto cb = out.Cells(0);
    EXPECT_EQ(cb.Type(), "polygon");
    ASSERT_TRUE(cb.IsRagged());
    ASSERT_EQ(cb.NumCells(), 2u);
    EXPECT_EQ(std::vector<std::int64_t>(cb.Row(0), cb.Row(0) + cb.RowSize(0)),
              (std::vector<std::int64_t>{0, 1, 2}));
    EXPECT_EQ(std::vector<std::int64_t>(cb.Row(1), cb.Row(1) + cb.RowSize(1)),
              (std::vector<std::int64_t>{1, 3, 4, 2, 5}));
    std::error_code ec;
    std::filesystem::remove(p, ec);
}

TEST(Med, FieldsNodalAndCellRoundTrip) {
    // The single-timestep common case: ordinary point_data/cell_data arrays,
    // no units, no component names, no multiple timesteps. Two DISTINCT cell
    // types, so the "field values follow their cell type" property below is
    // actually exercised (same-type blocks are consolidated into one section
    // since v9.8.0 -- see Med.SameTypeBlocksAreConsolidated in this file).
    std::string p = mt::temp_path(".med");
    meshioplusplus::Mesh m;
    m.AssignPoints(
        mt::points_from({{0, 0, 0}, {1, 0, 0}, {2, 0, 0}, {0, 1, 0}, {1, 1, 0}, {2, 1, 0}}));
    m.AddCellBlock("triangle", mt::conn_from({{0, 1, 4}}));
    m.AddCellBlock("quad", mt::conn_from({{1, 2, 5, 4}}));

    meshioplusplus::NDArray temperature(meshioplusplus::DType::Float64, {m.NumPoints()});
    for (std::size_t i = 0; i < m.NumPoints(); ++i)
        temperature.As<double>()[i] = static_cast<double>(i) + 0.5;
    m.AddPointData("temperature", std::move(temperature));

    std::vector<meshioplusplus::NDArray> stress;
    for (std::size_t b = 0; b < m.NumCellBlocks(); ++b) {
        meshioplusplus::NDArray blk(meshioplusplus::DType::Float64, {m.Cells(b).NumCells()});
        for (std::size_t c = 0; c < m.Cells(b).NumCells(); ++c)
            blk.As<double>()[c] = 100.0 * static_cast<double>(b + 1) + static_cast<double>(c);
        stress.push_back(std::move(blk));
    }
    m.AddCellData("stress", std::move(stress));

    meshioplusplus::write_med(p, m, meshioplusplus::MedInfo{});
    meshioplusplus::MedInfo info;
    meshioplusplus::Mesh out = meshioplusplus::read_med(p, info);

    ASSERT_TRUE(out.HasPointData("temperature"));
    const meshioplusplus::NDArray& t = out.PointData("temperature");
    ASSERT_EQ(t.Size(), m.NumPoints());
    for (std::size_t i = 0; i < m.NumPoints(); ++i)
        EXPECT_DOUBLE_EQ(read_double(t, i), static_cast<double>(i) + 0.5);

    ASSERT_TRUE(out.HasCellData("stress"));
    // Field values must follow their CELL TYPE, not a fixed block index --
    // MED reorders blocks alphabetically by type code on read, so a test that
    // assumed positional stability would pass by accident, not by contract.
    for (std::size_t b = 0; b < out.NumCellBlocks(); ++b) {
        const auto cb = out.Cells(b);
        const meshioplusplus::NDArray& d = out.CellData("stress", b);
        ASSERT_EQ(d.Size(), cb.NumCells());
        const double base = cb.Type() == "triangle" ? 100.0 : 200.0;
        for (std::size_t c = 0; c < cb.NumCells(); ++c)
            EXPECT_DOUBLE_EQ(read_double(d, c), base + static_cast<double>(c));
    }
    std::error_code ec;
    std::filesystem::remove(p, ec);
}

TEST(Med, FieldsDeferToPythonWhenUnitsPresent) {
    // A hand-set UNI/UNT attribute is real information this reader does not
    // carry -- it must decline (throw) rather than silently drop it.
    std::string p = mt::temp_path(".med");
    meshioplusplus::Mesh m = mt::tri_mesh();
    meshioplusplus::NDArray temperature(meshioplusplus::DType::Float64, {m.NumPoints()});
    for (std::size_t i = 0; i < m.NumPoints(); ++i)
        temperature.As<double>()[i] = static_cast<double>(i);
    m.AddPointData("temperature", std::move(temperature));
    meshioplusplus::write_med(p, m, meshioplusplus::MedInfo{});

    {
        h5::SilenceErrors silence;
        h5::Hid f(H5Fopen(p.c_str(), H5F_ACC_RDWR, H5P_DEFAULT), H5Fclose);
        h5::Hid field = h5::open_group(f, "CHA/temperature");
        H5Adelete(field, "UNI");  // the writer already created it empty
        h5::write_attr_string(field, "UNI", "K");
    }

    meshioplusplus::MedInfo info;
    EXPECT_THROW(meshioplusplus::read_med(p, info), meshioplusplus::ReadError);
    std::error_code ec;
    std::filesystem::remove(p, ec);
}

TEST(Med, FieldsDeferToPythonWhenTimestepMetadataIsNonDefault) {
    std::string p = mt::temp_path(".med");
    meshioplusplus::Mesh m = mt::tri_mesh();
    meshioplusplus::NDArray temperature(meshioplusplus::DType::Float64, {m.NumPoints()});
    for (std::size_t i = 0; i < m.NumPoints(); ++i)
        temperature.As<double>()[i] = static_cast<double>(i);
    m.AddPointData("temperature", std::move(temperature));
    meshioplusplus::write_med(p, m, meshioplusplus::MedInfo{});

    {
        h5::SilenceErrors silence;
        h5::Hid f(H5Fopen(p.c_str(), H5F_ACC_RDWR, H5P_DEFAULT), H5Fclose);
        h5::Hid field = h5::open_group(f, "CHA/temperature");
        std::vector<std::string> steps = h5::group_links(field);
        ASSERT_EQ(steps.size(), 1u);
        h5::Hid ts = h5::open_group(field, steps[0]);
        h5::Hid a(H5Aopen(ts, "NDT", H5P_DEFAULT), H5Aclose);
        std::int64_t seven = 7;
        H5Awrite(a, H5T_NATIVE_INT64, &seven);
    }

    meshioplusplus::MedInfo info;
    EXPECT_THROW(meshioplusplus::read_med(p, info), meshioplusplus::ReadError);
    std::error_code ec;
    std::filesystem::remove(p, ec);
}

namespace {

/// A `tri_mesh` with one nodal field, written by the C++ writer, ready for a
/// test to patch into an "enhanced" file the strict reader declines.
std::string med_field_fixture() {
    std::string p = mt::temp_path(".med");
    meshioplusplus::Mesh m = mt::tri_mesh();
    meshioplusplus::NDArray t(meshioplusplus::DType::Float64, {m.NumPoints()});
    for (std::size_t i = 0; i < m.NumPoints(); ++i)
        t.As<double>()[i] = static_cast<double>(i);
    m.AddPointData("temperature", std::move(t));
    meshioplusplus::write_med(p, m, meshioplusplus::MedInfo{});
    return p;
}

meshioplusplus::ReadOptions med_lenient() {
    meshioplusplus::ReadOptions o;
    o.mLenient = true;
    return o;
}

}  // namespace

TEST(Med, LenientReadsUnitsIntoMedInfo) {
    // Strict declines (FieldsDeferToPythonWhenUnitsPresent above); lenient must
    // read the field AND report the units, so nothing is lost even though the
    // C++ Mesh has nowhere to put a string.
    std::string p = med_field_fixture();
    {
        h5::SilenceErrors silence;
        h5::Hid f(H5Fopen(p.c_str(), H5F_ACC_RDWR, H5P_DEFAULT), H5Fclose);
        h5::Hid field = h5::open_group(f, "CHA/temperature");
        H5Adelete(field, "UNI");
        H5Adelete(field, "UNT");
        h5::write_attr_string(field, "UNI", "K");
        h5::write_attr_string(field, "UNT", "s");
    }

    meshioplusplus::MedInfo info;
    meshioplusplus::Mesh out = meshioplusplus::read_med(p, info, med_lenient());

    ASSERT_TRUE(out.HasPointData("temperature"));
    for (std::size_t i = 0; i < out.NumPoints(); ++i)
        EXPECT_DOUBLE_EQ(read_double(out.PointData("temperature"), i), static_cast<double>(i));
    ASSERT_EQ(info.mFieldUnits.count("temperature"), 1u);
    EXPECT_EQ(info.mFieldUnits["temperature"].first, "K");
    EXPECT_EQ(info.mFieldUnits["temperature"].second, "s");

    std::error_code ec;
    std::filesystem::remove(p, ec);
}

TEST(Med, LenientReadsNonDefaultStepMetadataIntoMedInfo) {
    std::string p = med_field_fixture();
    {
        h5::SilenceErrors silence;
        h5::Hid f(H5Fopen(p.c_str(), H5F_ACC_RDWR, H5P_DEFAULT), H5Fclose);
        h5::Hid field = h5::open_group(f, "CHA/temperature");
        std::vector<std::string> steps = h5::group_links(field);
        ASSERT_EQ(steps.size(), 1u);
        h5::Hid ts = h5::open_group(field, steps[0]);
        h5::Hid a(H5Aopen(ts, "NDT", H5P_DEFAULT), H5Aclose);
        std::int64_t seven = 7;
        H5Awrite(a, H5T_NATIVE_INT64, &seven);
    }

    meshioplusplus::MedInfo info;
    meshioplusplus::Mesh out = meshioplusplus::read_med(p, info, med_lenient());
    ASSERT_TRUE(out.HasPointData("temperature"));
    ASSERT_EQ(info.mStepMeta.count("temperature"), 1u);
    EXPECT_EQ(std::get<0>(info.mStepMeta["temperature"]), 7);

    std::error_code ec;
    std::filesystem::remove(p, ec);
}

TEST(Med, LenientSkipsAnElgaSupportButKeepsTheMesh) {
    // An unknown support kind (not NOE, MAI.<type>, or NOE.<type>) is rejected
    // in strict mode and skipped in lenient mode while keeping the geometry.
    std::string p = med_field_fixture();
    {
        h5::SilenceErrors silence;
        h5::Hid f(H5Fopen(p.c_str(), H5F_ACC_RDWR, H5P_DEFAULT), H5Fclose);
        h5::Hid field = h5::open_group(f, "CHA/temperature");
        std::vector<std::string> steps = h5::group_links(field);
        h5::Hid ts = h5::open_group(field, steps[0]);
        // Rename the NOE support to an unknown support kind the reader must refuse.
        H5Lmove(ts, "NOE", ts, "AUX.TR3", H5P_DEFAULT, H5P_DEFAULT);
    }

    meshioplusplus::MedInfo strict_info;
    EXPECT_THROW(meshioplusplus::read_med(p, strict_info), meshioplusplus::ReadError);

    meshioplusplus::MedInfo info;
    meshioplusplus::Mesh out = meshioplusplus::read_med(p, info, med_lenient());
    EXPECT_FALSE(out.HasPointData("temperature"));
    EXPECT_EQ(out.NumPoints(), mt::tri_mesh().NumPoints());
    EXPECT_EQ(out.NumCellBlocks(), 1u);
    ASSERT_EQ(info.mSkippedConstructs.size(), 1u);
    EXPECT_NE(info.mSkippedConstructs[0].find("unsupported support kind"), std::string::npos);

    std::error_code ec;
    std::filesystem::remove(p, ec);
}

TEST(Med, MissingNamedProfileIsMalformedEvenWhenLenient) {
    std::string p = med_field_fixture();
    {
        h5::SilenceErrors silence;
        h5::Hid f(H5Fopen(p.c_str(), H5F_ACC_RDWR, H5P_DEFAULT), H5Fclose);
        h5::Hid noe = h5::open_group(f, "CHA/temperature");
        std::vector<std::string> steps = h5::group_links(noe);
        h5::Hid ts = h5::open_group(noe, steps[0]);
        h5::Hid supp = h5::open_group(ts, "NOE");
        H5Adelete(supp, "PFL");
        h5::write_attr_string(supp, "PFL", "MY_PROFILE");
    }

    meshioplusplus::MedInfo strict_info;
    EXPECT_THROW(meshioplusplus::read_med(p, strict_info), meshioplusplus::ReadError);

    meshioplusplus::MedInfo info;
    EXPECT_THROW(meshioplusplus::read_med(p, info, med_lenient()), meshioplusplus::ReadError);

    std::error_code ec;
    std::filesystem::remove(p, ec);
}

TEST(Med, TimeStepSelectsOneStepOfAMultiStepField) {
    // A genuinely multi-step field: strict declines, `mTimeStep` picks one
    // WITHOUT needing mLenient (an explicit request, not a fallback), and
    // MedInfo reports every available step's PDT either way.
    std::string p = med_field_fixture();
    {
        h5::SilenceErrors silence;
        h5::Hid f(H5Fopen(p.c_str(), H5F_ACC_RDWR, H5P_DEFAULT), H5Fclose);
        h5::Hid field = h5::open_group(f, "CHA/temperature");
        std::vector<std::string> steps = h5::group_links(field);
        ASSERT_EQ(steps.size(), 1u);
        // A second step, with distinguishable values and its own PDT.
        char key[64];
        std::snprintf(key, sizeof(key), "%020lld%020lld", 2LL, -1LL);
        h5::Hid ts2 = h5::create_group(field, key);
        h5::write_attr_int(ts2, "NDT", 2);
        h5::write_attr_int(ts2, "NOR", -1);
        {
            h5::Hid space(H5Screate(H5S_SCALAR), H5Sclose);
            h5::Hid a(H5Acreate2(ts2, "PDT", H5T_IEEE_F64LE, space, H5P_DEFAULT, H5P_DEFAULT),
                      H5Aclose);
            double v = 2.5;
            H5Awrite(a, H5T_NATIVE_DOUBLE, &v);
        }
        h5::write_attr_int(ts2, "RDT", -1);
        h5::write_attr_int(ts2, "ROR", -1);
        h5::Hid supp = h5::create_group(ts2, "NOE");
        h5::write_attr_string(supp, "GAU", "");
        h5::write_attr_string(supp, "PFL", "MED_NO_PROFILE_INTERNAL");
        h5::Hid prof = h5::create_group(supp, "MED_NO_PROFILE_INTERNAL");
        const std::size_t np = mt::tri_mesh().NumPoints();
        h5::write_attr_int(prof, "NBR", static_cast<std::int64_t>(np));
        h5::write_attr_int(prof, "NGA", 1);
        h5::write_attr_string(prof, "GAU", "");
        meshioplusplus::NDArray vals(meshioplusplus::DType::Float64, {np});
        for (std::size_t i = 0; i < np; ++i)
            vals.As<double>()[i] = 100.0 + static_cast<double>(i);
        h5::write_dataset(prof, "CO", vals);
    }

    // Strict, default step: still a decline (the Python shim keeps falling back).
    meshioplusplus::MedInfo strict_info;
    EXPECT_THROW(meshioplusplus::read_med(p, strict_info), meshioplusplus::ReadError);

    // Explicit mTimeStep = 1 (ResolveTimeStep is 0-based: 0 = first) picks the
    // SECOND step, with no mLenient needed.
    meshioplusplus::ReadOptions second;
    second.mTimeStep = 1;
    meshioplusplus::MedInfo info2;
    meshioplusplus::Mesh out2 = meshioplusplus::read_med(p, info2, second);
    ASSERT_TRUE(out2.HasPointData("temperature"));
    EXPECT_DOUBLE_EQ(read_double(out2.PointData("temperature"), 0), 100.0);
    // Every step's time is reported so a caller can choose before asking.
    ASSERT_EQ(info2.mFieldTimeValues.count("temperature"), 1u);
    ASSERT_EQ(info2.mFieldTimeValues["temperature"].size(), 2u);
    EXPECT_DOUBLE_EQ(info2.mFieldTimeValues["temperature"][1], 2.5);

    // -1 counts from the end, which here is the same second step.
    meshioplusplus::ReadOptions last;
    last.mTimeStep = -1;
    meshioplusplus::MedInfo info_last;
    meshioplusplus::Mesh out_last = meshioplusplus::read_med(p, info_last, last);
    EXPECT_DOUBLE_EQ(read_double(out_last.PointData("temperature"), 0), 100.0);

    // Lenient with the default step takes the first, warning rather than
    // throwing.
    meshioplusplus::MedInfo info1;
    meshioplusplus::Mesh out1 = meshioplusplus::read_med(p, info1, med_lenient());
    ASSERT_TRUE(out1.HasPointData("temperature"));
    EXPECT_DOUBLE_EQ(read_double(out1.PointData("temperature"), 0), 0.0);

    // An out-of-range step is a named error, never a clamp.
    meshioplusplus::ReadOptions too_far;
    too_far.mTimeStep = 99;
    meshioplusplus::MedInfo bad;
    EXPECT_THROW(meshioplusplus::read_med(p, bad, too_far), meshioplusplus::ReadError);

    std::error_code ec;
    std::filesystem::remove(p, ec);
}

TEST(Med, MetadataReportsBothStepsWithoutAFullRead) {
    // roadmap §1 tier B1: read_med_metadata is a native path (never a
    // metadata_from_mesh fallback over a full read), and -- unlike read_med
    // itself -- never throws on a multi-step field: a metadata summary
    // reporting a strict decline on the very thing it exists to report would
    // defeat its purpose.
    std::string p = med_field_fixture();
    {
        h5::SilenceErrors silence;
        h5::Hid f(H5Fopen(p.c_str(), H5F_ACC_RDWR, H5P_DEFAULT), H5Fclose);
        h5::Hid field = h5::open_group(f, "CHA/temperature");
        char key[64];
        std::snprintf(key, sizeof(key), "%020lld%020lld", 2LL, -1LL);
        h5::Hid ts2 = h5::create_group(field, key);
        h5::write_attr_int(ts2, "NDT", 2);
        h5::write_attr_int(ts2, "NOR", -1);
        {
            h5::Hid space(H5Screate(H5S_SCALAR), H5Sclose);
            h5::Hid a(H5Acreate2(ts2, "PDT", H5T_IEEE_F64LE, space, H5P_DEFAULT, H5P_DEFAULT),
                      H5Aclose);
            double v = 2.5;
            H5Awrite(a, H5T_NATIVE_DOUBLE, &v);
        }
        h5::write_attr_int(ts2, "RDT", -1);
        h5::write_attr_int(ts2, "ROR", -1);
        h5::Hid supp = h5::create_group(ts2, "NOE");
        h5::write_attr_string(supp, "GAU", "");
        h5::write_attr_string(supp, "PFL", "MED_NO_PROFILE_INTERNAL");
        h5::Hid prof = h5::create_group(supp, "MED_NO_PROFILE_INTERNAL");
        const std::size_t np = mt::tri_mesh().NumPoints();
        h5::write_attr_int(prof, "NBR", static_cast<std::int64_t>(np));
        h5::write_attr_int(prof, "NGA", 1);
        h5::write_attr_string(prof, "GAU", "");
        meshioplusplus::NDArray vals(meshioplusplus::DType::Float64, {np});
        for (std::size_t i = 0; i < np; ++i)
            vals.As<double>()[i] = 100.0 + static_cast<double>(i);
        h5::write_dataset(prof, "CO", vals);
    }

    meshioplusplus::ReadOptions opts;
    meshioplusplus::MeshMetadata meta = meshioplusplus::read_med_metadata(p, opts);
    EXPECT_FALSE(meta.mFellBackToFullRead);
    EXPECT_EQ(meta.mFormat, "med");
    ASSERT_EQ(meta.mTimeValues.size(), 2u);
    EXPECT_DOUBLE_EQ(meta.mTimeValues[0], 0.0);
    EXPECT_DOUBLE_EQ(meta.mTimeValues[1], 2.5);
    EXPECT_EQ(meta.mNumPoints, mt::tri_mesh().NumPoints());
    ASSERT_FALSE(meta.mCellBlocks.empty());
    EXPECT_TRUE(std::find(meta.mPointDataNames.begin(), meta.mPointDataNames.end(),
                          "temperature") != meta.mPointDataNames.end());

    // The registry-derived sequence layer sees the same two steps, and
    // seq_format_may_have_steps() is what lets it ask without a full read.
    EXPECT_TRUE(meshioplusplus::seq_format_may_have_steps("med"));
    EXPECT_EQ(meshioplusplus::sequence_num_steps(p, "med"), 2u);

    std::error_code ec;
    std::filesystem::remove(p, ec);
}

TEST(Med, PartialCellTagsBecomeFamilyZero) {
    // A block the file left FAM off of belongs to no family, and MED spells
    // that as id 0 -- so the reader reports zeros instead of throwing
    // ("partial cell tags handled by Python fallback"), which used to make an
    // ordinary Salome file unreadable wherever there is no Python.
    std::string p = mt::temp_path(".med");
    meshioplusplus::Mesh m;
    m.AssignPoints(
        mt::points_from({{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}, {2, 0, 0}, {2, 1, 0}}));
    m.AddCellBlock("triangle", mt::conn_from({{0, 1, 2}}));
    m.AddCellBlock("quad", mt::conn_from({{1, 4, 5, 2}}));
    std::vector<meshioplusplus::NDArray> tags;
    for (std::size_t b = 0; b < m.NumCellBlocks(); ++b) {
        meshioplusplus::NDArray t(meshioplusplus::DType::Int64, {m.Cells(b).NumCells()});
        for (std::size_t c = 0; c < m.Cells(b).NumCells(); ++c)
            t.As<std::int64_t>()[c] = -1;
        tags.push_back(std::move(t));
    }
    m.AddCellData("cell_tags", std::move(tags));
    meshioplusplus::MedInfo win;
    win.mCellTags[-1] = {"grp"};
    win.mCellTagGroups[-1] = "FAM_-1_grp";
    meshioplusplus::write_med(p, m, win);

    // Delete one block's FAM so the file carries it on only one of two.
    {
        h5::SilenceErrors silence;
        h5::Hid f(H5Fopen(p.c_str(), H5F_ACC_RDWR, H5P_DEFAULT), H5Fclose);
        h5::Hid mai =
            h5::open_group(f, "ENS_MAA/mesh/-0000000000000000001-0000000000000000001/MAI");
        h5::Hid qu4 = h5::open_group(mai, "QU4");
        H5Ldelete(qu4, "FAM", H5P_DEFAULT);
    }

    meshioplusplus::MedInfo info;
    meshioplusplus::Mesh out = meshioplusplus::read_med(p, info);  // strict: must NOT throw
    ASSERT_TRUE(out.HasCellData("cell_tags"));
    // One array per block, always -- the invariant the old short-list Python
    // behaviour violated.
    ASSERT_EQ(out.CellDataNumBlocks("cell_tags"), out.NumCellBlocks());
    for (std::size_t b = 0; b < out.NumCellBlocks(); ++b) {
        const auto cb = out.Cells(b);
        const meshioplusplus::NDArray& t = out.CellData("cell_tags", b);
        ASSERT_EQ(t.Size(), cb.NumCells()) << cb.Type();
        const std::int64_t expect = cb.Type() == "quad" ? 0 : -1;
        for (std::size_t c = 0; c < t.Size(); ++c)
            EXPECT_EQ(meshioplusplus::detail::read_int(t, c), expect) << cb.Type();
    }

    std::error_code ec;
    std::filesystem::remove(p, ec);
}

TEST(Med, Regions) {
    // Point and Cell regions attach on read (med_attach_point_regions/
    // med_attach_cell_regions) and, when the mesh carries no native
    // point_tags/cell_tags, synthesize families on write
    // (med_point_regions_to_tags/med_cell_regions_to_tags).
    std::string p = mt::temp_path(".med");
    meshioplusplus::Mesh m = mt::tet_mesh();  // 2 tetra, 5 points

    meshioplusplus::NDArray pts(meshioplusplus::DType::Int64, {2});
    pts.As<std::int64_t>()[0] = 0;
    pts.As<std::int64_t>()[1] = 3;
    m.AddRegion(
        meshioplusplus::Region("clamped", meshioplusplus::RegionKind::Point, std::move(pts)));

    meshioplusplus::NDArray cells(meshioplusplus::DType::Int64, {1});
    cells.As<std::int64_t>()[0] = 0;
    m.AddRegion(
        meshioplusplus::Region("solid", meshioplusplus::RegionKind::Cell, std::move(cells)));

    meshioplusplus::write_med(p, m, meshioplusplus::MedInfo{});
    meshioplusplus::MedInfo info;
    meshioplusplus::Mesh out = meshioplusplus::read_med(p, info);

    ASSERT_TRUE(out.HasRegion("clamped", meshioplusplus::RegionKind::Point));
    const meshioplusplus::Region& rp =
        out.Region(out.FindRegion("clamped", meshioplusplus::RegionKind::Point));
    ASSERT_EQ(rp.NumEntries(), 2u);
    EXPECT_EQ(rp.Entries()[0], 0);
    EXPECT_EQ(rp.Entries()[1], 3);

    ASSERT_TRUE(out.HasRegion("solid", meshioplusplus::RegionKind::Cell));
    const meshioplusplus::Region& rc =
        out.Region(out.FindRegion("solid", meshioplusplus::RegionKind::Cell));
    ASSERT_EQ(rc.NumEntries(), 1u);
    EXPECT_EQ(rc.Entries()[0], 0);

    std::error_code ec;
    std::filesystem::remove(p, ec);
}

TEST(Med, RegionsSideDroppedWithWarning) {
    // A Side region has no MED equivalent; it must be dropped without
    // preventing Point/Cell regions in the same mesh from being written.
    std::string p = mt::temp_path(".med");
    meshioplusplus::Mesh m = mt::tet_mesh();

    meshioplusplus::NDArray cells(meshioplusplus::DType::Int64, {2});
    cells.As<std::int64_t>()[0] = 0;
    cells.As<std::int64_t>()[1] = 1;
    m.AddRegion(
        meshioplusplus::Region("solid", meshioplusplus::RegionKind::Cell, std::move(cells)));

    meshioplusplus::NDArray sides(meshioplusplus::DType::Int64, {1, 2});
    sides.As<std::int64_t>()[0] = 0;
    sides.As<std::int64_t>()[1] = 1;
    m.AddRegion(meshioplusplus::Region("wall", meshioplusplus::RegionKind::Side, std::move(sides)));

    meshioplusplus::write_med(p, m, meshioplusplus::MedInfo{});
    meshioplusplus::MedInfo info;
    meshioplusplus::Mesh out = meshioplusplus::read_med(p, info);

    EXPECT_TRUE(out.HasRegion("solid", meshioplusplus::RegionKind::Cell));
    EXPECT_FALSE(out.HasRegion("wall", meshioplusplus::RegionKind::Side));
    EXPECT_EQ(out.NumRegions(), 1u);

    std::error_code ec;
    std::filesystem::remove(p, ec);
}

TEST(Med, RegionsPrecedenceNativeTagsWin) {
    // A mesh that already carries point_tags/cell_tags (the MED-read shape)
    // must write exactly that, ignoring any Region -- native data wins.
    std::string p = mt::temp_path(".med");
    meshioplusplus::Mesh m = mt::tri_mesh();
    const std::size_t ntri = m.Cells(0).NumCells();
    meshioplusplus::NDArray tag(meshioplusplus::DType::Int64, {ntri});
    for (std::size_t i = 0; i < ntri; ++i)
        tag.As<std::int64_t>()[i] = -1;
    m.AddCellData("cell_tags", {std::move(tag)});

    meshioplusplus::NDArray region_cells(meshioplusplus::DType::Int64, {1});
    region_cells.As<std::int64_t>()[0] = 0;
    m.AddRegion(meshioplusplus::Region("should_be_ignored", meshioplusplus::RegionKind::Cell,
                                       std::move(region_cells)));

    meshioplusplus::MedInfo win;
    win.mCellTags[-1] = {"native"};
    win.mCellTagGroups[-1] = "FAM_-1_native";
    meshioplusplus::write_med(p, m, win);

    meshioplusplus::MedInfo info;
    meshioplusplus::Mesh out = meshioplusplus::read_med(p, info);
    EXPECT_TRUE(out.HasRegion("native", meshioplusplus::RegionKind::Cell));
    EXPECT_FALSE(out.HasRegion("should_be_ignored", meshioplusplus::RegionKind::Cell));

    std::error_code ec;
    std::filesystem::remove(p, ec);
}

TEST(Med, GmshPhysicalGroupsBecomeFamilies) {
    // Writing a mesh through the C++ core used to throw unconditionally on
    // any `gmsh:physical` cell_data ("handled by Python fallback") -- it must
    // now synthesize families exactly as `_ensure_med_families` does in the
    // Python reference: named via `field_data` when available, else
    // "group_<id>", with id 0 meaning "no group".
    std::string p = mt::temp_path(".med");
    meshioplusplus::Mesh m;
    m.AssignPoints(
        mt::points_from({{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}, {2, 0, 0}, {2, 1, 0}}));
    m.AddCellBlock("quad", mt::conn_from({{0, 1, 2, 3}, {1, 4, 5, 2}}));

    // Cell 0 tagged 7 (named "surf" via field_data), cell 1 tagged 0 (no group).
    meshioplusplus::NDArray phys(meshioplusplus::DType::Int64, {2});
    phys.As<std::int64_t>()[0] = 7;
    phys.As<std::int64_t>()[1] = 0;
    m.AddCellData("gmsh:physical", {std::move(phys)});
    meshioplusplus::NDArray tag_dim(meshioplusplus::DType::Int64, {2});
    tag_dim.As<std::int64_t>()[0] = 7;
    tag_dim.As<std::int64_t>()[1] = 2;
    m.AddFieldData("surf", std::move(tag_dim));

    meshioplusplus::write_med(p, m, meshioplusplus::MedInfo{});
    meshioplusplus::MedInfo info;
    meshioplusplus::Mesh out = meshioplusplus::read_med(p, info);

    ASSERT_TRUE(out.HasRegion("surf", meshioplusplus::RegionKind::Cell));
    const meshioplusplus::Region& r =
        out.Region(out.FindRegion("surf", meshioplusplus::RegionKind::Cell));
    ASSERT_EQ(r.NumEntries(), 1u);
    EXPECT_EQ(r.Entries()[0], 0);
    // Cell 1 (tag 0) must not have earned a group.
    EXPECT_FALSE(out.HasRegion("group_0", meshioplusplus::RegionKind::Cell));

    std::error_code ec;
    std::filesystem::remove(p, ec);
}

TEST(Med, GmshPhysicalUnnamedIdBecomesGroupId) {
    std::string p = mt::temp_path(".med");
    meshioplusplus::Mesh m = mt::tri_mesh();  // 2 triangles
    const std::size_t ntri = m.Cells(0).NumCells();
    meshioplusplus::NDArray phys(meshioplusplus::DType::Int64, {ntri});
    for (std::size_t i = 0; i < ntri; ++i)
        phys.As<std::int64_t>()[i] = 42;  // no field_data name for id 42
    m.AddCellData("gmsh:physical", {std::move(phys)});

    meshioplusplus::write_med(p, m, meshioplusplus::MedInfo{});
    meshioplusplus::MedInfo info;
    meshioplusplus::Mesh out = meshioplusplus::read_med(p, info);

    ASSERT_TRUE(out.HasRegion("group_42", meshioplusplus::RegionKind::Cell));
    const meshioplusplus::Region& r =
        out.Region(out.FindRegion("group_42", meshioplusplus::RegionKind::Cell));
    EXPECT_EQ(r.NumEntries(), ntri);

    std::error_code ec;
    std::filesystem::remove(p, ec);
}

TEST(Med, GmshPhysicalSkipsIdAlreadyANamedCellRegion) {
    // Mirrors `_ensure_med_families`' "already captured as a named cell_set"
    // rule: a physical id resolving (via field_data) to a name that is
    // *already* a Cell region name is not also added via the raw numeric
    // path, even for a cell the existing region does not itself cover.
    std::string p = mt::temp_path(".med");
    meshioplusplus::Mesh m;
    m.AssignPoints(
        mt::points_from({{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}, {2, 0, 0}, {2, 1, 0}}));
    m.AddCellBlock("quad", mt::conn_from({{0, 1, 2, 3}, {1, 4, 5, 2}}));

    // "surf" already exists as a Cell region, covering only cell 1.
    meshioplusplus::NDArray region_cells(meshioplusplus::DType::Int64, {1});
    region_cells.As<std::int64_t>()[0] = 1;
    m.AddRegion(
        meshioplusplus::Region("surf", meshioplusplus::RegionKind::Cell, std::move(region_cells)));

    // Cell 0 is tagged 7, and field_data maps 7 -> "surf" too.
    meshioplusplus::NDArray phys(meshioplusplus::DType::Int64, {2});
    phys.As<std::int64_t>()[0] = 7;
    phys.As<std::int64_t>()[1] = 0;
    m.AddCellData("gmsh:physical", {std::move(phys)});
    meshioplusplus::NDArray tag_dim(meshioplusplus::DType::Int64, {2});
    tag_dim.As<std::int64_t>()[0] = 7;
    tag_dim.As<std::int64_t>()[1] = 2;
    m.AddFieldData("surf", std::move(tag_dim));

    meshioplusplus::write_med(p, m, meshioplusplus::MedInfo{});
    meshioplusplus::MedInfo info;
    meshioplusplus::Mesh out = meshioplusplus::read_med(p, info);

    ASSERT_TRUE(out.HasRegion("surf", meshioplusplus::RegionKind::Cell));
    const meshioplusplus::Region& r =
        out.Region(out.FindRegion("surf", meshioplusplus::RegionKind::Cell));
    // Cell 0 must NOT have been added -- only the original member (cell 1).
    ASSERT_EQ(r.NumEntries(), 1u);
    EXPECT_EQ(r.Entries()[0], 1);

    std::error_code ec;
    std::filesystem::remove(p, ec);
}

TEST(Med, SameTypeBlocksAreConsolidated) {
    // MSH 4.1's canonical structure is one cell block per entity -- two
    // `triangle` blocks must consolidate into ONE `TR3` MED section rather
    // than throwing (the pre-v9.8.0 "MED files cannot have two sections of
    // the same cell type" rejection).
    std::string p = mt::temp_path(".med");
    meshioplusplus::Mesh m = mt::tri_quad_mesh();  // triangle(2), quad(1), triangle(1)

    meshioplusplus::write_med(p, m, meshioplusplus::MedInfo{});

    {
        h5::SilenceErrors silence;
        h5::Hid f(H5Fopen(p.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT), H5Fclose);
        h5::Hid mai =
            h5::open_group(f, "ENS_MAA/mesh/-0000000000000000001-0000000000000000001/MAI");
        std::vector<std::string> sections = h5::group_links(mai);
        std::sort(sections.begin(), sections.end());
        EXPECT_EQ(sections, (std::vector<std::string>{"QU4", "TR3"}));
    }

    meshioplusplus::MedInfo info;
    meshioplusplus::Mesh out = meshioplusplus::read_med(p, info);
    ASSERT_EQ(out.NumCellBlocks(), 2u);
    std::size_t n_tri = 0, n_quad = 0;
    for (std::size_t b = 0; b < out.NumCellBlocks(); ++b) {
        if (out.Cells(b).Type() == "triangle")
            n_tri = out.Cells(b).NumCells();
        if (out.Cells(b).Type() == "quad")
            n_quad = out.Cells(b).NumCells();
    }
    EXPECT_EQ(n_tri, 3u);
    EXPECT_EQ(n_quad, 1u);

    std::error_code ec;
    std::filesystem::remove(p, ec);
}

TEST(Med, VectorFieldRoundTrip) {
    // A genuine (n, 3) point field and an (n, 6) cell field. Before v9.9.0 a
    // caller that lost its component count (notably the WASM boundary) handed
    // in a flattened (3n,) array, which wrote NCO=1/NBR=3n and produced a file
    // this reader rejects -- see Med.MisShapedFieldIsRejectedOnWrite.
    std::string p = mt::temp_path(".med");
    meshioplusplus::Mesh m = mt::tri_mesh();
    const std::size_t np = m.NumPoints();
    const std::size_t nc = m.Cells(0).NumCells();

    meshioplusplus::NDArray vel(meshioplusplus::DType::Float64, {np, 3});
    for (std::size_t i = 0; i < np * 3; ++i)
        vel.As<double>()[i] = static_cast<double>(i) + 0.25;
    m.AddPointData("velocity", std::move(vel));

    meshioplusplus::NDArray stress(meshioplusplus::DType::Float64, {nc, 6});
    for (std::size_t i = 0; i < nc * 6; ++i)
        stress.As<double>()[i] = 100.0 + static_cast<double>(i);
    m.AddCellData("stress", {std::move(stress)});

    meshioplusplus::write_med(p, m, meshioplusplus::MedInfo{});
    meshioplusplus::MedInfo info;
    meshioplusplus::Mesh out = meshioplusplus::read_med(p, info);

    ASSERT_TRUE(out.HasPointData("velocity"));
    const meshioplusplus::NDArray& v = out.PointData("velocity");
    ASSERT_EQ(v.Shape().size(), 2u);
    EXPECT_EQ(v.Shape()[0], np);
    EXPECT_EQ(v.Shape()[1], 3u);
    for (std::size_t i = 0; i < np * 3; ++i)
        EXPECT_DOUBLE_EQ(read_double(v, i), static_cast<double>(i) + 0.25);

    ASSERT_TRUE(out.HasCellData("stress"));
    const meshioplusplus::NDArray& s = out.CellData("stress", 0);
    ASSERT_EQ(s.Shape().size(), 2u);
    EXPECT_EQ(s.Shape()[0], nc);
    EXPECT_EQ(s.Shape()[1], 6u);
    for (std::size_t i = 0; i < nc * 6; ++i)
        EXPECT_DOUBLE_EQ(read_double(s, i), 100.0 + static_cast<double>(i));

    std::error_code ec;
    std::filesystem::remove(p, ec);
}

TEST(Med, MisShapedFieldIsRejectedOnWrite) {
    // The write-side guard added in v9.9.0. A field's row count IS its entity
    // count; without this the writer emitted NBR=3n against n points and the
    // failure only surfaced on the way back in, from a different function.
    std::string p = mt::temp_path(".med");
    meshioplusplus::Mesh m = mt::tri_mesh();
    meshioplusplus::NDArray flat(meshioplusplus::DType::Float64, {m.NumPoints() * 3});
    for (std::size_t i = 0; i < flat.Size(); ++i)
        flat.As<double>()[i] = static_cast<double>(i);
    m.AddPointData("velocity", std::move(flat));

    EXPECT_THROW(meshioplusplus::write_med(p, m, meshioplusplus::MedInfo{}),
                 meshioplusplus::WriteError);

    std::error_code ec;
    std::filesystem::remove(p, ec);
}

TEST(Med, VectorFieldWritesOneNomSlotPerComponent) {
    // MED's NOM is 16 characters PER COMPONENT. A k>1 field with no names of
    // its own gets MED's default `V1..Vk` spelling; a scalar keeps the single
    // blank 16-char slot it always had.
    std::string p = mt::temp_path(".med");
    meshioplusplus::Mesh m = mt::tri_mesh();
    meshioplusplus::NDArray vel(meshioplusplus::DType::Float64, {m.NumPoints(), 3});
    for (std::size_t i = 0; i < vel.Size(); ++i)
        vel.As<double>()[i] = static_cast<double>(i);
    m.AddPointData("velocity", std::move(vel));
    meshioplusplus::NDArray temp(meshioplusplus::DType::Float64, {m.NumPoints()});
    for (std::size_t i = 0; i < temp.Size(); ++i)
        temp.As<double>()[i] = static_cast<double>(i);
    m.AddPointData("temperature", std::move(temp));

    meshioplusplus::write_med(p, m, meshioplusplus::MedInfo{});
    {
        h5::SilenceErrors silence;
        h5::Hid f(H5Fopen(p.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT), H5Fclose);
        h5::Hid vfield = h5::open_group(f, "CHA/velocity");
        // read_attr_string trims trailing blanks, so compare on the tail name.
        const std::string nom = h5::read_attr_string(vfield, "NOM");
        EXPECT_EQ(nom.substr(0, 2), "V1");
        EXPECT_NE(nom.find("V2"), std::string::npos);
        EXPECT_NE(nom.find("V3"), std::string::npos);
        h5::Hid sfield = h5::open_group(f, "CHA/temperature");
        EXPECT_TRUE(h5::read_attr_string(sfield, "NOM").empty());  // one blank slot
    }

    std::error_code ec;
    std::filesystem::remove(p, ec);
}

TEST(Med, GlobalNumbers) {
    std::string p = mt::temp_path(".med");
    meshioplusplus::Mesh m = mt::tri_mesh();

    meshioplusplus::NDArray point_num(meshioplusplus::DType::Int32, {m.NumPoints()});
    for (std::size_t i = 0; i < m.NumPoints(); ++i)
        point_num.As<std::int32_t>()[i] = static_cast<std::int32_t>(10 + i);
    m.AddPointData("med:num", std::move(point_num));

    const std::size_t ntri = m.Cells(0).NumCells();
    meshioplusplus::NDArray cell_num(meshioplusplus::DType::Int32, {ntri});
    for (std::size_t i = 0; i < ntri; ++i)
        cell_num.As<std::int32_t>()[i] = static_cast<std::int32_t>(100 + i);
    m.AddCellData("med:num", {std::move(cell_num)});

    meshioplusplus::write_med(p, m, meshioplusplus::MedInfo{});
    meshioplusplus::MedInfo info;
    meshioplusplus::Mesh out = meshioplusplus::read_med(p, info);

    ASSERT_TRUE(out.HasPointData("med:num"));
    const meshioplusplus::NDArray& pn = out.PointData("med:num");
    ASSERT_EQ(pn.Size(), m.NumPoints());
    for (std::size_t i = 0; i < m.NumPoints(); ++i)
        EXPECT_EQ(meshioplusplus::detail::read_int(pn, i), 10 + static_cast<std::int64_t>(i));

    ASSERT_TRUE(out.HasCellData("med:num"));
    const meshioplusplus::NDArray& cn = out.CellData("med:num", 0);
    ASSERT_EQ(cn.Size(), ntri);
    for (std::size_t i = 0; i < ntri; ++i)
        EXPECT_EQ(meshioplusplus::detail::read_int(cn, i), 100 + static_cast<std::int64_t>(i));

    // med:num must not have leaked into CHA as an ordinary field.
    h5::Hid f(H5Fopen(p.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT), H5Fclose);
    EXPECT_FALSE(h5::exists(f, "CHA"));

    std::error_code ec;
    std::filesystem::remove(p, ec);
}

TEST(Med, NoGlobalNumbersWritesNoNumDataset) {
    std::string p = mt::temp_path(".med");
    meshioplusplus::write_med(p, mt::tri_mesh(), meshioplusplus::MedInfo{});

    h5::SilenceErrors silence;
    h5::Hid f(H5Fopen(p.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT), H5Fclose);
    h5::Hid noe = h5::open_group(f, "ENS_MAA/mesh/-0000000000000000001-0000000000000000001/NOE");
    EXPECT_FALSE(h5::exists(noe, "NUM"));

    std::error_code ec;
    std::filesystem::remove(p, ec);
}

TEST(Med, NewerVersionRejected) {
    // A file whose INFOS_GENERALES declares a MED major version newer than
    // 4 must be rejected with a named diagnosis rather than an obscure
    // structural error further down.
    std::string p = mt::temp_path(".med");
    meshioplusplus::write_med(p, mt::tri_mesh(), meshioplusplus::MedInfo{});

    {
        h5::SilenceErrors silence;
        h5::Hid f(H5Fopen(p.c_str(), H5F_ACC_RDWR, H5P_DEFAULT), H5Fclose);
        h5::Hid infos = h5::open_group(f, "INFOS_GENERALES");
        h5::Hid a(H5Aopen(infos, "MAJ", H5P_DEFAULT), H5Aclose);
        std::int64_t five = 5;
        H5Awrite(a, H5T_NATIVE_INT64, &five);
    }

    meshioplusplus::MedInfo info;
    try {
        meshioplusplus::read_med(p, info);
        FAIL() << "expected a ReadError";
    } catch (const meshioplusplus::ReadError& e) {
        EXPECT_NE(std::string(e.what()).find("newer than the MED 4.1"), std::string::npos);
    }

    std::error_code ec;
    std::filesystem::remove(p, ec);
}

TEST(Med, OlderVersionStillReads) {
    // Only a *newer* major version is rejected -- MED 3.x files (like the
    // Python test suite's cylinder.med fixture) must keep reading.
    std::string p = mt::temp_path(".med");
    meshioplusplus::write_med(p, mt::tri_mesh(), meshioplusplus::MedInfo{});

    {
        h5::SilenceErrors silence;
        h5::Hid f(H5Fopen(p.c_str(), H5F_ACC_RDWR, H5P_DEFAULT), H5Fclose);
        h5::Hid infos = h5::open_group(f, "INFOS_GENERALES");
        h5::Hid a(H5Aopen(infos, "MAJ", H5P_DEFAULT), H5Aclose);
        std::int64_t three = 3;
        H5Awrite(a, H5T_NATIVE_INT64, &three);
    }

    meshioplusplus::MedInfo info;
    meshioplusplus::Mesh out = meshioplusplus::read_med(p, info);
    EXPECT_EQ(out.NumPoints(), mt::tri_mesh().NumPoints());

    std::error_code ec;
    std::filesystem::remove(p, ec);
}

TEST(Med, ReadRejectsNonHdf5) {
    // A file that is not HDF5 must surface as a ReadError (the shared hdf5_util
    // open helper), not an uncaught HDF5 abort.
    std::string p = mt::temp_path(".med");
    {
        std::ofstream f(p);
        f << "not an HDF5 file\n";
    }
    meshioplusplus::MedInfo info;
    EXPECT_THROW(meshioplusplus::read_med(p, info), meshioplusplus::ReadError);
    std::error_code ec;
    std::filesystem::remove(p, ec);
}

TEST(Med, IsAnOptionsAwareReader) {
    // Registering MED in registry_readers_ex() is what lets ANY flat binding
    // pass `lenient`/`time_step` at all; before it this was false and there was
    // nowhere for either option to go -- which, with no Python fallback in a
    // WASM/C-API/Fortran build, meant a real Salome/Code_Aster file was simply
    // unreadable there. Exodus's twin assertion is in test_netcdf_formats.cpp.
    EXPECT_TRUE(meshioplusplus::registry_reader_supports_options("med"));
}

TEST(Med, PolyhedronPoeRoundTrip) {
    // MED_POLYHEDRON (POE) needs THREE 1-based arrays where a polygon needs
    // two: NOD, INN (face -> NOD) and IND (cell -> face). Before v9.19.0
    // neither the C++ nor the Python path had a POE entry at all -- contrary to
    // what doc/formats/med.md claimed, which said polyhedra were "Python-only".
    std::string p = mt::temp_path("_poe.med");
    meshioplusplus::Mesh m;
    m.AssignPoints(mt::points_from(
        {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}, {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}}));
    m.AddPolyhedronBlock(
        "polyhedron8",
        {{{0, 3, 2, 1}, {4, 5, 6, 7}, {0, 1, 5, 4}, {2, 3, 7, 6}, {0, 4, 7, 3}, {1, 2, 6, 5}}});

    meshioplusplus::write_med(p, m, meshioplusplus::MedInfo{});
    meshioplusplus::MedInfo info;
    meshioplusplus::Mesh out = meshioplusplus::read_med(p, info);
    ASSERT_EQ(out.NumCellBlocks(), 1u);
    const auto cb = out.Cells(0);
    EXPECT_TRUE(cb.IsPolyhedron());
    EXPECT_EQ(cb.Type(), "polyhedron8");
    ASSERT_EQ(cb.NumCells(), 1u);
    EXPECT_EQ(cb.NumFaces(0), 6u);
    // Geometry, not just arity: six faces of the right size prove nothing
    // about whether the node ids landed where they belong.
    EXPECT_NEAR(meshioplusplus::compute_stats(out).mUnsignedVolume, 1.0, 1e-12);
    std::error_code ec;
    std::filesystem::remove(p, ec);
}

TEST(Med, MixedPolyhedronNodeCountsShareOnePoeSection) {
    // MED holds ONE section per type inside a MAI group, so polyhedron4 and
    // polyhedron5 must consolidate into the SAME POE. Grouping on the exact
    // meshio type string would try to create POE twice and fail at group
    // creation -- which is why the writer canonicalises every polyhedron<N>.
    std::string p = mt::temp_path("_poe_mixed.med");
    meshioplusplus::Mesh m;
    m.AssignPoints(mt::points_from({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {1, 1, 1}}));
    m.AddPolyhedronBlock("polyhedron4", {{{0, 2, 1}, {0, 1, 3}, {1, 2, 3}, {2, 0, 3}}});
    m.AddPolyhedronBlock("polyhedron5", {{{1, 2, 3}, {1, 3, 4}, {2, 1, 4}, {3, 2, 4}}});

    meshioplusplus::write_med(p, m, meshioplusplus::MedInfo{});
    meshioplusplus::MedInfo info;
    meshioplusplus::Mesh out = meshioplusplus::read_med(p, info);
    std::size_t total = 0;
    for (const auto cb : out.CellRange()) {
        EXPECT_TRUE(cb.IsPolyhedron());
        total += cb.NumCells();
    }
    EXPECT_EQ(total, 2u);
    std::error_code ec;
    std::filesystem::remove(p, ec);
}

// ---- h5:: schema helpers (fixed-length strings, integer-array attributes, partial
// and appendable datasets, creation-ordered groups, soft links) ----

namespace {

// Removes the file on scope exit so an assertion failure does not leak it.
struct H5utilTempFile {
    std::string mPath;
    explicit H5utilTempFile(const std::string& rSuffix) : mPath(mt::temp_path(rSuffix)) {}
    ~H5utilTempFile() {
        std::error_code ec;
        std::filesystem::remove(mPath, ec);
    }
};

meshioplusplus::NDArray h5util_i64(std::vector<std::size_t> shape,
                                   const std::vector<std::int64_t>& v) {
    meshioplusplus::NDArray a(meshioplusplus::DType::Int64, std::move(shape));
    std::copy(v.begin(), v.end(), a.template As<std::int64_t>());
    return a;
}

}  // namespace

TEST(H5Util, FixedLengthStringAttrIsFixedAsciiAndReadsBack) {
    H5utilTempFile f(".h5");
    {
        h5::Hid file = h5::create_file(f.mPath);
        h5::Hid g = h5::create_group(file, "VTKHDF");
        h5::write_attr_string_fixed(g, "Type", "UnstructuredGrid");
        h5::write_attr_string(g, "Var", "UnstructuredGrid");
    }
    h5::Hid file = h5::open_file_read(f.mPath);
    h5::Hid g = h5::open_group(file, "VTKHDF");
    EXPECT_EQ(h5::read_attr_string(g, "Type"), "UnstructuredGrid");

    // The point of the helper: the on-disk type is fixed-length ASCII, not h5py's
    // variable-length UTF-8. A round trip through read_attr_string cannot tell.
    h5::Hid a(H5Aopen(g, "Type", H5P_DEFAULT), H5Aclose);
    h5::Hid t(H5Aget_type(a), H5Tclose);
    EXPECT_EQ(H5Tis_variable_str(t), 0);
    EXPECT_EQ(H5Tget_cset(t), H5T_CSET_ASCII);
    EXPECT_EQ(H5Tget_size(t), std::string("UnstructuredGrid").size());
    h5::Hid av(H5Aopen(g, "Var", H5P_DEFAULT), H5Aclose);
    h5::Hid tv(H5Aget_type(av), H5Tclose);
    EXPECT_GT(H5Tis_variable_str(tv), 0);  // the existing helper is still variable-length
}

TEST(H5Util, FixedLengthStringAttrRejectsEmptyAndNonAscii) {
    H5utilTempFile f(".h5");
    h5::Hid file = h5::create_file(f.mPath);
    h5::SilenceErrors silence;
    EXPECT_THROW(h5::write_attr_string_fixed(file, "Empty", ""), meshioplusplus::WriteError);
    EXPECT_THROW(h5::write_attr_string_fixed(file, "Utf8", "caf\xC3\xA9"),
                 meshioplusplus::WriteError);
}

TEST(H5Util, IntArrayAttrRoundTripsAndReadsScalarsToo) {
    H5utilTempFile f(".h5");
    {
        h5::Hid file = h5::create_file(f.mPath);
        h5::write_attr_int_array(file, "Version", {2, 5});
        h5::write_attr_int(file, "Scalar", 7);
        h5::write_attr_int_array(file, "Narrow", {-1, 3, 9}, H5T_STD_I32LE);
        h5::SilenceErrors silence;
        EXPECT_THROW(h5::write_attr_int_array(file, "Empty", {}), meshioplusplus::WriteError);
    }
    h5::Hid file = h5::open_file_read(f.mPath);
    EXPECT_EQ(h5::read_attr_int_array(file, "Version"), (std::vector<std::int64_t>{2, 5}));
    EXPECT_EQ(h5::read_attr_int_array(file, "Scalar"), (std::vector<std::int64_t>{7}));
    EXPECT_EQ(h5::read_attr_int_array(file, "Narrow"), (std::vector<std::int64_t>{-1, 3, 9}));
    h5::SilenceErrors silence;
    EXPECT_THROW(h5::read_attr_int_array(file, "Missing"), meshioplusplus::ReadError);
}

TEST(H5Util, DatasetShapeAndReadRowsKeepTrailingDimensions) {
    H5utilTempFile f(".h5");
    {
        h5::Hid file = h5::create_file(f.mPath);
        std::vector<std::int64_t> v(12);
        for (std::size_t i = 0; i < v.size(); ++i)
            v[i] = static_cast<std::int64_t>(i);
        h5::write_dataset(file, "m", h5util_i64({4, 3}, v));
        h5::write_dataset(file, "v", h5util_i64({12}, v), /*gzip_level=*/4);
    }
    h5::Hid file = h5::open_file_read(f.mPath);
    EXPECT_EQ(h5::dataset_shape(file, "m"), (std::vector<std::size_t>{4, 3}));
    EXPECT_EQ(h5::dataset_num_rows(file, "m"), 4u);

    auto rows = h5::read_dataset_rows(file, "m", 1, 2);
    EXPECT_EQ(rows.Shape(), (std::vector<std::size_t>{2, 3}));
    const auto* p = rows.template As<std::int64_t>();
    for (int i = 0; i < 6; ++i)
        EXPECT_EQ(p[i], 3 + i);

    auto tail = h5::read_dataset_rows(file, "v", 9, 3);  // a compressed, chunked 1-D slice
    ASSERT_EQ(tail.Shape(), (std::vector<std::size_t>{3}));
    EXPECT_EQ(tail.template As<std::int64_t>()[0], 9);
    EXPECT_EQ(tail.template As<std::int64_t>()[2], 11);

    auto empty = h5::read_dataset_rows(file, "m", 4, 0);  // Row0 == rows, Count == 0 is legal
    EXPECT_EQ(empty.Shape(), (std::vector<std::size_t>{0, 3}));
    EXPECT_EQ(empty.Size(), 0u);

    h5::SilenceErrors silence;
    EXPECT_THROW(h5::read_dataset_rows(file, "m", 3, 2), meshioplusplus::ReadError);
    EXPECT_THROW(h5::read_dataset_rows(file, "nope", 0, 1), meshioplusplus::ReadError);
}

TEST(H5Util, AppendableDatasetIsChunkedAndGrowsAlongAxisZero) {
    H5utilTempFile f(".h5");
    {
        h5::Hid file = h5::create_file(f.mPath);
        h5::create_appendable_dataset(file, "u", meshioplusplus::DType::Int64, {3});
        h5::create_appendable_dataset(file, "flat", meshioplusplus::DType::Int64, {},
                                      /*ChunkRows=*/2,
                                      /*gzip_level=*/4);
        EXPECT_EQ(h5::dataset_num_rows(file, "u"), 0u);
        h5::append_rows(file, "u", h5util_i64({2, 3}, {0, 1, 2, 3, 4, 5}));
        h5::append_rows(file, "u", h5util_i64({0, 3}, {}));  // appending nothing is a no-op
        h5::append_rows(file, "u", h5util_i64({1, 3}, {6, 7, 8}));
        h5::append_rows(file, "flat", h5util_i64({5}, {10, 11, 12, 13, 14}));
        EXPECT_EQ(h5::dataset_num_rows(file, "u"), 3u);

        h5::SilenceErrors silence;
        EXPECT_THROW(h5::append_rows(file, "u", h5util_i64({1, 2}, {0, 0})),
                     meshioplusplus::WriteError);
        EXPECT_THROW(h5::append_rows(file, "u", h5util_i64({3}, {0, 0, 0})),
                     meshioplusplus::WriteError);
        EXPECT_THROW(h5::append_rows(file, "missing", h5util_i64({1}, {0})),
                     meshioplusplus::WriteError);
        EXPECT_THROW(
            h5::create_appendable_dataset(file, "bad", meshioplusplus::DType::Float64, {0}),
            meshioplusplus::WriteError);
        // A fixed-size (non-appendable) dataset must be refused, not silently grown.
        h5::write_dataset(file, "fixed", h5util_i64({2}, {1, 2}));
        EXPECT_THROW(h5::append_rows(file, "fixed", h5util_i64({1}, {3})),
                     meshioplusplus::WriteError);
    }
    h5::Hid file = h5::open_file_read(f.mPath);
    // The chunking the roadmap names: an unlimited dimension is impossible without it.
    for (const char* name : {"u", "flat"}) {
        h5::Hid d(H5Dopen2(file, name, H5P_DEFAULT), H5Dclose);
        h5::Hid dcpl(H5Dget_create_plist(d), H5Pclose);
        EXPECT_EQ(H5Pget_layout(dcpl), H5D_CHUNKED) << name;
    }
    auto u = h5::read_dataset(file, "u");
    ASSERT_EQ(u.Shape(), (std::vector<std::size_t>{3, 3}));
    for (int i = 0; i < 9; ++i)
        EXPECT_EQ(u.template As<std::int64_t>()[i], i);
    auto flat = h5::read_dataset_rows(file, "flat", 1, 3);
    EXPECT_EQ(flat.template As<std::int64_t>()[0], 11);
}

#ifdef MESHIOPLUSPLUS_HAS_ZLIB
// Roadmap 5.8.1: appended rows that span whole chunks of a gzip dataset are
// compressed in parallel and written chunk by chunk. The stored chunks must
// be the bytes HDF5's own filter writes for the same appends, so the file is
// the one the H5Dwrite path made, on every backend and thread count.
TEST(H5Util, AppendedGzipChunksMatchHdf5sOwnFilter) {
    H5utilTempFile f(".h5");
    constexpr hsize_t kChunkRows = 64;
    constexpr int kLevel = 4;
    // Head-only, chunk-aligned, unaligned-with-tail and one-chunk appends.
    const std::vector<std::size_t> appends = {10, 300, 5, 200, 64, 1, 129};
    std::vector<double> all;
    {
        h5::Hid file = h5::create_file(f.mPath);
        h5::create_appendable_dataset(file, "ours", meshioplusplus::DType::Float64, {3}, kChunkRows,
                                      kLevel);
        // The reference: the same dataset, grown by plain H5Dwrite.
        const hsize_t dims[2] = {0, 3}, maxdims[2] = {H5S_UNLIMITED, 3}, chunk[2] = {kChunkRows, 3};
        h5::Hid space(H5Screate_simple(2, dims, maxdims), H5Sclose);
        h5::Hid dcpl(H5Pcreate(H5P_DATASET_CREATE), H5Pclose);
        H5Pset_chunk(dcpl, 2, chunk);
        H5Pset_deflate(dcpl, kLevel);
        h5::Hid ref(H5Dcreate2(file, "ref", H5T_IEEE_F64LE, space, H5P_DEFAULT, dcpl, H5P_DEFAULT),
                    H5Dclose);
        ASSERT_TRUE(ref.Valid());
        hsize_t rows = 0;
        for (std::size_t n : appends) {
            std::vector<double> v(n * 3);
            for (std::size_t i = 0; i < v.size(); ++i)
                v[i] = std::sin(static_cast<double>(all.size() + i)) * 1e3;
            all.insert(all.end(), v.begin(), v.end());
            meshioplusplus::NDArray a =
                meshioplusplus::NDArray::Uninit(meshioplusplus::DType::Float64, {n, 3});
            std::memcpy(a.Data(), v.data(), v.size() * sizeof(double));
            h5::append_rows(file, "ours", a);

            const hsize_t grown[2] = {rows + n, 3};
            ASSERT_GE(H5Dset_extent(ref, grown), 0);
            h5::Hid fspace(H5Dget_space(ref), H5Sclose);
            const hsize_t start[2] = {rows, 0}, count[2] = {n, 3};
            H5Sselect_hyperslab(fspace, H5S_SELECT_SET, start, nullptr, count, nullptr);
            h5::Hid mem(H5Screate_simple(2, count, nullptr), H5Sclose);
            ASSERT_GE(H5Dwrite(ref, H5T_NATIVE_DOUBLE, mem, fspace, H5P_DEFAULT, v.data()), 0);
            rows += n;
        }
    }
    h5::Hid file = h5::open_file_read(f.mPath);
    auto ours = h5::read_dataset(file, "ours");
    ASSERT_EQ(ours.Shape(), (std::vector<std::size_t>{all.size() / 3, 3}));
    EXPECT_EQ(std::memcmp(ours.Data(), all.data(), all.size() * sizeof(double)), 0);

    h5::Hid a(H5Dopen2(file, "ours", H5P_DEFAULT), H5Dclose);
    h5::Hid b(H5Dopen2(file, "ref", H5P_DEFAULT), H5Dclose);
    const std::size_t nrows = all.size() / 3;
    for (hsize_t r = 0; r < nrows; r += kChunkRows) {
        const hsize_t offset[2] = {r, 0};
        hsize_t sa = 0, sb = 0;
        ASSERT_GE(H5Dget_chunk_storage_size(a, offset, &sa), 0);
        ASSERT_GE(H5Dget_chunk_storage_size(b, offset, &sb), 0);
        ASSERT_EQ(sa, sb) << "chunk at row " << r;
        std::vector<unsigned char> ca(sa), cb(sb);
        std::uint32_t ma = 0, mb = 0;
#if H5_VERSION_GE(2, 0, 0)
        std::size_t na = ca.size(), nb = cb.size();
        ASSERT_GE(H5Dread_chunk2(a, H5P_DEFAULT, offset, &ma, ca.data(), &na), 0);
        ASSERT_GE(H5Dread_chunk2(b, H5P_DEFAULT, offset, &mb, cb.data(), &nb), 0);
#else
        ASSERT_GE(H5Dread_chunk(a, H5P_DEFAULT, offset, &ma, ca.data()), 0);
        ASSERT_GE(H5Dread_chunk(b, H5P_DEFAULT, offset, &mb, cb.data()), 0);
#endif
        EXPECT_EQ(ma, mb);
        EXPECT_EQ(ca, cb) << "chunk at row " << r;
    }
}

// Roadmap 5.8.2: a window of rows of a gzip dataset that spans several chunks
// is inflated in parallel (with the library lock given up) instead of through
// H5Dread; every window must read what H5Dread reads.
TEST(H5Util, RowWindowsOfAGzipDatasetMatchH5Dread) {
    H5utilTempFile f(".h5");
    const std::size_t rows = 1000;
    std::vector<double> all(rows * 3);
    for (std::size_t i = 0; i < all.size(); ++i)
        all[i] = std::cos(static_cast<double>(i)) * 1e2;
    {
        h5::Hid file = h5::create_file(f.mPath);
        h5::create_appendable_dataset(file, "d", meshioplusplus::DType::Float64, {3},
                                      /*ChunkRows=*/64, /*gzip_level=*/5);
        meshioplusplus::NDArray a =
            meshioplusplus::NDArray::Uninit(meshioplusplus::DType::Float64, {rows, 3});
        std::memcpy(a.Data(), all.data(), all.size() * sizeof(double));
        h5::append_rows(file, "d", a);
    }
    h5::Hid file = h5::open_file_read(f.mPath);
    const std::pair<std::size_t, std::size_t> windows[] = {
        {0, rows}, {0, 64}, {0, 65},    {10, 50}, {10, 200},
        {64, 128}, {63, 2}, {900, 100}, {999, 1}, {1, 998}};
    for (const auto& [row0, count] : windows) {
        const auto got = h5::read_dataset_rows(file, "d", row0, count);
        ASSERT_EQ(got.Shape(), (std::vector<std::size_t>{count, 3})) << row0 << "+" << count;
        EXPECT_EQ(std::memcmp(got.Data(), all.data() + row0 * 3, count * 3 * sizeof(double)), 0)
            << row0 << "+" << count;
    }
    const auto whole = h5::read_dataset(file, "d");
    EXPECT_EQ(std::memcmp(whole.Data(), all.data(), all.size() * sizeof(double)), 0);
}

namespace {
// Writes "d" as one chunk of `n` elements of `elem` bytes with the deflate filter, and
// the `payload` bytes as the chunk: deflated by zlib with the filter applied (`deflated`),
// or stored as given with the filter skipped. `shuffle` puts the byte shuffle first.
void write_one_chunk(const std::string& rPath, std::size_t elem, hsize_t n, std::size_t payload,
                     bool deflated, bool shuffle) {
    std::vector<unsigned char> raw(payload);
    for (std::size_t i = 0; i < payload; ++i)
        raw[i] = static_cast<unsigned char>(i * 7 + 1);
    if (shuffle) {
        std::vector<unsigned char> sh(payload);
        const std::size_t ne = payload / elem;
        for (std::size_t i = 0; i < ne; ++i)
            for (std::size_t b = 0; b < elem; ++b)
                sh[b * ne + i] = raw[i * elem + b];
        raw = sh;
    }
    std::vector<unsigned char> stored = raw;
    if (deflated) {
        uLongf cl = compressBound(static_cast<uLong>(payload));
        stored.resize(cl);
        ASSERT_EQ(compress2(stored.data(), &cl, raw.data(), static_cast<uLong>(payload), 6), Z_OK);
        stored.resize(cl);
    }
    // libhdf5 1.14.4+ refuses to create a dataset of a datatype with this many unused
    // numeric bits unless the file integrity checks are relaxed; the file is built
    // deliberately malformed here, and the read side must still refuse it.
    hid_t fapl = H5Pcreate(H5P_FILE_ACCESS);
#ifdef H5F_RFIC_ALL
    H5Pset_relax_file_integrity_checks(fapl, H5F_RFIC_ALL);
#endif
    hid_t file = H5Fcreate(rPath.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, fapl);
    H5Pclose(fapl);
    hid_t type = H5Tcopy(H5T_STD_I64LE);
    H5Tset_size(type, elem);
    hsize_t dims[1] = {n};
    hid_t space = H5Screate_simple(1, dims, nullptr);
    hid_t dcpl = H5Pcreate(H5P_DATASET_CREATE);
    H5Pset_chunk(dcpl, 1, dims);
    if (shuffle)
        H5Pset_shuffle(dcpl);
    H5Pset_deflate(dcpl, 1);
    hid_t dset = H5Dcreate2(file, "d", type, space, H5P_DEFAULT, dcpl, H5P_DEFAULT);
    hsize_t offset[1] = {0};
    // Filter mask 0: the bytes are already filtered. Mask 1: the deflate filter is skipped.
    const herr_t rc =
        H5Dwrite_chunk(dset, H5P_DEFAULT, deflated ? 0u : 1u, offset, stored.size(), stored.data());
    H5Dclose(dset);
    H5Pclose(dcpl);
    H5Sclose(space);
    H5Tclose(type);
    H5Fclose(file);
    ASSERT_GE(rc, 0);
}
}  // namespace

// libhdf5 1.10 over-reads a deflated chunk that inflates shorter than its elements
// take (the fuzzer's crash in tests/fuzz/regressions/xdmf): the read is refused first.
TEST(H5Util, ADeflatedChunkThatInflatesShortIsRefusedBeforeTheRead) {
    H5utilTempFile f(".h5");
    write_one_chunk(f.mPath, 8, 40, 16, /*deflated=*/true, /*shuffle=*/false);
    h5::Hid file = h5::open_file_read(f.mPath);
    EXPECT_THROW(h5::read_dataset(file, "d"), meshioplusplus::ReadError);
}

TEST(H5Util, ADeflatedChunkOfWideElementsInflatingShortIsRefused) {
    H5utilTempFile f(".h5");
    write_one_chunk(f.mPath, 65, 3, 24, /*deflated=*/true, /*shuffle=*/false);
    h5::Hid file = h5::open_file_read(f.mPath);
    EXPECT_THROW(h5::read_dataset(file, "d"), meshioplusplus::ReadError);
}

// A chunk whose deflate filter was skipped holds its elements as stored, so the stored
// record must be the whole chunk on a filtered dataset too.
TEST(H5Util, ARawChunkOfAFilteredDatasetMustHoldItsWholeChunk) {
    H5utilTempFile f(".h5");
    write_one_chunk(f.mPath, 8, 40, 16, /*deflated=*/false, /*shuffle=*/false);
    h5::Hid file = h5::open_file_read(f.mPath);
    EXPECT_THROW(h5::read_dataset(file, "d"), meshioplusplus::ReadError);
}

TEST(H5Util, AShuffledDeflatedChunkIsVerifiedToo) {
    H5utilTempFile shortf(".h5");
    write_one_chunk(shortf.mPath, 8, 40, 16, /*deflated=*/true, /*shuffle=*/true);
    h5::Hid short_file = h5::open_file_read(shortf.mPath);
    EXPECT_THROW(h5::read_dataset(short_file, "d"), meshioplusplus::ReadError);
}

TEST(H5Util, WellFormedFilteredChunksStillRead) {
    H5utilTempFile deflated(".h5");
    write_one_chunk(deflated.mPath, 8, 40, 320, /*deflated=*/true, /*shuffle=*/false);
    h5::Hid file = h5::open_file_read(deflated.mPath);
    EXPECT_EQ(h5::read_dataset(file, "d").Size(), 40u);
    H5utilTempFile shuffled(".h5");
    write_one_chunk(shuffled.mPath, 8, 40, 320, /*deflated=*/true, /*shuffle=*/true);
    h5::Hid shuffled_file = h5::open_file_read(shuffled.mPath);
    EXPECT_EQ(h5::read_dataset(shuffled_file, "d").Size(), 40u);
    H5utilTempFile raw(".h5");
    write_one_chunk(raw.mPath, 8, 40, 320, /*deflated=*/false, /*shuffle=*/false);
    h5::Hid raw_file = h5::open_file_read(raw.mPath);
    EXPECT_EQ(h5::read_dataset(raw_file, "d").Size(), 40u);
}

namespace {
// Writes "d" as deflated chunks of `chunk` 8-byte elements, one chunk per entry of
// `rPayloads`: chunk i stores its payload deflated, so it inflates to that many bytes.
void write_deflated_chunks(const std::string& rPath, hsize_t chunk,
                           const std::vector<std::size_t>& rPayloads) {
    hsize_t dims[1] = {chunk * rPayloads.size()};
    hsize_t cdims[1] = {chunk};
    hid_t file = H5Fcreate(rPath.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    hid_t type = H5Tcopy(H5T_STD_I64LE);
    hid_t space = H5Screate_simple(1, dims, nullptr);
    hid_t dcpl = H5Pcreate(H5P_DATASET_CREATE);
    H5Pset_chunk(dcpl, 1, cdims);
    H5Pset_deflate(dcpl, 1);
    hid_t dset = H5Dcreate2(file, "d", type, space, H5P_DEFAULT, dcpl, H5P_DEFAULT);
    for (std::size_t i = 0; i < rPayloads.size(); ++i) {
        std::vector<unsigned char> raw(rPayloads[i]);
        for (std::size_t b = 0; b < raw.size(); ++b)
            raw[b] = static_cast<unsigned char>(b * 7 + 1);
        uLongf cl = compressBound(static_cast<uLong>(raw.size()));
        std::vector<unsigned char> z(cl);
        ASSERT_EQ(compress2(z.data(), &cl, raw.data(), static_cast<uLong>(raw.size()), 6), Z_OK);
        hsize_t offset[1] = {static_cast<hsize_t>(i) * chunk};
        ASSERT_GE(H5Dwrite_chunk(dset, H5P_DEFAULT, 0u, offset, cl, z.data()), 0);
    }
    H5Dclose(dset);
    H5Pclose(dcpl);
    H5Sclose(space);
    H5Tclose(type);
    H5Fclose(file);
}
}  // namespace

// Only the chunks a row read reaches are verified: a slice of the valid chunk reads, a
// slice reaching the short chunk is refused, and so is a read of the whole dataset.
TEST(H5Util, ARowSliceVerifiesOnlyTheChunksItReads) {
    H5utilTempFile f(".h5");
    write_deflated_chunks(f.mPath, 40, {320, 16});  // chunk 1 inflates to 16 of 40 * 8 bytes
    h5::Hid file = h5::open_file_read(f.mPath);
    EXPECT_EQ(h5::read_dataset_rows(file, "d", 0, 40).Size(), 40u);
    EXPECT_THROW(h5::read_dataset_rows(file, "d", 40, 40), meshioplusplus::ReadError);
    EXPECT_THROW(h5::read_dataset_rows(file, "d", 39, 2), meshioplusplus::ReadError);
    EXPECT_THROW(h5::read_dataset(file, "d"), meshioplusplus::ReadError);
}
#endif  // MESHIOPLUSPLUS_HAS_ZLIB

namespace {
// Writes "c", six doubles in the compact layout (stored in the object header), and
// "g", a hundred in the contiguous one; returns the compact dataset's values.
std::vector<double> write_compact_and_contiguous(const std::string& rPath) {
    std::vector<double> c = {1.5, -2.25, 3.125, 4.0625, 5.03125, 6.015625};
    std::vector<double> g(100);
    for (std::size_t i = 0; i < g.size(); ++i)
        g[i] = 0.5 * static_cast<double>(i);
    hid_t file = H5Fcreate(rPath.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    hsize_t nc[1] = {c.size()}, ng[1] = {g.size()};
    hid_t sc = H5Screate_simple(1, nc, nullptr), sg = H5Screate_simple(1, ng, nullptr);
    hid_t compact = H5Pcreate(H5P_DATASET_CREATE);
    H5Pset_layout(compact, H5D_COMPACT);
    hid_t dc = H5Dcreate2(file, "c", H5T_IEEE_F64LE, sc, H5P_DEFAULT, compact, H5P_DEFAULT);
    hid_t dg = H5Dcreate2(file, "g", H5T_IEEE_F64LE, sg, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    H5Dwrite(dc, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, c.data());
    H5Dwrite(dg, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, g.data());
    H5Dclose(dc);
    H5Dclose(dg);
    H5Pclose(compact);
    H5Sclose(sc);
    H5Sclose(sg);
    H5Fclose(file);
    return c;
}
}  // namespace

// A compact or contiguous dataset whose storage holds its extent reads as before.
TEST(H5Util, CompactAndContiguousDatasetsHoldingTheirExtentRead) {
    H5utilTempFile f(".h5");
    const std::vector<double> c = write_compact_and_contiguous(f.mPath);
    h5::Hid file = h5::open_file_read(f.mPath);
    const auto a = h5::read_dataset(file, "c");
    ASSERT_EQ(a.Size(), c.size());
    for (std::size_t i = 0; i < c.size(); ++i)
        EXPECT_EQ(a.As<double>()[i], c[i]);
    const auto g = h5::read_dataset(file, "g");
    ASSERT_EQ(g.Size(), 100u);
    EXPECT_EQ(g.As<double>()[99], 49.5);
    EXPECT_EQ(h5::read_dataset_rows(file, "c", 2, 3).As<double>()[0], c[2]);
}

// libhdf5 1.10 copies a compact dataset's elements out of its stored bytes without
// checking there are enough (the fuzzer's crash in tests/fuzz/regressions/xdmf, a
// compact dataset stored in 0 bytes): such a dataset is refused before the read.
TEST(H5Util, ACompactDatasetStoredShortIsRefusedBeforeTheRead) {
    H5utilTempFile f(".h5");
    const std::vector<double> c = write_compact_and_contiguous(f.mPath);
    std::string bytes;
    {
        std::ifstream in(f.mPath, std::ios::binary);
        bytes.assign(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
    }
    // The layout message: version 3, class 0 (compact), a 2-byte size (48), the data.
    std::string message("\x03\x00\x30\x00", 4);
    message.append(reinterpret_cast<const char*>(c.data()), c.size() * sizeof(double));
    const std::size_t at = bytes.find(message);
    ASSERT_NE(at, std::string::npos);
    bytes[at + 2] = 0;  // stored in 0 bytes behind a 6-element extent
    {
        std::ofstream out(f.mPath, std::ios::binary | std::ios::trunc);
        out.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
    }
    h5::Hid file = h5::open_file_read(f.mPath);
    try {
        h5::read_dataset(file, "c");
        ADD_FAILURE() << "a compact dataset stored short was read";
    } catch (const meshioplusplus::ReadError& e) {
        // libhdf5 1.14.6 refuses such a dataset when it is opened ("size of compact
        // dataset's data buffer doesn't match"), before our guard sees it.
        const std::string what = e.what();
        EXPECT_TRUE(what.find("compact dataset 'c' stores 0 bytes") != std::string::npos ||
                    what.find("missing dataset 'c'") != std::string::npos)
            << what;
    }
    EXPECT_THROW(h5::read_dataset_rows(file, "c", 0, 2), meshioplusplus::ReadError);
}

namespace {
// Writes "d" as four int64 values in one chunk, with the filters `setup` adds.
template <typename Setup>
void write_four_values(const std::string& rPath, Setup setup) {
    h5::Hid file = h5::create_file(rPath);
    hsize_t dims[1] = {4};
    h5::Hid space(H5Screate_simple(1, dims, nullptr), H5Sclose);
    h5::Hid dcpl(H5Pcreate(H5P_DATASET_CREATE), H5Pclose);
    H5Pset_chunk(dcpl, 1, dims);
    setup(dcpl);
    h5::Hid dset(H5Dcreate2(file, "d", H5T_STD_I64LE, space, H5P_DEFAULT, dcpl, H5P_DEFAULT),
                 H5Dclose);
    const std::int64_t values[4] = {1, 2, 3, 4};
    EXPECT_GE(H5Dwrite(dset, H5T_NATIVE_INT64, H5S_ALL, H5S_ALL, H5P_DEFAULT, values), 0);
}
}  // namespace

// A pipeline meshio++ does not verify is read as libhdf5 always read it (NBIT here).
TEST(H5Util, AnUnverifiedFilterIsReadAsLibhdf5ReadsIt) {
    H5utilTempFile f(".h5");
    write_four_values(f.mPath, [](hid_t dcpl) { H5Pset_nbit(dcpl); });
    h5::Hid file = h5::open_file_read(f.mPath);
    EXPECT_EQ(h5::read_dataset(file, "d").Size(), 4u);
}

// MSC Nastran writes deflate followed by shuffle: that order is read unverified too.
TEST(H5Util, DeflateThenShuffleIsReadUnverified) {
    H5utilTempFile f(".h5");
    write_four_values(f.mPath, [](hid_t dcpl) {
        H5Pset_deflate(dcpl, 1);
        H5Pset_shuffle(dcpl);
    });
    h5::Hid file = h5::open_file_read(f.mPath);
    EXPECT_EQ(h5::read_dataset(file, "d").Size(), 4u);
}

// libhdf5 verifies a trailing fletcher32 checksum and strips it; a valid chunk reads.
TEST(H5Util, AValidFletcher32ChunkReads) {
    H5utilTempFile f(".h5");
    write_four_values(f.mPath, [](hid_t dcpl) { H5Pset_fletcher32(dcpl); });
    h5::Hid file = h5::open_file_read(f.mPath);
    EXPECT_EQ(h5::read_dataset(file, "d").Size(), 4u);
}

// A raw chunk whose checksum was skipped holds its elements as stored: a short one is
// refused before the read.
TEST(H5Util, AShortRawChunkWithAFletcher32ChecksumIsRefused) {
    H5utilTempFile f(".h5");
    {
        h5::Hid file = h5::create_file(f.mPath);
        hsize_t dims[1] = {4};
        h5::Hid space(H5Screate_simple(1, dims, nullptr), H5Sclose);
        h5::Hid dcpl(H5Pcreate(H5P_DATASET_CREATE), H5Pclose);
        H5Pset_chunk(dcpl, 1, dims);
        H5Pset_fletcher32(dcpl);
        h5::Hid dset(H5Dcreate2(file, "d", H5T_STD_I64LE, space, H5P_DEFAULT, dcpl, H5P_DEFAULT),
                     H5Dclose);
        const unsigned char raw[16] = {};  // 16 bytes where 4 int64 values take 32
        hsize_t offset[1] = {0};
        ASSERT_GE(H5Dwrite_chunk(dset, H5P_DEFAULT, 1u, offset, sizeof raw, raw), 0);  // mask 1
    }
    h5::Hid file = h5::open_file_read(f.mPath);
    EXPECT_THROW(h5::read_dataset(file, "d"), meshioplusplus::ReadError);
}

TEST(H5Util, RewriteDatasetOverwritesInPlaceAndRefusesAShapeChange) {
    H5utilTempFile f(".h5");
    h5::Hid file = h5::create_file(f.mPath);
    h5::write_dataset(file, "steps", h5util_i64({3}, {0, 0, 0}));
    h5::rewrite_dataset(file, "steps", h5util_i64({3}, {4, 5, 6}));
    auto back = h5::read_dataset(file, "steps");
    EXPECT_EQ(back.template As<std::int64_t>()[1], 5);
    h5::SilenceErrors silence;
    EXPECT_THROW(h5::rewrite_dataset(file, "steps", h5util_i64({2}, {1, 1})),
                 meshioplusplus::WriteError);
    EXPECT_THROW(h5::rewrite_dataset(file, "nope", h5util_i64({1}, {1})),
                 meshioplusplus::WriteError);
}

TEST(H5Util, CreationOrderGroupAndSoftLinkKeepChildOrder) {
    H5utilTempFile f(".h5");
    {
        h5::Hid file = h5::create_file(f.mPath);
        h5::Hid root = h5::create_group_crt(file, "VTKHDF");
        // Created in a NON-alphabetical order: a name-ordered listing would give a, m, z.
        h5::Hid z = h5::create_group(root, "zeta");
        h5::Hid a = h5::create_group(root, "alpha");
        h5::Hid asm_ = h5::create_group_crt(root, "Assembly");
        h5::create_soft_link(asm_, "zeta", "/VTKHDF/zeta");
        h5::create_soft_link(asm_, "alpha", "/VTKHDF/alpha");
        h5::create_soft_link(asm_, "dangling", "/VTKHDF/not_there_yet");  // a target need not exist
    }
    h5::Hid file = h5::open_file_read(f.mPath);
    h5::Hid root = h5::open_group(file, "VTKHDF");
    EXPECT_EQ(h5::group_links_crt(root), (std::vector<std::string>{"zeta", "alpha", "Assembly"}));

    // The flags the composite spec requires -- and a reader given an untracked group aborts.
    h5::Hid gcpl(H5Gget_create_plist(root), H5Pclose);
    unsigned crt = 0;
    ASSERT_GE(H5Pget_link_creation_order(gcpl, &crt), 0);
    EXPECT_EQ(crt, unsigned(H5P_CRT_ORDER_TRACKED | H5P_CRT_ORDER_INDEXED));

    h5::Hid asm_ = h5::open_group(root, "Assembly");
    EXPECT_EQ(h5::group_links_crt(asm_), (std::vector<std::string>{"zeta", "alpha", "dangling"}));
    EXPECT_TRUE(h5::is_soft_link(asm_, "zeta"));
    EXPECT_EQ(h5::soft_link_target(asm_, "zeta"), "/VTKHDF/zeta");
    EXPECT_FALSE(h5::is_soft_link(root, "zeta"));  // a hard link
    EXPECT_FALSE(h5::is_soft_link(root, "absent"));
    h5::SilenceErrors silence;
    EXPECT_THROW(h5::soft_link_target(root, "zeta"), meshioplusplus::ReadError);
}

// A gzip dataset larger than one ~1 MiB chunk is written as whole-row chunks
// compressed in parallel (HDF5 refuses a single chunk of 4 GiB or more), and
// read back through the parallel inflate path; a small one keeps its single
// chunk. Rows that do not fill the last chunk, and a row larger than a chunk,
// both round-trip.
TEST(Hdf5Util, ChunkedGzipDatasetsRoundTrip) {
    struct Case {
        std::size_t mRows;
        std::size_t mCols;
        std::size_t mExpectChunkRows;  // 0: the whole dataset
    };
    const Case cases[] = {
        {1000, 3, 0},                  // 24 KB: one chunk
        {300001, 4, (1u << 20) / 32},  // ~9.6 MB of Int64 rows, ragged last chunk
        {3, (1u << 20) / 8 + 5, 1},    // each row alone exceeds a chunk
    };
    for (const Case& c : cases) {
        const std::string p = mt::temp_path(".h5");
        meshioplusplus::NDArray a =
            meshioplusplus::NDArray::Uninit(meshioplusplus::DType::Int64, {c.mRows, c.mCols});
        for (std::size_t i = 0; i < a.Size(); ++i)
            a.As<std::int64_t>()[i] = static_cast<std::int64_t>((i * 2654435761u) % 1000003u) - 7;
        {
            h5::Hid f(H5Fcreate(p.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT), H5Fclose);
            h5::write_dataset(f, "a", a, 4);
        }
        h5::Hid f(H5Fopen(p.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT), H5Fclose);
        {
            h5::Hid d(H5Dopen2(f, "a", H5P_DEFAULT), H5Dclose);
            h5::Hid dcpl(H5Dget_create_plist(d), H5Pclose);
            hsize_t chunk[2] = {0, 0};
            ASSERT_EQ(H5Pget_chunk(dcpl, 2, chunk), 2);
            EXPECT_EQ(chunk[0], c.mExpectChunkRows ? c.mExpectChunkRows : c.mRows) << c.mRows;
            EXPECT_EQ(chunk[1], c.mCols);
            // The chunks are readable by the library's own filter pipeline too.
            meshioplusplus::NDArray via_h5 =
                meshioplusplus::NDArray::Uninit(meshioplusplus::DType::Int64, {c.mRows, c.mCols});
            ASSERT_GE(H5Dread(d, H5T_NATIVE_INT64, H5S_ALL, H5S_ALL, H5P_DEFAULT, via_h5.Data()),
                      0);
            EXPECT_EQ(std::memcmp(via_h5.Data(), a.Data(), a.Nbytes()), 0) << c.mRows;
        }
        const meshioplusplus::NDArray back = h5::read_dataset(f, "a");
        ASSERT_EQ(back.Shape(), a.Shape());
        EXPECT_EQ(std::memcmp(back.Data(), a.Data(), a.Nbytes()), 0) << c.mRows;
    }
}

// A gzip dataset chunked by another writer (four chunks, written through the
// library's filter pipeline) reads back identically through the parallel
// inflate path; one with a shuffle filter in front takes the plain H5Dread.
TEST(Hdf5Util, ReadsForeignChunkedGzipDatasets) {
    for (const bool shuffle : {false, true}) {
        const std::string p = mt::temp_path(".h5");
        const hsize_t dims[2] = {100003, 3};
        std::vector<double> vals(100003 * 3);
        for (std::size_t i = 0; i < vals.size(); ++i)
            vals[i] = 0.25 * static_cast<double>(i % 977) - 3.0;
        {
            h5::Hid f(H5Fcreate(p.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT), H5Fclose);
            h5::Hid space(H5Screate_simple(2, dims, nullptr), H5Sclose);
            h5::Hid dcpl(H5Pcreate(H5P_DATASET_CREATE), H5Pclose);
            const hsize_t chunk[2] = {25001, 3};
            H5Pset_chunk(dcpl, 2, chunk);
            if (shuffle)
                H5Pset_shuffle(dcpl);
            H5Pset_deflate(dcpl, 6);
            h5::Hid d(H5Dcreate2(f, "x", H5T_IEEE_F64LE, space, H5P_DEFAULT, dcpl, H5P_DEFAULT),
                      H5Dclose);
            ASSERT_GE(H5Dwrite(d, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, vals.data()),
                      0);
        }
        h5::Hid f(H5Fopen(p.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT), H5Fclose);
        const meshioplusplus::NDArray back = h5::read_dataset(f, "x");
        ASSERT_EQ(back.Size(), vals.size());
        EXPECT_EQ(std::memcmp(back.Data(), vals.data(), back.Nbytes()), 0) << shuffle;
    }
}

#endif  // MESHIOPLUSPLUS_HAS_HDF5
