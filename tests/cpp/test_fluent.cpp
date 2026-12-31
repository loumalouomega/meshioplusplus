//  License:         MIT License
//                   SPDX-License-Identifier: MIT
//                   meshio++ default license: LICENSE
// Ansys Fluent's legacy data files, its HDF5 cases, and the code both rebuild cells with.

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <map>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "../../src/cpp/src/detail/fluent_case.hpp"
#include "../../src/cpp/src/detail/fluent_variables.hpp"
#include "mesh_fixtures.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/ansys.hpp"

#ifdef MESHIOPLUSPLUS_HAS_HDF5
#include "meshioplusplus/detail/hdf5_util.hpp"
#include "meshioplusplus/formats/fluent_h5.hpp"
#endif

namespace {

using meshioplusplus::Mesh;

// A unit square beside two half squares: the edge at x = 1 is there whole (id 1) and in
// two halves (ids 2 and 3).
meshioplusplus::detail::FluentCase flt_refined_case() {
    meshioplusplus::detail::FluentCase out;
    out.mDim = 2;
    out.mBase = 1;
    const std::vector<double> xy = {0, 0, 1, 0, 1, 1, 0, 1, 1, 0.5, 1.5, 0, 1.5, 0.5, 1.5, 1};
    out.mPoints = meshioplusplus::NDArray(meshioplusplus::DType::Float64, {8, 2});
    std::copy(xy.begin(), xy.end(), out.mPoints.As<double>());
    std::int64_t id = 0;
    auto face = [&](std::int64_t Zone, std::int64_t Bc, std::int64_t A, std::int64_t B,
                    std::int64_t C0,
                    std::int64_t C1) { out.mFaces.push_back({Zone, Bc, C0, C1, {A, B}, ++id}); };
    face(7, meshioplusplus::detail::kFluentRefined, 2, 3, 1, 0);
    face(5, meshioplusplus::detail::kFluentInterior, 2, 5, 1, 2);
    face(5, meshioplusplus::detail::kFluentInterior, 5, 3, 1, 3);
    face(5, meshioplusplus::detail::kFluentInterior, 7, 5, 2, 3);
    for (const auto& [a, b, c] : std::vector<std::array<std::int64_t, 3>>{
             {1, 2, 1}, {3, 4, 1}, {4, 1, 1}, {2, 6, 2}, {6, 7, 2}, {7, 8, 3}, {8, 3, 3}})
        face(6, 3, a, b, c, 0);
    out.mCellZones = {{1, 1, 3}};
    return out;
}

std::vector<std::string> flt_types(const Mesh& rMesh) {
    std::vector<std::string> out;
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b)
        out.push_back(std::string(rMesh.Cells(b).Type()) + ":" +
                      std::to_string(rMesh.Cells(b).NumCells()));
    return out;
}

TEST(Fluent, ARefinedFace) {
    using Types = std::vector<std::string>;
    // Without a tree, or for a cell the file calls a polyhedron, the small faces.
    meshioplusplus::detail::FluentIds ids;
    EXPECT_EQ(flt_types(meshioplusplus::detail::build_fluent_mesh(flt_refined_case(), ids)),
              (Types{"polygon5:1", "quad:2", "line:7"}));
    auto tree = flt_refined_case();
    tree.mTree[1] = {2, 3};
    ids = {};
    EXPECT_EQ(flt_types(meshioplusplus::detail::build_fluent_mesh(std::move(tree), ids)),
              (Types{"quad:3", "line:7"}));
    EXPECT_EQ(ids.mIds[0], (std::vector<std::int64_t>{1, 2, 3}));
    auto polyhedron = flt_refined_case();
    polyhedron.mTree[1] = {2, 3};
    polyhedron.mPolyhedra = {1};
    ids = {};
    EXPECT_EQ(flt_types(meshioplusplus::detail::build_fluent_mesh(std::move(polyhedron), ids)),
              (Types{"polygon5:1", "quad:2", "line:7"}));
}

TEST(Fluent, ARefinedCell) {
    using Types = std::vector<std::string>;
    // Cell 1 is one that others replace: neither it nor its boundary is read.
    auto parent = flt_refined_case();
    parent.mParents = {1};
    meshioplusplus::detail::FluentIds ids;
    EXPECT_EQ(flt_types(meshioplusplus::detail::build_fluent_mesh(std::move(parent), ids)),
              (Types{"quad:2", "line:4"}));
    auto inactive = flt_refined_case();
    inactive.mCellZones = {{2, 1, 1, meshioplusplus::detail::kFluentInactive}, {1, 2, 3}};
    ids = {};
    EXPECT_EQ(flt_types(meshioplusplus::detail::build_fluent_mesh(std::move(inactive), ids)),
              (Types{"quad:2", "line:4"}));
}

TEST(Fluent, FieldsByIdRange) {
    meshioplusplus::detail::FluentIds ids;
    Mesh mesh = meshioplusplus::detail::build_fluent_mesh(flt_refined_case(), ids);
    std::map<std::string, meshioplusplus::detail::FluentField> fields;
    auto& f = fields["v"];
    f.mWidth = 2;
    f.mCell = {{1, 1, 0}, {3, 3, 2}, {3, 3, 4}};  // cell 3 twice: the last one holds
    f.mValues = {1, 2, 3, 4, 5, 6};
    meshioplusplus::detail::add_fluent_fields(mesh, ids, fields);
    const double* polygon = mesh.CellData("v", 0).As<double>();
    const double* quads = mesh.CellData("v", 1).As<double>();
    EXPECT_EQ(polygon[1], 2);
    EXPECT_TRUE(std::isnan(quads[0]));
    EXPECT_EQ(quads[2], 5);
    EXPECT_EQ(quads[3], 6);
}

TEST(Fluent, VariableNames) {
    using meshioplusplus::detail::fluent_variable_name;
    EXPECT_EQ(fluent_variable_name(1), "pressure");
    EXPECT_EQ(fluent_variable_name(3), "temperature");
    EXPECT_EQ(fluent_variable_name(111), "x_velocity");
    EXPECT_EQ(fluent_variable_name(207), "y_07");
    EXPECT_EQ(fluent_variable_name(999), "fluent:999");
}

// A binary data section ends as Fluent writes it, both brackets after the marker, or
// as meshes have it, one on either side.
TEST(Fluent, TheEndOfABinaryDataSection) {
    const std::string stem = mt::temp_path("_fluent_dat");
    meshioplusplus::write_ansys(stem + ".cas", mt::tet_mesh(), false);
    const Mesh plain = meshioplusplus::read_ansys(stem + ".cas");
    const std::int64_t zone = meshioplusplus::detail::read_int(plain.CellData("ansys:zone", 0), 0);
    const std::string end = "End of Binary Section   3300))\n";
    for (const std::string& tail : {"\n" + end, ")\n" + end.substr(0, end.size() - 2) + "\n"}) {
        const std::size_t n = plain.Cells(0).NumCells();
        std::string text =
            "(3300 (3 " + std::to_string(zone) + " 1 0 0 1 " + std::to_string(n) + ")(";
        const std::vector<double> t(n, 300.0);
        text.append(reinterpret_cast<const char*>(t.data()), n * sizeof(double));
        text += tail + "(300 (1 " + std::to_string(zone) + " 1 0 0 1 1)(\n5\n))\n";
        {
            auto out =
                meshioplusplus::detail::make_classic_ofstream(stem + ".dat", std::ios::binary);
            out << text;
        }
        const Mesh mesh = meshioplusplus::read_ansys(stem + ".cas");
        EXPECT_EQ(mesh.CellData("temperature", 0).As<double>()[0], 300.0);
        EXPECT_EQ(mesh.CellData("pressure", 0).As<double>()[0], 5.0);
    }
    std::remove((stem + ".cas").c_str());
    std::remove((stem + ".dat").c_str());
}

template <class T>
meshioplusplus::NDArray flt_array(meshioplusplus::DType Type, std::vector<std::size_t> Shape,
                                  const std::vector<T>& rValues) {
    meshioplusplus::NDArray a(Type, std::move(Shape));
    std::copy(rValues.begin(), rValues.end(), a.As<T>());
    return a;
}

// Two squares, and an edge of each in one zone, out of the faces' order.
Mesh flt_out_mesh() {
    using meshioplusplus::DType;
    Mesh mesh;
    mesh.AssignPoints(
        flt_array<double>(DType::Float64, {6, 2}, {0, 0, 1, 0, 2, 0, 0, 1, 1, 1, 2, 1}));
    mesh.AddCellBlock("quad",
                      flt_array<std::int64_t>(DType::Int64, {2, 4}, {0, 1, 4, 3, 1, 2, 5, 4}));
    mesh.AddCellBlock("line", flt_array<std::int64_t>(DType::Int64, {2, 2}, {5, 2, 3, 0}));
    std::vector<meshioplusplus::NDArray> zone, pressure;
    zone.push_back(flt_array<std::int64_t>(DType::Int64, {2}, {4, 4}));
    zone.push_back(flt_array<std::int64_t>(DType::Int64, {2}, {8, 8}));
    pressure.push_back(flt_array<float>(DType::Float32, {2}, {1, 2}));
    pressure.push_back(flt_array<float>(DType::Float32, {2}, {3, 4}));
    mesh.AddCellData("ansys:zone", std::move(zone));
    mesh.AddCellData("pressure", std::move(pressure));
    mesh.AddRegion(meshioplusplus::Region("in", meshioplusplus::RegionKind::Cell, 1, 8,
                                          flt_array<std::int64_t>(DType::Int64, {2}, {2, 3})));
    const std::string type = "velocity-inlet";
    mesh.AddFieldData("fluent:zone_type:in",
                      flt_array<std::uint8_t>(DType::UInt8, {type.size()},
                                              std::vector<std::uint8_t>(type.begin(), type.end())));
    return mesh;
}

TEST(Fluent, TheCaseOfAMesh) {
    const Mesh mesh = flt_out_mesh();
    const auto out = meshioplusplus::detail::fluent_case_of(mesh);
    EXPECT_EQ(out.mCells, (std::vector<std::int64_t>{0, 1}));
    ASSERT_EQ(out.mFaceZones.size(), 3u);
    EXPECT_EQ(out.mFaceZones[0].mType, "interior");
    const auto& in = out.mFaceZones[1];
    EXPECT_EQ(in.mName, "in");
    EXPECT_EQ(in.mType, "velocity-inlet");
    EXPECT_EQ(in.mCode, 10);
    // The zone's faces are in the order of the mesh's facets.
    EXPECT_EQ(out.mFaces[static_cast<std::size_t>(in.mFirst - 1)].mCell, 2);
    EXPECT_EQ(out.mFaces[static_cast<std::size_t>(in.mLast - 1)].mCell, 3);
    const auto field = meshioplusplus::detail::fluent_out_field(mesh, out, "pressure");
    EXPECT_TRUE(field.mSingle);
    EXPECT_EQ(field.mCells, (std::vector<double>{1, 2}));
    EXPECT_TRUE(field.Holds(field.mFaces, in));
    EXPECT_FALSE(field.Holds(field.mFaces, out.mFaceZones[2]));
}

TEST(Fluent, TheNumberOfAVariable) {
    using meshioplusplus::detail::fluent_variable_id;
    for (const auto& [id, name] : meshioplusplus::detail::kFluentVariables)
        EXPECT_EQ(
            meshioplusplus::detail::fluent_variable_name(fluent_variable_id(std::string(name))),
            name);
    EXPECT_EQ(fluent_variable_id("y_03"), 203);
    EXPECT_EQ(fluent_variable_id("fluent:4321"), 4321);
    for (const char* name : {"colour", "fluent:", "fluent:01", "fluent:1x", "y_50", ""})
        EXPECT_EQ(fluent_variable_id(name), 0) << name;
}

void flt_expect_written(const Mesh& rBack) {
    EXPECT_EQ(flt_types(rBack), (std::vector<std::string>{"quad:2", "line:2", "line:4"}));
    EXPECT_EQ(rBack.CellData("pressure", 0).As<double>()[1], 2.0);
    EXPECT_EQ(rBack.CellData("pressure", 1).As<double>()[0], 3.0);
    EXPECT_TRUE(std::isnan(rBack.CellData("pressure", 2).As<double>()[0]));
    EXPECT_TRUE(rBack.HasFieldData("fluent:zone_type:in"));
}

TEST(Fluent, ACaseWritesItsData) {
    const std::string stem = mt::temp_path("_fluent_out");
    for (const bool binary : {true, false}) {
        meshioplusplus::write_ansys(stem + ".cas", flt_out_mesh(), binary);
        flt_expect_written(meshioplusplus::read_ansys(stem + ".cas"));
        std::remove((stem + ".cas").c_str());
        std::remove((stem + ".dat").c_str());
    }
}

#ifdef MESHIOPLUSPLUS_HAS_HDF5

void flt_write_section(hid_t File, const std::string& rGroup,
                       const meshioplusplus::NDArray& rValues) {
    namespace h5 = meshioplusplus::h5;
    const h5::Hid group = h5::open_group(File, rGroup);
    h5::write_dataset(group, "1", rValues);
    const h5::Hid dset(H5Dopen2(group, "1", H5P_DEFAULT), H5Dclose);
    h5::write_attr_int(dset, "minId", 1);
    h5::write_attr_int(dset, "maxId", static_cast<std::int64_t>(rValues.Shape()[0]));
}

TEST(FluentH5, ACaseAndItsData) {
    namespace h5 = meshioplusplus::h5;
    using meshioplusplus::DType;
    using I = std::vector<std::int64_t>;
    const std::string stem = mt::temp_path("_fluent_h5");
    {
        const h5::Hid file = h5::create_file(stem + ".cas.h5");
        for (const char* g :
             {"meshes", "meshes/1", "meshes/1/nodes", "meshes/1/nodes/coords", "meshes/1/faces",
              "meshes/1/faces/nodes", "meshes/1/faces/nodes/1", "meshes/1/faces/c0",
              "meshes/1/faces/zoneTopology", "meshes/1/cells", "meshes/1/cells/zoneTopology"})
            h5::create_group(file, g);
        const h5::Hid mesh = h5::open_group(file, "meshes/1");
        for (const auto& [name, n] : std::vector<std::pair<std::string, std::int64_t>>{
                 {"dimension", 3}, {"nodeCount", 4}, {"faceCount", 4}, {"cellCount", 1}})
            h5::write_attr_int(mesh, name, n);
        flt_write_section(
            file, "meshes/1/nodes/coords",
            flt_array<double>(DType::Float64, {4, 3}, {0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1}));
        flt_write_section(file, "meshes/1/faces/c0",
                          flt_array<std::int64_t>(DType::Int64, {4}, I{1, 1, 1, 1}));
        const h5::Hid nodes = h5::open_group(file, "meshes/1/faces/nodes/1");
        h5::write_attr_int(nodes, "minId", 1);
        h5::write_attr_int(nodes, "maxId", 4);
        h5::write_dataset(nodes, "nnodes",
                          flt_array<std::int64_t>(DType::Int64, {4}, I{3, 3, 3, 3}));
        h5::write_dataset(
            nodes, "nodes",
            flt_array<std::int64_t>(DType::Int64, {12}, I{1, 2, 3, 1, 4, 2, 2, 4, 3, 1, 3, 4}));
        const h5::Hid faces = h5::open_group(file, "meshes/1/faces/zoneTopology");
        const h5::Hid cells = h5::open_group(file, "meshes/1/cells/zoneTopology");
        for (const auto& [name, a, b] :
             std::vector<std::tuple<std::string, I, I>>{{"id", {6}, {2}},
                                                        {"minId", {1}, {1}},
                                                        {"maxId", {4}, {1}},
                                                        {"zoneType", {3}, {1}}}) {
            h5::write_dataset(faces, name, flt_array<std::int64_t>(DType::Int64, {1}, a));
            h5::write_dataset(cells, name, flt_array<std::int64_t>(DType::Int64, {1}, b));
        }
    }
    {
        const h5::Hid file = h5::create_file(stem + ".dat.h5");
        std::string path;
        for (const char* g : {"results", "1", "phase-1", "cells", "SV_T_M1"}) {
            path += (path.empty() ? "" : "/") + std::string(g);
            h5::create_group(file, path);
        }
        flt_write_section(file, path, flt_array<double>(DType::Float64, {1}, {300.0}));
    }
    const Mesh mesh = meshioplusplus::read_fluent_h5(stem + ".cas.h5");
    EXPECT_EQ(flt_types(mesh), (std::vector<std::string>{"tetra:1", "triangle:4"}));
    ASSERT_EQ(mesh.NumRegions(), 2u);
    EXPECT_EQ(mesh.CellData("temperature_m1", 0).As<double>()[0], 300.0);
    EXPECT_TRUE(std::isnan(mesh.CellData("temperature_m1", 1).As<double>()[0]));
    meshioplusplus::AnsysReadOptions alone;
    alone.mSiblingData = false;
    EXPECT_FALSE(
        meshioplusplus::read_fluent_h5(stem + ".cas.h5", alone).HasCellData("temperature_m1"));
    EXPECT_THROW(meshioplusplus::read_fluent_h5(stem + ".dat.h5"), meshioplusplus::ReadError);
    std::remove((stem + ".cas.h5").c_str());
    std::remove((stem + ".dat.h5").c_str());
}

TEST(FluentH5, ACaseWritesItsData) {
    const std::string stem = mt::temp_path("_fluent_h5_out");
    meshioplusplus::write_fluent_h5(stem + ".cas.h5", flt_out_mesh());
    flt_expect_written(meshioplusplus::read_fluent_h5(stem + ".cas.h5"));
    std::remove((stem + ".cas.h5").c_str());
    std::remove((stem + ".dat.h5").c_str());
}

#endif  // MESHIOPLUSPLUS_HAS_HDF5

}  // namespace
