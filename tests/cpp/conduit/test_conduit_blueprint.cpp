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

// The C++ Conduit Mesh Blueprint adapter (roadmap 10.1) against LLNL Conduit
// itself: every node it writes passes conduit::blueprint::mesh::verify, every
// mesh comes back, and Conduit's own `braid` examples read. Built only when
// CMake finds Conduit (tests/cpp/conduit/ is outside the main test glob).

// System includes
#include <cstdint>
#include <string>
#include <vector>

// External includes
#include <conduit.hpp>
#include <conduit_blueprint.hpp>
#include <gtest/gtest.h>

// Project includes
#include "meshioplusplus/conduit_blueprint.hpp"
#include "meshioplusplus/mesh_view.hpp"

using namespace meshioplusplus;

namespace {

NDArray cbp_test_doubles(std::vector<double> Values, std::vector<std::size_t> Shape) {
    NDArray out(DType::Float64, std::move(Shape));
    std::copy(Values.begin(), Values.end(), out.As<double>());
    return out;
}

NDArray cbp_test_ints(std::vector<std::int64_t> Values, std::vector<std::size_t> Shape) {
    NDArray out(DType::Int64, std::move(Shape));
    std::copy(Values.begin(), Values.end(), out.As<std::int64_t>());
    return out;
}

void cbp_test_verify(const conduit::Node& rNode) {
    conduit::Node info;
    EXPECT_TRUE(conduit::blueprint::mesh::verify(rNode, info)) << info.to_yaml();
}

void cbp_test_expect_same(const Mesh& rA, const Mesh& rB) {
    const MeshView a(rA), b(rB);
    ASSERT_EQ(a.NumPoints(), b.NumPoints());
    ASSERT_EQ(a.PointDim(), b.PointDim());
    const auto pa = a.Points().Flat(), pb = b.Points().Flat();
    for (std::size_t i = 0; i < pa.size(); ++i)
        EXPECT_EQ(pa[i], pb[i]);
    ASSERT_EQ(a.NumCellBlocks(), b.NumCellBlocks());
    for (std::size_t k = 0; k < a.NumCellBlocks(); ++k) {
        ASSERT_EQ(a.Block(k).Type(), b.Block(k).Type());
        ASSERT_EQ(a.Block(k).NumCells(), b.Block(k).NumCells());
        if (!a.Block(k).IsRagged()) {
            const auto ca = a.Block(k).Conn().Flat(), cb = b.Block(k).Conn().Flat();
            for (std::size_t i = 0; i < ca.size(); ++i)
                EXPECT_EQ(ca[i], cb[i]);
        }
    }
}

// Two tetrahedra sharing a face, with a vector point field and an integer cell tag.
Mesh cbp_test_tets() {
    Mesh m;
    m.AssignPoints(cbp_test_doubles({0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 1, 1, 1}, {5, 3}));
    m.AddCellBlock("tetra", cbp_test_ints({0, 1, 2, 3, 1, 2, 3, 4}, {2, 4}));
    m.AddPointData("u", cbp_test_doubles({0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 1, 1, 1}, {5, 3}));
    std::vector<NDArray> tag;
    tag.push_back(cbp_test_ints({7, 9}, {2}));
    m.AddCellData("material", std::move(tag));
    m.AddFieldData("meshio:time", cbp_test_doubles({0.5}, {1}));
    return m;
}

}  // namespace

TEST(ConduitBlueprint, OneShapeVerifiesAndComesBack) {
    const Mesh m = cbp_test_tets();
    conduit::Node node;
    std::vector<std::string> notes;
    to_blueprint(m, node, &notes);
    cbp_test_verify(node);
    EXPECT_TRUE(notes.empty());
    EXPECT_EQ(node["topologies/mesh/elements/shape"].as_string(), "tet");
    EXPECT_EQ(node["fields/u/association"].as_string(), "vertex");
    EXPECT_TRUE(node.has_path("fields/u/values/z"));
    EXPECT_DOUBLE_EQ(node["state/time"].to_float64(), 0.5);

    const Mesh back = from_blueprint(node);
    cbp_test_expect_same(back, m);
    const MeshView v(back);
    EXPECT_EQ(v.PointData("u").Cols(), 3u);
    EXPECT_EQ(v.CellData("material", 0).As<std::int64_t>()(1, 0), 9);
    EXPECT_DOUBLE_EQ(v.FieldData("meshio:time").As<double>()(0, 0), 0.5);
}

TEST(ConduitBlueprint, MixedShapesUseVtkIdsAndRegroupOnRead) {
    Mesh m;
    m.AssignPoints(cbp_test_doubles({0, 0, 1, 0, 2, 0, 0, 1, 1, 1, 2, 1}, {6, 2}));
    m.AddCellBlock("triangle", cbp_test_ints({0, 1, 3}, {1, 3}));
    m.AddCellBlock("quad", cbp_test_ints({1, 2, 5, 4}, {1, 4}));
    std::vector<NDArray> rho;
    rho.push_back(cbp_test_doubles({1.5}, {1}));
    rho.push_back(cbp_test_doubles({2.5}, {1}));
    m.AddCellData("rho", std::move(rho));
    conduit::Node node;
    to_blueprint(m, node);
    cbp_test_verify(node);
    EXPECT_EQ(node["topologies/mesh/elements/shape"].as_string(), "mixed");
    EXPECT_EQ(node["topologies/mesh/elements/shape_map/tri"].dtype().id(),
              conduit::DataType::INT32_ID);
    EXPECT_EQ(node["topologies/mesh/elements/shape_map/quad"].as_int32(), 9);

    const Mesh back = from_blueprint(node);
    cbp_test_expect_same(back, m);
    EXPECT_DOUBLE_EQ(MeshView(back).CellData("rho", 1).As<double>()(0, 0), 2.5);
}

TEST(ConduitBlueprint, PolygonsAndPolyhedraComeBack) {
    Mesh poly;
    poly.AssignPoints(
        cbp_test_doubles({0, 0, 0, 1, 0, 0, 1.5, 1, 0, 0.5, 1.5, 0, 0, 1, 0}, {5, 3}));
    poly.AddPolygonBlock("polygon", std::vector<std::int64_t>{0, 1, 2, 3, 4, 0, 2, 3},
                         std::vector<std::int64_t>{0, 5, 8});
    conduit::Node pnode;
    to_blueprint(poly, pnode);
    cbp_test_verify(pnode);
    const Mesh pback = from_blueprint(pnode);
    ASSERT_EQ(pback.NumCellBlocks(), 1u);
    EXPECT_EQ(MeshView(pback).Block(0).Row(0).size(), 5u);
    EXPECT_EQ(MeshView(pback).Block(0).Row(1).size(), 3u);

    // One cube as a polyhedron of six quads.
    Mesh cube;
    cube.AssignPoints(cbp_test_doubles(
        {0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0, 0, 0, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1}, {8, 3}));
    cube.AddPolyhedronBlock(
        "polyhedron", std::vector<std::int64_t>{0, 3, 2, 1, 4, 5, 6, 7, 0, 1, 5, 4,
                                                1, 2, 6, 5, 2, 3, 7, 6, 3, 0, 4, 7},
        std::vector<std::int64_t>{0, 4, 8, 12, 16, 20, 24}, std::vector<std::int64_t>{0, 6});
    conduit::Node hnode;
    to_blueprint(cube, hnode);
    cbp_test_verify(hnode);
    const Mesh hback = from_blueprint(hnode);
    const MeshView hv(hback);
    ASSERT_TRUE(hv.Block(0).IsPolyhedron());
    ASSERT_EQ(hv.Block(0).NumFaces(0), 6u);
    const MeshView cv(cube);
    for (std::size_t f = 0; f < 6; ++f) {
        const auto a = hv.Block(0).Face(0, f), b = cv.Block(0).Face(0, f);
        ASSERT_EQ(a.size(), b.size());
        for (std::size_t i = 0; i < a.size(); ++i)
            EXPECT_EQ(a[i], b[i]);
    }
}

TEST(ConduitBlueprint, FloatPointsAreWrittenAsFloat64) {
    Mesh m;
    NDArray pts(DType::Float32, {3, 2});
    const float values[] = {0.f, 0.f, 1.f, 0.f, 0.f, 1.f};
    std::copy(values, values + 6, pts.As<float>());
    m.AssignPoints(std::move(pts));
    m.AddCellBlock("triangle", cbp_test_ints({0, 1, 2}, {1, 3}));
    conduit::Node node;
    to_blueprint(m, node);
    cbp_test_verify(node);
    EXPECT_EQ(node["coordsets/coords/values/x"].dtype().id(), conduit::DataType::FLOAT64_ID);
    EXPECT_DOUBLE_EQ(node["coordsets/coords/values/x"].as_float64_ptr()[1], 1.0);
}

TEST(ConduitBlueprint, WhatHasNoPlaceIsNotedAndDropped) {
    Mesh m = cbp_test_tets();
    m.AddCellBlock("tetra10", cbp_test_ints({0, 1, 2, 3, 0, 1, 2, 3, 4, 4}, {1, 10}));
    m.AddFieldData("other", cbp_test_doubles({1.0}, {1}));
    conduit::Node node;
    std::vector<std::string> notes;
    to_blueprint(m, node, &notes);
    cbp_test_verify(node);
    ASSERT_GE(notes.size(), 2u);
    EXPECT_NE(notes[0].find("tetra10"), std::string::npos);
}

TEST(ConduitBlueprint, ReadsConduitsOwnBraidExamples) {
    for (const char* p_kind : {"tets", "hexs", "quads", "tris"}) {
        conduit::Node node;
        conduit::blueprint::mesh::examples::braid(
            p_kind, 4, 4, std::string(p_kind) == "tets" || std::string(p_kind) == "hexs" ? 4 : 0,
            node);
        const Mesh m = from_blueprint(node);
        EXPECT_GT(m.NumPoints(), 0u) << p_kind;
        EXPECT_EQ(m.NumCellBlocks(), 1u) << p_kind;
        EXPECT_TRUE(m.HasPointData("braid")) << p_kind;
        // ...and what it reads, it writes back as a valid Blueprint.
        conduit::Node again;
        to_blueprint(m, again);
        cbp_test_verify(again);
    }
}

TEST(ConduitBlueprint, RefusesWhatItDoesNotRead) {
    conduit::Node uniform;
    conduit::blueprint::mesh::examples::basic("uniform", 3, 3, 0, uniform);
    EXPECT_THROW(from_blueprint(uniform), Unsupported);
    conduit::Node bad;
    EXPECT_THROW(from_blueprint(bad), ReadError);
    Mesh m = cbp_test_tets();
    conduit::Node node;
    to_blueprint(m, node);
    node["topologies/mesh/elements/connectivity"].set(std::vector<std::int64_t>{0, 1, 2, 99});
    EXPECT_THROW(from_blueprint(node), ReadError);
}
