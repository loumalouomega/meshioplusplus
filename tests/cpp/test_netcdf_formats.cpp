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

#ifdef MESHIOPLUSPLUS_HAS_NETCDF

#include <netcdf.h>

#include <cstddef>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <set>
#include <string>

#include "meshioplusplus/detail/cell_faces.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/exodus.hpp"
#include "meshioplusplus/registry.hpp"

TEST(Exodus, Basic) {
    auto w = [](const std::string& p, const mt::Mesh& m) { meshioplusplus::write_exodus(p, m); };
    auto r = [](const std::string& p) { return meshioplusplus::read_exodus(p); };
    mt::roundtrip(w, r, mt::tri_mesh(), ".e");
    mt::roundtrip(w, r, mt::tet_mesh(), ".e");
    mt::roundtrip(w, r, mt::hex_mesh(), ".e");
    mt::roundtrip(w, r, mt::tri_quad_mesh(), ".e");
}

TEST(Exodus, SetsAndStatefulSeriesPreserveEmptyGroupsAndFacetNumbers) {
    using namespace meshioplusplus;
    const auto path = mt::temp_path("_series.e");
    Mesh mesh = mt::hex_mesh();
    NDArray nodes(DType::Int64, {2});
    nodes.As<std::int64_t>()[0] = 0;
    nodes.As<std::int64_t>()[1] = 3;
    mesh.AddRegion(Region("anchors", RegionKind::Point, -1, 41, std::move(nodes)));
    NDArray sides(DType::Int64, {1, 2});
    sides.As<std::int64_t>()[0] = 0;
    sides.As<std::int64_t>()[1] = 0;  // Exodus side 4, not side 1.
    mesh.AddRegion(Region("wall", RegionKind::Side, -1, 91, std::move(sides)));
    mesh.AddRegion(Region("empty", RegionKind::Side, -1, 92, NDArray(DType::Int64, {0, 2})));
    ExodusTimeSeriesWriter series(path);
    EXPECT_THROW(series.WriteData(0, mesh), WriteError);
    series.WritePointsCells(mesh);
    EXPECT_THROW(series.WritePointsCells(mesh), WriteError);
    NDArray values(DType::Float64, {mesh.NumPoints()});
    std::fill_n(values.As<double>(), values.Size(), 2.0);
    mesh.AddPointData("temperature", std::move(values));
    series.WriteData(0.123456789012345, mesh);
    series.WriteData(1.5, mesh);
    series.Flush();
    EXPECT_EQ(series.NumSteps(), 2u);
    series.Finalize();
    series.Finalize();
    series.Flush();
    EXPECT_TRUE(series.Finalized());
    EXPECT_THROW(series.WriteData(2.0, mesh), WriteError);
    ReadOptions options;
    options.mTimeStep = -1;
    auto back = read_exodus(path, options);
    EXPECT_EQ(back.NumRegions(), mesh.NumRegions() + mesh.NumCellBlocks());
    for (std::size_t i = 0; i < back.NumRegions(); ++i) {
        const auto& region = back.Region(i);
        if (region.mName == "wall") {
            ASSERT_EQ(region.NumEntries(), 1u);
            EXPECT_EQ(region.Entries()[1], 0);
            EXPECT_EQ(region.mTag, 91);
        }
        if (region.mName == "empty") {
            EXPECT_EQ(region.NumEntries(), 0u);
        }
    }
    auto metadata = read_exodus_metadata(path);
    ASSERT_EQ(metadata.mTimeValues.size(), 2u);
    EXPECT_DOUBLE_EQ(metadata.mTimeValues[0], 0.123456789012345);
    std::filesystem::remove(path);
}

// The Exodus side->facet tables are a transcription from the Exodus II spec's
// side-node lists, and a wrong entry still yields a *valid-looking* facet index
// -- a Side region pointing confidently at the wrong face. So rather than trust
// the table, check the property it is supposed to have: the facet it names must
// have exactly the corner nodes the Exodus side did.
namespace {

/// The Exodus II spec's side->node lists (1-based node numbers within the cell).
struct ExodusSideNodes {
    const char* mCellType;
    int mNumSides;
    std::vector<std::vector<int>> mSides;
};

const std::vector<ExodusSideNodes>& exodus_side_node_lists() {
    static const std::vector<ExodusSideNodes> lists = {
        {"tetra", 4, {{1, 2, 4}, {2, 3, 4}, {1, 4, 3}, {1, 3, 2}}},
        {"hexahedron",
         6,
         {{1, 2, 6, 5}, {2, 3, 7, 6}, {3, 4, 8, 7}, {4, 1, 5, 8}, {1, 4, 3, 2}, {5, 6, 7, 8}}},
        {"wedge", 5, {{1, 2, 5, 4}, {2, 3, 6, 5}, {1, 4, 6, 3}, {1, 3, 2}, {4, 5, 6}}},
        {"pyramid", 5, {{1, 2, 5}, {2, 3, 5}, {3, 4, 5}, {4, 1, 5}, {1, 4, 3, 2}}},
    };
    return lists;
}

}  // namespace

TEST(Exodus, FaceIndexTablesMatchCellFaces) {
    for (const ExodusSideNodes& entry : exodus_side_node_lists()) {
        const meshioplusplus::CellType type = meshioplusplus::cell_type_from_name(entry.mCellType);
        const std::vector<meshioplusplus::detail::CellFaceDef>& faces =
            meshioplusplus::detail::cell_faces(type);
        ASSERT_EQ(static_cast<int>(faces.size()), entry.mNumSides) << entry.mCellType;

        std::set<int> mapped;
        for (int side = 1; side <= entry.mNumSides; ++side) {
            const int facet = meshioplusplus::exo_face_index(entry.mCellType, side);
            ASSERT_GE(facet, 0) << entry.mCellType << " side " << side << " is unmapped";
            ASSERT_LT(facet, static_cast<int>(faces.size()));

            // The corner-node SET must match; winding may legitimately differ,
            // since meshio++ orients every facet outward and Exodus does not.
            std::set<int> expected;
            for (int n : entry.mSides[static_cast<std::size_t>(side - 1)])
                expected.insert(n - 1);  // Exodus node numbers are 1-based
            std::set<int> got;
            const meshioplusplus::detail::CellFaceDef& face =
                faces[static_cast<std::size_t>(facet)];
            for (std::uint8_t i = 0; i < face.mNumCorners; ++i)
                got.insert(static_cast<int>(face.mNodes[i]));

            EXPECT_EQ(got, expected) << entry.mCellType << " Exodus side " << side
                                     << " maps to facet " << facet << ", which is a different face";
            mapped.insert(facet);
        }
        // Every facet must be hit exactly once: a table with a duplicate would
        // leave one real face unreachable from any side set.
        EXPECT_EQ(mapped.size(), faces.size())
            << entry.mCellType << ": the side->facet map is not a bijection";
    }
}

TEST(Exodus, FaceIndexRejectsUnknownPairs) {
    EXPECT_EQ(meshioplusplus::exo_face_index("hexahedron", 0), -1);
    EXPECT_EQ(meshioplusplus::exo_face_index("hexahedron", 7), -1);
    EXPECT_EQ(meshioplusplus::exo_face_index("line", 1), -1);
    // Higher-order variants share their linear base's facet ordering.
    EXPECT_EQ(meshioplusplus::exo_face_index("hexahedron20", 4),
              meshioplusplus::exo_face_index("hexahedron", 4));
    EXPECT_EQ(meshioplusplus::exo_face_index("tetra10", 3),
              meshioplusplus::exo_face_index("tetra", 3));
}

namespace {

/// Write a minimal Exodus file of one-node SPHERE elements, straight through the
/// netCDF C API so `elem_type`'s length can be chosen exactly.
///
/// `ElemTypeLen` of 7 for "SPHERE" is what NetCDF.jl -- and so PeriLab, and any
/// other Julia-written peridynamics output -- actually stores: the C string's
/// terminating NUL counted as part of the attribute. netCDF4-python strips it,
/// which is why only the C++ reader ever failed on these files and why this
/// fixture has to be built here rather than in the Python suite.
void write_sphere_file(const std::string& rPath, std::size_t ElemTypeLen, bool WithAttribute) {
    int ncid;
    ASSERT_EQ(nc_create(rPath.c_str(), NC_CLOBBER | NC_NETCDF4, &ncid), NC_NOERR);
    int d_nodes, d_dim, d_el, d_npe, d_att, d_str;
    ASSERT_EQ(nc_def_dim(ncid, "num_nodes", 3, &d_nodes), NC_NOERR);
    ASSERT_EQ(nc_def_dim(ncid, "num_dim", 3, &d_dim), NC_NOERR);
    ASSERT_EQ(nc_def_dim(ncid, "num_el_in_blk1", 3, &d_el), NC_NOERR);
    ASSERT_EQ(nc_def_dim(ncid, "num_nod_per_el1", 1, &d_npe), NC_NOERR);
    ASSERT_EQ(nc_def_dim(ncid, "len_string", 33, &d_str), NC_NOERR);

    int coord_dims[2] = {d_dim, d_nodes};
    int v_coord;
    ASSERT_EQ(nc_def_var(ncid, "coord", NC_DOUBLE, 2, coord_dims, &v_coord), NC_NOERR);
    const double coords[9] = {0, 1, 2, 0, 0, 0, 0, 0, 0};
    ASSERT_EQ(nc_put_var_double(ncid, v_coord, coords), NC_NOERR);

    int conn_dims[2] = {d_el, d_npe};
    int v_conn;
    ASSERT_EQ(nc_def_var(ncid, "connect1", NC_INT, 2, conn_dims, &v_conn), NC_NOERR);
    // The NUL is *inside* the value, so the length is what decides what arrives.
    ASSERT_EQ(nc_put_att_text(ncid, v_conn, "elem_type", ElemTypeLen, "SPHERE\0"), NC_NOERR);
    const int conn[3] = {1, 2, 3};
    ASSERT_EQ(nc_put_var_int(ncid, v_conn, conn), NC_NOERR);

    if (WithAttribute) {
        ASSERT_EQ(nc_def_dim(ncid, "num_att_in_blk1", 1, &d_att), NC_NOERR);
        int att_dims[2] = {d_el, d_att};
        int v_att;
        ASSERT_EQ(nc_def_var(ncid, "attrib1", NC_DOUBLE, 2, att_dims, &v_att), NC_NOERR);
        const double radii[3] = {0.5, 0.25, 0.125};
        ASSERT_EQ(nc_put_var_double(ncid, v_att, radii), NC_NOERR);
        int name_dims[2] = {d_att, d_str};
        int v_name;
        ASSERT_EQ(nc_def_var(ncid, "attrib_name1", NC_CHAR, 2, name_dims, &v_name), NC_NOERR);
        std::size_t start[2] = {0, 0}, count[2] = {1, 6};
        ASSERT_EQ(nc_put_vara_text(ncid, v_name, start, count, "RADIUS"), NC_NOERR);
    }
    ASSERT_EQ(nc_close(ncid), NC_NOERR);
}

}  // namespace

// The regression behind
// https://github.com/loumalouomega/VSCode-MDPA-Preview/issues/63: a SPHERE block
// whose `elem_type` counts its terminating NUL used to fail the read with
// "unknown element type SPHERE" -- the NUL invisible in the message, since
// `what()` is a `const char*` that stops at it. Only the C++ path was affected,
// so the Python shim's fallback hid it everywhere except WASM.
TEST(Exodus, NulTerminatedElemTypeIsRead) {
    for (std::size_t len : {std::size_t(6), std::size_t(7)}) {
        std::string path = mt::temp_path(".e");
        write_sphere_file(path, len, false);
        meshioplusplus::Mesh mesh = meshioplusplus::read_exodus(path);
        ASSERT_EQ(mesh.NumCellBlocks(), 1u) << "elem_type length " << len;
        EXPECT_EQ(mesh.Cells(0).Type(), "vertex") << "elem_type length " << len;
        EXPECT_EQ(mesh.Cells(0).NumCells(), 3u);
        std::filesystem::remove(path);
    }
}

TEST(Exodus, ElementAttributesRoundTripAsCellData) {
    const std::string name = std::string(meshioplusplus::kExodusAttributePrefix) + "RADIUS";
    std::string path = mt::temp_path(".e");
    write_sphere_file(path, 7, true);
    meshioplusplus::Mesh mesh = meshioplusplus::read_exodus(path);
    std::filesystem::remove(path);

    ASSERT_TRUE(mesh.HasCellData(name));
    ASSERT_EQ(mesh.CellDataNumBlocks(name), 1u);
    const meshioplusplus::NDArray& radii = mesh.CellData(name, 0);
    ASSERT_EQ(radii.Size(), 3u);
    EXPECT_DOUBLE_EQ(radii.As<double>()[0], 0.5);
    EXPECT_DOUBLE_EQ(radii.As<double>()[2], 0.125);

    // ... and back out again: the attribute is the one thing a sphere viewer
    // needs, so losing it on write would make the read half pointless.
    std::string out = mt::temp_path(".e");
    meshioplusplus::write_exodus(out, mesh);
    meshioplusplus::Mesh back = meshioplusplus::read_exodus(out);
    std::filesystem::remove(out);
    ASSERT_TRUE(back.HasCellData(name));
    const meshioplusplus::NDArray& again = back.CellData(name, 0);
    ASSERT_EQ(again.Size(), 3u);
    EXPECT_DOUBLE_EQ(again.As<double>()[0], 0.5);
    EXPECT_DOUBLE_EQ(again.As<double>()[2], 0.125);
}

// One zero of the truth table: `vals_elem_var1eb2` is not in the file. The values of the
// blocks around it used to slide onto its cells, and the last block read past the end.
TEST(Exodus, AVariableAbsentFromABlockIsNanThere) {
    const std::string path = mt::temp_path(".e");
    int nc = 0;
    ASSERT_EQ(nc_create(path.c_str(), NC_CLOBBER, &nc), NC_NOERR);
    int one = 0, two = 0, step = 0, nodes = 0, four = 0, len = 0;
    nc_def_dim(nc, "one", 1, &one);
    nc_def_dim(nc, "two", 2, &two);
    nc_def_dim(nc, "time_step", 1, &step);
    nc_def_dim(nc, "num_nodes", 5, &nodes);
    nc_def_dim(nc, "four", 4, &four);
    nc_def_dim(nc, "len_string", 2, &len);
    int axes[3], connect[3], values[2], name = 0;
    const char* axis_names[3] = {"coordx", "coordy", "coordz"};
    for (int k = 0; k < 3; ++k)
        nc_def_var(nc, axis_names[k], NC_DOUBLE, 1, &nodes, &axes[k]);
    const int first[2] = {two, four}, other[2] = {one, four};
    nc_def_var(nc, "connect1", NC_INT, 2, first, &connect[0]);
    nc_def_var(nc, "connect2", NC_INT, 2, other, &connect[1]);
    nc_def_var(nc, "connect3", NC_INT, 2, other, &connect[2]);
    for (const int id : connect)
        nc_put_att_text(nc, id, "elem_type", 5, "TETRA");
    const int in_first[2] = {step, two}, in_third[2] = {step, one}, name_dims[2] = {one, len};
    nc_def_var(nc, "vals_elem_var1eb1", NC_DOUBLE, 2, in_first, &values[0]);
    nc_def_var(nc, "vals_elem_var1eb3", NC_DOUBLE, 2, in_third, &values[1]);
    nc_def_var(nc, "name_elem_var", NC_CHAR, 2, name_dims, &name);
    ASSERT_EQ(nc_enddef(nc), NC_NOERR);
    const double coords[3][5] = {{0, 1, 0, 0, 1}, {0, 0, 1, 0, 1}, {0, 0, 0, 1, 1}};
    for (int k = 0; k < 3; ++k)
        nc_put_var_double(nc, axes[k], coords[k]);
    const int cells[8] = {1, 2, 3, 4, 2, 3, 4, 5};
    nc_put_var_int(nc, connect[0], cells);
    nc_put_var_int(nc, connect[1], cells);
    nc_put_var_int(nc, connect[2], cells + 4);
    const double in_one[2] = {1.0, 2.0}, in_three = 3.0;
    nc_put_var_double(nc, values[0], in_one);
    nc_put_var_double(nc, values[1], &in_three);
    nc_put_var_text(nc, name, "p\0");
    ASSERT_EQ(nc_close(nc), NC_NOERR);

    const meshioplusplus::Mesh mesh = meshioplusplus::read_exodus(path);
    std::filesystem::remove(path);
    ASSERT_EQ(mesh.CellDataNumBlocks("p"), 3u);
    EXPECT_EQ(mesh.CellData("p", 0).As<double>()[1], 2.0);
    ASSERT_EQ(mesh.CellData("p", 1).Size(), 1u);
    EXPECT_TRUE(std::isnan(mesh.CellData("p", 1).As<double>()[0]));
    EXPECT_EQ(mesh.CellData("p", 2).As<double>()[0], 3.0);
}

TEST(Exodus, CellDataRoundTripsAsElementVariables) {
    // v9.9.0: this writer emitted no `vals_elem_var` at all, so every ordinary
    // cell_data array was silently dropped while point_data round-tripped.
    std::string p = mt::temp_path(".e");
    meshioplusplus::Mesh m;
    m.AssignPoints(mt::points_from({{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}}));
    m.AddCellBlock("triangle", mt::conn_from({{0, 1, 2}, {0, 2, 3}}));

    meshioplusplus::NDArray mat(meshioplusplus::DType::Float64, {2});
    mat.As<double>()[0] = 7.0;
    mat.As<double>()[1] = 8.0;
    m.AddCellData("material", {std::move(mat)});
    meshioplusplus::NDArray pd(meshioplusplus::DType::Float64, {4});
    for (std::size_t i = 0; i < 4; ++i)
        pd.As<double>()[i] = static_cast<double>(i);
    m.AddPointData("T", std::move(pd));

    meshioplusplus::write_exodus(p, m);
    meshioplusplus::Mesh back = meshioplusplus::read_exodus(p);
    std::filesystem::remove(p);

    ASSERT_TRUE(back.HasCellData("material"));
    ASSERT_EQ(back.CellDataNumBlocks("material"), 1u);
    const meshioplusplus::NDArray& got = back.CellData("material", 0);
    ASSERT_EQ(got.Size(), 2u);
    EXPECT_DOUBLE_EQ(meshioplusplus::detail::read_double(got, 0), 7.0);
    EXPECT_DOUBLE_EQ(meshioplusplus::detail::read_double(got, 1), 8.0);
    ASSERT_TRUE(back.HasPointData("T"));  // unchanged by the new element vars
}

TEST(Exodus, MultiComponentCellDataRoundTrips) {
    // Also the regression test for a heap buffer overflow: the reader's
    // cell_data assembly allocated `{total}` (scalar) but memcpy'd each block's
    // full `Nbytes()`, so a k>1 element variable wrote k*n bytes into an
    // n-byte buffer. No real SEACAS file has one (standard Exodus element
    // variables are scalar per element), so nothing reached it until this
    // writer started emitting the trailing dims the nodal path already did.
    std::string p = mt::temp_path(".e");
    meshioplusplus::Mesh m;
    m.AssignPoints(mt::points_from({{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}}));
    m.AddCellBlock("triangle", mt::conn_from({{0, 1, 2}, {0, 2, 3}}));
    meshioplusplus::NDArray s(meshioplusplus::DType::Float64, {2, 3});
    for (std::size_t i = 0; i < 6; ++i)
        s.As<double>()[i] = static_cast<double>(i);
    m.AddCellData("stress", {std::move(s)});

    meshioplusplus::write_exodus(p, m);
    meshioplusplus::Mesh back = meshioplusplus::read_exodus(p);
    std::filesystem::remove(p);

    ASSERT_TRUE(back.HasCellData("stress"));
    const meshioplusplus::NDArray& got = back.CellData("stress", 0);
    ASSERT_EQ(got.Shape().size(), 2u);
    EXPECT_EQ(got.Shape()[0], 2u);
    EXPECT_EQ(got.Shape()[1], 3u);
    for (std::size_t i = 0; i < 6; ++i)
        EXPECT_DOUBLE_EQ(meshioplusplus::detail::read_double(got, i), static_cast<double>(i));
}

TEST(Exodus, ArraysOfAnyShapeComeBackAsTheyWere) {
    // Exodus has scalar variables only: one per component, joined again on reading.
    const std::string p = mt::temp_path(".e");
    meshioplusplus::Mesh m;
    m.AssignPoints(mt::points_from({{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}}));
    m.AddCellBlock("triangle", mt::conn_from({{0, 1, 2}, {0, 2, 3}}));
    meshioplusplus::NDArray velocity(meshioplusplus::DType::Int32, {4, 3});
    for (std::size_t i = 0; i < 12; ++i)
        velocity.As<std::int32_t>()[i] = static_cast<std::int32_t>(i);
    m.AddPointData("U", std::move(velocity));
    meshioplusplus::NDArray tensor(meshioplusplus::DType::Float32, {2, 2, 2});
    for (std::size_t i = 0; i < 8; ++i)
        tensor.As<float>()[i] = static_cast<float>(i);
    m.AddCellData("F", {std::move(tensor)});
    meshioplusplus::write_exodus(p, m);
    const meshioplusplus::Mesh back = meshioplusplus::read_exodus(p);
    std::filesystem::remove(p);

    const meshioplusplus::NDArray& u = back.PointData("U");
    ASSERT_EQ(u.Dtype(), meshioplusplus::DType::Int32);
    ASSERT_EQ(u.Shape(), (std::vector<std::size_t>{4, 3}));
    for (std::size_t i = 0; i < 12; ++i)
        EXPECT_EQ(u.As<std::int32_t>()[i], static_cast<std::int32_t>(i));
    const meshioplusplus::NDArray& f = back.CellData("F", 0);
    ASSERT_EQ(f.Dtype(), meshioplusplus::DType::Float32);
    ASSERT_EQ(f.Shape(), (std::vector<std::size_t>{2, 2, 2}));
    for (std::size_t i = 0; i < 8; ++i)
        EXPECT_EQ(f.As<float>()[i], static_cast<float>(i));
}

TEST(Exodus, BlockNamesRoundTripThroughCellRegions) {
    // The writer emitted no `eb_names`, so a block name became the reader's
    // synthetic "Block N" on the way back. It is now recovered from the Cell
    // region the reader itself derives from `eb_names`.
    std::string p = mt::temp_path(".e");
    meshioplusplus::Mesh m;
    m.AssignPoints(
        mt::points_from({{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}, {2, 0, 0}, {2, 1, 0}}));
    m.AddCellBlock("triangle", mt::conn_from({{0, 1, 2}}));
    m.AddCellBlock("quad", mt::conn_from({{1, 4, 5, 2}}));
    // Global block-major cell indices: block 0 is cell 0, block 1 is cell 1.
    meshioplusplus::NDArray a(meshioplusplus::DType::Int64, {1});
    a.As<std::int64_t>()[0] = 0;
    m.AddRegion(meshioplusplus::Region("skin", meshioplusplus::RegionKind::Cell, std::move(a)));
    meshioplusplus::NDArray b(meshioplusplus::DType::Int64, {1});
    b.As<std::int64_t>()[0] = 1;
    m.AddRegion(meshioplusplus::Region("body", meshioplusplus::RegionKind::Cell, std::move(b)));

    meshioplusplus::write_exodus(p, m);
    meshioplusplus::Mesh back = meshioplusplus::read_exodus(p);
    std::filesystem::remove(p);

    EXPECT_TRUE(back.HasRegion("skin", meshioplusplus::RegionKind::Cell));
    EXPECT_TRUE(back.HasRegion("body", meshioplusplus::RegionKind::Cell));
    EXPECT_FALSE(back.HasRegion("Block 1", meshioplusplus::RegionKind::Cell));
}

TEST(Exodus, TimeValueComesFromFieldData) {
    // The single step's recorded time was hard-coded 0; `exodus:time` supplies
    // it so one frame of a transient solve can be labelled correctly. A real
    // multi-step writer remains a follow-up (XdmfTimeSeriesWriter's shape).
    std::string p = mt::temp_path(".e");
    meshioplusplus::Mesh m = mt::tri_mesh();
    meshioplusplus::NDArray t(meshioplusplus::DType::Float64, {1});
    t.As<double>()[0] = 2.5;
    m.AddFieldData("exodus:time", std::move(t));
    meshioplusplus::write_exodus(p, m);

    meshioplusplus::MeshMetadata md = meshioplusplus::read_exodus_metadata(p);
    std::filesystem::remove(p);
    ASSERT_EQ(md.mTimeValues.size(), 1u);
    EXPECT_NEAR(md.mTimeValues[0], 2.5, 1e-6);  // stored as NC_FLOAT
}

TEST(Exodus, IsAnOptionsAwareReader) {
    // Registering exodus in registry_readers_ex()/registry_metadata_readers() is
    // what lets any flat binding pass a time step at all; before it, this was
    // false and `--time-step` had nowhere to go.
    EXPECT_TRUE(meshioplusplus::registry_reader_supports_options("exodus"));
}

TEST(Exodus, InfoAndQaRecordsRoundTripWithoutGrowing) {
    meshioplusplus::ExodusInfo info;
    info.mInfoRecords = {"a note", std::string(90, 'n')};
    info.mQaRecords = {{"CUBIT", "15.2", "2024/01/01", "12:00:00"},
                       {std::string(40, 'q'), "1", "2026/12/02", "08:00:00"}};
    const std::string path = mt::temp_path(".e");
    meshioplusplus::write_exodus(path, mt::tri_mesh(), info);
    for (int pass = 0; pass < 2; ++pass) {
        meshioplusplus::ExodusInfo back;
        const meshioplusplus::Mesh mesh = meshioplusplus::read_exodus(path, back);
        ASSERT_EQ(back.mInfoRecords.size(), 2U);
        EXPECT_EQ(back.mInfoRecords[0], "a note");
        EXPECT_EQ(back.mInfoRecords[1], std::string(80, 'n'));  // cut to 80 bytes
        ASSERT_EQ(back.mQaRecords.size(), 2U);
        EXPECT_EQ(back.mQaRecords[0][0], "CUBIT");
        EXPECT_EQ(back.mQaRecords[0][3], "12:00:00");
        EXPECT_EQ(back.mQaRecords[1][0], std::string(32, 'q'));  // cut to 32 bytes
        meshioplusplus::write_exodus(path, mesh, back);          // written back as read
    }
    std::filesystem::remove(path);
}

TEST(Exodus, AssembliesRoundTripByMemberName) {
    meshioplusplus::Mesh mesh = mt::tet_mesh();
    meshioplusplus::NDArray all(meshioplusplus::DType::Int64, {mesh.Cells(0).NumCells()});
    for (std::size_t i = 0; i < all.Size(); ++i)
        all.As<std::int64_t>()[i] = static_cast<std::int64_t>(i);
    mesh.AddRegion(
        meshioplusplus::Region("fuel", meshioplusplus::RegionKind::Cell, 3, 10, std::move(all)));
    meshioplusplus::ExodusInfo info;
    info.mAssemblies = {{"core", 100, 1, {"fuel", "missing"}}, {"top", 200, 16, {"core"}}};
    const std::string path = mt::temp_path(".e");
    meshioplusplus::write_exodus(path, mesh, info);
    meshioplusplus::ExodusInfo back;
    meshioplusplus::read_exodus(path, back);
    ASSERT_EQ(back.mAssemblies.size(), 2U);
    EXPECT_EQ(back.mAssemblies[0].mName, "core");
    EXPECT_EQ(back.mAssemblies[0].mMembers, (std::vector<std::string>{"fuel"}));
    EXPECT_EQ(back.mAssemblies[1].mType, 16);
    EXPECT_EQ(back.mAssemblies[1].mMembers, (std::vector<std::string>{"core"}));
    std::filesystem::remove(path);
}

TEST(Exodus, AssembliesAreRegionsNamedByTheirPath) {
    using meshioplusplus::RegionKind;
    meshioplusplus::Mesh mesh = mt::tet_mesh();
    meshioplusplus::NDArray all(meshioplusplus::DType::Int64, {mesh.Cells(0).NumCells()});
    for (std::size_t i = 0; i < all.Size(); ++i)
        all.As<std::int64_t>()[i] = static_cast<std::int64_t>(i);
    mesh.AddRegion(meshioplusplus::Region("fuel", RegionKind::Cell, 3, 10, std::move(all)));
    meshioplusplus::NDArray inlet(meshioplusplus::DType::Int64, {2});
    inlet.As<std::int64_t>()[0] = 0;
    inlet.As<std::int64_t>()[1] = 1;
    mesh.AddRegion(meshioplusplus::Region("inlet", RegionKind::Point, -1, 5, std::move(inlet)));
    meshioplusplus::ExodusInfo info;
    info.mAssemblies = {{"core", 1, 1, {"fuel"}},
                        {"bcs", 2, 2, {"inlet"}},
                        {"solids", 10, 16, {"core"}},
                        {"sets", 20, 16, {"bcs"}},
                        {"everything", 30, 16, {"core", "bcs"}}};
    const std::string path = mt::temp_path(".e");
    meshioplusplus::write_exodus(path, mesh, info);
    meshioplusplus::ExodusInfo back;
    const meshioplusplus::Mesh read = meshioplusplus::read_exodus(path, back);
    const std::size_t core = read.FindRegion("solids/core", RegionKind::Cell);
    ASSERT_NE(core, meshioplusplus::Mesh::npos);
    EXPECT_EQ(read.Region(core).NumEntries(), mesh.Cells(0).NumCells());
    EXPECT_NE(read.FindRegion("solids", RegionKind::Cell), meshioplusplus::Mesh::npos);
    EXPECT_NE(read.FindRegion("sets/bcs", RegionKind::Point), meshioplusplus::Mesh::npos);
    EXPECT_NE(read.FindRegion("fuel", RegionKind::Cell), meshioplusplus::Mesh::npos);
    // A mixed assembly nothing else lies below is an empty node of the tree.
    ASSERT_TRUE(read.HasFieldData("meshio:tree"));

    // Written back, the derived regions are the assemblies again, not sets.
    meshioplusplus::write_exodus(path, read, back);
    meshioplusplus::ExodusInfo again;
    const meshioplusplus::Mesh second = meshioplusplus::read_exodus(path, again);
    EXPECT_EQ(second.RegionNames(), read.RegionNames());
    ASSERT_EQ(again.mAssemblies.size(), 5U);
    EXPECT_EQ(again.mAssemblies[0].mMembers, (std::vector<std::string>{"fuel"}));
    std::filesystem::remove(path);
}

#endif  // MESHIOPLUSPLUS_HAS_NETCDF
