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
 * @file test_step_ap242.cpp
 * @brief The STEP files read and written without a CAD kernel: AP242 triangles,
 *        assemblies, units, and the callouts `measure` checks a scan against.
 *        The files of OpenCASCADE's own writer are read by
 *        `tests/python/test_step_ap242.py`.
 */

// External includes
#include <gtest/gtest.h>

// System includes
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

// Project includes
#include "mesh_fixtures.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/step.hpp"
#include "meshioplusplus/operations/measure.hpp"

// Project includes (private, not installed)
#include "../../src/cpp/src/detail/step_part21.hpp"

namespace {

using meshioplusplus::BrepInfo;
using meshioplusplus::CadGeometry;
using meshioplusplus::CadReadOptions;
using meshioplusplus::Mesh;
using meshioplusplus::ReadError;
using meshioplusplus::detail::StepCursor;
using meshioplusplus::detail::StepFile;

// A directory of the test's own, gone with it.
class ApTmpDir {
public:
    ApTmpDir() {
        const auto* p_test = testing::UnitTest::GetInstance()->current_test_info();
        mPath = std::filesystem::temp_directory_path() /
                (std::string("mio_ap242_") + p_test->name() + "_" +
                 std::to_string(testing::UnitTest::GetInstance()->random_seed()));
        std::filesystem::create_directories(mPath);
    }
    ~ApTmpDir() {
        std::error_code ignored;
        std::filesystem::remove_all(mPath, ignored);
    }
    ApTmpDir(const ApTmpDir&) = delete;
    ApTmpDir& operator=(const ApTmpDir&) = delete;
    std::string File(const char* pName) const { return (mPath / pName).generic_string(); }

private:
    std::filesystem::path mPath;
};

// Millimetres, and a part's product structure: #20 is its shape.
const char* const kApContext =
    "#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));\n"
    "#2=(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.));\n"
    "#5=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2)) "
    "REPRESENTATION_CONTEXT('',''));\n"
    "#10=PRODUCT('id','Part','',());\n#11=PRODUCT_DEFINITION_FORMATION('','',#10);\n"
    "#12=PRODUCT_DEFINITION('','',#11,$);\n#20=PRODUCT_DEFINITION_SHAPE('','',#12);\n"
    "#21=SHAPE_DEFINITION_REPRESENTATION(#20,#22);\n";

// The unit square, and a face of its two triangles.
const char* const kApSquare =
    "#30=COORDINATES_LIST('',4,((0.,0.,0.),(1.,0.,0.),(0.,1.,0.),(1.,1.,0.)));\n"
    "#31=TRIANGULATED_FACE('',#30,4,((0.,0.,1.)),$,(),((1,2,3),(3,2,4)));\n";

std::string ap_file(const ApTmpDir& rDir, const std::string& rData) {
    const std::string path = rDir.File("part.step");
    std::ofstream(path, std::ios::binary)
        << "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nENDSEC;\nDATA;\n"
        << rData << "ENDSEC;\nEND-ISO-10303-21;\n";
    return path;
}

Mesh ap_read(const std::string& rPath) {
    BrepInfo info;
    CadReadOptions options;
    options.mGeometry = CadGeometry::Tessellated;
    return meshioplusplus::read_step(rPath, info, options);
}

double ap_point(const Mesh& rMesh, std::size_t Row, std::size_t K) {
    return rMesh.Points().As<double>()[3 * Row + K];
}

double ap_max(const Mesh& rMesh, std::size_t K) {
    double out = -1e300;
    for (std::size_t i = 0; i < rMesh.NumPoints(); ++i)
        out = std::max(out, ap_point(rMesh, i, K));
    return out;
}

// A box of 40 x 30 x 10 as six faces, each its own `cad:index`.
Mesh ap_box(double Lift = 0.0) {
    Mesh out = mt::make_mesh({{0, 0, 0}, {40, 0, 0}, {40, 30, 0}, {0, 30, 0},
                              {0, 0, 10}, {40, 0, 10}, {40, 30, 10 + Lift}, {0, 30, 10}},
                             "quad",
                             {{0, 3, 2, 1}, {4, 5, 6, 7}, {0, 1, 5, 4},
                              {1, 2, 6, 5}, {2, 3, 7, 6}, {3, 0, 4, 7}});
    meshioplusplus::NDArray index(meshioplusplus::DType::Int64, {6});
    for (std::int64_t f = 0; f < 6; ++f)
        index.As<std::int64_t>()[f] = f;
    std::vector<meshioplusplus::NDArray> blocks;
    blocks.push_back(std::move(index));
    out.AddCellData("cad:index", std::move(blocks));
    return out;
}

std::string ap_text(const Mesh& rMesh, const char* pName) {
    const auto& r_bytes = rMesh.FieldData(pName);
    std::string out;
    for (std::size_t i = 0; i < r_bytes.Size(); ++i)
        out += static_cast<char>(meshioplusplus::detail::read_int(r_bytes, i));
    return out;
}

}  // namespace

TEST(StepPart21, ReadsEveryKindOfParameter) {
    ApTmpDir dir;
    const StepFile file(ap_file(dir,
                                "#1 = A ( 'it''s \\X2\\00E9\\X0\\ \\X\\E8 \\S\\i ;', -1.5E2, .T., $, "
                                "#2, /* ; */ (1,2), LENGTH_MEASURE(2.) ) ;\n"
                                "#2=( B(1) C('x',#1) );\n"));
    EXPECT_EQ(file.Instances().size(), 2u);
    std::optional<StepCursor> found = file.Args(1, "A");
    ASSERT_TRUE(found);
    EXPECT_FALSE(file.Args(1, "B"));
    StepCursor in = *found;  // in front of the first parameter
    std::string text;
    std::string_view name;
    double real = 0.0;
    std::int64_t ref = 0;
    ASSERT_TRUE(in.Item() && in.String(text));
    EXPECT_EQ(text, "it's \xC3\xA9 \xC3\xA8 \xC3\xA9 ;");
    ASSERT_TRUE(in.Item() && in.Real(real));
    EXPECT_EQ(real, -150.0);
    ASSERT_TRUE(in.Item() && in.Enum(name));
    EXPECT_EQ(name, "T");
    ASSERT_TRUE(in.Item() && in.Unset());
    ASSERT_TRUE(in.Item());
    EXPECT_FALSE(in.Real(real));  // left where it was
    ASSERT_TRUE(in.Ref(ref));
    EXPECT_EQ(ref, 2);
    ASSERT_TRUE(in.Item());
    in.Skip();
    ASSERT_TRUE(in.Item() && in.Real(real));
    EXPECT_EQ(real, 2.0);
    EXPECT_FALSE(in.Item());
    // A part of a complex instance, by its keyword.
    std::optional<StepCursor> part = file.Args(2, "C");
    ASSERT_TRUE(part && part->Item() && part->String(text));
    EXPECT_EQ(text, "x");
}

TEST(StepAp242, ReadsAShellWithItsProductName) {
    ApTmpDir dir;
    const Mesh mesh = ap_read(ap_file(dir, std::string(kApContext) + kApSquare +
                                               "#32=TESSELLATED_SHELL('',(#31),$);\n"
                                               "#22=TESSELLATED_SHAPE_REPRESENTATION('',(#32),#5);\n"));
    EXPECT_EQ(mesh.NumPoints(), 4u);
    ASSERT_EQ(mesh.NumCellBlocks(), 1u);
    EXPECT_EQ(mesh.Cells(0).Type(), "triangle");
    EXPECT_EQ(mesh.Cells(0).NumCells(), 2u);
    ASSERT_EQ(mesh.NumRegions(), 1u);
    EXPECT_EQ(mesh.Region(0).mName, "Part");
    EXPECT_EQ(meshioplusplus::detail::read_int(mesh.CellData("step:face", 0), 0), 31);
}

TEST(StepAp242, ExpandsStripsAndFans) {
    ApTmpDir dir;
    const Mesh mesh = ap_read(ap_file(
        dir, std::string(kApContext) +
                 "#30=COORDINATES_LIST('',5,((0.,0.,0.),(1.,0.,0.),(0.,1.,0.),(1.,1.,0.),"
                 "(0.,2.,0.)));\n"
                 // The point index numbers the face's own points: 1 is the list's 2.
                 "#31=COMPLEX_TRIANGULATED_FACE('',#30,5,(),$,(2,1,4,3,5),((2,1,4,3)),"
                 "((4,3,5)));\n"
                 "#32=TESSELLATED_SHELL('strip',(#31),$);\n"
                 "#22=TESSELLATED_SHAPE_REPRESENTATION('',(#32),#5);\n"));
    EXPECT_EQ(mesh.NumPoints(), 5u);
    EXPECT_EQ(mesh.Cells(0).NumCells(), 3u);
    EXPECT_EQ(mesh.Region(0).mName, "strip");
}

TEST(StepAp242, LengthsAreMillimetres) {
    ApTmpDir dir;
    std::string data = std::string(kApContext) + kApSquare +
                       "#3=(CONVERSION_BASED_UNIT('INCH',#4) LENGTH_UNIT() NAMED_UNIT(*));\n"
                       "#4=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#1);\n"
                       "#6=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#3,#2)) "
                       "REPRESENTATION_CONTEXT('',''));\n"
                       "#22=TESSELLATED_SHAPE_REPRESENTATION('',(#31),#6);\n";
    EXPECT_NEAR(ap_max(ap_read(ap_file(dir, data)), 0), 25.4, 1e-12);
}

TEST(StepAp242, PlacesMappedItems) {
    ApTmpDir dir;
    // The square turned a quarter about z and moved by (10, 0, 5), twice nested.
    const std::string data =
        std::string(kApContext) + kApSquare +
        "#40=CARTESIAN_POINT('',(0.,0.,0.));\n#41=AXIS2_PLACEMENT_3D('',#40,$,$);\n"
        "#42=CARTESIAN_POINT('',(10.,0.,5.));\n#43=DIRECTION('',(0.,0.,1.));\n"
        "#44=DIRECTION('',(0.,1.,0.));\n#45=AXIS2_PLACEMENT_3D('',#42,#43,#44);\n"
        "#50=TESSELLATED_SHAPE_REPRESENTATION('',(#31),#5);\n"
        "#51=REPRESENTATION_MAP(#41,#50);\n#52=MAPPED_ITEM('',#51,#45);\n"
        "#53=MAPPED_ITEM('',#51,#41);\n"
        "#22=SHAPE_REPRESENTATION('',(#52,#53),#5);\n";
    const Mesh mesh = ap_read(ap_file(dir, data));
    EXPECT_EQ(mesh.NumPoints(), 8u);
    EXPECT_EQ(mesh.NumRegions(), 2u);
    EXPECT_NEAR(ap_max(mesh, 0), 10.0, 1e-12);
    EXPECT_NEAR(ap_max(mesh, 1), 1.0, 1e-12);
    EXPECT_NEAR(ap_max(mesh, 2), 5.0, 1e-12);
    // The local x axis is y: point (1, 0, 0) goes to (10, 1, 5).
    EXPECT_NEAR(ap_point(mesh, 1, 1), 1.0, 1e-12);
}

TEST(StepAp242, AnAssemblyThatContainsItselfEnds) {
    ApTmpDir dir;
    const std::string data =
        std::string(kApContext) + kApSquare +
        "#40=CARTESIAN_POINT('',(0.,0.,0.));\n#41=AXIS2_PLACEMENT_3D('',#40,$,$);\n"
        "#51=REPRESENTATION_MAP(#41,#22);\n#52=MAPPED_ITEM('',#51,#41);\n"
        "#22=SHAPE_REPRESENTATION('',(#31,#52),#5);\n";
    EXPECT_EQ(ap_read(ap_file(dir, data)).Cells(0).NumCells(), 2u);
}

TEST(StepAp242, RefusesWhatItCannotTrust) {
    ApTmpDir dir;
    const std::string rep = "#22=TESSELLATED_SHAPE_REPRESENTATION('',(#31),#5);\n";
    for (const char* p_face :
         {"#30=COORDINATES_LIST('',2,((0.,0.,0.),(1.,0.,0.)));\n"
          "#31=TRIANGULATED_FACE('',#30,2,(),$,(),((1,2,3)));\n",
          "#30=COORDINATES_LIST('',3,((0.,0.,0.),(1.,0.,0.),(1.,1.,0.)));\n"
          "#31=TRIANGULATED_FACE('',#30,3,(),$,(1,2,9),((1,2,3)));\n",
          "#30=COORDINATES_LIST('',3,((0.,0.,0.),(1.,0.),(1.,1.,0.)));\n"
          "#31=TRIANGULATED_FACE('',#30,3,(),$,(),((1,2,3)));\n",
          "#31=TRIANGULATED_FACE('',#99,3,(),$,(),((1,2,3)));\n",
          "#31=TRIANGULATED_FACE('',#99);\n"})
        EXPECT_THROW(ap_read(ap_file(dir, std::string(kApContext) + p_face + rep)), ReadError)
            << p_face;
    // A face no shape representation reaches.
    EXPECT_THROW(ap_read(ap_file(dir, std::string(kApContext) + kApSquare)), ReadError);
}

TEST(StepAp242, TheGeometryOptionPicksTheTriangles) {
    ApTmpDir dir;
    const std::string path = dir.File("box.step");
    meshioplusplus::StepWriteOptions write;
    write.mFaces = meshioplusplus::StepFaces::Planar;
    meshioplusplus::write_step(path, ap_box(), write);
    EXPECT_THROW(ap_read(path), ReadError);  // a B-rep only
    write.mFaces = meshioplusplus::StepFaces::Tessellated;
    meshioplusplus::write_step(path, ap_box(), write);
    BrepInfo info;
    CadReadOptions read;
    EXPECT_EQ(meshioplusplus::read_step(path, info, read).Cells(0).NumCells(), 12u);
    EXPECT_EQ(meshioplusplus::cad_geometry_from_name("brep"), CadGeometry::Brep);
    EXPECT_THROW(meshioplusplus::cad_geometry_from_name("mesh"), std::invalid_argument);
}

TEST(StepAp242, WritesTrianglesAndReadsThemBack) {
    ApTmpDir dir;
    const std::string path = dir.File("box.step");
    meshioplusplus::StepWriteOptions write;
    write.mFaces = meshioplusplus::StepFaces::Tessellated;
    const Mesh box = ap_box();
    meshioplusplus::write_step(path, box, write);
    const Mesh back = ap_read(path);
    EXPECT_EQ(back.NumPoints(), 8u);
    EXPECT_EQ(back.Cells(0).NumCells(), 12u);
    EXPECT_EQ(back.Region(0).mName, "solid1");
    // One face per cad:index, two triangles each.
    for (std::size_t c = 0; c < 12; ++c)
        EXPECT_EQ(meshioplusplus::detail::read_int(back.CellData("cad:index", 0), c),
                  static_cast<std::int64_t>(c / 2));
    // An open surface is a shell.
    const Mesh open = mt::make_mesh({{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}}, "quad",
                                    {{0, 1, 2, 3}});
    meshioplusplus::write_step(path, open, write);
    EXPECT_EQ(ap_read(path).Region(0).mName, "shell1");
}

namespace {

// The box above with callouts: datum A at the bottom (face 2 of the file), the
// top parallel to it and flat, and their distance.
std::string ap_box_with_pmi(const ApTmpDir& rDir) {
    const std::string path = rDir.File("box.step");
    meshioplusplus::StepWriteOptions write;
    write.mFaces = meshioplusplus::StepFaces::Tessellated;
    meshioplusplus::write_step(path, ap_box(), write);
    std::ifstream in(path, std::ios::binary);
    std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    in.close();
    const StepFile file(path);
    std::vector<std::int64_t> faces;
    std::int64_t shape = 0, context = 0;
    for (const auto& r_instance : file.Instances()) {
        if (file.Is(r_instance.mId, "TRIANGULATED_FACE"))
            faces.push_back(r_instance.mId);
        if (file.Is(r_instance.mId, "PRODUCT_DEFINITION_SHAPE"))
            shape = r_instance.mId;
        if (file.Is(r_instance.mId, "GEOMETRIC_REPRESENTATION_CONTEXT"))
            context = r_instance.mId;
    }
    auto ref = [](std::int64_t Id) { return "#" + std::to_string(Id); };
    const std::string pds = ref(shape);
    const std::string more =
        "#901=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.CENTI.,.METRE.));\n"
        "#902=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.01),#901);\n"
        "#910=SHAPE_ASPECT('','',"+pds+",.T.);\n#911=SHAPE_ASPECT('','',"+pds+",.T.);\n"
        "#912=DATUM('','',"+pds+",.F.,'A');\n#913=DATUM_FEATURE('','',"+pds+",.T.);\n"
        "#914=SHAPE_ASPECT_RELATIONSHIP('','',#913,#912);\n"
        "#915=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#913,$," + ref(faces[0]) + ");\n"
        "#916=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#910,$," + ref(faces[1]) + ");\n"
        "#917=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#911,$," + ref(faces[0]) + ");\n"
        "#920=FLATNESS_TOLERANCE('flat','',#902,#910);\n"
        "#921=DATUM_REFERENCE_COMPARTMENT('','',"+pds+",.F.,#912,$);\n"
        "#922=DATUM_SYSTEM('','',"+pds+",.F.,(#921));\n"
        "#923=PARALLELISM_TOLERANCE('','',#902,#910,(#922));\n"
        "#930=DIMENSIONAL_LOCATION('linear distance','',#911,#910);\n"
        "#931=(LENGTH_MEASURE_WITH_UNIT() MEASURE_REPRESENTATION_ITEM() "
        "MEASURE_WITH_UNIT(LENGTH_MEASURE(1.),#901) REPRESENTATION_ITEM('nominal value'));\n"
        "#932=SHAPE_DIMENSION_REPRESENTATION('',(#931)," + ref(context) + ");\n"
        "#933=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#930,#932);\n"
        "#934=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(-0.02),#901);\n"
        "#935=TOLERANCE_VALUE(#934,#902);\n#936=PLUS_MINUS_TOLERANCE(#935,#930);\n";
    text.insert(text.rfind("ENDSEC;"), more);
    std::ofstream(path, std::ios::binary) << text;
    return path;
}

}  // namespace

TEST(StepPmi, CalloutsNameTheirFaces) {
    ApTmpDir dir;
    const Mesh mesh = ap_read(ap_box_with_pmi(dir));
    ASSERT_TRUE(mesh.HasFieldData("step:pmi"));
    const std::string text = ap_text(mesh, "step:pmi");
    EXPECT_NE(text.find(R"({"name":"A","region":"pmi:A"})"), std::string::npos) << text;
    EXPECT_NE(text.find(R"("name":"flat","type":"flatness","limit":0.1)"), std::string::npos)
        << text;
    EXPECT_NE(text.find(R"("datums":["A"])"), std::string::npos) << text;
    EXPECT_NE(text.find(R"("nominal":10)"), std::string::npos) << text;
    EXPECT_NE(text.find(R"("lower":-0.2,"upper":0.1)"), std::string::npos) << text;
    ASSERT_TRUE(mesh.HasRegion("pmi:A"));
}

TEST(StepPmi, MeasureChecksTheModelAndAScan) {
    ApTmpDir dir;
    const std::string path = ap_box_with_pmi(dir);
    const auto own = meshioplusplus::measure(ap_read(path), R"({"pmi": true})");
    ASSERT_EQ(own.mDimensions.size(), 1u);
    ASSERT_EQ(own.mTolerances.size(), 2u);
    EXPECT_EQ(own.mNumFail, 0);
    EXPECT_NEAR(own.mDimensions[0].mValue, 10.0, 1e-9);
    EXPECT_NEAR(own.mDimensions[0].mLower, -0.2, 1e-12);
    // A scan whose top is not flat, with no names of its own.
    const std::string spec = R"({"pmi": {"reference": ")" + path + R"("}})";
    const auto scan = meshioplusplus::measure(ap_box(0.4), spec);
    ASSERT_EQ(scan.mTolerances.size(), 2u);
    EXPECT_FALSE(scan.mTolerances[0].mPass);
    EXPECT_GT(scan.mTolerances[0].mValue, 0.1);
    EXPECT_TRUE(scan.mMesh.HasRegion("pmi:A"));
    // A part of the surface: what the scan does not show is skipped, not thrown.
    const Mesh bottom = mt::make_mesh({{0, 0, 0}, {40, 0, 0}, {40, 30, 0}, {0, 30, 0}}, "quad",
                                      {{0, 3, 2, 1}});
    const auto part = meshioplusplus::measure(bottom, spec);
    EXPECT_EQ(part.mTolerances.size(), 0u);
    ASSERT_EQ(part.mSkipped.size(), 3u);
    EXPECT_NE(part.mSkipped[0].second.find("no surface cells"), std::string::npos);
}

TEST(Measure, AnEmptyRegionIsRefused) {
    Mesh mesh = ap_box();
    mesh.AddRegion(meshioplusplus::Region("none", meshioplusplus::RegionKind::Cell,
                                          meshioplusplus::NDArray(meshioplusplus::DType::Int64, {0})));
    EXPECT_THROW(meshioplusplus::measure(
                     mesh, R"({"elements": [{"name": "A", "fit": "plane", "region": "none"}]})"),
                 std::invalid_argument);
}

TEST(StepPmi, MeasureRefusesAReferenceWithoutCallouts) {
    EXPECT_THROW(meshioplusplus::measure(ap_box(), R"({"pmi": true})"), std::invalid_argument);
    EXPECT_THROW(meshioplusplus::measure(ap_box(), R"({"pmi": 3})"), std::invalid_argument);
    EXPECT_THROW(meshioplusplus::measure(ap_box(), R"({"pmi": {"file": "x"}})"),
                 std::invalid_argument);
}

TEST(Measure, LimitsAndNominalPositions) {
    const auto r = meshioplusplus::measure(ap_box(), R"({
        "elements": [{"name": "O", "point": [0, 0, 0]}, {"name": "P", "point": [0.3, 0, 0.4]}],
        "dimensions": [{"name": "low", "type": "distance", "between": ["O", "P"],
                        "nominal": 0.55, "tolerance": [-0.1, 0]},
                       {"name": "high", "type": "distance", "between": ["O", "P"],
                        "nominal": 0.45, "tolerance": [-0.1, 0]}],
        "tolerances": [{"name": "p", "type": "position", "feature": "P", "limit": 1.1,
                        "nominal": {"kind": "point", "point": [0, 0, 0]}}]})");
    EXPECT_TRUE(r.mDimensions[0].mPass);
    EXPECT_FALSE(r.mDimensions[1].mPass);  // above the upper limit
    EXPECT_NEAR(r.mTolerances[0].mValue, 1.0, 1e-12);
    EXPECT_TRUE(r.mTolerances[0].mPass);
    EXPECT_NE(r.mReportJson.find("\"lower\""), std::string::npos);
    for (const char* p_bad :
         {R"({"elements": [{"name": "O", "point": [0, 0, 0]}],
             "dimensions": [{"name": "d", "type": "diameter", "between": "O"}]})",
          R"({"elements": [{"name": "O", "point": [0, 0, 0]}],
             "tolerances": [{"name": "p", "type": "position", "feature": "O"}]})"})
        EXPECT_THROW(meshioplusplus::measure(ap_box(), p_bad), std::invalid_argument);
}
