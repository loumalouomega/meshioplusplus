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

#include <gtest/gtest.h>

#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

#if !defined(_WIN32)
#include <sys/stat.h>
#endif

#include "../../src/cpp/src/detail/csg_parser.hpp"
#include "meshioplusplus/brep.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/cad_json.hpp"
#include "meshioplusplus/formats/openscad.hpp"
#include "meshioplusplus/operations/mass_properties.hpp"
#include "meshioplusplus/operations/mesh_cad.hpp"
#include "meshioplusplus/registry.hpp"

namespace {

using namespace meshioplusplus;

struct TempDirGuard {
    std::filesystem::path mDir;
    explicit TempDirGuard(const std::string& rName) {
        mDir = std::filesystem::temp_directory_path() / ("meshio_test_openscad_" + rName);
        std::error_code ec;
        std::filesystem::remove_all(mDir, ec);
        std::filesystem::create_directories(mDir);
    }
    ~TempDirGuard() {
        std::error_code ec;
        std::filesystem::remove_all(mDir, ec);
    }
    std::string WriteFile(const std::string& rName, const std::string& rContent) const {
        const auto path = mDir / rName;
        std::ofstream out(path, std::ios::binary);
        out << rContent;
        return path.string();
    }
};

double mesh_volume(const Mesh& rMesh) {
    return mass_properties(rMesh).mTotal.mMeasure;
}

TEST(OpenScadParser, ResolveSegments) {
    EXPECT_EQ(detail::csg_resolve_segments(10.0, 8.0, std::nullopt, std::nullopt), 8);
    EXPECT_EQ(detail::csg_resolve_segments(10.0, 0.0, 12.0, 2.0), 32);
    EXPECT_EQ(detail::csg_resolve_segments(0.1, 0.0, 120.0, 10.0), 5);
}

TEST(OpenScadParser, ParsesTreeAndPolyhedronFaces) {
    const std::string csg = R"(
        // line comment
        /* block comment */
        group() {
            difference() {
                cube(size = [10, 20, 5], center = true);
                *cylinder($fn = 12, h = 10, r1 = 2, r2 = 2, center = true);
            }
            polyhedron(
                points = [[0,0,0],[1,0,0],[0,1,0],[0,0,1]],
                faces = [[0,2,1],[0,1,3],[1,2,3],[2,0,3]]
            );
        }
    )";
    const auto parsed = detail::parse_csg(csg);
    ASSERT_EQ(parsed.mRoots.size(), 1u);
    EXPECT_EQ(parsed.mRoots[0].mName, "group");
    ASSERT_EQ(parsed.mRoots[0].mChildren.size(), 2u);
    const auto& r_diff = parsed.mRoots[0].mChildren[0];
    EXPECT_EQ(r_diff.mName, "difference");
    ASSERT_EQ(r_diff.mChildren.size(), 2u);
    EXPECT_EQ(r_diff.mChildren[1].mModifier, '*');
    const auto& r_poly = parsed.mRoots[0].mChildren[1];
    EXPECT_EQ(r_poly.mName, "polyhedron");
    ASSERT_EQ(r_poly.mFaces.size(), 4u);
    EXPECT_EQ(r_poly.mFaces[0], (std::vector<std::int64_t>{0, 2, 1}));
}

TEST(OpenScadParser, RejectsEmptyAndMalformed) {
    EXPECT_THROW(detail::parse_csg("   \n// only comment\n"), ReadError);
    EXPECT_THROW(detail::parse_csg(";;;"), ReadError);
}

TEST(OpenScadParser, ValidatesNamesAndCapsStderrBySeverity) {
    EXPECT_TRUE(detail::scad_is_valid_name("wall_thickness"));
    EXPECT_TRUE(detail::scad_is_valid_name("$fn"));
    EXPECT_FALSE(detail::scad_is_valid_name(""));
    EXPECT_FALSE(detail::scad_is_valid_name("1abc"));
    EXPECT_FALSE(detail::scad_is_valid_name("a=b"));

    const std::string err_log =
        "ECHO: line1\n"
        "ECHO: line2\n"
        "WARNING: real warning\n"
        "ECHO: line3\n"
        "ERROR: fatal problem\n";
    std::size_t dropped = 0;
    const auto diags = detail::scad_parse_stderr(err_log, 2, dropped);
    ASSERT_EQ(diags.size(), 2u);
    EXPECT_EQ(dropped, 3u);
    // Survivors preserve file order while prioritizing errors and warnings over echoes.
    EXPECT_EQ(diags[0].mSeverityName, "warning");
    EXPECT_EQ(diags[1].mSeverityName, "error");
}

bool has_warning(const detail::CsgParseResult& rParsed, const std::string& rNeedle) {
    for (const std::string& r_w : rParsed.mWarnings) {
        if (r_w.find(rNeedle) != std::string::npos)
            return true;
    }
    return false;
}

TEST(OpenScadParser, ReadsNumbersStringsBooleansAndModifiers) {
    const auto parsed = detail::parse_csg(R"(
        #cube(size = [1e1, -2.5, +.5], center = true);
        %sphere(r = 1.5E+1, name = "a\"b", flag = false, nothing = undef, up = -3);
        !group() { translate([-1, - 2, 3]) { cube(1); } }
    )");
    ASSERT_EQ(parsed.mRoots.size(), 3u);

    const auto& r_cube = parsed.mRoots[0];
    EXPECT_EQ(r_cube.mModifier, '#');
    ASSERT_NE(r_cube.mParams.at("size").AsVector(), nullptr);
    EXPECT_EQ(*r_cube.mParams.at("size").AsVector(), (std::vector<double>{10.0, -2.5, 0.5}));
    EXPECT_TRUE(r_cube.mParams.at("center").AsBool());

    const auto& r_sphere = parsed.mRoots[1];
    EXPECT_EQ(r_sphere.mModifier, '%');
    EXPECT_NEAR(*r_sphere.mParams.at("r").AsNumber(), 15.0, 1e-12);
    ASSERT_NE(r_sphere.mParams.at("name").AsString(), nullptr);
    EXPECT_EQ(*r_sphere.mParams.at("name").AsString(), "a\"b");
    EXPECT_TRUE(r_sphere.mParams.at("flag").IsBool());
    EXPECT_FALSE(r_sphere.mParams.at("flag").AsBool(true));
    EXPECT_TRUE(r_sphere.mParams.at("nothing").IsNull());
    EXPECT_FALSE(r_sphere.mParams.at("nothing").AsNumber().has_value());
    EXPECT_EQ(r_sphere.mParams.at("nothing").AsString(), nullptr);
    EXPECT_EQ(r_sphere.mParams.at("nothing").AsVector(), nullptr);
    EXPECT_NEAR(*r_sphere.mParams.at("up").AsNumber(), -3.0, 1e-12);

    const auto& r_group = parsed.mRoots[2];
    EXPECT_EQ(r_group.mModifier, '!');
    ASSERT_EQ(r_group.mChildren.size(), 1u);
    const auto& r_move = r_group.mChildren[0];
    EXPECT_EQ(*r_move.mParams.at("#0").AsVector(), (std::vector<double>{-1.0, -2.0, 3.0}));
    ASSERT_EQ(r_move.mChildren.size(), 1u);
    EXPECT_NEAR(*r_move.mChildren[0].mParams.at("#0").AsNumber(), 1.0, 1e-12);
}

TEST(OpenScadParser, FlattensNestedVectorsAndKeepsOddValues) {
    const auto parsed = detail::parse_csg(R"(
        multmatrix(m = [[1, 0, 0, 5], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]) { cube(1); }
        cube(size = [true, false, 2]);
        cube(size = -width);
        cube(size = [1, foo, "s", 2]);
    )");
    ASSERT_EQ(parsed.mRoots.size(), 4u);
    const auto* p_m = parsed.mRoots[0].mParams.at("m").AsVector();
    ASSERT_NE(p_m, nullptr);
    EXPECT_EQ(p_m->size(), 16u);
    EXPECT_EQ((*p_m)[3], 5.0);
    EXPECT_EQ(*parsed.mRoots[1].mParams.at("size").AsVector(), (std::vector<double>{1, 0, 2}));
    // A negated non-number keeps the operand (here an identifier).
    ASSERT_NE(parsed.mRoots[2].mParams.at("size").AsString(), nullptr);
    EXPECT_EQ(*parsed.mRoots[2].mParams.at("size").AsString(), "width");
    EXPECT_EQ(*parsed.mRoots[3].mParams.at("size").AsVector(), (std::vector<double>{1, 2}));
    EXPECT_TRUE(has_warning(parsed, "unexpected vector entry"));
}

TEST(OpenScadParser, RecoversFromStrayAndUnbalancedInput) {
    auto parsed = detail::parse_csg("cube(1); @ cube(2); /* never closed");
    EXPECT_EQ(parsed.mRoots.size(), 2u);
    EXPECT_TRUE(has_warning(parsed, "unexpected character '@'"));

    parsed = detail::parse_csg("cube(1); sphere(r = 2");
    EXPECT_EQ(parsed.mRoots.size(), 1u);
    EXPECT_TRUE(has_warning(parsed, "unbalanced params on sphere"));

    parsed = detail::parse_csg("group() { cube(1);");
    ASSERT_EQ(parsed.mRoots.size(), 1u);
    EXPECT_EQ(parsed.mRoots[0].mChildren.size(), 1u);
    EXPECT_TRUE(has_warning(parsed, "unbalanced block on group"));
}

TEST(OpenScadParser, PolyhedronFaceRowsAcceptAliasesAndDropShortRows) {
    auto parsed = detail::parse_csg(R"(
        polyhedron(points = [[0,0,0],[1,0,0],[0,1,0],[0,0,1]],
                   triangles = [[0,1,2],[0,1],[0,"x",3,1], 7]);
    )");
    ASSERT_EQ(parsed.mRoots.size(), 1u);
    EXPECT_EQ(parsed.mRoots[0].mFaces,
              (std::vector<std::vector<std::int64_t>>{{0, 1, 2}, {0, 3, 1}}));

    parsed = detail::parse_csg("polyhedron(points = [[0,0,0]], polygons = [[0,0,0,0]]);");
    ASSERT_EQ(parsed.mRoots.size(), 1u);
    EXPECT_EQ(parsed.mRoots[0].mFaces.size(), 1u);

    // A scalar where a face list belongs is consumed without faces.
    parsed = detail::parse_csg("polyhedron(points = [[0,0,0]], faces = 5);");
    ASSERT_EQ(parsed.mRoots.size(), 1u);
    EXPECT_TRUE(parsed.mRoots[0].mFaces.empty());
}

TEST(OpenScadParser, LimitsInputSizeAndNesting) {
    EXPECT_THROW(detail::parse_csg(std::string(detail::kCsgMaxBytes + 1, ' ')), ReadError);

    std::string deep_blocks;
    for (int i = 0; i < 300; ++i)
        deep_blocks += "group() {";
    EXPECT_THROW(detail::parse_csg(deep_blocks), ReadError);

    EXPECT_THROW(detail::parse_csg("cube(size = " + std::string(300, '[') + ");"), ReadError);
    EXPECT_THROW(detail::parse_csg("cube(size = " + std::string(300, '-') + "1);"), ReadError);
}

TEST(OpenScadParser, ResolvesSegmentsAtTheEdges) {
    EXPECT_EQ(detail::csg_resolve_segments(1.0, 2.0, std::nullopt, std::nullopt), 3);
    // An unusable $fn falls through to $fa / $fs; unusable $fa / $fs fall back to 12 deg / 2.
    EXPECT_EQ(detail::csg_resolve_segments(1.0, std::nan(""), 0.0, -1.0), 30);
    EXPECT_EQ(detail::csg_resolve_segments(0.0, std::nullopt, std::nullopt, std::nullopt), 5);
    EXPECT_EQ(detail::csg_resolve_segments(std::nan(""), std::nullopt, std::nullopt, std::nullopt),
              5);
    EXPECT_EQ(detail::csg_resolve_segments(1e12, std::nullopt, std::nullopt, std::nullopt),
              1000000);
}

TEST(OpenScadParser, ClassifiesEveryStderrSeverity) {
    const std::string long_line = "ECHO: " + std::string(1000, 'x');
    const std::string log =
        "deprecated: old syntax\n"
        "error: lower case\n"
        "something untagged\n"
        "\n" +
        long_line + "\n";
    std::size_t dropped = 99;
    const auto diags = detail::scad_parse_stderr(log, 10, dropped);
    EXPECT_EQ(dropped, 0u);
    ASSERT_EQ(diags.size(), 4u);
    EXPECT_EQ(diags[0].mSeverityName, "deprecated");
    EXPECT_EQ(diags[0].mMessage, "old syntax");
    EXPECT_EQ(diags[1].mSeverityName, "error");
    EXPECT_EQ(diags[2].mSeverityName, "warning");
    EXPECT_EQ(diags[2].mMessage, "something untagged");
    EXPECT_EQ(diags[3].mSeverityName, "echo");
    EXPECT_EQ(diags[3].mMessage.size(), 400u);
}

TEST(OpenScad, RefusesWithoutACadKernelAndOnBadOptions) {
    TempDirGuard tmp("refusals");
    const std::string csg_path = tmp.WriteFile("cube.csg", "cube(size = 1);\n");
    OpenScadReadOptions bad;
    bad.mUseMaxFn = -1;
    BrepInfo info;
    EXPECT_THROW(read_openscad(csg_path, info, bad), std::invalid_argument);
    if (!cad_read_has_occt())
        EXPECT_THROW(read_openscad(csg_path), Unsupported);
    else
        EXPECT_GT(read_openscad(csg_path).NumPoints(), 0u);
}

TEST(OpenScad, RegistryRecognizesExtensions) {
    EXPECT_EQ(resolve_format("part.scad", ""), "openscad");
    EXPECT_EQ(resolve_format("part.csg", ""), "openscad");
}

TEST(OpenScad, ReadsCsgPrimitivesBooleansAndExtrusions) {
    if (!cad_read_has_occt())
        GTEST_SKIP() << "OpenCASCADE backend not available";

    TempDirGuard tmp("csg_ops");
    // 20x10x5 box (vol=1000) minus a cylinder r=2, h=10 (hole vol = pi*4*5 = 62.83185)
    // Analytic volume = 1000 - 20*pi ~= 937.168
    const std::string csg_path = tmp.WriteFile("bracket.csg", R"(
        group() {
            difference() {
                cube(size = [20, 10, 5], center = true);
                cylinder($fn = 32, h = 10, r1 = 2, r2 = 2, center = true);
            }
        }
    )");

    BrepInfo brep;
    OpenScadReadOptions opts;
    opts.mCad.mDeflection = 0.05;
    const Mesh mesh = read_openscad(csg_path, brep, opts);
    EXPECT_GT(mesh.NumPoints(), 0u);
    EXPECT_FALSE(brep.mFaces.empty());
    EXPECT_NEAR(mesh_volume(mesh), 1000.0 - 20.0 * 3.14159265358979323846, 2.0);

    // Downstream CAD operations: write_cad_json + mesh_cad_surface
    const std::string cad_json_path = (tmp.mDir / "bracket.cad.json").string();
    write_cad_json(cad_json_path, mesh, brep);
    EXPECT_TRUE(std::filesystem::exists(cad_json_path));

    MeshCadSurfaceOptions mcad_opts;
    mcad_opts.mTargetSize = 2.0;
    const auto mcad_res = mesh_cad_surface(brep, mcad_opts);
    EXPECT_GT(mcad_res.mMesh.NumPoints(), 0u);
    EXPECT_EQ(mcad_res.mNumFailed, 0);
}

TEST(OpenScad, FacetedCylinderAndPolyhedronAndExtrudes) {
    if (!cad_read_has_occt())
        GTEST_SKIP() << "OpenCASCADE backend not available";

    TempDirGuard tmp("csg_shapes");
    // Hexagonal prism ($fn = 6 <= default use_max_fn=16): exact volume = (3*sqrt(3)/2) * r^2 * h
    const std::string hex_path = tmp.WriteFile("hex.csg", R"(
        cylinder($fn = 6, h = 10, r1 = 4, r2 = 4, center = false);
    )");
    BrepInfo hex_brep;
    const Mesh hex_mesh = read_openscad(hex_path, hex_brep);
    // 6 side faces + 2 caps = 8 planar faces
    EXPECT_EQ(hex_brep.mFaces.size(), 8u);
    EXPECT_NEAR(mesh_volume(hex_mesh), 1.5 * std::sqrt(3.0) * 16.0 * 10.0, 1e-2);

    // Polyhedron (unit tetrahedron, volume = 1/6)
    const std::string tet_path = tmp.WriteFile("tet.csg", R"(
        polyhedron(
            points = [[0,0,0],[1,0,0],[0,1,0],[0,0,1]],
            faces = [[0,2,1],[0,1,3],[1,2,3],[2,0,3]]
        );
    )");
    BrepInfo tet_brep;
    const Mesh tet_mesh = read_openscad(tet_path, tet_brep);
    EXPECT_EQ(tet_brep.mFaces.size(), 4u);
    EXPECT_NEAR(mesh_volume(tet_mesh), 1.0 / 6.0, 1e-4);

    // linear_extrude of a 4x5 square by height 3 -> volume 60
    const std::string lin_path = tmp.WriteFile("lin.csg", R"(
        linear_extrude(height = 3, center = true) {
            square(size = [4, 5], center = true);
        }
    )");
    BrepInfo lin_brep;
    const Mesh lin_mesh = read_openscad(lin_path, lin_brep);
    EXPECT_NEAR(mesh_volume(lin_mesh), 60.0, 1e-2);

    // rotate_extrude of a 2x4 rectangle at radius [3, 5] -> volume = pi*(5^2 - 3^2)*4 = 64*pi
    const std::string rev_path = tmp.WriteFile("rev.csg", R"(
        rotate_extrude(angle = 360) {
            polygon(points = [[3, 0], [5, 0], [5, 4], [3, 4]]);
        }
    )");
    BrepInfo rev_brep;
    OpenScadReadOptions rev_opts;
    rev_opts.mCad.mDeflection = 0.02;
    const Mesh rev_mesh = read_openscad(rev_path, rev_brep, rev_opts);
    EXPECT_NEAR(mesh_volume(rev_mesh), 64.0 * 3.14159265358979323846, 2.0);
}

TEST(OpenScad, TransformsAndGracefulSkipWarnings) {
    if (!cad_read_has_occt())
        GTEST_SKIP() << "OpenCASCADE backend not available";

    TempDirGuard tmp("csg_xform");
    // Scale 2x2x2 of a 1x1x1 cube -> volume 8, plus an unsupported hull() that warns
    const std::string path = tmp.WriteFile("xform.csg", R"(
        group() {
            color([1, 0, 0, 1]) {
                translate(v = [5, 0, 0]) {
                    scale(v = [2, 2, 2]) {
                        cube(size = 1, center = true);
                    }
                }
            }
            hull() { cube(size = 1); }
        }
    )");
    BrepInfo brep;
    const Mesh mesh = read_openscad(path, brep);
    EXPECT_NEAR(mesh_volume(mesh), 8.0, 1e-3);
    EXPECT_NE(brep.mExtra.find("warnings"), std::string::npos);
    EXPECT_NE(brep.mExtra.find("hull"), std::string::npos);
}

constexpr double kTestPi = 3.14159265358979323846;

Mesh read_csg_text(const TempDirGuard& rTmp, const std::string& rCsg, BrepInfo& rBrep,
                   double Deflection = 0.01) {
    const std::string path = rTmp.WriteFile("case.csg", rCsg);
    OpenScadReadOptions opts;
    opts.mCad.mDeflection = Deflection;
    return read_openscad(path, rBrep, opts);
}

TEST(OpenScad, AnalyticPrimitivesMatchTheirClosedFormVolumes) {
    if (!cad_read_has_occt())
        GTEST_SKIP() << "OpenCASCADE backend not available";

    TempDirGuard tmp("analytic");
    struct Case {
        const char* mCsg;
        double mVolume;
    };
    const Case cases[] = {
        // Sphere beyond the faceting threshold: 4/3 pi r^3.
        {"sphere($fn = 64, r = 2);", 4.0 / 3.0 * kTestPi * 8.0},
        // A tapered cylinder is an analytic cone frustum: pi h / 3 (r1^2 + r1 r2 + r2^2).
        {"cylinder($fn = 64, h = 6, r1 = 3, r2 = 1);", kTestPi * 6.0 / 3.0 * (9.0 + 3.0 + 1.0)},
        // Diameter forms, centred, above the threshold: pi r^2 h.
        {"cylinder($fn = 48, h = 4, d = 4, center = true);", kTestPi * 4.0 * 4.0},
        // Diameter spellings, a profile in a group, and a unit scale vector.
        {"sphere($fn = 64, d = 4);", 4.0 / 3.0 * kTestPi * 8.0},
        {"cylinder($fn = 64, h = 6, d1 = 6, d2 = 2);", kTestPi * 6.0 / 3.0 * (9.0 + 3.0 + 1.0)},
        {"linear_extrude(h = 2) { circle(d = 4, $fn = 64); }",
         2.0 * 0.5 * 64.0 * 4.0 * std::sin(2.0 * kTestPi / 64.0)},
        {"linear_extrude(height = 2, scale = [1, 1]) { group() { square([2, 2]); } }", 8.0},
        // Positional cube size, then an off-centre box.
        {"cube(3);", 27.0},
        {"cube(size = [1, 2, 3], center = true);", 6.0},
        // A circle profile extruded to height 2 is a 64-gon prism.
        {"linear_extrude(height = 2) { circle(r = 2, $fn = 64); }",
         2.0 * 0.5 * 64.0 * 4.0 * std::sin(2.0 * kTestPi / 64.0)},
        // A half revolution of a 2 x 4 rectangle around z.
        {"rotate_extrude(angle = 180) { polygon(points = [[3, 0], [5, 0], [5, 4], [3, 4]]); }",
         32.0 * kTestPi},
    };
    for (const Case& r_case : cases) {
        SCOPED_TRACE(r_case.mCsg);
        BrepInfo brep;
        const Mesh mesh = read_csg_text(tmp, r_case.mCsg, brep);
        EXPECT_FALSE(brep.mFaces.empty());
        EXPECT_NEAR(mesh_volume(mesh), r_case.mVolume, 0.02 * r_case.mVolume);
    }
}

TEST(OpenScad, BooleansAndTransformsKeepTheirVolumes) {
    if (!cad_read_has_occt())
        GTEST_SKIP() << "OpenCASCADE backend not available";

    TempDirGuard tmp("booleans");
    struct Case {
        const char* mCsg;
        double mVolume;
    };
    const Case cases[] = {
        {"intersection() { cube(2); translate([1, 1, 1]) { cube(2); } }", 1.0},
        {"union() { cube(1); translate([3, 0, 0]) { cube(1); } }", 2.0},
        {"difference() { cube(4); translate([1, 1, -1]) { cube([1, 1, 6]); }"
         " translate([2.5, 2.5, -1]) { cube([1, 1, 6]); } }",
         64.0 - 4.0 * 2.0},
        // Rotations: axis-angle, Euler vector and the positional spelling stay rigid.
        {"rotate(a = 90, v = [0, 1, 0]) { cube([1, 2, 3]); }", 6.0},
        {"rotate(a = [10, 20, 30]) { cube([1, 2, 3]); }", 6.0},
        {"rotate(45) { cube([1, 2, 3]); }", 6.0},
        // A mirror flips handedness; a general scale and a matrix go through the affine path.
        {"mirror(v = [1, 0, 0]) { translate([1, 0, 0]) { cube(1); } }", 1.0},
        {"scale(v = [1, 2, 3]) { cube(1); }", 6.0},
        {"scale(2) { cube(1); }", 8.0},
        {"multmatrix(m = [[1, 0, 0, 2], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]) { cube(1); }",
         1.0},
        {"multmatrix(m = [[2, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]) { cube(1); }",
         2.0},
        {"render() { color(\"red\") { cube(1); } }", 1.0},
    };
    for (const Case& r_case : cases) {
        SCOPED_TRACE(r_case.mCsg);
        BrepInfo brep;
        const Mesh mesh = read_csg_text(tmp, r_case.mCsg, brep);
        EXPECT_NEAR(mesh_volume(mesh), r_case.mVolume, 1e-3 * r_case.mVolume + 1e-6);
    }
}

TEST(OpenScad, SkippedConstructsWarnAndTheRestStillImports) {
    if (!cad_read_has_occt())
        GTEST_SKIP() << "OpenCASCADE backend not available";

    TempDirGuard tmp("skips");
    const std::string tetra_points = "points = [[0,0,0],[1,0,0],[0,1,0],[0,0,1]]";
    struct Case {
        std::string mBad;
        const char* mWarning;
    };
    const std::vector<Case> cases = {
        {"sphere(r = 0);", "sphere with unparseable radius"},
        {"cylinder(h = 0, r = 1);", "cylinder with unparseable height"},
        {"cylinder(h = 1);", "cylinder with unparseable radii"},
        {"cube(size = [0, 1, 1]);", "cube with non-positive/unparseable size"},
        {"sphere($fn = 6, r = 1);", "is faceted in OpenSCAD -- importing analytic"},
        {"cylinder($fn = 6, h = 2, r1 = 2, r2 = 1);", "tapered cylinder with 6 segments"},
        {"linear_extrude(height = 0) { square(1); }", "linear_extrude() with non-positive"},
        {"linear_extrude(height = 1, twist = 90) { square(1); }", "twist is not supported"},
        {"linear_extrude(height = 1, scale = 2) { square(1); }", "non-identity scale"},
        {"linear_extrude(height = 1) { hull() { cube(1); } }", "linear_extrude() of hull"},
        {"linear_extrude(height = 1) { square(1); square(2); }", "with 2 children"},
        {"linear_extrude(height = 1) { square(0); }", "square() with non-positive"},
        {"linear_extrude(height = 1) { circle(r = 0); }", "circle() with non-positive"},
        {"linear_extrude(height = 1) { polygon(points = [[0,0],[1,0]]); }",
         "polygon() with <3 points"},
        {"linear_extrude(height = 1) { polygon(points = [[0,0],[1,0],[0,1]], paths = [[0,1,2]]); }",
         "polygon() with paths="},
        {"rotate_extrude(angle = 0) { square(1); }", "non-finite/zero angle"},
        {"polyhedron(" + tetra_points + ", faces = [[0,1,2]]);", "polyhedron with <4 faces"},
        {"polyhedron(points = [[0,0,0],[1,0,0],[0,1,0]], faces = [[0,1,2]]);",
         "polyhedron with <4 points"},
        {"polyhedron(" + tetra_points + ", faces = [[0,2,1],[0,1,3],[1,2,3],[2,0,9]]);",
         "out-of-range face index"},
        {"polygon(points = [[0,0],[1,0],[0,1]]);", "polygon() is not supported"},
        {"text(\"x\");", "text() is not supported"},
        {"minkowski() { cube(1); cube(1); }", "minkowski() is not supported"},
        {"*cube(1);", "disabled (*cube)"},
        {"!cube(1);", "show-only (!cube)"},
        {"scale() { cube(1); }", "scale with unparseable parameters"},
        {"rotate(a = 90, v = [0, 0, 0]) { cube(1); }", "rotate with unparseable parameters"},
        {"mirror(v = [0, 0, 0]) { cube(1); }", "mirror with unparseable parameters"},
        {"translate(v = \"x\") { cube(1); }", "translate with unparseable parameters"},
        {"multmatrix(m = [1, 2]) { cube(1); }", "multmatrix with unparseable parameters"},
        {"difference() { }", "difference() with no children"},
        {"difference() { *cube(1); cube(1); }", "difference() base child was skipped"},
        {"union() { *cube(1); }", "every child was skipped"},
    };
    for (const Case& r_case : cases) {
        SCOPED_TRACE(r_case.mBad);
        BrepInfo brep;
        // A solid cube keeps the document non-empty so only the construct under test warns.
        const Mesh mesh =
            read_csg_text(tmp, "group() { cube(size = 1); " + r_case.mBad + " }", brep);
        EXPECT_FALSE(brep.mFaces.empty());
        EXPECT_NE(brep.mExtra.find(r_case.mWarning), std::string::npos) << brep.mExtra;
    }

    // Nothing buildable at all is an error, not an empty mesh.
    BrepInfo none;
    EXPECT_THROW(read_csg_text(tmp, "sphere(r = 0);", none), ReadError);
}

#if !defined(_WIN32)
TEST(OpenScad, SubprocessErrorsAndTimeoutWithStub) {
    if (!cad_read_has_occt())
        GTEST_SKIP() << "OpenCASCADE backend not available";

    TempDirGuard tmp("stubs");
    const std::string scad_path = tmp.WriteFile("m.scad", "cube(10);\n");

    const std::string fail_stub =
        tmp.WriteFile("fail.sh", "#!/bin/sh\necho 'ERROR: syntax' >&2\nexit 1\n");
    chmod(fail_stub.c_str(), 0755);
    OpenScadReadOptions fail_opts;
    fail_opts.mBinary = fail_stub;
    BrepInfo info;
    EXPECT_THROW(read_openscad(scad_path, info, fail_opts), ReadError);

    const std::string slow_stub = tmp.WriteFile("slow.sh", "#!/bin/sh\nsleep 5\n");
    chmod(slow_stub.c_str(), 0755);
    OpenScadReadOptions slow_opts;
    slow_opts.mBinary = slow_stub;
    slow_opts.mTimeoutMs = 150;
    EXPECT_THROW(read_openscad(scad_path, info, slow_opts), ReadError);

    // Invalid -D name and invalid backend
    OpenScadReadOptions bad_opts;
    bad_opts.mBinary = fail_stub;
    bad_opts.mDefines.emplace_back("bad=name", "1");
    EXPECT_THROW(read_openscad(scad_path, info, bad_opts), std::invalid_argument);

    OpenScadReadOptions bad_backend;
    bad_backend.mBinary = fail_stub;
    bad_backend.mBackend = "invalid_engine";
    EXPECT_THROW(read_openscad(scad_path, info, bad_backend), std::invalid_argument);
}

TEST(OpenScad, ScadEvaluationThroughAStubBinary) {
    if (!cad_read_has_occt())
        GTEST_SKIP() << "OpenCASCADE backend not available";

    TempDirGuard tmp("stub_eval");
    const std::string scad_path = tmp.WriteFile("m.scad", "cube(10);\n");
    const std::string args_log = (tmp.mDir / "args.txt").string();
    // The stub records how it was called, floods stderr past the diagnostic cap, and writes a
    // 2 x 2 x 2 cube to the file named after -o.
    const std::string stub =
        tmp.WriteFile("ok.sh",
                      "#!/bin/sh\n"
                      "echo \"$@\" > '" +
                          args_log +
                          "'\n"
                          "echo \"$OPENSCADPATH\" >> '" +
                          args_log +
                          "'\n"
                          "i=0\n"
                          "while [ $i -lt 60 ]; do echo \"ECHO: line $i\" >&2; "
                          "i=$((i+1)); done\n"
                          "echo 'WARNING: stub warning' >&2\n"
                          "printf 'WARNING: tab\\there back\\\\slash \\\"q\\\" cr\\rend\\n' >&2\n"
                          "while [ $# -gt 0 ]; do\n"
                          "  if [ \"$1\" = \"-o\" ]; then out=\"$2\"; fi\n"
                          "  shift\n"
                          "done\n"
                          "printf 'cube(size = 2);\\n' > \"$out\"\n");
    chmod(stub.c_str(), 0755);

    OpenScadReadOptions opts;
    opts.mBinary = stub;
    opts.mBackend = "Manifold";
    opts.mDefines.emplace_back("w", "1");
    opts.mDefines.emplace_back("label", "\"x\"");
    opts.mLibraryPaths = {"/opt/libA", "", "/opt/libB"};
    BrepInfo brep;
    const Mesh mesh = read_openscad(scad_path, brep, opts);
    EXPECT_NEAR(mesh_volume(mesh), 8.0, 1e-3);
    EXPECT_NE(brep.mExtra.find("openscad warning: stub warning"), std::string::npos) << brep.mExtra;
    EXPECT_NE(brep.mExtra.find("more diagnostic(s) not shown"), std::string::npos) << brep.mExtra;
    // Tab, backslash, quote and carriage return in a diagnostic are JSON-escaped.
    EXPECT_NE(brep.mExtra.find("tab\\there back\\\\slash"), std::string::npos) << brep.mExtra;
    EXPECT_NE(brep.mExtra.find("cr\\rend"), std::string::npos) << brep.mExtra;

    std::ifstream in(args_log);
    std::string argv_line;
    std::string path_line;
    std::getline(in, argv_line);
    std::getline(in, path_line);
    EXPECT_NE(argv_line.find("--backend=manifold"), std::string::npos) << argv_line;
    EXPECT_NE(argv_line.find("-D w=1"), std::string::npos) << argv_line;
    EXPECT_NE(argv_line.find("-D label=\"x\""), std::string::npos) << argv_line;
    EXPECT_EQ(path_line.rfind("/opt/libA:/opt/libB", 0), 0u) << path_line;

    // The binary can also be named through the environment.
    OpenScadReadOptions env_opts;
    ASSERT_EQ(setenv("OPENSCAD_BINARY", stub.c_str(), 1), 0);
    ASSERT_EQ(setenv("OPENSCAD_BACKEND", "cgal", 1), 0);
    EXPECT_TRUE(openscad_available());
    BrepInfo env_brep;
    const Mesh env_mesh = read_openscad(scad_path, env_brep, env_opts);
    unsetenv("OPENSCAD_BINARY");
    unsetenv("OPENSCAD_BACKEND");
    {
        std::ifstream env_in(args_log);
        std::string env_argv;
        std::getline(env_in, env_argv);
        EXPECT_NE(env_argv.find("--backend=cgal"), std::string::npos) << env_argv;
    }
    EXPECT_NEAR(mesh_volume(env_mesh), 8.0, 1e-3);
    EXPECT_TRUE(openscad_available(stub));
    EXPECT_FALSE(openscad_available((tmp.mDir / "missing").string()));
}

TEST(OpenScad, ScadEvaluationFailuresAreNamed) {
    if (!cad_read_has_occt())
        GTEST_SKIP() << "OpenCASCADE backend not available";

    TempDirGuard tmp("stub_fail");
    const std::string scad_path = tmp.WriteFile("m.scad", "cube(10);\n");
    const std::string quiet_stub = tmp.WriteFile("quiet.sh", "#!/bin/sh\nexit 0\n");
    chmod(quiet_stub.c_str(), 0755);

    BrepInfo info;
    // No binary on disk or on PATH.
    OpenScadReadOptions missing;
    missing.mBinary = (tmp.mDir / "missing").string();
    EXPECT_THROW(read_openscad(scad_path, info, missing), Unsupported);
    // The script itself is absent.
    OpenScadReadOptions quiet;
    quiet.mBinary = quiet_stub;
    EXPECT_THROW(read_openscad((tmp.mDir / "absent.scad").string(), info, quiet), ReadError);
    // A failing run reports the tail of a long log.
    const std::string noisy_stub = tmp.WriteFile(
        "noisy.sh",
        "#!/bin/sh\ni=0\nwhile [ $i -lt 300 ]; do echo \"ERROR: line $i padding padding\" >&2; "
        "i=$((i+1)); done\nexit 3\n");
    chmod(noisy_stub.c_str(), 0755);
    OpenScadReadOptions noisy;
    noisy.mBinary = noisy_stub;
    try {
        read_openscad(scad_path, info, noisy);
        FAIL() << "a failing run must throw";
    } catch (const ReadError& rErr) {
        EXPECT_NE(std::string(rErr.what()).find("exited with code 3"), std::string::npos);
        EXPECT_NE(std::string(rErr.what()).find("line 299"), std::string::npos);
    }
    // The process succeeds but writes no .csg.
    EXPECT_THROW(read_openscad(scad_path, info, quiet), ReadError);
    // A missing .csg input.
    EXPECT_THROW(read_openscad((tmp.mDir / "absent.csg").string(), info, quiet), ReadError);
}
#endif

TEST(OpenScad, LiveOpenscadScriptEvaluation) {
    if (!cad_read_has_occt())
        GTEST_SKIP() << "OpenCASCADE backend not available";
    if (!openscad_available())
        GTEST_SKIP() << "openscad executable not installed";

    TempDirGuard tmp("live_scad");
    tmp.WriteFile("dims.scad", "hole_r = 2;\n");
    const std::string scad_path = tmp.WriteFile("part.scad", R"(
        include <dims.scad>
        w = 10;
        difference() {
            cube([w, 10, 5], center = true);
            cylinder(h = 10, r = hole_r, $fn = 32, center = true);
        }
    )");

    BrepInfo brep;
    OpenScadReadOptions opts;
    opts.mCad.mDeflection = 0.05;
    opts.mDefines.emplace_back("w", "20");
    const Mesh mesh = read_openscad(scad_path, brep, opts);
    EXPECT_FALSE(brep.mFaces.empty());
    // w overridden to 20 -> 20*10*5 - pi*2^2*5 ~= 937.168
    EXPECT_NEAR(mesh_volume(mesh), 1000.0 - 20.0 * 3.14159265358979323846, 2.0);
}

}  // namespace
