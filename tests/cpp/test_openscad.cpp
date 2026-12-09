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
