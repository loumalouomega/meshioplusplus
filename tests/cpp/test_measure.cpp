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
// Elements, dimensions and GD&T (roadmap 7.2); datum alignment (7.3.4).

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "mesh_fixtures.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/operations/measure.hpp"
#include "meshioplusplus/region.hpp"

using namespace meshioplusplus;

namespace {

constexpr double kMsTestPi = 3.14159265358979323846;

// A block of quads, one cell region per face: bottom (z = 0), top, xmin,
// xmax, ymin, ymax. The xmax face leans by `Tilt` radians about its bottom
// edge; the whole block is then rotated about z by `Turn` and moved by `Shift`.
Mesh ms_block(double H, double Tilt, double Turn = 0.0,
              const std::array<double, 3>& rShift = {0.0, 0.0, 0.0}) {
    const double d = H * std::tan(Tilt);
    std::vector<std::vector<double>> pts = {{0, 0, 0}, {2, 0, 0},     {2, 3, 0},     {0, 3, 0},
                                            {0, 0, H}, {2 + d, 0, H}, {2 + d, 3, H}, {0, 3, H}};
    for (auto& r_p : pts) {
        const double x = r_p[0], y = r_p[1];
        r_p[0] = std::cos(Turn) * x - std::sin(Turn) * y + rShift[0];
        r_p[1] = std::sin(Turn) * x + std::cos(Turn) * y + rShift[1];
        r_p[2] += rShift[2];
    }
    Mesh m = mt::make_mesh(
        pts, "quad",
        {{0, 3, 2, 1}, {4, 5, 6, 7}, {0, 4, 7, 3}, {1, 2, 6, 5}, {0, 1, 5, 4}, {3, 7, 6, 2}});
    const char* names[] = {"bottom", "top", "xmin", "xmax", "ymin", "ymax"};
    for (std::int64_t c = 0; c < 6; ++c) {
        NDArray e = NDArray::Uninit(DType::Int64, {std::size_t{1}});
        e.As<std::int64_t>()[0] = c;
        m.AddRegion(Region(names[c], RegionKind::Cell, std::move(e)));
    }
    return m;
}

std::string ms_planes_spec(const std::string& rRest) {
    return R"({"elements": [
        {"name": "A", "fit": "plane", "region": "bottom"},
        {"name": "B", "fit": "plane", "region": "xmax"},
        {"name": "C", "fit": "plane", "region": "ymin"},
        {"name": "T", "fit": "plane", "region": "top"}],)" +
           rRest + "}";
}

// A part whose features have exact answers, one triangle block per region:
//   c0     a cylinder about z, radius 2, z in [-3, 3];
//   c1     the same, its axis through (5, 0, 0);
//   tilted the same, turned by 10 degrees about y and moved to (20, 3, 0);
//   wavy   as c0 at (0, 30, 0), its points alternating at radius 2 -+ 0.01;
//   ball   a sphere of radius 1 about (10, 0, 0);
//   cone   apex (0, 0, 20), opening along +z, half angle 30 degrees;
//   floor  a square in the plane z = -3; wall: one in the plane x = 40.
constexpr double kMsTilt = 10.0 * kMsTestPi / 180.0;

Mesh ms_part() {
    std::vector<std::vector<double>> pts;
    std::vector<std::vector<std::int64_t>> tris;
    std::vector<std::pair<std::string, std::vector<std::int64_t>>> regions;
    auto add = [&](const std::string& rName, const Mesh& rM, auto Move) {
        const auto first = static_cast<std::int64_t>(pts.size());
        for (std::size_t i = 0; i < rM.NumPoints(); ++i) {
            std::array<double, 3> x{};
            for (std::size_t k = 0; k < 3; ++k)
                x[k] = detail::read_double(rM.Points(), 3 * i + k);
            x = Move(x, i);
            pts.push_back({x[0], x[1], x[2]});
        }
        regions.emplace_back(rName, std::vector<std::int64_t>{});
        const auto cells = rM.Cells(0);
        for (std::size_t c = 0; c < cells.NumCells(); ++c) {
            regions.back().second.push_back(static_cast<std::int64_t>(tris.size()));
            tris.push_back({});
            for (std::size_t k = 0; k < 3; ++k)
                tris.back().push_back(first + detail::read_int(cells.Conn(), 3 * c + k));
        }
    };
    using P = std::array<double, 3>;
    const Mesh tube = mt::open_cylinder(24, 6, 2.0, 6.0);
    const Mesh square = mt::make_mesh({{-1, -1, 0}, {1, -1, 0}, {1, 1, 0}, {-1, 1, 0}}, "triangle",
                                      {{0, 1, 2}, {0, 2, 3}});
    add("c0", tube, [](P x, std::size_t) { return x; });
    add("c1", tube, [](P x, std::size_t) { return P{x[0] + 5.0, x[1], x[2]}; });
    add("tilted", tube, [](P x, std::size_t) {
        const double c = std::cos(kMsTilt), s = std::sin(kMsTilt);
        return P{c * x[0] + s * x[2] + 20.0, x[1] + 3.0, c * x[2] - s * x[0]};
    });
    add("wavy", tube, [](P x, std::size_t i) {
        const double r = i % 2 ? 2.01 / 2.0 : 1.99 / 2.0;
        return P{r * x[0], r * x[1] + 30.0, x[2]};
    });
    add("ball", mt::icosphere(2, 1.0), [](P x, std::size_t) { return P{x[0] + 10.0, x[1], x[2]}; });
    add("cone", tube, [](P x, std::size_t) {
        const double h = x[2] + 4.0, r = h * std::tan(kMsTestPi / 6.0) / 2.0;
        return P{r * x[0], r * x[1], 20.0 + h};
    });
    add("floor", square, [](P x, std::size_t) { return P{x[0], x[1], -3.0}; });
    add("wall", square, [](P x, std::size_t) { return P{40.0, x[0], x[1]}; });
    Mesh m = mt::make_mesh(pts, "triangle", tris);
    NDArray label = NDArray::Uninit(DType::Int64, {tris.size()});
    std::int64_t k = 0;
    for (auto& [name, cells] : regions) {
        NDArray e = NDArray::Uninit(DType::Int64, {cells.size()});
        std::copy(cells.begin(), cells.end(), e.As<std::int64_t>());
        for (const std::int64_t c : cells)
            label.As<std::int64_t>()[c] = k;
        ++k;
        m.AddRegion(Region(name, RegionKind::Cell, std::move(e)));
    }
    std::vector<NDArray> blocks;
    blocks.push_back(std::move(label));
    m.AddCellData("segment:patch", std::move(blocks));
    return m;
}

// The elements of `ms_part`, then @p rRest: more elements (they start with a
// comma), the closing bracket, and the other lists.
std::string ms_part_spec(const std::string& rRest) {
    return R"({"elements": [
        {"name": "c0", "fit": "cylinder", "region": "c0"},
        {"name": "c1", "fit": "cylinder", "patch": 1},
        {"name": "tilted", "fit": "auto", "region": "tilted"},
        {"name": "wavy", "fit": "cylinder", "region": "wavy", "tolerance": 0.05, "absolute": true},
        {"name": "ball", "fit": "sphere", "seeds": [[10, 0, 1]], "feature_angle": 40},
        {"name": "cone", "fit": "cone", "region": "cone"},
        {"name": "floor", "fit": "plane", "region": "floor"},
        {"name": "wall", "fit": "plane", "region": "wall"},
        {"name": "o", "point": [0, 0, 0]})" +
           rRest + "}";
}

std::string ms_refusal(const Mesh& rMesh, const std::string& rSpec) {
    try {
        measure(rMesh, rSpec);
    } catch (const std::invalid_argument& r_err) {
        return r_err.what();
    }
    return "accepted";
}

}  // namespace

TEST(Measure, ATiltedSideIsOutOfPerpendicularity) {
    const double tilt = 0.05 * kMsTestPi / 180.0;
    const Mesh block = ms_block(20.0, tilt);
    const MeasureResult r = measure(block, ms_planes_spec(R"(
        "tolerances": [{"name": "perp", "type": "perpendicularity", "feature": "B",
                        "datum": "A", "limit": 0.01},
                       {"name": "par", "type": "parallelism", "feature": "T", "datum": "A",
                        "limit": 0.01},
                       {"name": "flat", "type": "flatness", "feature": "A"}],
        "dimensions": [{"name": "h", "type": "distance", "between": ["A", "T"],
                        "nominal": 20, "tolerance": 0.001},
                       {"name": "ang", "type": "angle", "between": ["A", "B"]}])"));
    ASSERT_EQ(r.mTolerances.size(), 3u);
    EXPECT_NEAR(r.mTolerances[0].mValue, 20.0 * std::tan(tilt), 1e-9);
    EXPECT_FALSE(r.mTolerances[0].mPass);
    EXPECT_NEAR(r.mTolerances[1].mValue, 0.0, 1e-12);
    EXPECT_TRUE(r.mTolerances[1].mPass);
    EXPECT_NEAR(r.mTolerances[2].mValue, 0.0, 1e-12);
    EXPECT_NEAR(r.mDimensions[0].mValue, 20.0, 1e-12);
    EXPECT_TRUE(r.mDimensions[0].mPass);
    EXPECT_NEAR(r.mDimensions[1].mValue, 90.0 - 0.05, 1e-9);
    EXPECT_EQ(r.mNumFail, 1);
    EXPECT_TRUE(r.mMesh.HasFieldData(kMeasureTableName));
    EXPECT_NE(r.mMesh.FindRegion("measure:B", RegionKind::Cell), Mesh::npos);
    EXPECT_EQ(measure_table(r.mMesh).size(), 4u);
}

TEST(Measure, ConstructionsAndAngularity) {
    const Mesh block = ms_block(4.0, 0.0);
    const MeasureResult r = measure(block, ms_planes_spec(R"(
        "tolerances": [{"type": "angularity", "feature": "B", "datum": "A", "basic_angle": 90},
                       {"type": "angularity", "feature": "T", "datum": "A", "basic_angle": 0}])"));
    EXPECT_NEAR(r.mTolerances[0].mValue, 0.0, 1e-12);
    EXPECT_NEAR(r.mTolerances[1].mValue, 0.0, 1e-12);
    // The constructions, on their own spec.
    const MeasureResult c = measure(block, R"({"elements": [
        {"name": "A", "fit": "plane", "region": "bottom"},
        {"name": "B", "fit": "plane", "region": "xmax"},
        {"name": "C", "fit": "plane", "region": "ymin"},
        {"name": "T", "fit": "plane", "region": "top"},
        {"name": "edge", "construct": "intersection", "of": ["A", "B"]},
        {"name": "corner", "construct": "intersection", "of": ["edge", "C"]},
        {"name": "mid", "construct": "mid_plane", "of": ["A", "T"]},
        {"name": "origin", "point": [0, 0, 0]},
        {"name": "p", "construct": "projection", "of": ["origin", "T"]}],
      "dimensions": [{"type": "distance", "between": ["corner", "origin"]},
                     {"type": "distance", "between": ["mid", "A"]},
                     {"type": "distance", "between": ["p", "origin"]},
                     {"type": "distance", "between": ["edge", "origin"]}]})");
    EXPECT_NEAR(c.mDimensions[0].mValue, 2.0, 1e-12);  // the corner (2, 0, 0)
    EXPECT_NEAR(c.mDimensions[1].mValue, 2.0, 1e-12);
    EXPECT_NEAR(c.mDimensions[2].mValue, 4.0, 1e-12);
    EXPECT_NEAR(c.mDimensions[3].mValue, 2.0, 1e-12);
}

TEST(Measure, Refusals) {
    const Mesh block = ms_block(4.0, 0.0);
    EXPECT_THROW(measure(block, "not json"), std::invalid_argument);
    EXPECT_THROW(measure(block, R"({"elements": [{"name": "A", "fit": "plane"}]})"),
                 std::invalid_argument);  // no region
    EXPECT_THROW(measure(block, R"({"elements": [{"name": "A", "fit": "plane", "region": "bottom"},
                                                  {"name": "A", "point": [0, 0, 0]}]})"),
                 std::invalid_argument);  // duplicate
    EXPECT_THROW(measure(block, R"({"elements": [{"name": "A", "fit": "plane", "region": "bottom"},
                                                  {"name": "B", "construct": "axis", "of": "A"}]})"),
                 std::invalid_argument);  // a plane has no axis
    EXPECT_THROW(measure(block, R"({"dimensions": [{"type": "distance", "between": ["X", "Y"]}]})"),
                 std::invalid_argument);
}

TEST(AlignDatums, ABlockLiesOnTheCoordinatePlanes) {
    const Mesh block = ms_block(4.0, 0.0, 0.7, {5.0, -3.0, 2.0});
    const MeasureResult r = measure(block, ms_planes_spec(R"("dimensions": [])"));
    const AlignDatumsResult a = align_datums(r.mMesh, "A", "B", "C");
    const NDArray& p = a.mMesh.Points();
    // bottom (z = 0): points 0-3; xmax: points 1, 2, 5, 6 at x = 0 after the
    // move (B sets X); ymin: points 0, 1, 4, 5 at y = 0.
    for (const std::size_t i : {0u, 1u, 2u, 3u})
        EXPECT_NEAR(p.As<double>()[3 * i + 2], 0.0, 1e-12);
    for (const std::size_t i : {1u, 2u, 5u, 6u})
        EXPECT_NEAR(p.As<double>()[3 * i], 0.0, 1e-12);
    for (const std::size_t i : {0u, 1u, 4u, 5u})
        EXPECT_NEAR(p.As<double>()[3 * i + 1], 0.0, 1e-12);
    const std::vector<MeasureElement> t = measure_table(a.mMesh);
    EXPECT_NEAR(std::fabs(t[0].mDir[2]), 1.0, 1e-12);                      // A's normal is now z
    EXPECT_THROW(align_datums(r.mMesh, "A", "T"), std::invalid_argument);  // parallel
    EXPECT_THROW(align_datums(block, "A", "B"), std::invalid_argument);    // no table
}

TEST(Measure, AnElementIsADeviationReference) {
    const Mesh block = ms_block(4.0, 0.0);
    const MeasureResult r = measure(block, ms_planes_spec(R"("dimensions": [])"));
    const auto [type, params] = measure_element_primitive(measure_element(r.mMesh, "T"));
    EXPECT_EQ(type, 1);
    EXPECT_NEAR(std::fabs(params[5]), 1.0, 1e-12);
    EXPECT_THROW(measure_element(r.mMesh, "nope"), std::invalid_argument);
}

TEST(Measure, ExtendedValidationAndConstructions) {
    const Mesh block = ms_block(4.0, 0.0);

    // Points, plane_through 3 points, plane intersections to lines, line-line intersection & angle,
    // and line projection onto a plane.
    const MeasureResult r = measure(block, R"({"elements": [
        {"name": "p0", "point": [0, 0, 0]},
        {"name": "p1", "point": [2, 0, 0]},
        {"name": "p2", "point": [0, 2, 0]},
        {"name": "A", "fit": "plane", "region": "bottom"},
        {"name": "B", "fit": "plane", "region": "xmax"},
        {"name": "C", "fit": "plane", "region": "ymin"},
        {"name": "pl", "construct": "plane_through", "of": ["p0", "p1", "p2"]},
        {"name": "lx", "construct": "intersection", "of": ["A", "C"]},
        {"name": "ly", "construct": "intersection", "of": ["A", "B"]},
        {"name": "ix", "construct": "intersection", "of": ["lx", "ly"]},
        {"name": "proj_l", "construct": "projection", "of": ["lx", "pl"]}],
      "dimensions": [
        {"name": "d_ix", "type": "distance", "between": ["ix", "p0"]},
        {"name": "a_ll", "type": "angle", "between": ["lx", "ly"]},
        {"name": "a_lp", "type": "angle", "between": ["lx", "pl"]}]})");
    ASSERT_EQ(r.mDimensions.size(), 3u);
    EXPECT_NEAR(r.mDimensions[0].mValue, 2.0, 1e-12);
    EXPECT_NEAR(r.mDimensions[1].mValue, 90.0, 1e-12);
    EXPECT_NEAR(r.mDimensions[2].mValue, 0.0, 1e-12);

    // Spec validation & construction refusal branches.
    const std::vector<std::string> bad_specs = {
        R"({"elements": [{"name": "A", "fit": "bogus", "region": "bottom"}]})",
        R"({"elements": [{"name": "A", "fit": "plane", "patch": 1}]})",
        R"({"elements": [{"name": "A", "fit": "plane", "seeds": "not_a_list"}]})",
        R"({"elements": [{"name": "p", "point": [1, 2]}]})",
        R"({"elements": [{"name": "A", "fit": "plane", "region": "bottom"},
                         {"name": "T", "fit": "plane", "region": "top"},
                         {"name": "bad", "construct": "intersection", "of": ["A", "T"]}]})",
        R"({"elements": [{"name": "p0", "point": [0, 0, 0]},
                         {"name": "p1", "point": [1, 0, 0]},
                         {"name": "p2", "point": [2, 0, 0]},
                         {"name": "pl", "construct": "plane_through", "of": ["p0", "p1", "p2"]}]})",
        R"({"elements": [{"name": "p0", "point": [0, 0, 0]},
                         {"name": "x", "construct": "unknown_op", "of": ["p0"]}]})",
        R"({"elements": [{"name": "p0", "point": [0, 0, 0]}, {"name": "p1", "point": [1, 0, 0]}],
            "dimensions": [{"type": "angle", "between": ["p0", "p1"]}]})",
        R"({"elements": [{"name": "p0", "point": [0, 0, 0]}, {"name": "p1", "point": [1, 0, 0]}],
            "dimensions": [{"type": "bogus", "between": ["p0", "p1"]}]})",
        R"({"elements": [{"name": "p0", "point": [0, 0, 0]}, {"name": "p1", "point": [1, 0, 0]}],
            "dimensions": [{"type": "distance", "between": ["p0", "p1"], "tolerance": 0.1}]})",
        R"({"elements": [{"name": "p0", "point": [0, 0, 0]}, {"name": "p1", "point": [1, 0, 0]}],
            "dimensions": [{"type": "distance", "between": ["p0", "p1"], "nominal": 1.0, "tolerance": -1.0}]})",
        R"({"elements": [{"name": "A", "fit": "plane", "region": "bottom"}],
            "tolerances": [{"type": "flatness"}]})",
        R"({"elements": [{"name": "A", "fit": "plane", "region": "bottom"}],
            "tolerances": [{"type": "perpendicularity", "feature": "A"}]})",
        R"({"elements": [{"name": "A", "fit": "plane", "region": "bottom"}],
            "tolerances": [{"type": "roundness", "feature": "A", "sections": 0}]})",
    };
    for (const std::string& r_spec : bad_specs)
        EXPECT_THROW(measure(block, r_spec), std::invalid_argument) << r_spec;
}

TEST(Measure, RoundFeaturesAndTheirConstructions) {
    const MeasureResult r = measure(ms_part(), ms_part_spec(R"(,
        {"name": "axis", "construct": "axis", "of": "c0"},
        {"name": "centre", "construct": "centre", "of": ["ball"]},
        {"name": "apex", "construct": "apex", "of": ["cone"]}],
      "dimensions": [
        {"name": "d", "type": "diameter", "between": "c0", "nominal": 4, "tolerance": [-0.01, 0.02]},
        {"name": "r", "type": "radius", "between": ["ball"]},
        {"name": "point-line", "type": "distance", "between": ["centre", "axis"]},
        {"name": "line-point", "type": "distance", "between": ["axis", "centre"]},
        {"name": "parallel", "type": "distance", "between": ["c0", "c1"]},
        {"name": "skew", "type": "distance", "between": ["c0", "tilted"]},
        {"name": "point-plane", "type": "distance", "between": ["apex", "floor"]},
        {"name": "plane-point", "type": "distance", "between": ["floor", "o"]},
        {"name": "line-wall", "type": "distance", "between": ["axis", "wall"]},
        {"name": "line-floor", "type": "distance", "between": ["floor", "axis"]},
        {"name": "planes", "type": "distance", "between": ["floor", "wall"]},
        {"name": "angle", "type": "angle", "between": ["tilted", "floor"]}])"));
    ASSERT_EQ(r.mElements.size(), 12u);
    EXPECT_EQ(r.mElements[2].mKind, ElementKind::Cylinder);  // found by "auto"
    EXPECT_EQ(r.mElements[4].mKind, ElementKind::Sphere);
    EXPECT_NEAR(r.mElements[5].mAngleDeg, 30.0, 1e-6);
    const std::vector<double> expected = {4.0,  1.0, 10.0, 10.0, 5.0, 3.0,
                                          23.0, 3.0, 40.0, 0.0,  3.0, 80.0};
    ASSERT_EQ(r.mDimensions.size(), expected.size());
    for (std::size_t k = 0; k < expected.size(); ++k)
        EXPECT_NEAR(r.mDimensions[k].mValue, expected[k], 1e-6) << r.mDimensions[k].mName;
    EXPECT_TRUE(r.mDimensions[0].mPass);
    // The axis meets the floor, and the two planes are not parallel.
    ASSERT_EQ(r.mWarnings.size(), 2u);
    EXPECT_NE(r.mWarnings[0].find("the line meets the plane"), std::string::npos);
    EXPECT_NE(r.mWarnings[1].find("the planes are not parallel"), std::string::npos);
    EXPECT_NE(r.mReportJson.find("the line meets the plane"), std::string::npos);
    // The table keeps every kind, and a fitted surface is a deviation reference.
    for (const auto& [name, type] : std::vector<std::pair<std::string, std::int64_t>>{
             {"wall", 1}, {"ball", 2}, {"c0", 3}, {"cone", 4}})
        EXPECT_EQ(measure_element_primitive(measure_element(r.mMesh, name)).first, type) << name;
    EXPECT_THROW(measure_element_primitive(measure_element(r.mMesh, "axis")),
                 std::invalid_argument);
}

TEST(Measure, FormAndOrientationOfRoundFeatures) {
    const double off = 6.0 * std::sin(kMsTilt);  // an axis of length 6, turned by 10 degrees
    const MeasureResult r = measure(ms_part(), ms_part_spec(R"(],
      "tolerances": [
        {"name": "cylindricity", "type": "cylindricity", "feature": "c0"},
        {"name": "sphericity", "type": "sphericity", "feature": "ball"},
        {"name": "circularity", "type": "circularity", "feature": "wavy", "sections": 7},
        {"name": "round", "type": "circularity", "feature": "c0"},
        {"name": "perp", "type": "perpendicularity", "feature": "tilted", "datum": "floor"},
        {"name": "parallel", "type": "parallelism", "feature": "tilted", "datum": "c0"},
        {"name": "perp-line", "type": "perpendicularity", "feature": "c1", "datum": "wall"},
        {"name": "ang-plane", "type": "angularity", "feature": "tilted", "datum": "floor",
         "basic_angle": 80},
        {"name": "ang-axis", "type": "angularity", "feature": "tilted", "datum": "c0",
         "basic_angle": 10},
        {"name": "par-plane", "type": "parallelism", "feature": "c0", "datum": "wall"},
        {"name": "plane-axis", "type": "perpendicularity", "feature": "floor", "datum": "c0"},
        {"name": "coaxial", "type": "coaxiality", "feature": "c1", "datum": "c0"},
        {"name": "concentric", "type": "concentricity", "feature": "ball", "datum": "c0"},
        {"name": "concentric-point", "type": "concentricity", "feature": "ball", "datum": "o"},
        {"name": "position", "type": "position", "feature": "c1",
         "nominal": {"kind": "cylinder", "point": [0, 0, 0], "dir": [0, 0, 1], "radius": 2}},
        {"name": "position-centre", "type": "position", "feature": "ball",
         "nominal": {"kind": "point", "point": [10, 0, 0.5]}},
        {"name": "profile-ball", "type": "surface_profile", "feature": "ball",
         "nominal": {"kind": "sphere", "point": [10, 0, 0], "radius": 1.1}},
        {"name": "profile-floor", "type": "surface_profile", "feature": "floor",
         "nominal": {"kind": "plane", "point": [0, 0, -2.9], "dir": [0, 0, 2]}}])"));
    const std::vector<double> expected = {0.0, 0.0, 0.02, 0.0,  off,  off,  6.0, 0.0, 0.0,
                                          0.0, 0.0, 10.0, 20.0, 20.0, 10.0, 1.0, 0.2, 0.2};
    ASSERT_EQ(r.mTolerances.size(), expected.size());
    for (std::size_t k = 0; k < expected.size(); ++k)
        EXPECT_NEAR(r.mTolerances[k].mValue, expected[k], 1e-6) << r.mTolerances[k].mName;
}

TEST(Measure, EveryRefusalNamesItsCause) {
    const Mesh part = ms_part();
    const Mesh bare = ms_block(4.0, 0.0);
    const std::string lines = R"(,
        {"name": "l0", "construct": "axis", "of": ["c0"]},
        {"name": "l1", "construct": "axis", "of": ["c1"]})";
    const std::vector<std::pair<std::string, std::string>> elements = {
        {R"({"name": "x", "construct": "intersection", "of": ["l0"]})", "takes 2 element(s)"},
        {R"({"name": "x", "construct": "intersection", "of": ["l0", "wall"]})",
         "the line is parallel to the plane"},
        {R"({"name": "x", "construct": "intersection", "of": ["l0", "l1"]})",
         "the lines are parallel"},
        {R"({"name": "x", "construct": "intersection", "of": ["o", "l1"]})", "takes two planes"},
        {R"({"name": "x", "construct": "apex", "of": ["ball"]})", "takes a cone"},
        {R"({"name": "x", "construct": "centre", "of": ["floor"]})", "takes a sphere"},
        {R"({"name": "x", "construct": "mid_plane", "of": ["l0", "floor"]})", "takes two planes"},
        {R"({"name": "x", "construct": "projection", "of": ["floor", "l0"]})",
         "projects onto a plane"},
        {R"({"name": "x", "construct": "projection", "of": ["l0", "floor"]})",
         "the line is perpendicular to the plane"},
        {R"({"name": "x", "construct": "projection", "of": ["wall", "floor"]})",
         "takes a point or a line"},
        {R"({"name": "x", "construct": "axis", "of": 3})", "'of' must name elements"},
        {R"({"name": "x", "construct": "axis", "of": [3]})", "'of' must name elements"},
        {R"({"name": "x", "construct": 3})", "'construct' must be a string"},
        {R"({"name": "x", "point": ["a", 0, 0]})", "a point is [x, y, z]"},
        {R"({"name": "x"})", "it needs 'fit', 'construct' or 'point'"},
        {R"({"point": [0, 0, 0]})", "every element needs a 'name'"},
        {R"({"name": "x", "fit": "plane", "patch": "a"})", "'patch' is a segment:patch label"},
        {R"({"name": "x", "fit": "plane", "patch": 99})", "no cell carries patch 99"},
        {R"({"name": "x", "fit": "plane", "region": "c0"})", "no plane explains its cells"},
        {R"({"name": "x", "fit": "plane", "region": "c0", "tolerance": "a"})",
         "'tolerance' must be a finite number"},
    };
    for (const auto& [spec, why] : elements)
        EXPECT_NE(ms_refusal(part, ms_part_spec(lines + "," + spec + "]")).find(why),
                  std::string::npos)
            << spec << ms_refusal(part, ms_part_spec(lines + "," + spec + "]"));
    const std::vector<std::pair<std::string, std::string>> checks = {
        {R"("dimensions": 3)", "'dimensions' is a list"},
        {R"("tolerances": 3)", "'tolerances' is a list"},
        {R"("dimensions": [{"type": "distance", "between": ["c0"]}])", "names two elements"},
        {R"("dimensions": [{"type": "diameter", "between": ["floor"]}])",
         "takes a cylinder or a sphere"},
        {R"("dimensions": [{"type": "radius", "between": ["c0"], "nominal": "a"}])",
         "'nominal' must be a number"},
        {R"("tolerances": [{"type": "flatness", "feature": "c0"}])", "takes a measured plane"},
        {R"("tolerances": [{"type": "circularity", "feature": "c0", "sections": 0}])",
         "'sections' must be at least 1"},
        {R"("tolerances": [{"type": "parallelism", "feature": "c0", "datum": "o"}])",
         "the datum must be a plane or an axis"},
        {R"("tolerances": [{"type": "parallelism", "feature": "o", "datum": "c0"}])",
         "the feature must be a plane or an axis"},
        {R"("tolerances": [{"type": "angularity", "feature": "c0", "datum": "floor"}])",
         "needs a 'basic_angle'"},
        {R"("tolerances": [{"type": "coaxiality", "feature": "c0"}])", "needs a 'datum'"},
        {R"("tolerances": [{"type": "coaxiality", "feature": "c0", "datum": "floor"}])",
         "the datum must be an axis or a point"},
        {R"("tolerances": [{"type": "coaxiality", "feature": "ball", "datum": "c0"}])",
         "'coaxiality' takes an axis"},
        {R"("tolerances": [{"type": "concentricity", "feature": "floor", "datum": "c0"}])",
         "'concentricity' takes a centre"},
        {R"("tolerances": [{"type": "cylindricity", "feature": "c0", "limit": -1}])",
         "'limit' must be a number >= 0"},
        {R"("tolerances": [{"type": "position", "feature": "c0"}])", "it needs a 'nominal'"},
        {R"("tolerances": [{"type": "position", "feature": "c0",
             "nominal": {"kind": "blob", "point": [0, 0, 0]}}])",
         "unknown element kind 'blob'"},
        {R"("tolerances": [{"type": "position", "feature": "c0",
             "nominal": {"kind": "line", "point": [0, 0, 0]}}])",
         "a nominal line needs a 'dir'"},
        {R"("tolerances": [{"type": "surface_profile", "feature": "c0",
             "nominal": {"kind": "sphere", "point": [0, 0, 0], "radius": 1}}])",
         "a cylinder cannot be compared with a nominal sphere"},
    };
    for (const auto& [spec, why] : checks)
        EXPECT_NE(ms_refusal(part, ms_part_spec("]," + spec)).find(why), std::string::npos)
            << spec << ms_refusal(part, ms_part_spec("]," + spec));
    EXPECT_NE(ms_refusal(part, "[]").find("the spec is a JSON object"), std::string::npos);
    EXPECT_NE(ms_refusal(part, R"({"elements": 3})").find("'elements' is a list"),
              std::string::npos);
    EXPECT_NE(ms_refusal(bare, R"({"elements": [{"name": "x", "fit": "plane", "patch": 0}]})")
                  .find("needs segment:patch cell data"),
              std::string::npos);
    EXPECT_THROW(measure_element(bare, "x"), std::invalid_argument);
}

TEST(AlignDatums, AnAxisAndAPlaneMeetAtTheOrigin) {
    const MeasureResult r = measure(ms_part(), ms_part_spec("]"));
    const auto moved = [](const AlignDatumsResult& rA, std::size_t K) {
        return measure_table(rA.mMesh).at(K);
    };
    // The cylinder's axis is Z, the wall's normal X, and the axis meets the floor at the origin.
    const AlignDatumsResult a = align_datums(r.mMesh, "c0", "wall", "floor");
    EXPECT_NEAR(std::fabs(moved(a, 7).mPoint[0]), 40.0, 1e-6);  // the wall
    EXPECT_NEAR(moved(a, 6).mPoint[2], 0.0, 1e-6);              // the floor
    EXPECT_NEAR(std::fabs(moved(a, 8).mPoint[2]), 3.0, 1e-6);   // the old origin
    // A point-like element as the origin.
    const AlignDatumsResult b = align_datums(r.mMesh, "floor", "wall", "ball");
    for (const double x : moved(b, 4).mPoint)
        EXPECT_NEAR(x, 0.0, 1e-6);
    EXPECT_THROW(align_datums(r.mMesh, "nope", "wall"), std::invalid_argument);
    EXPECT_THROW(align_datums(r.mMesh, "o", "wall"), std::invalid_argument);
    EXPECT_THROW(align_datums(r.mMesh, "floor", "o"), std::invalid_argument);
    EXPECT_THROW(align_datums(r.mMesh, "c0", "wall", "wall"), std::invalid_argument);
    EXPECT_THROW(align_datums(r.mMesh, "floor", "wall", "floor"), std::invalid_argument);
}
