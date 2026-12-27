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
// Mortar coupling of non-matching surfaces (roadmap 15.11).

// System includes
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <vector>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "meshioplusplus/operations/mortar_interface.hpp"
#include "meshioplusplus/operations/primitives.hpp"
#include "meshioplusplus/operations/surface.hpp"
#include "math_mesh_fixtures.hpp"

using namespace meshioplusplus;
using math_mesh::multiply;
using math_mesh::Point;

namespace {

constexpr double kTurn = 37.0 * M_PI / 180.0;

Mesh turned(const Mesh& rMesh, double Angle) {
    std::vector<double> xyz;
    for (std::size_t i = 0; i < rMesh.NumPoints(); ++i) {
        const Point p = math_mesh::point(rMesh, i);
        xyz.insert(xyz.end(), {std::cos(Angle) * p[0] - std::sin(Angle) * p[1],
                               std::sin(Angle) * p[0] + std::cos(Angle) * p[1], p[2]});
    }
    Mesh out;
    out.AssignPoints(math_mesh::floats(xyz, {xyz.size() / 3, 3}));
    for (const auto cb : rMesh.CellRange())
        out.AddCellBlock(cb.Type(), detail::data_owned_copy(cb.Conn()));
    for (std::size_t r = 0; r < rMesh.NumRegions(); ++r)
        out.AddRegion(rMesh.Region(r));
    return out;
}

std::vector<double> values(const Mesh& rMesh, const std::function<double(const Point&)>& rField) {
    std::vector<double> out;
    for (std::size_t i = 0; i < rMesh.NumPoints(); ++i)
        out.push_back(rField(math_mesh::point(rMesh, i)));
    return out;
}

double sum(const std::vector<double>& rValues) {
    double s = 0.0;
    for (const double v : rValues)
        s += v;
    return s;
}

double linear(const Point& rP) {
    return 2.0 + 3.0 * rP[0] - rP[1] + 0.5 * rP[2];
}

}  // namespace

TEST(MortarInterface, MismatchedSquaresAreExact) {
    // Quads against triangles over the same square, neither a refinement.
    const Mesh slave = rectangle({{5, 4}}, {{2.0, 1.0}}, {{0.0, 0.0, 0.0}}, "quad");
    const Mesh master = math_mesh::jiggled(
        rectangle({{7, 6}}, {{2.0, 1.0}}, {{0.0, 0.0, 0.0}}, "triangle"), 0.03);
    MortarInterfaceOptions o;
    o.mReturnQuadrature = true;
    const MortarInterfaceResult r = mortar_interface(slave, master, o);
    EXPECT_NEAR(r.mOverlapArea, 2.0, 1e-13);
    EXPECT_EQ(r.mNumPartial, 0);
    EXPECT_EQ(r.mNumUncovered, 0);
    EXPECT_EQ(r.mM.mValues.size(), slave.NumPoints());
    const std::vector<double> um = values(master, linear), us = values(slave, linear);
    const std::vector<double> pu = multiply(r.mP, um);
    for (std::size_t i = 0; i < us.size(); ++i)
        EXPECT_NEAR(pu[i], us[i], 1e-13);
    // The integral of any master field: int P u over the slave is 1^T M P u.
    const std::vector<double> wild =
        values(master, [](const Point& rP) { return std::sin(9.0 * rP[0] * rP[1]); });
    const std::vector<double> pw = multiply(r.mP, wild);
    double weights = 0.0, cloud = 0.0;
    for (std::size_t i = 0; i < pw.size(); ++i)
        weights += r.mM.mValues[i] * pw[i];
    EXPECT_NEAR(weights, sum(multiply(r.mD, wild)), 1e-13);
    const double* w = r.mQuadrature.PointData(kMortarWeightName).As<double>();
    for (std::size_t q = 0; q < static_cast<std::size_t>(r.mNumQuadrature); ++q)
        cloud += w[q] * linear(math_mesh::point(r.mQuadrature, q));
    EXPECT_NEAR(cloud, 2.0 * (2.0 + 3.0 - 0.5), 1e-12);
    // Rows are sorted.
    for (std::size_t i = 0; i < pu.size(); ++i)
        for (std::int64_t k = r.mP.mIndptr[i] + 1; k < r.mP.mIndptr[i + 1]; ++k)
            EXPECT_LT(r.mP.mIndices[static_cast<std::size_t>(k - 1)],
                      r.mP.mIndices[static_cast<std::size_t>(k)]);
}

TEST(MortarInterface, StandardBasisHasTheConsistentMass) {
    const Mesh slave = rectangle({{3, 3}}, {{1.0, 1.0}}, {{0.0, 0.0, 0.0}}, "triangle");
    const Mesh master = rectangle({{4, 5}}, {{1.0, 1.0}}, {{0.0, 0.0, 0.0}}, "quad");
    MortarInterfaceOptions o;
    o.mBasis = mortar_basis_from_name("standard");
    const MortarInterfaceResult r = mortar_interface(slave, master, o);
    EXPECT_TRUE(r.mP.mValues.empty());
    // M u_s = D u_m for the linear field on both sides.
    const std::vector<double> a = multiply(r.mM, values(slave, linear));
    const std::vector<double> b = multiply(r.mD, values(master, linear));
    for (std::size_t i = 0; i < a.size(); ++i)
        EXPECT_NEAR(a[i], b[i], 1e-13);
}

TEST(MortarInterface, RotatedAnnularFacesOfTwoSolids) {
    // A sliding interface: the end faces of two rings, one turned by 37
    // degrees, coarse quads against fine triangles. Both tessellate the same
    // ring where their angular divisions meet the same circle, so the overlap
    // is the smaller of the two and everything inside it is exact.
    const Mesh slave = turned(annulus(0.5, 1.0, 24, 3), kTurn);
    const Mesh master = annulus(0.5 * std::cos(M_PI / 48.0) * 0.98, 1.1, 48, 5, 2.0 * M_PI,
                                {{0.0, 0.0, 0.001}}, "triangle");
    const MortarInterfaceResult r = mortar_interface(slave, master);
    EXPECT_GT(r.mOverlapArea / r.mSlaveArea, 0.999);
    const std::vector<double> ones(master.NumPoints(), 1.0);
    for (const double v : multiply(r.mP, ones))
        EXPECT_NEAR(v, 1.0, 1e-13);
    const std::vector<double> flat = multiply(
        r.mP, values(master, [](const Point& rP) { return 3.0 * rP[0] - rP[1]; }));
    const std::vector<double> want =
        values(slave, [](const Point& rP) { return 3.0 * rP[0] - rP[1]; });
    for (std::size_t i = 0; i < want.size(); ++i)
        EXPECT_NEAR(flat[i], want[i], 1e-12);
}

TEST(MortarInterface, RotatedCylinderSkinsConverge) {
    // Hexahedral pipe against another inside it: the walls are Side regions.
    double previous = 0.0;
    for (const std::int64_t n : {16, 32}) {
        const Mesh inner = turned(pipe(0.5, 1.0, 1.0, n, 1, 3), kTurn);
        const Mesh outer = pipe(1.0, 1.5, 1.0, 2 * n + 3, 1, 5);
        MortarInterfaceOptions o;
        o.mSlaveRegion = "outer";
        o.mMasterRegion = "inner";
        const MortarInterfaceResult r = mortar_interface(inner, outer, o);
        EXPECT_EQ(r.mNumUncovered, 0);
        EXPECT_NEAR(r.mOverlapArea / r.mSlaveArea, 1.0, 1e-3);
        const std::vector<double> um = values(outer, linear);
        const std::vector<double> pu = multiply(r.mP, um), us = values(inner, linear);
        double worst = 0.0;
        for (std::size_t i = 0; i < us.size(); ++i) {
            const bool on = r.mP.mIndptr[i + 1] > r.mP.mIndptr[i];
            if (on)
                worst = std::max(worst, std::abs(pu[i] - us[i]));
        }
        if (previous > 0.0) {
            EXPECT_NEAR(previous / worst, 4.0, 1.2);
        }
        previous = worst;
        // Constants stay exact on a curved interface.
        const std::vector<double> ones = multiply(r.mP, std::vector<double>(um.size(), 1.0));
        for (std::size_t i = 0; i < us.size(); ++i)
            if (r.mP.mIndptr[i + 1] > r.mP.mIndptr[i]) {
                EXPECT_NEAR(ones[i], 1.0, 1e-13);
            }
    }
}

TEST(MortarInterface, GapAndPartialCover) {
    const Mesh slave = rectangle({{4, 4}}, {{1.0, 1.0}}, {{0.0, 0.0, 0.0}}, "quad");
    const Mesh half = rectangle({{3, 3}}, {{0.4, 1.0}}, {{0.0, 0.0, 0.02}}, "quad");
    const MortarInterfaceResult r = mortar_interface(slave, half);
    EXPECT_NEAR(r.mOverlapArea, 0.4, 1e-13);
    EXPECT_NEAR(r.mGap, 0.02, 1e-14);
    EXPECT_EQ(r.mNumPartial, 4 * 3);
    EXPECT_EQ(r.mNumUncovered, 5 * 2);
    const std::vector<double> ones = multiply(r.mP, std::vector<double>(half.NumPoints(), 1.0));
    for (std::size_t i = 0; i < ones.size(); ++i)
        EXPECT_NEAR(ones[i], math_mesh::point(slave, i)[0] < 0.6 ? 1.0 : 0.0, 1e-13);
    MortarInterfaceOptions o;
    o.mMaxGap = 0.01;
    EXPECT_EQ(mortar_interface(slave, half, o).mNumPairs, 0);
}

TEST(MortarInterface, RefusesWhatItCannotUse) {
    const Mesh square = rectangle({{2, 2}});
    MortarInterfaceOptions o;
    o.mSlaveRegion = "nowhere";
    EXPECT_THROW(mortar_interface(square, square, o), std::invalid_argument);
    o.mSlaveRegion = "xmin";  // edges, not a surface
    EXPECT_THROW(mortar_interface(square, square, o), std::invalid_argument);
    o.mSlaveRegion.clear();
    o.mNormalAngle = 120.0;
    EXPECT_THROW(mortar_interface(square, square, o), std::invalid_argument);
    EXPECT_THROW(mortar_basis_from_name("triple"), std::invalid_argument);
}
