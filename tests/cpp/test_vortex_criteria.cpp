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
// Vortex criteria and wall shear stress in one pass (roadmap 15.7).

// System includes
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <vector>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "meshioplusplus/operations/primitives.hpp"
#include "meshioplusplus/operations/side_data.hpp"
#include "meshioplusplus/operations/vortex_criteria.hpp"
#include "math_mesh_fixtures.hpp"

using namespace meshioplusplus;
using math_mesh::jiggled;
using math_mesh::Point;
using math_mesh::sample;

namespace {

Mesh channel(const char* pType = "tetra") {
    return jiggled(box({{4, 4, 6}}, {{1.0, 1.0, 1.0}}, {{0.0, 0.0, 0.0}}, pType), 0.03);
}

}  // namespace

TEST(VortexCriteria, RigidRotationWithAxialFlow) {
    // u = (-w y, w x, c): Omega alone. Q = w^2, lambda2 = -w^2, |curl| = 2 w.
    const double w = 1.5, c = 0.7;
    Mesh m = channel();
    sample(m, "u", 3, [&](const Point& rP) {
        return std::vector<double>{-w * rP[1], w * rP[0], c};
    });
    VortexCriteriaOptions o;
    o.mVelocityField = "u";
    const VortexCriteriaResult r = vortex_criteria(m, o);
    EXPECT_EQ(r.mNumSkipped, 0);
    const std::size_t n = m.Cells(0).NumCells();
    for (std::size_t i = 0; i < n; ++i) {
        EXPECT_NEAR(r.mMesh.CellData(kVortexQName, 0).As<double>()[i], w * w, 1e-12);
        EXPECT_NEAR(r.mMesh.CellData(kVortexLambda2Name, 0).As<double>()[i], -w * w, 1e-12);
        EXPECT_NEAR(r.mMesh.CellData(kVortexDeltaName, 0).As<double>()[i],
                    std::pow(w * w / 3.0, 3), 1e-12);
        EXPECT_NEAR(r.mMesh.CellData(kVortexEnstrophyName, 0).As<double>()[i], 2.0 * w * w, 1e-12);
        const double h = r.mMesh.CellData(kVortexHelicityName, 0).As<double>()[i];
        EXPECT_GT(h, 0.0);
        EXPECT_LE(h, 1.0);
    }
}

TEST(VortexCriteria, SharesGradientsNumbersBitForBit) {
    Mesh m = channel();
    sample(m, "u", 3, [](const Point& rP) {
        return std::vector<double>{std::sin(3.0 * rP[1]), rP[0] * rP[2], std::cos(rP[0])};
    });
    for (const DataLocation where : {DataLocation::Cell, DataLocation::Point}) {
        VortexCriteriaOptions o;
        o.mVelocityField = "u";
        o.mLocation = where;
        const VortexCriteriaResult r = vortex_criteria(m, o);
        GradientOptions g;
        g.mArrayName = "u";
        g.mOperator = GradientOperator::QCriterion;
        g.mLocation = where;
        const Mesh q = gradient(m, g).mMesh;
        const NDArray& a = where == DataLocation::Cell ? r.mMesh.CellData(kVortexQName, 0)
                                                       : r.mMesh.PointData(kVortexQName);
        const NDArray& b = where == DataLocation::Cell ? q.CellData("u:q_criterion", 0)
                                                       : q.PointData("u:q_criterion");
        ASSERT_EQ(a.Size(), b.Size());
        for (std::size_t i = 0; i < a.Size(); ++i)
            EXPECT_EQ(a.As<double>()[i], b.As<double>()[i]);
    }
}

TEST(VortexCriteria, PoiseuilleWallShearIsExact) {
    // u = (z (1 - z), 0, 0): du/dz is 1 at z = 0, so tau = (mu, 0, 0) there.
    const double mu = 0.25;
    for (const char* type : {"tetra", "hexahedron"}) {
        Mesh m = channel(type);
        sample(m, "u", 3, [](const Point& rP) {
            return std::vector<double>{rP[2] * (1.0 - rP[2]), 0.0, 0.0};
        });
        VortexCriteriaOptions o;
        o.mVelocityField = "u";
        o.mCriteria = vortex_criterion_from_name("wall_shear");
        o.mDynamicViscosity = mu;
        o.mWallRegions = {"zmin", "zmax"};
        o.mWallFacets = true;
        const VortexCriteriaResult r = vortex_criteria(m, o);
        EXPECT_NEAR(r.mWallArea, 2.0, 1e-12) << type;
        EXPECT_NEAR(r.mWallForce[0], 2.0 * mu, 1e-11) << type;
        EXPECT_NEAR(r.mWallForce[1], 0.0, 1e-11) << type;
        const double* tau = r.mMesh.PointData(kVortexWallShearName).As<double>();
        const double* length = r.mMesh.PointData(kVortexTauName).As<double>();
        for (std::size_t i = 0; i < m.NumPoints(); ++i) {
            const double z = math_mesh::point(m, i)[2];
            if (z == 0.0 || z == 1.0) {
                EXPECT_NEAR(tau[i * 3], mu, 1e-11) << type;
                EXPECT_NEAR(length[i], mu, 1e-11) << type;
            } else {
                EXPECT_TRUE(std::isnan(length[i])) << type;
            }
        }
        // The walls as cells, each with its owner and its own stress.
        const std::size_t last = r.mMesh.NumCellBlocks() - 1;
        ASSERT_GT(last, 0u);
        EXPECT_EQ(static_cast<std::int64_t>(r.mMesh.Cells(last).NumCells()), r.mNumWallFacets);
        EXPECT_GE(r.mMesh.CellData(kSideOfName, last).As<std::int64_t>()[0], 0);
        EXPECT_NEAR(r.mMesh.CellData(kVortexTauName, last).As<double>()[0], mu, 1e-11);
        EXPECT_TRUE(std::isnan(r.mMesh.CellData(kVortexTauName, 0).As<double>()[0]));
        EXPECT_TRUE(r.mMesh.HasRegion(kVortexWallRegionName, RegionKind::Cell));
    }
}

TEST(VortexCriteria, PlanarFlowHasEdgeWalls) {
    Mesh m = jiggled(rectangle({{6, 6}}, {{2.0, 1.0}}, {{0.0, 0.0, 0.0}}, "triangle"), 0.03);
    sample(m, "u", 2, [](const Point& rP) {
        return std::vector<double>{rP[1] * (1.0 - rP[1]), 0.0};
    });
    VortexCriteriaOptions o;
    o.mVelocityField = "u";
    o.mCriteria = vortex_criterion_from_name("all");
    o.mWallRegions = {"ymin"};
    const VortexCriteriaResult r = vortex_criteria(m, o);
    EXPECT_NEAR(r.mWallArea, 2.0, 1e-12);
    EXPECT_NEAR(r.mWallForce[0], 2.0, 1e-11);
    // With no region named, every outer edge is a wall.
    o.mWallRegions.clear();
    EXPECT_NEAR(vortex_criteria(m, o).mWallArea, 6.0, 1e-12);
}

TEST(VortexCriteria, RefusesWhatItCannotUse) {
    Mesh m = channel();
    sample(m, "s", 1, [](const Point& rP) { return std::vector<double>{rP[0]}; });
    sample(m, "u", 3, [](const Point& rP) { return std::vector<double>{rP[0], 0.0, 0.0}; });
    VortexCriteriaOptions o;
    o.mVelocityField = "s";
    EXPECT_THROW(vortex_criteria(m, o), std::invalid_argument);
    o.mVelocityField = "u";
    o.mCriteria = 0;
    EXPECT_THROW(vortex_criteria(m, o), std::invalid_argument);
    o.mCriteria = vortex_criterion_from_name("wall_shear");
    o.mWallRegions = {"nowhere"};
    EXPECT_THROW(vortex_criteria(m, o), std::invalid_argument);
    o.mWallRegions.clear();
    const Mesh once = vortex_criteria(m, o).mMesh;
    EXPECT_THROW(vortex_criteria(once, o), std::invalid_argument);
    EXPECT_THROW(vortex_criterion_from_name("swirl"), std::invalid_argument);
}
