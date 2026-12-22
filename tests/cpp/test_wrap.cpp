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
// Tests for wrap.

// System includes
#include <cmath>
#include <numbers>
#include <stdexcept>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "meshioplusplus/operations/diagnose.hpp"
#include "meshioplusplus/operations/wrap.hpp"
#include "repair_fixtures.hpp"

namespace {

using meshioplusplus::DiagnoseSurface;
using meshioplusplus::Mesh;
using meshioplusplus::wrap;
using meshioplusplus::WrapOptions;
using meshioplusplus::WrapResult;
namespace rf = repair_fixtures;

DiagnoseSurface wrt_surface(const Mesh& rMesh) {
    return *meshioplusplus::diagnose(rMesh).mSurface;
}

WrapOptions wrt_cells(double Size) {
    WrapOptions o;
    o.mCellSize = Size;
    return o;
}

TEST(Wrap, SphereKeepsItsVolume) {
    const WrapResult r = wrap(mt::icosphere(3, 1.0), wrt_cells(0.04));
    const DiagnoseSurface s = wrt_surface(r.mMesh);
    EXPECT_TRUE(s.mIsWatertight);
    EXPECT_TRUE(s.mIsManifold);
    EXPECT_EQ(s.mEulerCharacteristic, 2);
    EXPECT_EQ(r.Count("num_components"), 1);
    EXPECT_GT(r.Count("num_projected"), 0);
    EXPECT_NEAR(s.mSignedVolume.value_or(0.0), 4.0 * std::numbers::pi / 3.0, 0.1);
}

TEST(Wrap, JoinsOverlappingBodies) {
    const WrapResult r = wrap(rf::t13_overlapping_cubes(), wrt_cells(0.03));
    const DiagnoseSurface s = wrt_surface(r.mMesh);
    EXPECT_TRUE(s.mIsWatertight);
    EXPECT_TRUE(s.mIsManifold);
    EXPECT_EQ(r.Count("num_components"), 1);
    EXPECT_GT(s.mSignedVolume.value_or(0.0), 1.0);
    EXPECT_LT(s.mSignedVolume.value_or(0.0), 2.0);
}

TEST(Wrap, SheetNeedsAnOffset) {
    rf::TriTable sheet;
    sheet.mPoints = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}};
    sheet.mTriangles = {{0, 1, 2}, {0, 2, 3}};
    const Mesh in = rf::to_mesh(sheet);
    const WrapResult none = wrap(in, wrt_cells(0.05));
    EXPECT_EQ(none.Count("num_faces"), 0);
    EXPECT_EQ(none.mWarnings.size(), 1u);
    WrapOptions o = wrt_cells(0.03);
    o.mOffset = 0.06;
    const DiagnoseSurface s = wrt_surface(wrap(in, o).mMesh);
    EXPECT_TRUE(s.mIsWatertight);
    EXPECT_TRUE(s.mIsManifold);
    EXPECT_GT(s.mSignedVolume.value_or(0.0), 0.1);
}

TEST(Wrap, Refusals) {
    EXPECT_THROW(wrap(rf::t01_cube(), wrt_cells(0.0)), std::invalid_argument);
    EXPECT_THROW(wrap(rf::t01_cube(), wrt_cells(0.9)), std::invalid_argument);
    WrapOptions o;
    o.mIsovalue = 1.0;
    EXPECT_THROW(wrap(rf::t01_cube(), o), std::invalid_argument);
}

}  // namespace
