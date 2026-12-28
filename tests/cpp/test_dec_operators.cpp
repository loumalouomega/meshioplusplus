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
// Discrete exterior calculus and the Helmholtz-Hodge decomposition
// (roadmap 15.12).

// System includes
#include <cmath>
#include <cstdint>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "meshioplusplus/operations/dec_operators.hpp"
#include "meshioplusplus/operations/primitives.hpp"
#include "math_mesh_fixtures.hpp"

using namespace meshioplusplus;
using math_mesh::jiggled;
using math_mesh::multiply;
using math_mesh::Point;
using math_mesh::sample;
using math_mesh::transposed;

namespace {

std::vector<Mesh> complexes() {
    std::vector<Mesh> out;
    out.push_back(torus(1.0, 0.4, 24, 12, {{0.0, 0.0, 0.0}}, "triangle"));
    out.push_back(annulus(0.4, 1.0, 20, 4, 2.0 * M_PI, {{0.0, 0.0, 0.0}}, "triangle"));
    out.push_back(jiggled(box({{4, 4, 4}}, {{1.0, 1.0, 1.0}}, {{0.0, 0.0, 0.0}}, "tetra"), 0.05));
    return out;
}

/// The largest entry of a sparse product, formed exactly (the entries are +-1).
double worst_product(const MeshOperatorResult& rA, const MeshOperatorResult& rB) {
    double worst = 0.0;
    for (std::size_t r = 0; r < static_cast<std::size_t>(rA.mRows); ++r) {
        std::map<std::int64_t, double> row;
        for (std::int64_t k = rA.mIndptr[r]; k < rA.mIndptr[r + 1]; ++k) {
            const std::size_t j =
                static_cast<std::size_t>(rA.mIndices[static_cast<std::size_t>(k)]);
            for (std::int64_t l = rB.mIndptr[j]; l < rB.mIndptr[j + 1]; ++l)
                row[rB.mIndices[static_cast<std::size_t>(l)]] +=
                    rA.mValues[static_cast<std::size_t>(k)] *
                    rB.mValues[static_cast<std::size_t>(l)];
        }
        for (const auto& [c, v] : row)
            worst = std::max(worst, std::abs(v));
    }
    return worst;
}

double total(const std::vector<double>& rValues) {
    double s = 0.0;
    for (const double v : rValues)
        s += v;
    return s;
}

}  // namespace

TEST(DecOperators, DerivativesComposeToZeroExactly) {
    for (const Mesh& m : complexes()) {
        const DecOperatorsResult r = dec_operators(m);
        EXPECT_EQ(r.mD0.mCols, static_cast<std::int64_t>(m.NumPoints()));
        EXPECT_EQ(r.mD1.mCols, r.mD0.mRows);
        EXPECT_EQ(worst_product(r.mD1, r.mD0), 0.0);
        if (r.mDim == 3) {
            EXPECT_EQ(r.mD2.mRows, static_cast<std::int64_t>(m.Cells(0).NumCells()));
            EXPECT_EQ(worst_product(r.mD2, r.mD1), 0.0);
        } else {
            EXPECT_EQ(r.mD2.mRows, 0);
        }
    }
}

TEST(DecOperators, CotanStarIsTheLaplacian) {
    for (const Mesh& m : complexes()) {
        const DecOperatorsResult r = dec_operators(m);
        const MeshOperatorResult k = mesh_operator(m);
        std::vector<double> x(m.NumPoints());
        for (std::size_t i = 0; i < x.size(); ++i)
            x[i] = math_mesh::wobble(i + 1);
        std::vector<double> e = multiply(r.mD0, x);
        for (std::size_t i = 0; i < e.size(); ++i)
            e[i] *= r.mStar1[i];
        const std::vector<double> a = transposed(r.mD0, e), b = multiply(k, x);
        for (std::size_t i = 0; i < x.size(); ++i)
            EXPECT_NEAR(a[i], b[i], 1e-13);
    }
}

TEST(DecOperators, StarsAddUpToTheMeasure) {
    for (const Mesh& m : complexes())
        for (const char* name : {"cotan", "circumcentric", "barycentric"}) {
            DecOperatorsOptions o;
            o.mStar = dec_star_from_name(name);
            const DecOperatorsResult r = dec_operators(m, o);
            double measure = 0.0;
            for (const double v : r.mDim == 2 ? r.mStar2 : r.mStar3)
                measure += 1.0 / v;
            EXPECT_NEAR(total(r.mStar0), measure, 1e-12 * measure) << name;
            // The Voronoi and cotangent weights carry a constant field exactly:
            // sum_e *1 (E . a)(E . b) = measure a . b on the tetrahedral box.
            if (r.mDim == 3 && std::string(name) != "barycentric") {
                double xx = 0.0, xy = 0.0;
                for (std::size_t e = 0; e < r.mStar1.size(); ++e) {
                    const Point a = math_mesh::point(m, static_cast<std::size_t>(r.mEdges[2 * e]));
                    const Point b =
                        math_mesh::point(m, static_cast<std::size_t>(r.mEdges[2 * e + 1]));
                    xx += r.mStar1[e] * (b[0] - a[0]) * (b[0] - a[0]);
                    xy += r.mStar1[e] * (b[0] - a[0]) * (b[1] - a[1]);
                }
                EXPECT_NEAR(xx, measure, 1e-12) << name;
                EXPECT_NEAR(xy, 0.0, 1e-12) << name;
            }
        }
}

TEST(DecOperators, PositiveClampLeavesNoOtherEntry) {
    const Mesh m = jiggled(box({{4, 4, 4}}, {{1.0, 1.0, 1.0}}, {{0.0, 0.0, 0.0}}, "tetra"), 0.08);
    DecOperatorsOptions o;
    o.mStar = DecStar::Circumcentric;
    EXPECT_EQ(dec_operators(m, o).mNumClamped, 0);
    o.mPositive = true;
    const DecOperatorsResult r = dec_operators(m, o);
    EXPECT_GT(r.mNumClamped, 0);
    for (const std::vector<double>* star : {&r.mStar0, &r.mStar1, &r.mStar2, &r.mStar3})
        for (const double v : *star)
            EXPECT_GT(v, 0.0);
}

TEST(HelmholtzHodge, RecoversPlantedParts) {
    for (const Mesh& m : complexes()) {
        DecOperatorsOptions o;
        o.mPositive = true;
        const DecOperatorsResult dec = dec_operators(m, o);
        const std::size_t ne = dec.mStar1.size();
        std::vector<double> alpha(m.NumPoints()), beta(static_cast<std::size_t>(dec.mD1.mRows));
        for (std::size_t i = 0; i < alpha.size(); ++i)
            alpha[i] = math_mesh::wobble(i + 5);
        for (std::size_t i = 0; i < beta.size(); ++i)
            beta[i] = math_mesh::wobble(i + 900);
        const std::vector<double> exact = multiply(dec.mD0, alpha);
        std::vector<double> coexact = transposed(dec.mD1, beta);
        for (std::size_t e = 0; e < ne; ++e)
            coexact[e] /= dec.mStar1[e];
        // The harmonic part of an arbitrary form, taken off with the operation
        // itself, then planted.
        Mesh work = jiggled(m, 0.0);
        std::vector<double> noise(ne);
        for (std::size_t e = 0; e < ne; ++e)
            noise[e] = math_mesh::wobble(e + 77);
        work.AddFieldData("noise", math_mesh::floats(noise, {ne}));
        HelmholtzHodgeOptions h;
        h.mArray = "noise";
        h.mLocation = DataLocation::Field;
        const HelmholtzHodgeResult first = helmholtz_hodge(work, h);
        const double* harmonic = first.mMesh.FieldData("noise:harmonic").As<double>();
        const bool box_like = dec.mDim == 3;
        if (box_like) {
            EXPECT_NEAR(first.mEnergyHarmonic, 0.0, 1e-18 + 1e-22 * first.mEnergy);
        } else {
            EXPECT_GT(first.mEnergyHarmonic, 1e-6 * first.mEnergy);
        }
        std::vector<double> form(ne);
        for (std::size_t e = 0; e < ne; ++e)
            form[e] = exact[e] + coexact[e] + harmonic[e];
        work.AddFieldData("form", math_mesh::floats(form, {ne}));
        h.mArray = "form";
        const HelmholtzHodgeResult r = helmholtz_hodge(work, h);
        // A raised star entry is a thousandth of its neighbours, so a coexact
        // value there reaches 1e5: 1e-10 of a plain one, or the rounding of the
        // largest through a solve of that conditioning.
        double peak = 0.0;
        for (const double v : form)
            peak = std::max(peak, std::abs(v));
        const double tolerance = std::max(1e-10, 1e-12 * peak);
        for (std::size_t e = 0; e < ne; ++e) {
            EXPECT_NEAR(r.mMesh.FieldData("form:exact").As<double>()[e], exact[e], tolerance);
            EXPECT_NEAR(r.mMesh.FieldData("form:coexact").As<double>()[e], coexact[e], tolerance);
            EXPECT_NEAR(r.mMesh.FieldData("form:harmonic").As<double>()[e], harmonic[e], tolerance);
        }
        EXPECT_NEAR(r.mEnergy, r.mEnergyExact + r.mEnergyCoexact + r.mEnergyHarmonic,
                    1e-10 * r.mEnergy);
    }
}

TEST(HelmholtzHodge, GradientAndRotationOfVectorArrays) {
    // On a disk without holes: a gradient is all exact, a rotation all coexact.
    Mesh m = jiggled(rectangle({{10, 10}}, {{2.0, 2.0}}, {{-1.0, -1.0, 0.0}}, "triangle"), 0.03);
    sample(m, "g", 2, [](const Point& rP) { return std::vector<double>{2.0 * rP[0], rP[1]}; });
    HelmholtzHodgeOptions h;
    h.mArray = "g";
    const HelmholtzHodgeResult g = helmholtz_hodge(m, h);
    EXPECT_NEAR(g.mEnergyExact / g.mEnergy, 1.0, 1e-12);
    // The potential is x^2 + y^2 / 2 up to its constant.
    const double* a = g.mMesh.PointData("g:potential").As<double>();
    for (std::size_t i = 0; i < m.NumPoints(); ++i) {
        const Point p = math_mesh::point(m, i);
        EXPECT_NEAR(a[i] - a[0], p[0] * p[0] + 0.5 * p[1] * p[1] - 1.5, 1e-12);
    }
    sample(m, "r", 3, [](const Point& rP) { return std::vector<double>{-rP[1], rP[0], 0.0}; });
    h.mArray = "r";
    const HelmholtzHodgeResult r = helmholtz_hodge(m, h);
    const double* curl = r.mMesh.CellData("r:curl", 0).As<double>();
    for (std::size_t c = 0; c < m.Cells(0).NumCells(); ++c)
        EXPECT_NEAR(curl[c * 3 + 2], 2.0, 1e-11);
    EXPECT_NEAR(r.mEnergyHarmonic / r.mEnergy, 0.0, 1e-20);
    // Parts add up to the field at the centroids, and from cell data too.
    const double* e = r.mMesh.CellData("r:exact", 0).As<double>();
    const double* c = r.mMesh.CellData("r:coexact", 0).As<double>();
    std::vector<double> cells(m.Cells(0).NumCells() * 3);
    for (std::size_t i = 0; i < cells.size(); ++i)
        cells[i] = e[i] + c[i];
    m.AddCellData("w", {math_mesh::floats(cells, {cells.size() / 3, 3})});
    h.mArray = "w";
    h.mLocation = DataLocation::Cell;
    EXPECT_GT(helmholtz_hodge(m, h).mEnergyCoexact, 0.0);
}

TEST(DecOperators, RefusesWhatItCannotUse) {
    EXPECT_THROW(dec_operators(rectangle({{2, 2}})), std::invalid_argument);  // quads
    EXPECT_THROW(dec_star_from_name("round"), std::invalid_argument);
    Mesh m = rectangle({{2, 2}}, {{1.0, 1.0}}, {{0.0, 0.0, 0.0}}, "triangle");
    HelmholtzHodgeOptions h;
    h.mArray = "missing";
    EXPECT_THROW(helmholtz_hodge(m, h), std::invalid_argument);
    m.AddFieldData("short", math_mesh::floats({1.0, 2.0}, {2}));
    h.mArray = "short";
    h.mLocation = DataLocation::Field;
    EXPECT_THROW(helmholtz_hodge(m, h), std::invalid_argument);
}
