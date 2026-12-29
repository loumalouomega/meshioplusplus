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

// Deformation by a cage (operations/deform_cage.hpp).

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <random>
#include <stdexcept>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "mesh_fixtures.hpp"
#include "thread_sweep.hpp"

#include "meshioplusplus/operations/convert_cells.hpp"
#include "meshioplusplus/operations/deform_cage.hpp"
#include "meshioplusplus/operations/primitives.hpp"
#include "meshioplusplus/operations/surface.hpp"
#include "meshioplusplus/operations/tet_poly.hpp"

using namespace meshioplusplus;

namespace {

using CgeMap = std::array<double, 12>;  ///< rows of `[A | b]`

const CgeMap kCgeAffine{1.3, 0.4, -0.2, 3.0, 0.1, 0.8, 0.5, -2.0, -0.3, 0.2, 1.1, 1.0};

CgeMap cge_similarity() {
    const double c = 1.4 * std::cos(0.7), s = 1.4 * std::sin(0.7);
    return {c, -s, 0.0, 3.0, s, c, 0.0, -2.0, 0.0, 0.0, 1.4, 1.0};
}

NDArray cge_moved(const NDArray& rPoints, const CgeMap& rM) {
    NDArray out(DType::Float64, rPoints.Shape());
    const double* x = rPoints.As<double>();
    for (std::size_t i = 0; i < rPoints.Size() / 3; ++i)
        for (std::size_t k = 0; k < 3; ++k)
            out.As<double>()[3 * i + k] = rM[4 * k] * x[3 * i] + rM[4 * k + 1] * x[3 * i + 1] +
                                          rM[4 * k + 2] * x[3 * i + 2] + rM[4 * k + 3];
    return out;
}

/// The cage moved: the same triangles over other points.
Mesh cge_with_points(const Mesh& rCage, NDArray Points) {
    Mesh out;
    out.AssignPoints(std::move(Points));
    out.AddCellBlock("triangle", NDArray(rCage.Cells(0).Conn()));
    return out;
}

Mesh cge_simplices(const Mesh& rMesh) {
    ConvertCellsOptions o;
    o.mMode = ConvertCellsMode::Simplexify;
    return convert_cells(rMesh, o).mMesh;
}

/// The box `[0, 1]^3`, two triangles a square, four squares a side.
Mesh cge_box() {
    return cge_simplices(extract_surface(box({2, 2, 2})));
}

/// Points in the unit box: inside it, on its faces, edges and corners, and next
/// to them.
Mesh cge_probe(std::size_t N) {
    std::mt19937 random(7);
    std::uniform_real_distribution<double> unit(0.0, 1.0);
    NDArray p(DType::Float64, {N, std::size_t{3}});
    for (std::size_t i = 0; i < N; ++i) {
        double* x = p.As<double>() + 3 * i;
        for (int k = 0; k < 3; ++k)
            x[k] = unit(random);
        const double near[4] = {0.0, 1e-12, 1e-9, 1e-5};
        if (i % 3 > 0)
            x[0] = near[i % 4];
        if (i % 3 > 1)
            x[1] = 1.0 - near[i % 4];
        if (i % 24 == 23)
            x[2] = 0.5;
    }
    Mesh m;
    m.AssignPoints(std::move(p));
    return m;
}

double cge_error(const Mesh& rGot, const NDArray& rWant) {
    double e = 0.0;
    for (std::size_t i = 0; i < rWant.Size(); ++i)
        e = std::max(e, std::fabs(rGot.Points().As<double>()[i] - rWant.As<double>()[i]));
    return e;
}

}  // namespace

TEST(DeformCage, MeanValueCoordinatesReproduceAnAffineMap) {
    const Mesh probe = cge_probe(2400);
    const NDArray want = cge_moved(probe.Points(), kCgeAffine);
    for (const Mesh& cage : {cge_box(), icosa_sphere(1.2, 2, {{0.5, 0.5, 0.5}})}) {
        const CageResult r =
            deform_cage(probe, cage, cge_with_points(cage, cge_moved(cage.Points(), kCgeAffine)));
        EXPECT_LT(cge_error(r.mMesh, want), 1e-13);
        EXPECT_EQ(r.mNumOutside, 0);
    }
}

TEST(DeformCage, AnAffineMapOfAPolyhedralMesh) {
    // The polyhedra dual to a tetrahedral box.
    const Mesh polyhedra = tet_to_poly(cge_simplices(box({3, 3, 3}))).mMesh;
    ASSERT_TRUE(polyhedra.Cells(0).IsPolyhedron());
    const Mesh cage = icosa_sphere(1.2, 1, {{0.5, 0.5, 0.5}});
    const CageResult r =
        deform_cage(polyhedra, cage, cge_with_points(cage, cge_moved(cage.Points(), kCgeAffine)));
    EXPECT_LT(cge_error(r.mMesh, cge_moved(polyhedra.Points(), kCgeAffine)), 1e-13);
    EXPECT_EQ(r.mMesh.Cells(0).NumCells(), polyhedra.Cells(0).NumCells());
}

TEST(DeformCage, GreenCoordinatesReproduceASimilarity) {
    const Mesh probe = cge_probe(2400);
    const NDArray want = cge_moved(probe.Points(), cge_similarity());
    CageOptions o;
    o.mCoordinates = CageCoordinates::Green;
    for (const Mesh& cage : {cge_box(), icosa_sphere(1.2, 2, {{0.5, 0.5, 0.5}})}) {
        const CageResult r = deform_cage(
            probe, cage, cge_with_points(cage, cge_moved(cage.Points(), cge_similarity())), o);
        EXPECT_LT(cge_error(r.mMesh, want), 1e-12);
    }
}

TEST(DeformCage, ACageThatStandsStillMovesNothing) {
    const Mesh probe = cge_probe(240), cage = cge_box();
    for (const CageCoordinates c : {CageCoordinates::MeanValue, CageCoordinates::Green}) {
        CageOptions o;
        o.mCoordinates = c;
        const CageResult r = deform_cage(probe, cage, cage, o);
        EXPECT_EQ(cge_error(r.mMesh, probe.Points()), 0.0);
        EXPECT_EQ(r.mNumNodesMoved, 0);
    }
}

TEST(DeformCage, MeanValueInterpolatesTheCage) {
    // The cage's own vertices go where the cage puts them, and a point just
    // beside one goes nearly there.
    const Mesh cage = cge_box();
    NDArray to(DType::Float64, cage.Points().Shape());
    std::mt19937 random(3);
    std::uniform_real_distribution<double> shake(-0.1, 0.1);
    for (std::size_t i = 0; i < to.Size(); ++i)
        to.As<double>()[i] = cage.Points().As<double>()[i] + shake(random);
    const Mesh moved = cge_with_points(cage, std::move(to));
    EXPECT_LT(cge_error(deform_cage(cage, cage, moved).mMesh, moved.Points()), 1e-14);
    NDArray beside(DType::Float64, cage.Points().Shape());
    for (std::size_t i = 0; i < beside.Size(); ++i)
        beside.As<double>()[i] = 0.5 + (cage.Points().As<double>()[i] - 0.5) * (1.0 - 1e-6);
    Mesh probe;
    probe.AssignPoints(std::move(beside));
    EXPECT_LT(cge_error(deform_cage(probe, cage, moved).mMesh, moved.Points()), 1e-5);
}

TEST(DeformCage, GreenCoordinatesShearLess) {
    // The top of a tall cage slides: Green coordinates turn the cells of the
    // middle, mean value coordinates shear them.
    const Mesh cage = cge_simplices(extract_surface(box({1, 1, 4}, {1.0, 1.0, 4.0})));
    NDArray to(DType::Float64, cage.Points().Shape());
    const double* c = cage.Points().As<double>();
    for (std::size_t i = 0; i < cage.NumPoints(); ++i) {
        to.As<double>()[3 * i] = c[3 * i] + 0.5 * c[3 * i + 2];
        to.As<double>()[3 * i + 1] = c[3 * i + 1];
        to.As<double>()[3 * i + 2] = c[3 * i + 2];
    }
    const Mesh moved = cge_with_points(cage, std::move(to));
    // Three points: a corner and one step along x and along z from it.
    const Mesh corner = mt::make_mesh({{0.45, 0.5, 2.0}, {0.55, 0.5, 2.0}, {0.45, 0.5, 2.1}},
                                      "triangle", {{0, 1, 2}});
    const auto cosine = [&](CageCoordinates Kind) {
        CageOptions o;
        o.mCoordinates = Kind;
        const CageResult r = deform_cage(corner, cage, moved, o);
        const double* x = r.mMesh.Points().As<double>();
        double uv = 0.0, uu = 0.0, vv = 0.0;
        for (int k = 0; k < 3; ++k) {
            const double u = x[3 + k] - x[k], v = x[6 + k] - x[k];
            uv += u * v;
            uu += u * u;
            vv += v * v;
        }
        return std::fabs(uv) / std::sqrt(uu * vv);
    };
    EXPECT_GT(cosine(CageCoordinates::MeanValue), 0.4);  // the shear, 0.447
    EXPECT_LT(cosine(CageCoordinates::Green), 0.5 * cosine(CageCoordinates::MeanValue));
}

TEST(DeformCage, OutsideTheCage) {
    const Mesh cage = cge_box();
    const Mesh moved = cge_with_points(cage, cge_moved(cage.Points(), kCgeAffine));
    Mesh probe;
    probe.AssignPoints(mt::points_from({{0.5, 0.5, 0.5}, {2.0, 0.5, 0.5}, {0.5, 1.0, 1.7}}));
    const CageResult r = deform_cage(probe, cage, moved);
    EXPECT_EQ(r.mNumOutside, 2);
    EXPECT_LT(cge_error(r.mMesh, cge_moved(probe.Points(), kCgeAffine)), 1e-12);
    CageOptions green;
    green.mCoordinates = CageCoordinates::Green;
    EXPECT_THROW(deform_cage(probe, cage, moved, green), std::invalid_argument);
}

TEST(DeformCage, SameOnEveryThreadCount) {
#if MESHIOPLUSPLUS_TEST_THREAD_SWEEP
    const Mesh probe = cge_probe(1000), cage = icosa_sphere(1.2, 2, {{0.5, 0.5, 0.5}});
    const Mesh moved = cge_with_points(cage, cge_moved(cage.Points(), kCgeAffine));
    const Mesh ref = deform_cage(probe, cage, moved).mMesh;
    const int saved = mio_test::max_threads();
    for (int threads : {1, 2, 8}) {
        mio_test::set_threads(threads);
        EXPECT_EQ(cge_error(deform_cage(probe, cage, moved).mMesh, ref.Points()), 0.0);
    }
    mio_test::set_threads(saved);
#endif
}

TEST(DeformCage, Refusals) {
    const Mesh probe = cge_probe(3), cage = cge_box();
    // Open.
    const Mesh open = mt::make_mesh({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}, "triangle",
                                    {{0, 2, 1}, {0, 1, 3}, {1, 2, 3}});
    EXPECT_THROW(deform_cage(probe, open, open), std::invalid_argument);
    // A cage of squares.
    EXPECT_THROW(deform_cage(probe, extract_surface(box({1, 1, 1})), cage), std::invalid_argument);
    // Another cage.
    EXPECT_THROW(deform_cage(probe, cage, icosa_sphere(1.0, 1)), std::invalid_argument);
    // Points in the plane.
    EXPECT_THROW(deform_cage(mt::tri_mesh_2d(), cage, cage), std::invalid_argument);
    EXPECT_EQ(cage_coordinates_from_name("green"), CageCoordinates::Green);
    EXPECT_THROW(cage_coordinates_from_name("harmonic"), std::invalid_argument);
}
