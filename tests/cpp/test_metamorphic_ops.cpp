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
//                   meshio++ default license: LICENSE
//
//  Main authors:    Vicente Mataix Ferrandiz
//
//
// Metamorphic relations (roadmap 3.26) on the native operations, for every mesh
// backend: moving a mesh by a similarity and then operating gives what operating
// and then moving does. tests/python/test_metamorphic_ops.py holds every
// operation to them; this holds a representative of each kind without Python.

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <string>
#include <utility>
#include <vector>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "mesh_fixtures.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/operations/clean.hpp"
#include "meshioplusplus/operations/convert_cells.hpp"
#include "meshioplusplus/operations/curvature.hpp"
#include "meshioplusplus/operations/flip_normals.hpp"
#include "meshioplusplus/operations/gradient.hpp"
#include "meshioplusplus/operations/mass_properties.hpp"
#include "meshioplusplus/operations/mirror.hpp"
#include "meshioplusplus/operations/primitives.hpp"
#include "meshioplusplus/operations/refine.hpp"
#include "meshioplusplus/operations/stats.hpp"
#include "meshioplusplus/operations/surface.hpp"
#include "meshioplusplus/operations/transform.hpp"

namespace {

using meshioplusplus::Mesh;
using meshioplusplus::NDArray;
using meshioplusplus::detail::read_double;

struct MmMotion {
    const char* mName;
    double mScale;
    double mAngle;
    std::array<double, 3> mShift;
};

const MmMotion kMmMotions[] = {
    {"turn", 1.0, 0.7, {{0.0, 0.0, 0.0}}},
    {"grow", 8.0, 0.0, {{0.0, 0.0, 0.0}}},
    {"shrink", 1.0 / 1024.0, 0.0, {{0.0, 0.0, 0.0}}},
    {"place", 4.0, -1.1, {{8.0, -3.0, 5.0}}},
};

const std::array<double, 3> kMmAxis{{0.36, 0.48, 0.8}};

// A vector array (three columns) or tensor array (nine) turned, not scaled; any
// other as it is.
NDArray mm_turned(const NDArray& rA, const std::array<double, 16>& rRotation) {
    const std::size_t cols = rA.Shape().size() == 2 ? rA.Shape()[1] : 1;
    std::vector<double> out(rA.Size());
    for (std::size_t i = 0; i < out.size(); ++i)
        out[i] = read_double(rA, i);
    // R v for each column of a tensor's transpose, twice, is R A R^T
    const auto turn = [&](std::size_t First, std::size_t Step) {
        double v[3];
        for (std::size_t r = 0; r < 3; ++r) {
            v[r] = 0.0;
            for (std::size_t c = 0; c < 3; ++c)
                v[r] += rRotation[4 * r + c] * out[First + c * Step];
        }
        for (std::size_t r = 0; r < 3; ++r)
            out[First + r * Step] = v[r];
    };
    if (cols == 3)
        for (std::size_t first = 0; first < out.size(); first += 3)
            turn(first, 1);
    if (cols == 9)
        for (std::size_t first = 0; first < out.size(); first += 9)
            for (std::size_t k = 0; k < 3; ++k)
                turn(first + 3 * k, 1);
    if (cols == 9)
        for (std::size_t first = 0; first < out.size(); first += 9)
            for (std::size_t k = 0; k < 3; ++k)
                turn(first + k, 3);
    return mt::data_array(out, cols);
}

Mesh mm_move(const Mesh& rMesh, const MmMotion& rBy) {
    using namespace meshioplusplus;
    const AffineTransform turn = transform_rotation(kMmAxis[0], kMmAxis[1], kMmAxis[2], rBy.mAngle);
    const AffineTransform scaled = transform_compose(transform_units(rBy.mScale), turn);
    const AffineTransform shift =
        transform_translation(rBy.mShift[0], rBy.mShift[1], rBy.mShift[2]);
    Mesh out = transform(rMesh, transform_compose(shift, scaled));
    for (const std::string& name : rMesh.PointDataNames())
        out.AddPointData(name, mm_turned(rMesh.PointData(name), turn.mMatrix));
    for (const std::string& name : rMesh.CellDataNames()) {
        std::vector<NDArray> blocks;
        for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b)
            blocks.push_back(mm_turned(rMesh.CellData(name, b), turn.mMatrix));
        out.AddCellData(name, std::move(blocks));
    }
    return out;
}

double mm_size(const NDArray& rA) {
    double most = 0.0;
    for (std::size_t i = 0; i < rA.Size(); ++i)
        if (std::isfinite(read_double(rA, i)))
            most = std::max(most, std::abs(read_double(rA, i)));
    return most;
}

void mm_expect_close(const NDArray& rA, const NDArray& rB, double Factor,
                     const std::string& rWhat) {
    ASSERT_EQ(rA.Size(), rB.Size()) << rWhat;
    const double tol = 1e-9 * std::max(mm_size(rB), 1e-300);
    for (std::size_t i = 0; i < rA.Size(); ++i) {
        const double a = read_double(rA, i) * Factor;
        const double b = read_double(rB, i);
        if (std::isnan(a) && std::isnan(b))
            continue;
        ASSERT_NEAR(a, b, tol) << rWhat << "[" << i << "]";
    }
}

// What an operation makes of the moved mesh is what it made, moved: the points,
// the connectivity exactly, and the arrays named in `rPowers`, which measure
// that power of a length.
void mm_expect_moves_with(const Mesh& rMesh, const std::function<Mesh(const Mesh&, double)>& rRun,
                          const std::vector<std::pair<std::string, int>>& rPointPowers = {},
                          const std::vector<std::pair<std::string, int>>& rCellPowers = {}) {
    for (const MmMotion& by : kMmMotions) {
        SCOPED_TRACE(by.mName);
        const Mesh first = mm_move(rRun(rMesh, 1.0), by);
        const Mesh second = rRun(mm_move(rMesh, by), by.mScale);
        mm_expect_close(first.Points(), second.Points(), 1.0, "points");
        ASSERT_EQ(first.NumCellBlocks(), second.NumCellBlocks());
        for (std::size_t b = 0; b < first.NumCellBlocks(); ++b) {
            const auto one = first.Cells(b);
            const auto two = second.Cells(b);
            ASSERT_EQ(std::string(one.Type()), std::string(two.Type()));
            ASSERT_EQ(one.Conn().Size(), two.Conn().Size());
            for (std::size_t i = 0; i < one.Conn().Size(); ++i)
                ASSERT_EQ(meshioplusplus::detail::read_int(one.Conn(), i),
                          meshioplusplus::detail::read_int(two.Conn(), i));
        }
        for (const auto& [name, power] : rPointPowers)
            mm_expect_close(first.PointData(name), second.PointData(name),
                            std::pow(by.mScale, power), name);
        for (const auto& [name, power] : rCellPowers)
            for (std::size_t b = 0; b < first.NumCellBlocks(); ++b)
                mm_expect_close(first.CellData(name, b), second.CellData(name, b),
                                std::pow(by.mScale, power), name);
    }
}

// A solid of hexahedra, or of tetrahedra, whose points are off the lattice, with
// a scalar, a vector and a per-cell array.
Mesh mm_solid(const std::string& rType) {
    Mesh made = meshioplusplus::box({{3, 2, 2}}, {{1.0, 0.9, 1.1}}, {{0.2, -0.3, 0.1}}, rType);
    const std::size_t n = made.NumPoints();
    std::vector<std::vector<double>> points;
    std::vector<double> f, v;
    for (std::size_t p = 0; p < n; ++p) {
        std::vector<double> at(3);
        for (std::size_t c = 0; c < 3; ++c)
            at[c] = read_double(made.Points(), 3 * p + c) +
                    0.04 * std::sin(static_cast<double>(7 * p + 3 * c));
        f.push_back(std::sin(2.0 * at[0]) + at[1] * at[2]);
        v.insert(v.end(), {at[1] - 0.3 * at[2], at[0] * at[2], 0.5 - at[0]});
        points.push_back(std::move(at));
    }
    made.AssignPoints(mt::points_from(points));
    made.AddPointData("f", mt::data_array(f));
    made.AddPointData("v", mt::data_array(v, 3));
    std::vector<NDArray> c;
    for (std::size_t b = 0; b < made.NumCellBlocks(); ++b) {
        std::vector<double> of_cell(made.Cells(b).NumCells());
        for (std::size_t i = 0; i < of_cell.size(); ++i)
            of_cell[i] = 1.0 + std::cos(static_cast<double>(i));
        c.push_back(mt::data_array(of_cell));
    }
    made.AddCellData("c", std::move(c));
    return made;
}

}  // namespace

TEST(MetamorphicOps, TopologyFollowsTheMesh) {
    for (const char* type : {"hexahedron", "tetra"}) {
        SCOPED_TRACE(type);
        const Mesh mesh = mm_solid(type);
        mm_expect_moves_with(
            mesh, [](const Mesh& rM, double) { return meshioplusplus::extract_surface(rM); },
            {{"f", 0}, {"v", 0}});
        mm_expect_moves_with(
            mesh, [](const Mesh& rM, double) { return meshioplusplus::refine(rM).mMesh; },
            {{"f", 0}, {"v", 0}}, {{"c", 0}});
        mm_expect_moves_with(mesh,
                             [](const Mesh& rM, double) {
                                 meshioplusplus::ConvertCellsOptions options;
                                 options.mMode = meshioplusplus::ConvertCellsMode::Elevate;
                                 return meshioplusplus::convert_cells(rM, options).mMesh;
                             },
                             {{"f", 0}, {"v", 0}}, {{"c", 0}});
        mm_expect_moves_with(mesh, [](const Mesh& rM, double Scale) {
            meshioplusplus::CleanOptions options;
            options.weld = true;
            options.atol = 1e-8 * Scale;
            return meshioplusplus::clean(rM, options).mMesh;
        });
    }
}

TEST(MetamorphicOps, DerivativesAreOneOverALength) {
    const Mesh mesh = mm_solid("tetra");
    mm_expect_moves_with(mesh,
                         [](const Mesh& rM, double) {
                             meshioplusplus::GradientOptions options;
                             options.mArrayName = "f";
                             options.mOutputName = "df";
                             Mesh out = meshioplusplus::gradient(rM, options).mMesh;
                             options.mArrayName = "v";
                             options.mOutputName = "dv";
                             out = meshioplusplus::gradient(out, options).mMesh;
                             options.mOperator = meshioplusplus::GradientOperator::Curl;
                             options.mOutputName = "curl";
                             out = meshioplusplus::gradient(out, options).mMesh;
                             options.mOperator = meshioplusplus::GradientOperator::Divergence;
                             options.mOutputName = "div";
                             return meshioplusplus::gradient(out, options).mMesh;
                         },
                         {}, {{"df", -1}, {"dv", -1}, {"curl", -1}, {"div", -1}});
}

TEST(MetamorphicOps, CurvatureIsOneOverALength) {
    const Mesh ball = meshioplusplus::icosa_sphere(1.3, 2, {{0.2, 0.1, -0.4}});
    mm_expect_moves_with(
        ball,
        [](const Mesh& rM, double) {
            meshioplusplus::CurvatureOptions options;
            options.mRecordArea = true;
            return meshioplusplus::compute_curvature(rM, options).mMesh;
        },
        {{"curvature:mean", -1}, {"curvature:gaussian", -2}, {"curvature:area", 2}});
}

TEST(MetamorphicOps, IntegralsScaleWithTheirDimension) {
    const Mesh mesh = mm_solid("tetra");
    const auto stats = meshioplusplus::compute_stats(mesh);
    const auto mass = meshioplusplus::mass_properties(mesh).mTotal;
    for (const MmMotion& by : kMmMotions) {
        SCOPED_TRACE(by.mName);
        const Mesh moved = mm_move(mesh, by);
        const auto after = meshioplusplus::compute_stats(moved);
        const double s = by.mScale;
        EXPECT_NEAR(after.mTotalArea / (stats.mTotalArea * s * s), 1.0, 1e-9);
        EXPECT_NEAR(after.mUnsignedVolume / (stats.mUnsignedVolume * s * s * s), 1.0, 1e-9);
        EXPECT_EQ(after.mNumInverted, stats.mNumInverted);
        const auto body = meshioplusplus::mass_properties(moved).mTotal;
        EXPECT_NEAR(body.mMass / (mass.mMass * s * s * s), 1.0, 1e-9);
        for (std::size_t k = 0; k < 3; ++k)
            EXPECT_NEAR(body.mPrincipalMoments[k] / (mass.mPrincipalMoments[k] * std::pow(s, 5)),
                        1.0, 1e-9);
        // the centre of mass moves as a point does
        Mesh point;
        point.AssignPoints(mt::points_from({{mass.mCentre[0], mass.mCentre[1], mass.mCentre[2]}}));
        const Mesh carried = mm_move(point, by);
        for (std::size_t k = 0; k < 3; ++k)
            EXPECT_NEAR(body.mCentre[k], read_double(carried.Points(), k), 1e-9 * (10.0 + s));
    }
}

TEST(MetamorphicOps, DoneAlreadyOrUndone) {
    const Mesh solid = mm_solid("tetra");
    meshioplusplus::CleanOptions weld;
    weld.weld = true;
    const Mesh once = meshioplusplus::clean(solid, weld).mMesh;
    mt::expect_same_geometry(once, meshioplusplus::clean(once, weld).mMesh);

    const Mesh skin = meshioplusplus::extract_surface(solid);
    const Mesh flipped = meshioplusplus::flip_normals(skin).mMesh;
    mt::expect_same_geometry(skin, meshioplusplus::flip_normals(flipped).mMesh);

    meshioplusplus::MirrorOptions plane;
    plane.mOrigin = {{0.3, 0.1, 0.2}};
    plane.mNormal = {{1.0, 0.2, 0.1}};
    plane.mReflectVectorData = true;
    const Mesh image = meshioplusplus::mirror(solid, plane).mMesh;
    const Mesh back = meshioplusplus::mirror(image, plane).mMesh;
    mm_expect_close(solid.Points(), back.Points(), 1.0, "points");
    mm_expect_close(solid.PointData("v"), back.PointData("v"), 1.0, "v");
    for (std::size_t i = 0; i < solid.Cells(0).Conn().Size(); ++i)
        ASSERT_EQ(meshioplusplus::detail::read_int(solid.Cells(0).Conn(), i),
                  meshioplusplus::detail::read_int(back.Cells(0).Conn(), i));
}
