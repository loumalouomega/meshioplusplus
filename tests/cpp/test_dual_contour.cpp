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
// Dual contouring: the topology kernel on every sign pattern
// (detail/dual_contour.hpp), the octree (detail/dual_octree_contour.hpp), and
// isosurface(method = Dual).

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <functional>
#include <map>
#include <random>
#include <set>
#include <string>
#include <vector>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "meshioplusplus/detail/face_mesh.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/operations/convert_cells.hpp"
#include "meshioplusplus/operations/find_intersections.hpp"
#include "meshioplusplus/operations/isosurface.hpp"
#include "../../src/cpp/src/detail/dual_contour.hpp"
#include "../../src/cpp/src/detail/dual_octree_contour.hpp"
#include "mesh_fixtures.hpp"

using namespace meshioplusplus;
using meshioplusplus::detail::Vec3;

namespace {

using Face = std::array<std::int64_t, 4>;
using Field = std::function<double(const Vec3&)>;

/// Hexahedra over nx * ny * nz nodes, spacing Step from Lo.
Mesh dc_grid(std::array<int, 3> Nodes, const Vec3& rLo, double Step) {
    std::vector<std::vector<double>> p;
    for (int k = 0; k < Nodes[2]; ++k)
        for (int j = 0; j < Nodes[1]; ++j)
            for (int i = 0; i < Nodes[0]; ++i)
                p.push_back({rLo[0] + Step * i, rLo[1] + Step * j, rLo[2] + Step * k});
    const auto at = [&](int I, int J, int K) {
        return static_cast<std::int64_t>((K * Nodes[1] + J) * Nodes[0] + I);
    };
    std::vector<std::vector<std::int64_t>> c;
    for (int k = 0; k + 1 < Nodes[2]; ++k)
        for (int j = 0; j + 1 < Nodes[1]; ++j)
            for (int i = 0; i + 1 < Nodes[0]; ++i)
                c.push_back({at(i, j, k), at(i + 1, j, k), at(i + 1, j + 1, k), at(i, j + 1, k),
                             at(i, j, k + 1), at(i + 1, j, k + 1), at(i + 1, j + 1, k + 1),
                             at(i, j + 1, k + 1)});
    return mt::make_mesh(p, "hexahedron", c);
}

/// Whether the faces are a closed, consistently wound manifold: every directed
/// edge once, its opposite once, and one fan around every vertex.
std::string dc_defect(const std::vector<Face>& rFaces) {
    std::map<std::pair<std::int64_t, std::int64_t>, std::size_t> edge;
    std::map<std::int64_t, std::size_t> degree;
    for (std::size_t f = 0; f < rFaces.size(); ++f) {
        const std::size_t n = rFaces[f][3] < 0 ? 3 : 4;
        std::set<std::int64_t> distinct(rFaces[f].begin(), rFaces[f].begin() + n);
        if (distinct.size() != n)
            return "a face repeats a corner";
        for (std::size_t k = 0; k < n; ++k) {
            if (!edge.emplace(std::pair{rFaces[f][k], rFaces[f][(k + 1) % n]}, f).second)
                return "an edge is walked twice the same way";
            ++degree[rFaces[f][k]];
        }
    }
    for (const auto& [e, f] : edge)
        if (edge.count({e.second, e.first}) == 0)
            return "an edge has one face";
    // Walk round each vertex: from the edge out of it, over the face, to the
    // edge into it, whose opposite leaves it again.
    std::set<std::int64_t> seen;
    for (const auto& [e, f0] : edge) {
        const std::int64_t v = e.first;
        if (!seen.insert(v).second)
            continue;
        std::size_t steps = 0, f = f0;
        do {
            const std::size_t n = rFaces[f][3] < 0 ? 3 : 4;
            const std::size_t k = static_cast<std::size_t>(
                std::find(rFaces[f].begin(), rFaces[f].begin() + n, v) - rFaces[f].begin());
            f = edge.at({v, rFaces[f][(k + n - 1) % n]});
            ++steps;
        } while (f != f0);
        if (steps != degree[v])
            return "a vertex has more than one fan";
    }
    return "";
}

struct Contoured {
    detail::DualContour mContour;
    std::vector<Face> mFaces;
    std::vector<Vec3> mPoints;
};

/// The kernel alone, vertices at the mean of their crossings.
Contoured dc_run(const detail::GlobalFaces& rCells, const std::vector<Vec3>& rPoints,
                 const std::vector<double>& rValues) {
    Contoured out;
    out.mContour = detail::dual_contour(rCells, rValues);
    const auto at = detail::dual_contour_at_crossings(out.mContour, rValues, rPoints);
    const std::vector<Vec3> none(at.size(), Vec3{0, 0, 0});
    out.mPoints =
        detail::dual_contour_place(out.mContour, at, none, 0.02,
                                   [](std::int64_t, const Vec3&, const Vec3& rTo) { return rTo; });
    out.mFaces = detail::dual_contour_faces(out.mContour, out.mPoints).mFaces;
    return out;
}

std::vector<Vec3> dc_points(const Mesh& rM) {
    std::vector<Vec3> p(rM.NumPoints());
    for (std::size_t i = 0; i < p.size(); ++i)
        for (std::size_t k = 0; k < 3; ++k)
            p[i][k] = rM.Points().As<double>()[3 * i + k];
    return p;
}

void dc_add(Mesh& rM, const std::string& rName, const Field& rF) {
    const auto p = dc_points(rM);
    NDArray a(DType::Float64, {p.size()});
    for (std::size_t i = 0; i < p.size(); ++i)
        a.As<double>()[i] = rF(p[i]);
    rM.AddPointData(rName, std::move(a));
}

/// The faces of a surface mesh.
std::vector<Face> dc_faces(const Mesh& rM) {
    std::vector<Face> out;
    for (const auto cb : rM.CellRange()) {
        const std::size_t n = cb.NodesPerCell();
        for (std::size_t c = 0; c < cb.NumCells(); ++c) {
            Face f{-1, -1, -1, -1};
            for (std::size_t k = 0; k < n; ++k)
                f[k] = detail::read_int(cb.Conn(), c * n + k);
            out.push_back(f);
        }
    }
    return out;
}

/// Quadrilaterals cut along the shorter diagonal.
std::vector<Face> dc_split(const std::vector<Vec3>& rP, const std::vector<Face>& rF) {
    std::vector<Face> out;
    for (const Face& f : rF) {
        if (f[3] < 0) {
            out.push_back(f);
            continue;
        }
        const auto d = [&](int A, int B) {
            return detail::vec3_norm(detail::vec3_sub(rP[f[A]], rP[f[B]]));
        };
        if (d(0, 2) <= d(1, 3)) {
            out.push_back({f[0], f[1], f[2], -1});
            out.push_back({f[0], f[2], f[3], -1});
        } else {
            out.push_back({f[0], f[1], f[3], -1});
            out.push_back({f[1], f[2], f[3], -1});
        }
    }
    return out;
}

/// The share of triangles with an angle under @p Degrees.
double dc_share_under(const std::vector<Vec3>& rP, const std::vector<Face>& rT, double Degrees) {
    std::size_t bad = 0;
    for (const Face& t : rT) {
        double least = 180.0;
        for (int k = 0; k < 3; ++k) {
            const Vec3 u = detail::vec3_sub(rP[t[(k + 1) % 3]], rP[t[k]]);
            const Vec3 w = detail::vec3_sub(rP[t[(k + 2) % 3]], rP[t[k]]);
            least = std::min(least, std::atan2(detail::vec3_norm(detail::vec3_cross(u, w)),
                                               detail::vec3_dot(u, w)) *
                                        57.29577951308232);
        }
        bad += least < Degrees;
    }
    return static_cast<double>(bad) / static_cast<double>(rT.size());
}

double dc_volume(const std::vector<Vec3>& rP, const std::vector<Face>& rT) {
    double v = 0.0;
    for (const Face& t : rT)
        v += detail::triple_product(rP[t[0]], rP[t[1]], rP[t[2]]) / 6.0;
    return v;
}

double dc_sphere(const Vec3& rX) {
    return detail::vec3_norm(rX) - 0.7;
}

double dc_torus(const Vec3& rX) {
    return std::hypot(std::hypot(rX[0], rX[1]) - 0.6, rX[2]) - 0.25;
}

/// A cube of half-edge 0.5 turned about no axis of the grid: rows are its
/// axes.
const std::array<Vec3, 3> kTurn = [] {
    const Vec3 a = detail::vec3_normalize({0.8, 0.3, 0.52});
    const Vec3 b = detail::vec3_normalize(detail::vec3_cross({0.1, 0.9, 0.2}, a));
    return std::array<Vec3, 3>{a, b, detail::vec3_cross(a, b)};
}();

double dc_cube(const Vec3& rX) {
    double m = -1.0;
    for (const Vec3& a : kTurn)
        m = std::max(m, std::fabs(detail::vec3_dot(a, rX)) - 0.5);
    return m;
}

Vec3 dc_cube_normal(const Vec3& rX) {
    double m = -1.0;
    Vec3 n{};
    for (const Vec3& a : kTurn) {
        const double s = detail::vec3_dot(a, rX);
        if (std::fabs(s) > m) {
            m = std::fabs(s);
            n = detail::vec3_scale(a, s < 0.0 ? -1.0 : 1.0);
        }
    }
    return n;
}

}  // namespace

// Every sign pattern of one cell, and of two cells that share a face: the
// second holds each pair of patterns that meet in an ambiguous face, which is
// where one vertex per component is not enough by itself.
TEST(DualContour, EverySignPatternIsAClosedManifold) {
    std::mt19937_64 g(3);
    for (const int length : {2, 3}) {
        const Mesh grid = dc_grid({4, 4, length + 2}, {0, 0, 0}, 1.0);
        const detail::GlobalFaces cells = detail::build_global_faces(grid);
        const std::vector<Vec3> points = dc_points(grid);
        std::int64_t extra = 0;
        for (unsigned pattern = 1; pattern < (1u << (4 * length)); ++pattern) {
            std::vector<double> v(points.size(), 1.0);
            for (unsigned b = 0; b < 4u * static_cast<unsigned>(length); ++b)
                if ((pattern >> b & 1u) != 0u)
                    v[((b / 4 + 1) * 4 + (b / 2 % 2) + 1) * 4 + (b % 2) + 1] =
                        -0.1 - static_cast<double>(g() % 16) / 4.0;
            const Contoured c = dc_run(cells, points, v);
            ASSERT_EQ(dc_defect(c.mFaces), "") << length << " cells, pattern " << pattern;
            ASSERT_EQ(c.mContour.mNumOpen, 0);
            ASSERT_GT(dc_volume(c.mPoints, dc_split(c.mPoints, c.mFaces)), 0.0)
                << "the normals point toward the increasing field";
            extra += c.mContour.mNumArcVertices;
        }
        EXPECT_GT(extra, 0);  // the case one vertex per component alone would pinch
    }
}

TEST(DualContour, RandomFieldsAreClosedManifolds) {
    std::mt19937_64 g(5);
    const Mesh grid = dc_grid({7, 7, 7}, {0, 0, 0}, 1.0);
    ConvertCellsOptions simplex;
    simplex.mMode = ConvertCellsMode::Simplexify;
    const Mesh tets = convert_cells(grid, simplex).mMesh;
    for (const Mesh* mesh : {&grid, &tets}) {
        const detail::GlobalFaces cells = detail::build_global_faces(*mesh);
        const std::vector<Vec3> points = dc_points(*mesh);
        for (int trial = 0; trial < 200; ++trial) {
            std::vector<double> v(points.size(), 1.0);
            for (std::size_t i = 0; i < v.size(); ++i) {
                bool inner = true;
                for (std::size_t k = 0; k < 3; ++k)
                    inner = inner && points[i][k] > 0.0 && points[i][k] < 6.0;
                // Zeros too: they count as positive.
                if (inner)
                    v[i] = static_cast<double>(static_cast<int>(g() % 9) - 4 - trial % 3);
            }
            const Contoured c = dc_run(cells, points, v);
            ASSERT_EQ(dc_defect(c.mFaces), "") << trial;
        }
    }
}

TEST(DualContour, OctreesOfAnyGradingAreClosedManifolds) {
    std::mt19937_64 g(7);
    for (int trial = 0; trial < 60; ++trial) {
        detail::LinearOctree tree = detail::linear_octree_roots({2, 1, 1}, 4);
        for (int round = 0; round < 4; ++round) {
            std::vector<std::uint8_t> mark(tree.Size());
            for (auto& m : mark)
                m = g() % (round == 0 ? 1 : 3) == 0 && tree.Size() < 1500;
            detail::linear_octree_split(tree, mark, 100000);
        }
        const detail::OctreeComplex complex = detail::octree_complex(tree);
        std::vector<double> v(complex.mCorners.size(), 1.0);
        for (std::size_t i = 0; i < v.size(); ++i) {
            bool inner = true;
            for (std::size_t k = 0; k < 3; ++k)
                inner =
                    inner && complex.mCorners[i][k] > 0 && complex.mCorners[i][k] < tree.Extent(k);
            if (inner)
                v[i] = static_cast<double>(g() % 1000) - 400.5;
        }
        const detail::OctreeContour c =
            detail::dual_octree_contour(tree, complex, {0, 0, 0}, 1.0, v);
        ASSERT_EQ(dc_defect(c.mFaces.mFaces), "") << trial;
        ASSERT_EQ(c.mContour.mNumOpen, 0);
    }
}

// A sphere on a tree that is fine on one side only: no crack where the levels
// meet, and every vertex on the surface.
TEST(DualContour, AGradedOctreeHoldsASphere) {
    detail::LinearOctree tree = detail::linear_octree_roots({1, 1, 1}, 6);
    const double step = 2.0 / 64.0;
    const auto place = [&](const std::array<std::int64_t, 3>& rP) {
        return Vec3{step * static_cast<double>(rP[0]) - 1.0,
                    step * static_cast<double>(rP[1]) - 1.0,
                    step * static_cast<double>(rP[2]) - 1.0};
    };
    for (int level = 0; level < 6; ++level) {
        std::vector<std::uint8_t> mark(tree.Size());
        for (std::size_t i = 0; i < mark.size(); ++i) {
            const auto lo = tree.Lo(i);
            const double half = 0.5 * step * static_cast<double>(tree.Span(i));
            Vec3 c = place(lo);
            for (double& x : c)
                x += half;
            mark[i] = std::fabs(dc_sphere(c)) < 1.8 * half && (level < 4 || c[0] > 0.0);
        }
        detail::linear_octree_split(tree, mark, 1000000);
    }
    const detail::OctreeComplex complex = detail::octree_complex(tree);
    std::vector<double> v;
    std::vector<Vec3> gradient;
    for (const auto& c : complex.mCorners) {
        v.push_back(dc_sphere(place(c)));
        gradient.push_back(place(c));
    }
    const detail::OctreeContour c =
        detail::dual_octree_contour(tree, complex, {-1, -1, -1}, step, v, &gradient);
    EXPECT_EQ(dc_defect(c.mFaces.mFaces), "");
    EXPECT_EQ(c.mContour.mNumArcVertices, 0);
    double far = 0.0;
    for (const Vec3& p : c.mPoints)
        far = std::max(far, std::fabs(dc_sphere(p)));
    EXPECT_LT(far, 0.012);  // the cells are 0.125 and 0.031 wide
    EXPECT_NEAR(dc_volume(c.mPoints, dc_split(c.mPoints, c.mFaces.mFaces)),
                4.0 / 3.0 * 3.14159265358979 * 0.343, 0.02);
}

// The complex of the crossed leaves alone gives the same surface, when the value
// at a hanging corner is the mean of those it hangs on.
TEST(DualContour, TheCrossedLeavesAreEnough) {
    detail::LinearOctree tree = detail::linear_octree_roots({1, 1, 1}, 5);
    std::vector<std::uint8_t> mark;
    for (int round = 0; round < 5; ++round) {
        mark.assign(tree.Size(), 0);
        for (std::size_t i = 0; i < tree.Size(); ++i)
            mark[i] = round < 3 || tree.Lo(i)[0] == 16;
        detail::linear_octree_split(tree, mark, 100000);
    }
    detail::linear_octree_balance(tree, detail::OctreeAdjacency::Full, 100000);
    const detail::OctreeComplex whole = detail::octree_complex(tree);
    // A plane is linear, so every hanging value is the mean.
    const auto field = [](const std::array<std::int64_t, 3>& rP) {
        return static_cast<double>(4 * rP[0] + 2 * rP[1] + rP[2]) - 90.0;
    };
    std::vector<double> values;
    for (const auto& c : whole.mCorners)
        values.push_back(field(c));
    std::vector<char> crossed(tree.Size(), 0);
    std::vector<std::array<std::int64_t, 3>> corners;
    for (std::size_t i = 0; i < tree.Size(); ++i) {
        std::vector<std::array<std::int64_t, 3>> own;
        std::size_t positive = 0;
        for (std::size_t c = 0; c < 8; ++c) {
            auto p = tree.Lo(i);
            for (std::size_t k = 0; k < 3; ++k)
                p[k] += ((c >> k) & 1U) != 0U ? tree.Span(i) : 0;
            own.push_back(p);
            positive += field(p) >= 0.0 ? 1U : 0U;
        }
        if (positive % 8 == 0)
            continue;
        crossed[i] = 1;
        corners.insert(corners.end(), own.begin(), own.end());
    }
    std::sort(corners.begin(), corners.end());
    corners.erase(std::unique(corners.begin(), corners.end()), corners.end());
    std::vector<double> some;
    for (const auto& c : corners)
        some.push_back(field(c));
    const detail::OctreeComplex part = detail::octree_complex(tree, corners, some, crossed);
    EXPECT_LT(part.mCells.mOwner.size(), whole.mCells.mOwner.size() / 2);
    const std::vector<Vec3> slope(whole.mCorners.size(), {4, 2, 1});
    const std::vector<Vec3> some_slope(corners.size(), {4, 2, 1});
    const detail::OctreeContour a =
        detail::dual_octree_contour(tree, whole, {0, 0, 0}, 1.0, values, &slope);
    const detail::OctreeContour b =
        detail::dual_octree_contour(tree, part, {0, 0, 0}, 1.0, some, &some_slope);
    ASSERT_EQ(a.mPoints.size(), b.mPoints.size());
    EXPECT_EQ(a.mFaces.mFaces.size(), b.mFaces.mFaces.size());
    std::vector<Vec3> pa = a.mPoints, pb = b.mPoints;
    std::sort(pa.begin(), pa.end());
    std::sort(pb.begin(), pb.end());
    for (std::size_t i = 0; i < pa.size(); ++i)
        for (std::size_t k = 0; k < 3; ++k)
            EXPECT_NEAR(pa[i][k], pb[i][k], 1e-9);
}

// With the exact crossings and normals (Hermite data) the corners of a turned
// cube come out as they are.
TEST(DualContour, CubeCornersAreExactWithExactNormals) {
    const Mesh grid = dc_grid({25, 25, 25}, {-1, -1, -1}, 1.0 / 12.0);
    const detail::GlobalFaces cells = detail::build_global_faces(grid);
    const std::vector<Vec3> points = dc_points(grid);
    std::vector<double> v;
    for (const Vec3& p : points)
        v.push_back(dc_cube(p));
    const detail::DualContour contour = detail::dual_contour(cells, v);
    std::vector<Vec3> at, normals;
    for (const auto& e : contour.mCrossings) {
        Vec3 a = points[static_cast<std::size_t>(e[0])], b = points[static_cast<std::size_t>(e[1])];
        if (dc_cube(a) > 0.0)
            std::swap(a, b);
        for (int i = 0; i < 60; ++i) {
            const Vec3 m = detail::vec3_scale(detail::vec3_add(a, b), 0.5);
            (dc_cube(m) > 0.0 ? b : a) = m;
        }
        at.push_back(a);
        normals.push_back(dc_cube_normal(a));
    }
    std::vector<Vec3> p = detail::dual_contour_place(
        contour, at, normals, 0.02, [&](std::int64_t Cell, const Vec3&, const Vec3& rTo) {
            Vec3 lo{9, 9, 9}, hi{-9, -9, -9}, x = rTo;
            for (std::size_t k = 0; k < cells.NumCellFaces(static_cast<std::size_t>(Cell)); ++k) {
                const std::int64_t f = cells.CellFaces(static_cast<std::size_t>(Cell))[k];
                for (std::size_t i = 0; i < 4; ++i)
                    for (std::size_t d = 0; d < 3; ++d) {
                        const double q = points[static_cast<std::size_t>(
                            cells.Face(static_cast<std::size_t>(std::abs(f) - 1))[i])][d];
                        lo[d] = std::min(lo[d], q);
                        hi[d] = std::max(hi[d], q);
                    }
            }
            for (std::size_t d = 0; d < 3; ++d)
                x[d] = std::min(std::max(x[d], lo[d]), hi[d]);
            return x;
        });
    EXPECT_EQ(dc_defect(detail::dual_contour_faces(contour, p).mFaces), "");
    // A corner is exact when the edges of its cell cross all three of its planes.
    int exact = 0;
    for (int c = 0; c < 8; ++c) {
        Vec3 corner{0, 0, 0};
        for (int k = 0; k < 3; ++k)
            corner = detail::vec3_add(corner,
                                      detail::vec3_scale(kTurn[k], (c >> k & 1) != 0 ? 0.5 : -0.5));
        double nearest = 9.0;
        for (const Vec3& q : p)
            nearest = std::min(nearest, detail::vec3_norm(detail::vec3_sub(q, corner)));
        std::set<Vec3> planes;
        for (std::size_t i = 0; i < at.size(); ++i) {
            bool cell = true;  // both ends of the edge are nodes of the corner's cell
            for (const std::int64_t e : contour.mCrossings[i])
                for (std::size_t d = 0; d < 3; ++d)
                    cell = cell && std::fabs(12.0 * points[static_cast<std::size_t>(e)][d] -
                                             std::floor(12.0 * corner[d]) - 0.5) < 0.6;
            if (cell)
                planes.insert(normals[i]);
        }
        if (planes.size() < 3)
            continue;
        ++exact;
        EXPECT_LT(nearest, 1e-6) << "corner " << c;
    }
    EXPECT_GE(exact, 4);
}

TEST(IsosurfaceDual, SmoothSurfacesAreClosedWellShapedAndOutward) {
    Mesh grid = dc_grid({25, 25, 25}, {-1, -1, -1}, 1.0 / 12.0);
    dc_add(grid, "sphere", dc_sphere);
    dc_add(grid, "torus", dc_torus);
    dc_add(grid, "cube", dc_cube);
    const double pi = 3.14159265358979;
    const std::map<std::string, double> volume = {
        {"sphere", 4.0 / 3.0 * pi * 0.343}, {"torus", 2.0 * pi * pi * 0.6 * 0.0625}, {"cube", 1.0}};
    for (const auto& [name, want] : volume) {
        IsosurfaceOptions o;
        o.mArrayName = name;
        o.mIsovalues = {0.0};
        const Mesh s = isosurface(grid, o, IsosurfaceMethod::Dual);
        ASSERT_EQ(s.NumCellBlocks(), 1u);
        EXPECT_EQ(std::string(s.Cells(0).Type()), "quad");
        const std::vector<Vec3> p = dc_points(s);
        const std::vector<Face> f = dc_faces(s), t = dc_split(p, f);
        EXPECT_EQ(dc_defect(f), "") << name;
        EXPECT_NEAR(dc_volume(p, t), want, 0.03 * want) << name;
        for (std::size_t i = 0; i < s.NumPoints(); ++i)
            ASSERT_EQ(s.PointData(name).As<double>()[i], 0.0);
        const double under = dc_share_under(p, t, 20.0);
        RecordProperty("under20_" + name, std::to_string(under));
        EXPECT_EQ(find_intersections(s).mNumPairs, 0) << name;
        if (name != "cube") {
            EXPECT_LT(under, 0.05) << name;
        }
    }
}

TEST(IsosurfaceDual, CarriesDataAndProvenance) {
    Mesh grid = dc_grid({9, 9, 9}, {-1, -1, -1}, 0.25);
    dc_add(grid, "f", dc_sphere);
    dc_add(grid, "linear", [](const Vec3& rX) { return 2.0 * rX[0] - rX[1] + 0.5 * rX[2] + 1.0; });
    NDArray id(DType::Int32, {std::size_t{512}});
    for (std::int32_t c = 0; c < 512; ++c)
        id.As<std::int32_t>()[c] = 1000 + c;
    std::vector<NDArray> blocks;
    blocks.push_back(std::move(id));
    grid.AddCellData("id", std::move(blocks));
    ConvertCellsOptions simplex;
    simplex.mMode = ConvertCellsMode::Simplexify;
    const Mesh tets = convert_cells(grid, simplex).mMesh;
    IsosurfaceOptions o;
    o.mArrayName = "f";
    o.mIsovalues = {0.0, -0.2, 5.0};
    o.mRecordParentIds = true;
    for (const Mesh* mesh : {static_cast<const Mesh*>(&grid), &tets}) {
        const Mesh s = isosurface(*mesh, o, IsosurfaceMethod::Dual);
        EXPECT_EQ(dc_defect(dc_faces(s)), "");
        const auto p = dc_points(s);
        for (std::size_t i = 0; i < p.size(); ++i)
            EXPECT_NEAR(s.PointData("linear").As<double>()[i],
                        2.0 * p[i][0] - p[i][1] + 0.5 * p[i][2] + 1.0, 1e-12);
        std::set<std::int64_t> levels;
        for (std::size_t b = 0; b < s.NumCellBlocks(); ++b)
            for (std::size_t c = 0; c < s.Cells(b).NumCells(); ++c) {
                levels.insert(s.CellData("iso:index", b).As<std::int64_t>()[c]);
                const std::int64_t parent = s.CellData("iso:parent_cell", b).As<std::int64_t>()[c];
                EXPECT_EQ(
                    detail::read_int(s.CellData("id", b), c),
                    detail::read_int(mesh->CellData("id", 0), static_cast<std::size_t>(parent)));
            }
        EXPECT_EQ(levels, (std::set<std::int64_t>{0, 1}));
    }
}

// A given gradient puts the corners of the cube back where the field's own
// values, which bend it over a cell, round them.
TEST(IsosurfaceDual, AGivenGradientSharpensTheCreases) {
    Mesh grid = dc_grid({25, 25, 25}, {-1, -1, -1}, 1.0 / 12.0);
    dc_add(grid, "cube", dc_cube);
    const auto points = dc_points(grid);
    NDArray n(DType::Float64, {points.size(), std::size_t{3}});
    for (std::size_t i = 0; i < points.size(); ++i) {
        const Vec3 g = dc_cube_normal(points[i]);
        std::copy(g.begin(), g.end(), n.As<double>() + 3 * i);
    }
    grid.AddPointData("n", std::move(n));
    IsosurfaceOptions o;
    o.mArrayName = "cube";
    o.mIsovalues = {0.0};
    const auto mean = [&](const Mesh& rS) {
        double sum = 0.0;
        for (const Vec3& p : dc_points(rS))
            sum += std::fabs(dc_cube(p));
        return sum / static_cast<double>(rS.NumPoints());
    };
    const double given = mean(isosurface(grid, o, IsosurfaceMethod::Dual, "n"));
    const double fitted = mean(isosurface(grid, o, IsosurfaceMethod::Dual));
    RecordProperty("given", std::to_string(given));
    RecordProperty("fitted", std::to_string(fitted));
    EXPECT_LT(given, fitted);
}

// Both ends of a cut edge say which plane its crossing lies on, so the turned
// cube comes out as it is: the linear crossing missed it by up to 0.017.
TEST(IsosurfaceDual, TheGradientPlacesTheCrossingsAtACrease) {
    Mesh grid = dc_grid({49, 49, 49}, {-1, -1, -1}, 1.0 / 24.0);
    dc_add(grid, "cube", dc_cube);
    dc_add(grid, "sphere", dc_sphere);
    const auto points = dc_points(grid);
    NDArray n(DType::Float64, {points.size(), std::size_t{3}});
    NDArray r(DType::Float64, {points.size(), std::size_t{3}});
    for (std::size_t i = 0; i < points.size(); ++i) {
        const Vec3 g = dc_cube_normal(points[i]);
        std::copy(g.begin(), g.end(), n.As<double>() + 3 * i);
        const Vec3 h = detail::vec3_normalize(points[i]);
        std::copy(h.begin(), h.end(), r.As<double>() + 3 * i);
    }
    grid.AddPointData("n", std::move(n));
    grid.AddPointData("r", std::move(r));
    const auto worst = [&](const char* pName, const char* pGradient, const auto& rField) {
        IsosurfaceOptions o;
        o.mArrayName = pName;
        o.mIsovalues = {0.0};
        IsosurfaceReport report;
        const Mesh s = isosurface(grid, o, IsosurfaceMethod::Dual, pGradient, report);
        EXPECT_EQ(dc_defect(dc_faces(s)), "") << pName;
        EXPECT_EQ(find_intersections(s).mNumPairs, 0) << pName;
        EXPECT_EQ(report.mNumCrossingFaces, 0) << pName;
        double far = 0.0;
        for (const Vec3& p : dc_points(s))
            far = std::max(far, std::fabs(rField(p)));
        return far;
    };
    const double cube = worst("cube", "n", dc_cube);
    RecordProperty("cube", std::to_string(cube));
    EXPECT_LT(cube, 1e-3);
    // A field that is smooth keeps its linear crossings.
    EXPECT_LT(worst("sphere", "r", dc_sphere), 9e-4);
}

// A crease that zigzags between cells has vertices next to each other in the
// wrong order: they stay on it. Drawn back to the mean of their crossings at
// once, they left it on 11 of these 12 cubes; on the 3 left the grid misses the
// tip of a corner.
TEST(IsosurfaceDual, VerticesOfAFoldedCreaseStayOnIt) {
    std::mt19937_64 g(5);
    const auto pick = [&] { return static_cast<double>(g() % 20001) / 10000.0 - 1.0; };
    int off = 0;
    constexpr int trials = 12;
    for (int trial = 0; trial < trials; ++trial) {
        std::array<Vec3, 3> axes{};
        std::array<double, 6> r{};
        for (double& x : r)
            x = pick();
        axes[0] = detail::vec3_normalize({r[0], r[1], r[2]});
        axes[1] = detail::vec3_normalize(detail::vec3_cross({r[3], r[4], r[5]}, axes[0]));
        axes[2] = detail::vec3_cross(axes[0], axes[1]);
        const auto cube = [&](const Vec3& rX, Vec3& rN) {
            double m = -1.0;
            for (const Vec3& a : axes)
                if (const double s = detail::vec3_dot(a, rX); std::fabs(s) > m) {
                    m = std::fabs(s);
                    rN = detail::vec3_scale(a, s < 0.0 ? -1.0 : 1.0);
                }
            return m - 0.5;
        };
        Mesh grid = dc_grid({33, 33, 33}, {-1, -1, -1}, 1.0 / 16.0);
        const auto points = dc_points(grid);
        NDArray f(DType::Float64, {points.size()});
        NDArray n(DType::Float64, {points.size(), std::size_t{3}});
        for (std::size_t i = 0; i < points.size(); ++i) {
            Vec3 normal{};
            f.As<double>()[i] = cube(points[i], normal);
            std::copy(normal.begin(), normal.end(), n.As<double>() + 3 * i);
        }
        grid.AddPointData("f", std::move(f));
        grid.AddPointData("n", std::move(n));
        IsosurfaceOptions o;
        o.mArrayName = "f";
        o.mIsovalues = {0.0};
        IsosurfaceReport report;
        const Mesh s = isosurface(grid, o, IsosurfaceMethod::Dual, "n", report);
        EXPECT_EQ(dc_defect(dc_faces(s)), "") << trial;
        EXPECT_EQ(find_intersections(s).mNumPairs, 0) << trial;
        double far = 0.0;
        for (const Vec3& p : dc_points(s)) {
            Vec3 normal{};
            far = std::max(far, std::fabs(cube(p, normal)));
        }
        off += far > 1e-9 ? 1 : 0;
    }
    RecordProperty("off", std::to_string(off));
    EXPECT_LE(off, 3);
}

// Needles thinner than a cell fold the faces around them; the vertices go back
// toward their crossings until no face passes through another.
TEST(IsosurfaceDual, FacesThatCrossArePulledApart) {
    std::mt19937_64 g(11);
    std::int64_t pulled = 0, before = 0;
    for (int trial = 0; trial < 40; ++trial) {
        Mesh grid = dc_grid({9, 9, 9}, {-1, -1, -1}, 0.25);
        const auto points = dc_points(grid);
        NDArray f(DType::Float64, {points.size()});
        NDArray n(DType::Float64, {points.size(), std::size_t{3}});
        for (std::size_t i = 0; i < points.size(); ++i) {
            const bool inner = std::fabs(points[i][0]) < 0.9 && std::fabs(points[i][1]) < 0.9 &&
                               std::fabs(points[i][2]) < 0.9;
            f.As<double>()[i] = inner ? static_cast<double>(g() % 100) / 50.0 - 0.7 : 1.0;
            for (std::size_t k = 0; k < 3; ++k)
                n.As<double>()[3 * i + k] = static_cast<double>(g() % 200) / 100.0 - 1.0;
        }
        std::vector<double> v(f.As<double>(), f.As<double>() + points.size());
        std::vector<Vec3> normals(points.size());
        for (std::size_t i = 0; i < points.size(); ++i)
            for (std::size_t k = 0; k < 3; ++k)
                normals[i][k] = n.As<double>()[3 * i + k];
        grid.AddPointData("f", std::move(f));
        grid.AddPointData("n", std::move(n));
        IsosurfaceOptions o;
        o.mArrayName = "f";
        o.mIsovalues = {0.0};
        IsosurfaceReport report;
        const Mesh s = isosurface(grid, o, IsosurfaceMethod::Dual, "n", report);
        EXPECT_EQ(dc_defect(dc_faces(s)), "") << trial;
        const FindIntersectionsResult found = find_intersections(s);
        EXPECT_EQ(found.mNumPairs == 0, report.mNumCrossingFaces == 0) << trial;
        pulled += report.mNumVerticesPulled;
        before += found.mNumPairs;
    }
    RecordProperty("pulled", std::to_string(pulled));
    RecordProperty("left", std::to_string(before));
    EXPECT_GT(pulled, 0);
}

TEST(IsosurfaceDual, OpensOnlyAtTheBoundary) {
    // A plane through the block: four cells around every inner edge.
    Mesh grid = dc_grid({6, 6, 6}, {0, 0, 0}, 1.0);
    dc_add(grid, "z", [](const Vec3& rX) { return rX[2]; });
    IsosurfaceOptions o;
    o.mArrayName = "z";
    o.mIsovalues = {2.25};
    const Mesh s = isosurface(grid, o, IsosurfaceMethod::Dual);
    ASSERT_EQ(s.Cells(0).NumCells(), 16u);  // inner nodes only: 4 x 4
    EXPECT_EQ(s.NumPoints(), 25u);
    for (const Vec3& p : dc_points(s))
        EXPECT_NEAR(p[2], 2.25, 1e-14);
}

TEST(IsosurfaceDual, RefusesByName) {
    EXPECT_EQ(isosurface_method_from_name("tetra"), IsosurfaceMethod::Tetra);
    EXPECT_EQ(isosurface_method_from_name("dual"), IsosurfaceMethod::Dual);
    EXPECT_THROW((void)isosurface_method_from_name("mc"), std::invalid_argument);
    IsosurfaceOptions o;
    o.mArrayName = "f";
    o.mIsovalues = {0.0};
    Mesh flat = mt::tri_mesh();
    dc_add(flat, "f", dc_sphere);
    EXPECT_THROW((void)isosurface(flat, o, IsosurfaceMethod::Dual), std::invalid_argument);
    Mesh grid = dc_grid({3, 3, 3}, {-1, -1, -1}, 1.0);
    dc_add(grid, "f", dc_sphere);
    EXPECT_THROW((void)isosurface(grid, o, IsosurfaceMethod::Tetra, "f"), std::invalid_argument);
    EXPECT_THROW((void)isosurface(grid, o, IsosurfaceMethod::Dual, "f"), std::invalid_argument);
    EXPECT_THROW((void)isosurface(grid, o, IsosurfaceMethod::Dual, "none"), std::invalid_argument);
}
