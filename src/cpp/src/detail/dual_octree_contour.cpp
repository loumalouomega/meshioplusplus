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
// The octree as a conforming complex, and its contour; see the header.

// System includes
#include <algorithm>
#include <stdexcept>
#include <string>
#include <utility>

// Project includes (private, not installed)
#include "dual_octree_contour.hpp"

// Project includes
#include "meshioplusplus/parallel.hpp"

namespace meshioplusplus {
namespace detail {

namespace {

using LatticePoint = std::array<std::int64_t, 3>;

/// The corner of @p rC at @p rP, or -1.
std::int64_t oc_find(const std::vector<LatticePoint>& rC, const LatticePoint& rP) {
    const auto it = std::lower_bound(rC.begin(), rC.end(), rP);
    return it != rC.end() && *it == rP ? static_cast<std::int64_t>(it - rC.begin()) : -1;
}

/// The corners strictly between @p rA and @p rB, in order. An edge of a leaf
/// holds a hanging corner exactly when it holds one at its middle.
void oc_between(const std::vector<LatticePoint>& rC, const LatticePoint& rA, const LatticePoint& rB,
                std::vector<std::int64_t>& rOut) {
    LatticePoint m{};
    for (std::size_t k = 0; k < 3; ++k) {
        if ((rA[k] + rB[k]) % 2 != 0)
            return;
        m[k] = (rA[k] + rB[k]) / 2;
    }
    const std::int64_t v = oc_find(rC, m);
    if (v < 0)
        return;
    oc_between(rC, rA, m, rOut);
    rOut.push_back(v);
    oc_between(rC, m, rB, rOut);
}

}  // namespace

OctreeComplex octree_complex(const LinearOctree& rTree) {
    OctreeComplex out;
    const std::size_t n = rTree.Size();
    std::vector<LatticePoint>& corners = out.mCorners;
    corners.resize(8 * n);
    parallel_for(n, [&](std::size_t i) {
        const LatticePoint lo = rTree.Lo(i);
        const std::int64_t s = rTree.Span(i);
        for (std::size_t c = 0; c < 8; ++c)
            corners[8 * i + c] = {lo[0] + ((c & 1u) != 0u ? s : 0),
                                  lo[1] + ((c & 2u) != 0u ? s : 0),
                                  lo[2] + ((c & 4u) != 0u ? s : 0)};
    });
    parallel_sort(corners.begin(), corners.end());
    corners.erase(std::unique(corners.begin(), corners.end()), corners.end());

    // Each minimal face is a whole face of the smaller leaf beside it (of the
    // one on the low side when they are equal), which owns it.
    GlobalFaces& cells = out.mCells;
    cells.mFaceStart.push_back(0);
    std::vector<std::int64_t> beside;
    for (std::size_t i = 0; i < n; ++i) {
        const LatticePoint lo = rTree.Lo(i);
        const std::int64_t s = rTree.Span(i);
        for (std::size_t axis = 0; axis < 3; ++axis)
            for (const int side : {-1, 1}) {
                std::array<int, 3> d{0, 0, 0};
                d[axis] = side;
                linear_octree_neighbours_into(rTree, i, d[0], d[1], d[2], beside);
                std::int64_t other = -1;
                if (!beside.empty()) {
                    other = beside[0];
                    const std::int64_t t = rTree.Span(static_cast<std::size_t>(other));
                    if (t < s || (t == s && side < 0))
                        continue;  // theirs
                }
                // The four corners, wound out of this leaf.
                const std::size_t u = (axis + 1) % 3, w = (axis + 2) % 3;
                std::array<LatticePoint, 4> q{lo, lo, lo, lo};
                for (LatticePoint& c : q)
                    c[axis] += side > 0 ? s : 0;
                q[1][u] += s;
                q[2][u] += s;
                q[2][w] += s;
                q[3][w] += s;
                if (side < 0)
                    std::swap(q[1], q[3]);
                for (std::size_t k = 0; k < 4; ++k) {
                    cells.mFaceNodes.push_back(oc_find(corners, q[k]));
                    oc_between(corners, q[k], q[(k + 1) % 4], cells.mFaceNodes);
                }
                cells.mFaceStart.push_back(static_cast<std::int64_t>(cells.mFaceNodes.size()));
                cells.mOwner.push_back(static_cast<std::int64_t>(i));
                cells.mNeighbour.push_back(other);
            }
    }
    return out;
}

OctreeContour dual_octree_contour(const LinearOctree& rTree, const OctreeComplex& rComplex,
                                  const Vec3& rOrigin, double Step,
                                  const std::vector<double>& rValues,
                                  const std::vector<Vec3>* pGradients, double Rank) {
    const std::size_t n = rComplex.mCorners.size();
    if (rValues.size() != n || (pGradients != nullptr && pGradients->size() != n))
        throw std::invalid_argument("meshio++: dual_octree_contour: " + std::to_string(n) +
                                    " corners need as many values and gradients");
    const auto place = [&](const LatticePoint& rP) {
        Vec3 x{};
        for (std::size_t k = 0; k < 3; ++k)
            x[k] = rOrigin[k] + Step * static_cast<double>(rP[k]);
        return x;
    };
    std::vector<Vec3> points(n);
    parallel_for(n, [&](std::size_t i) { points[i] = place(rComplex.mCorners[i]); });
    OctreeContour out;
    out.mContour = dual_contour(rComplex.mCells, rValues);
    const std::vector<Vec3> at = dual_contour_at_crossings(out.mContour, rValues, points);
    const std::vector<Vec3> normals =
        pGradients == nullptr
            ? dual_contour_gradients(out.mContour, rComplex.mCells, points, rValues)
            : dual_contour_at_crossings(out.mContour, rValues, *pGradients);
    out.mPoints = dual_contour_place(
        out.mContour, at, normals, Rank, [&](std::int64_t Cell, const Vec3&, const Vec3& rTo) {
            const LatticePoint lo = rTree.Lo(static_cast<std::size_t>(Cell));
            const std::int64_t s = rTree.Span(static_cast<std::size_t>(Cell));
            const Vec3 a = place(lo), b = place({lo[0] + s, lo[1] + s, lo[2] + s});
            Vec3 x = rTo;
            for (std::size_t k = 0; k < 3; ++k)
                x[k] = std::min(std::max(x[k], a[k]), b[k]);
            return x;
        });
    out.mFaces = dual_contour_faces(out.mContour, out.mPoints);
    return out;
}

}  // namespace detail
}  // namespace meshioplusplus
