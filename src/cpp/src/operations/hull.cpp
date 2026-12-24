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
// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/operations/hull.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/parallel.hpp"
#include "meshioplusplus/detail/surface_distance.hpp"
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/detail/subset.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "../detail/cdt2d.hpp"
#include "../detail/dt3d.hpp"
#include "../detail/edge_use_table.hpp"
#include "../detail/fem_kernels.hpp"
#include "../detail/geometry_utils.hpp"
#include "../detail/predicates.hpp"
#include "../detail/union_find.hpp"
#include "meshioplusplus/detail/geometry.hpp"

namespace meshioplusplus {

namespace {

using detail::Vec3;

/// Every point as three doubles (a 2-D point gets z = 0); refuses non-finite
/// coordinates and 1-D points by name.
std::vector<Vec3> hull_points(const Mesh& rMesh, const char* pOp) {
    const std::size_t n = rMesh.NumPoints();
    const std::size_t dim = rMesh.PointDim();
    if (n > 0 && dim < 2)
        throw std::invalid_argument(std::string("meshio++: ") + pOp +
                                    ": the points must have 2 or 3 coordinates, not " +
                                    std::to_string(dim));
    std::vector<Vec3> out(n, Vec3{0.0, 0.0, 0.0});
    const NDArray& points = rMesh.Points();
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t k = 0; k < dim && k < 3; ++k) {
            const double v = detail::read_double(points, i * dim + k);
            if (!std::isfinite(v))
                throw std::invalid_argument(std::string("meshio++: ") + pOp + ": point " +
                                            std::to_string(i) + " has a non-finite coordinate");
            out[i][k] = v;
        }
    return out;
}

/// Andrew's monotone chain over (x, y): the strictly convex hull,
/// counter-clockwise from the lowest-leftmost point, as input indices (the
/// first of any coincident points). Fewer than three entries: collinear.
std::vector<std::int64_t> hull_chain_2d(const std::vector<Vec3>& rP) {
    std::vector<std::int64_t> order(rP.size());
    for (std::size_t i = 0; i < order.size(); ++i)
        order[i] = static_cast<std::int64_t>(i);
    std::sort(order.begin(), order.end(), [&](std::int64_t A, std::int64_t B) {
        const Vec3& a = rP[static_cast<std::size_t>(A)];
        const Vec3& b = rP[static_cast<std::size_t>(B)];
        if (a[0] != b[0])
            return a[0] < b[0];
        if (a[1] != b[1])
            return a[1] < b[1];
        return A < B;
    });
    std::vector<std::int64_t> unique;
    unique.reserve(order.size());
    for (const std::int64_t i : order) {
        if (!unique.empty()) {
            const Vec3& last = rP[static_cast<std::size_t>(unique.back())];
            const Vec3& p = rP[static_cast<std::size_t>(i)];
            if (last[0] == p[0] && last[1] == p[1])
                continue;
        }
        unique.push_back(i);
    }
    if (unique.size() < 3)
        return unique;
    const auto turn = [&](std::int64_t A, std::int64_t B, std::int64_t C) {
        return detail::orient2d(rP[static_cast<std::size_t>(A)].data(),
                                rP[static_cast<std::size_t>(B)].data(),
                                rP[static_cast<std::size_t>(C)].data());
    };
    std::vector<std::int64_t> hull(2 * unique.size());
    std::size_t k = 0;
    for (const std::int64_t i : unique) {  // lower chain
        while (k >= 2 && turn(hull[k - 2], hull[k - 1], i) <= 0.0)
            --k;
        hull[k++] = i;
    }
    for (std::size_t j = unique.size() - 1, lower = k + 1; j-- > 0;) {  // upper chain
        const std::int64_t i = unique[j];
        while (k >= lower && turn(hull[k - 2], hull[k - 1], i) <= 0.0)
            --k;
        hull[k++] = i;
    }
    hull.resize(k - 1);  // the last point repeats the first
    return hull;
}

/// A hull face: counter-clockwise seen from outside; `mN[e]` the face across
/// edge `e` = (`mV[e]`, `mV[(e + 1) % 3]`).
struct HullFace {
    std::array<std::int64_t, 3> mV{};
    std::array<std::int64_t, 3> mN{-1, -1, -1};
    std::vector<std::int64_t> mOutside;
    bool mAlive = true;
    /// The eye that last tested this face, and whether it sees it (a stamp,
    /// so no per-step array over every face ever made).
    std::int64_t mTestedBy = -1;
    bool mVisible = false;
};

class HullBuilder {
public:
    explicit HullBuilder(const std::vector<Vec3>& rP) : mP(rP) {}

    /// Strictly outside the face's plane (exact).
    bool Sees(const HullFace& rF, std::int64_t P) const {
        return detail::orient3d(At(rF.mV[0]), At(rF.mV[1]), At(rF.mV[2]), At(P)) < 0.0;
    }

    void Build() {
        std::array<std::int64_t, 4> s = InitialSimplex();
        // Each face of the tetrahedron, wound so the opposite vertex is
        // inside (orient3d > 0: below the face).
        const std::array<std::array<int, 4>, 4> kFaces{
            {{0, 1, 2, 3}, {0, 3, 1, 2}, {1, 3, 2, 0}, {0, 2, 3, 1}}};
        for (const auto& f : kFaces) {
            HullFace face;
            face.mV = {s[static_cast<std::size_t>(f[0])], s[static_cast<std::size_t>(f[1])],
                       s[static_cast<std::size_t>(f[2])]};
            if (detail::orient3d(At(face.mV[0]), At(face.mV[1]), At(face.mV[2]),
                                 At(s[static_cast<std::size_t>(f[3])])) < 0.0)
                std::swap(face.mV[1], face.mV[2]);
            mFaces.push_back(std::move(face));
        }
        LinkAll();
        std::vector<char> in_simplex(mP.size(), 0);
        for (const std::int64_t v : s)
            in_simplex[static_cast<std::size_t>(v)] = 1;
        for (std::size_t i = 0; i < mP.size(); ++i) {
            if (in_simplex[i])
                continue;
            for (auto& face : mFaces)
                if (Sees(face, static_cast<std::int64_t>(i))) {
                    face.mOutside.push_back(static_cast<std::int64_t>(i));
                    break;
                }
        }
        std::deque<std::int64_t> queue;
        for (std::size_t f = 0; f < mFaces.size(); ++f)
            queue.push_back(static_cast<std::int64_t>(f));
        while (!queue.empty()) {
            const std::int64_t f = queue.front();
            queue.pop_front();
            if (!mFaces[static_cast<std::size_t>(f)].mAlive ||
                mFaces[static_cast<std::size_t>(f)].mOutside.empty())
                continue;
            for (const std::int64_t created : AddPoint(f))
                queue.push_back(created);
        }
    }

    const std::vector<HullFace>& Faces() const { return mFaces; }

private:
    const std::vector<Vec3>& mP;
    std::vector<HullFace> mFaces;

    const double* At(std::int64_t I) const { return mP[static_cast<std::size_t>(I)].data(); }

    bool Collinear(std::int64_t A, std::int64_t B, std::int64_t C) const {
        // Collinear in 3-D exactly when every coordinate projection is.
        for (int drop = 0; drop < 3; ++drop) {
            const int u = (drop + 1) % 3, v = (drop + 2) % 3;
            const double a[2] = {At(A)[u], At(A)[v]};
            const double b[2] = {At(B)[u], At(B)[v]};
            const double c[2] = {At(C)[u], At(C)[v]};
            if (detail::orient2d(a, b, c) != 0.0)
                return false;
        }
        return true;
    }

    std::array<std::int64_t, 4> InitialSimplex() const {
        const std::size_t n = mP.size();
        const auto less = [&](std::size_t A, std::size_t B) { return mP[A] < mP[B]; };
        std::size_t lo = 0, hi = 0;
        for (std::size_t i = 1; i < n; ++i) {
            if (less(i, lo))
                lo = i;
            if (less(hi, i))
                hi = i;
        }
        if (mP[lo] == mP[hi])
            throw std::invalid_argument(
                "meshio++: convex_hull: the points all coincide; they span no hull");
        const auto a = static_cast<std::int64_t>(lo), b = static_cast<std::int64_t>(hi);
        // The point farthest from the line (a, b) that is exactly off it.
        const Vec3 d = detail::MathUtils::Sub(mP[hi], mP[lo]);
        std::int64_t c = -1;
        double best = -1.0;
        for (std::size_t i = 0; i < n; ++i) {
            const double dist = detail::MathUtils::NormSq(
                detail::MathUtils::Cross(d, detail::MathUtils::Sub(mP[i], mP[lo])));
            if (dist > best && !Collinear(a, b, static_cast<std::int64_t>(i))) {
                best = dist;
                c = static_cast<std::int64_t>(i);
            }
        }
        if (c < 0)
            throw std::invalid_argument(
                "meshio++: convex_hull: the points are collinear; they span no hull");
        // The point farthest from the plane (a, b, c) that is exactly off it.
        std::int64_t e = -1;
        best = -1.0;
        for (std::size_t i = 0; i < n; ++i) {
            const double o = detail::orient3d(At(a), At(b), At(c), mP[i].data());
            if (o != 0.0 && std::abs(o) > best) {
                best = std::abs(o);
                e = static_cast<std::int64_t>(i);
            }
        }
        if (e < 0)
            throw std::invalid_argument(
                "meshio++: convex_hull: the points are coplanar, so they span no 3-D hull; "
                "pass dimension=2 for points in the x, y plane");
        return {a, b, c, e};
    }

    /// Neighbour links of the initial tetrahedron (four faces, so a plain search).
    void LinkAll() {
        for (std::size_t f = 0; f < mFaces.size(); ++f)
            for (std::size_t e = 0; e < 3; ++e) {
                const std::int64_t from = mFaces[f].mV[e], to = mFaces[f].mV[(e + 1) % 3];
                for (std::size_t g = 0; g < mFaces.size(); ++g)
                    for (std::size_t h = 0; h < 3; ++h)
                        if (mFaces[g].mV[h] == to && mFaces[g].mV[(h + 1) % 3] == from)
                            mFaces[f].mN[e] = static_cast<std::int64_t>(g);
            }
    }

    /// Adds the farthest outside point of face `F`; returns the new faces.
    std::vector<std::int64_t> AddPoint(std::int64_t F) {
        HullFace& start = mFaces[static_cast<std::size_t>(F)];
        // The farthest outside point (floating distance; the visibility
        // decisions below are exact), the lowest index on a tie.
        const double* a = At(start.mV[0]);
        const double* b = At(start.mV[1]);
        const double* c = At(start.mV[2]);
        const Vec3 nrm = detail::GeometryUtils::TriangleNormal(a, b, c);
        std::int64_t eye = -1;
        double best = -std::numeric_limits<double>::infinity();
        for (const std::int64_t p : start.mOutside) {
            const double* q = At(p);
            const double dist = detail::MathUtils::Dot(nrm, detail::MathUtils::Sub(q, a));
            if (dist > best || (dist == best && p < eye)) {
                best = dist;
                eye = p;
            }
        }
        // The faces the eye sees: connected, found from F across edges.
        std::vector<std::int64_t> visible{F};
        start.mTestedBy = eye;
        start.mVisible = true;
        for (std::size_t k = 0; k < visible.size(); ++k) {
            const std::array<std::int64_t, 3> around =
                mFaces[static_cast<std::size_t>(visible[k])].mN;
            for (const std::int64_t nb : around) {
                HullFace& other = mFaces[static_cast<std::size_t>(nb)];
                if (other.mTestedBy == eye)
                    continue;
                other.mTestedBy = eye;
                other.mVisible = Sees(other, eye);
                if (other.mVisible)
                    visible.push_back(nb);
            }
        }
        // The horizon: edges of visible faces whose neighbour is not; a new
        // face (a, b, eye) on each keeps the visible face's winding.
        std::vector<std::int64_t> created;
        std::unordered_map<std::int64_t, std::int64_t> by_start, by_end;
        for (const std::int64_t vf : visible) {
            for (int e = 0; e < 3; ++e) {
                const HullFace& face = mFaces[static_cast<std::size_t>(vf)];
                const std::int64_t nb = face.mN[static_cast<std::size_t>(e)];
                if (mFaces[static_cast<std::size_t>(nb)].mVisible &&
                    mFaces[static_cast<std::size_t>(nb)].mTestedBy == eye)
                    continue;
                HullFace nf;
                nf.mV = {face.mV[static_cast<std::size_t>(e)],
                         face.mV[static_cast<std::size_t>((e + 1) % 3)], eye};
                nf.mN[0] = nb;
                nf.mTestedBy = eye;
                const auto id = static_cast<std::int64_t>(mFaces.size());
                HullFace& other = mFaces[static_cast<std::size_t>(nb)];
                for (int oe = 0; oe < 3; ++oe)
                    if (other.mN[static_cast<std::size_t>(oe)] == vf &&
                        other.mV[static_cast<std::size_t>(oe)] == nf.mV[1])
                        other.mN[static_cast<std::size_t>(oe)] = id;
                if (!by_start.emplace(nf.mV[0], id).second || !by_end.emplace(nf.mV[1], id).second)
                    throw std::runtime_error(
                        "meshio++: convex_hull: internal error: the horizon is not a simple "
                        "cycle");
                mFaces.push_back(std::move(nf));
                created.push_back(id);
            }
        }
        for (const std::int64_t id : created) {
            HullFace& nf = mFaces[static_cast<std::size_t>(id)];
            nf.mN[1] = by_start.at(nf.mV[1]);  // across (b, eye): the face starting at b
            nf.mN[2] = by_end.at(nf.mV[0]);    // across (eye, a): the face ending at a
        }
        // The visible faces' outside points go to the first new face that
        // sees them; the rest are inside now.
        for (const std::int64_t vf : visible) {
            HullFace& face = mFaces[static_cast<std::size_t>(vf)];
            face.mAlive = false;
            std::vector<std::int64_t> outside;
            outside.swap(face.mOutside);
            for (const std::int64_t p : outside) {
                if (p == eye)
                    continue;
                for (const std::int64_t id : created) {
                    HullFace& nf = mFaces[static_cast<std::size_t>(id)];
                    if (Sees(nf, p)) {
                        nf.mOutside.push_back(p);
                        break;
                    }
                }
            }
        }
        return created;
    }
};

/// The hull's faces regrouped into its facets: adjacent faces in one plane
/// (exact `orient3d` == 0) form a convex polygon, reduced to its strict
/// corners (a point inside it or on its edges, which quickhull may have made
/// a vertex while the hull was still growing, is not extreme) and fanned
/// into triangles, wound outward.
std::vector<std::array<std::int64_t, 3>> hull_facets(const std::vector<Vec3>& rP,
                                                     const std::vector<HullFace>& rFaces) {
    detail::UnionFind<std::int64_t> sets(rFaces.size());
    const auto find = [&](std::int64_t F) { return sets.Find(F); };
    for (std::size_t f = 0; f < rFaces.size(); ++f) {
        const HullFace& face = rFaces[f];
        if (!face.mAlive)
            continue;
        for (std::size_t e = 0; e < 3; ++e) {
            const HullFace& other = rFaces[static_cast<std::size_t>(face.mN[e])];
            std::int64_t opposite = -1;
            for (const std::int64_t v : other.mV)
                if (v != face.mV[e] && v != face.mV[(e + 1) % 3])
                    opposite = v;
            if (detail::orient3d(rP[static_cast<std::size_t>(face.mV[0])].data(),
                                 rP[static_cast<std::size_t>(face.mV[1])].data(),
                                 rP[static_cast<std::size_t>(face.mV[2])].data(),
                                 rP[static_cast<std::size_t>(opposite)].data()) == 0.0) {
                sets.Unite(static_cast<std::int64_t>(f), face.mN[e]);
            }
        }
    }
    // Facets in the order of their first face; their vertices, ascending.
    std::vector<std::int64_t> roots;
    std::unordered_map<std::int64_t, std::vector<std::int64_t>> members;
    for (std::size_t f = 0; f < rFaces.size(); ++f) {
        if (!rFaces[f].mAlive)
            continue;
        const std::int64_t r = find(static_cast<std::int64_t>(f));
        auto& list = members[r];
        if (list.empty())
            roots.push_back(r);
        list.insert(list.end(), rFaces[f].mV.begin(), rFaces[f].mV.end());
    }
    std::vector<std::array<std::int64_t, 3>> out;
    for (const std::int64_t r : roots) {
        std::vector<std::int64_t>& verts = members[r];
        std::sort(verts.begin(), verts.end());
        verts.erase(std::unique(verts.begin(), verts.end()), verts.end());
        const HullFace& first = rFaces[static_cast<std::size_t>(r)];
        if (verts.size() == 3) {
            out.push_back(first.mV);
            continue;
        }
        // Project along the normal's largest component, keeping the winding
        // (counter-clockwise from outside is counter-clockwise in (u, v)).
        const double* a = rP[static_cast<std::size_t>(first.mV[0])].data();
        const double* b = rP[static_cast<std::size_t>(first.mV[1])].data();
        const double* c = rP[static_cast<std::size_t>(first.mV[2])].data();
        const Vec3 n{(b[1] - a[1]) * (c[2] - a[2]) - (b[2] - a[2]) * (c[1] - a[1]),
                     (b[2] - a[2]) * (c[0] - a[0]) - (b[0] - a[0]) * (c[2] - a[2]),
                     (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])};
        std::size_t k = 0;
        for (std::size_t j = 1; j < 3; ++j)
            if (std::abs(n[j]) > std::abs(n[k]))
                k = j;
        std::size_t u = (k + 1) % 3, v = (k + 2) % 3;
        if (n[k] < 0.0)
            std::swap(u, v);
        std::vector<Vec3> plane(verts.size());
        for (std::size_t i = 0; i < verts.size(); ++i) {
            const Vec3& q = rP[static_cast<std::size_t>(verts[i])];
            plane[i] = {q[u], q[v], 0.0};
        }
        const std::vector<std::int64_t> chain = hull_chain_2d(plane);
        for (std::size_t i = 1; i + 1 < chain.size(); ++i)
            out.push_back({verts[static_cast<std::size_t>(chain[0])],
                           verts[static_cast<std::size_t>(chain[i])],
                           verts[static_cast<std::size_t>(chain[i + 1])]});
    }
    return out;
}

/// The hull vertices' output mesh: their points, gathered point data,
/// `hull:point_id`, field data.
Mesh hull_vertex_mesh(const Mesh& rMesh, const std::vector<std::int64_t>& rIds) {
    Mesh out;
    out.AssignPoints(detail::subset_gather_rows(rMesh.Points(), rIds));
    for (const std::string& name : rMesh.PointDataNames())
        out.AddPointData(name, detail::subset_gather_rows(rMesh.PointData(name), rIds));
    NDArray ids(DType::Int64, {rIds.size()});
    std::copy(rIds.begin(), rIds.end(), ids.As<std::int64_t>());
    out.AddPointData(kHullPointIdName, std::move(ids));
    for (const std::string& name : rMesh.FieldDataNames())
        out.AddFieldData(name, detail::data_owned_copy(rMesh.FieldData(name)));
    return out;
}

}  // namespace

ConvexHullResult convex_hull(const Mesh& rMesh, const ConvexHullOptions& rOptions) {
    if (rOptions.mDimension != 0 && rOptions.mDimension != 2 && rOptions.mDimension != 3)
        throw std::invalid_argument(
            "meshio++: convex_hull: dimension must be 0 (automatic), 2 "
            "or 3, not " +
            std::to_string(rOptions.mDimension));
    const std::vector<Vec3> p = hull_points(rMesh, "convex_hull");
    if (p.size() < 3)
        throw std::invalid_argument("meshio++: convex_hull: needs at least three points, not " +
                                    std::to_string(p.size()));
    int dimension = rOptions.mDimension;
    if (dimension == 0) {
        dimension = 2;
        if (rMesh.PointDim() >= 3)
            for (const Vec3& q : p)
                if (q[2] != p[0][2]) {
                    dimension = 3;
                    break;
                }
    }
    if (dimension == 3 && rMesh.PointDim() < 3)
        throw std::invalid_argument(
            "meshio++: convex_hull: dimension 3 needs points with three coordinates");

    ConvexHullResult result;
    result.mDimension = dimension;
    if (dimension == 2) {
        const std::vector<std::int64_t> chain = hull_chain_2d(p);
        if (chain.size() < 3)
            throw std::invalid_argument(
                "meshio++: convex_hull: the points are collinear in x, y; they span no hull");
        // Vertices in ascending input order; the loop follows the chain.
        std::vector<std::int64_t> ids = chain;
        std::sort(ids.begin(), ids.end());
        std::unordered_map<std::int64_t, std::int64_t> local;
        for (std::size_t i = 0; i < ids.size(); ++i)
            local[ids[i]] = static_cast<std::int64_t>(i);
        const std::size_t m = chain.size();
        NDArray conn(DType::Int64, {m, std::size_t{2}});
        std::int64_t* pc = conn.As<std::int64_t>();
        double twice_area = 0.0;
        for (std::size_t i = 0; i < m; ++i) {
            const std::int64_t a = chain[i], b = chain[(i + 1) % m];
            pc[2 * i] = local.at(a);
            pc[2 * i + 1] = local.at(b);
            const Vec3& pa = p[static_cast<std::size_t>(a)];
            const Vec3& pb = p[static_cast<std::size_t>(b)];
            result.mPerimeter += std::hypot(pb[0] - pa[0], pb[1] - pa[1]);
            twice_area += pa[0] * pb[1] - pb[0] * pa[1];
        }
        result.mArea = 0.5 * twice_area;
        result.mNumVertices = static_cast<std::int64_t>(m);
        result.mNumFacets = static_cast<std::int64_t>(m);
        result.mMesh = hull_vertex_mesh(rMesh, ids);
        result.mMesh.AddCellBlock("line", std::move(conn));
        return result;
    }

    HullBuilder builder(p);
    builder.Build();
    const std::vector<std::array<std::int64_t, 3>> tris = hull_facets(p, builder.Faces());
    std::vector<std::int64_t> ids;
    for (const auto& t : tris)
        ids.insert(ids.end(), t.begin(), t.end());
    std::sort(ids.begin(), ids.end());
    ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
    std::unordered_map<std::int64_t, std::int64_t> local;
    for (std::size_t i = 0; i < ids.size(); ++i)
        local[ids[i]] = static_cast<std::int64_t>(i);
    NDArray conn(DType::Int64, {tris.size(), std::size_t{3}});
    std::int64_t* pc = conn.As<std::int64_t>();
    const Vec3& o = p[static_cast<std::size_t>(ids.front())];
    double six_volume = 0.0;
    for (std::size_t t = 0; t < tris.size(); ++t) {
        const Vec3& a = p[static_cast<std::size_t>(tris[t][0])];
        const Vec3& b = p[static_cast<std::size_t>(tris[t][1])];
        const Vec3& c = p[static_cast<std::size_t>(tris[t][2])];
        for (int k = 0; k < 3; ++k)
            pc[3 * t + static_cast<std::size_t>(k)] =
                local.at(tris[t][static_cast<std::size_t>(k)]);
        const Vec3 x = detail::GeometryUtils::TriangleNormal(a, b, c);
        result.mArea += 0.5 * detail::MathUtils::Norm(x);
        six_volume += detail::MathUtils::Dot(x, detail::MathUtils::Sub(a, o));
    }
    result.mVolume = six_volume / 6.0;
    result.mNumVertices = static_cast<std::int64_t>(ids.size());
    result.mNumFacets = static_cast<std::int64_t>(tris.size());
    result.mMesh = hull_vertex_mesh(rMesh, ids);
    result.mMesh.AddCellBlock("triangle", std::move(conn));
    return result;
}

namespace {

/// Refuses a coordinate the exact predicates do not hold for.
void hull_check_range(const std::vector<Vec3>& rP, std::size_t Dim, const char* pOp) {
    for (std::size_t i = 0; i < rP.size(); ++i)
        for (std::size_t k = 0; k < Dim; ++k)
            if (!detail::cdt2d_in_range(rP[i][k]))
                throw std::invalid_argument(
                    std::string("meshio++: ") + pOp + ": point " + std::to_string(i) +
                    " has a coordinate outside the exact range (zero, or a magnitude in "
                    "[2^-128, 2^128]); rescale the points first");
}

/// The triangulation of the points' `x, y`, its hull's edges constrained and
/// its inside classified.
struct HullPlane {
    detail::Cdt2d mCdt;
    std::vector<std::int64_t> mVertexOf;  // per input point
    std::vector<std::int64_t> mInputOf;   // per vertex: the first input point at it
    std::int64_t mNumDuplicates = 0;
};

HullPlane hull_plane(const std::vector<Vec3>& rP) {
    double lo[2] = {std::numeric_limits<double>::infinity(),
                    std::numeric_limits<double>::infinity()};
    double hi[2] = {-lo[0], -lo[1]};
    for (const Vec3& q : rP)
        for (std::size_t k = 0; k < 2; ++k) {
            lo[k] = std::min(lo[k], q[k]);
            hi[k] = std::max(hi[k], q[k]);
        }
    const std::vector<std::int64_t> chain = hull_chain_2d(rP);
    if (chain.size() < 3)
        throw std::invalid_argument(
            "meshio++: delaunay_2d: needs at least three distinct points that are not collinear "
            "in x, y");
    HullPlane out{detail::Cdt2d(lo[0], lo[1], hi[0], hi[1]), {}, {}, 0};
    std::vector<detail::Cdt2d::Vec2> xy(rP.size());
    for (std::size_t i = 0; i < rP.size(); ++i)
        xy[i] = {rP[i][0], rP[i][1]};
    out.mVertexOf = out.mCdt.InsertBatch(xy);
    out.mInputOf.assign(static_cast<std::size_t>(out.mCdt.NumVertices()), -1);
    for (std::size_t i = 0; i < out.mVertexOf.size(); ++i) {
        std::int64_t& slot = out.mInputOf[static_cast<std::size_t>(out.mVertexOf[i])];
        if (slot < 0)
            slot = static_cast<std::int64_t>(i);
        else
            ++out.mNumDuplicates;
    }
    for (std::size_t i = 0; i < chain.size(); ++i) {
        const detail::Cdt2dStatus status = out.mCdt.InsertSegment(
            out.mVertexOf[static_cast<std::size_t>(chain[i])],
            out.mVertexOf[static_cast<std::size_t>(chain[(i + 1) % chain.size()])]);
        if (status != detail::Cdt2dStatus::Ok)
            throw std::runtime_error(std::string("meshio++: delaunay_2d: internal error: a hull "
                                                 "edge was refused (") +
                                     detail::cdt2d_status_name(status) + ")");
    }
    const detail::Cdt2dStatus status = out.mCdt.Classify();
    if (status != detail::Cdt2dStatus::Ok)
        throw std::runtime_error(std::string("meshio++: delaunay_2d: internal error: ") +
                                 detail::cdt2d_status_name(status));
    return out;
}

/// The input mesh's points, point data and field data: a triangulation's
/// output before its cells.
Mesh hull_same_points(const Mesh& rMesh) {
    Mesh out;
    out.AssignPoints(detail::data_owned_copy(rMesh.Points()));
    for (const std::string& name : rMesh.PointDataNames())
        out.AddPointData(name, detail::data_owned_copy(rMesh.PointData(name)));
    for (const std::string& name : rMesh.FieldDataNames())
        out.AddFieldData(name, detail::data_owned_copy(rMesh.FieldData(name)));
    return out;
}

/// A connectivity array of @p N-node cells.
template <std::size_t N>
NDArray hull_connectivity(const std::vector<std::array<std::int64_t, N>>& rCells) {
    NDArray conn = NDArray::Uninit(DType::Int64, {rCells.size(), N});
    std::int64_t* p = conn.As<std::int64_t>();
    for (const auto& r_c : rCells)
        p = std::copy(r_c.begin(), r_c.end(), p);
    return conn;
}

/// The squared circumradius of a triangle in `x, y`, from its corners in the
/// order of their coordinates, so that it does not depend on their ids.
double hull_radius2(Vec3 A, Vec3 B, Vec3 C) {
    if (B < A)
        std::swap(A, B);
    if (C < B)
        std::swap(B, C);
    if (B < A)
        std::swap(A, B);
    const double ux = B[0] - A[0], uy = B[1] - A[1];
    const double vx = C[0] - A[0], vy = C[1] - A[1];
    const double wx = C[0] - B[0], wy = C[1] - B[1];
    const double twice = ux * vy - uy * vx;
    return (ux * ux + uy * uy) * (vx * vx + vy * vy) * (wx * wx + wy * wy) / (4.0 * twice * twice);
}

/// The `line` cells as pairs of input points; refuses higher-order lines and
/// points out of range by name.
std::vector<std::array<std::int64_t, 2>> hull_line_cells(const Mesh& rMesh) {
    std::vector<std::array<std::int64_t, 2>> out;
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const auto cells = rMesh.Cells(b);
        const std::string_view type = cells.Type();
        if (!type.starts_with("line"))
            continue;
        if (type != "line")
            throw std::invalid_argument(
                "meshio++: delaunay_2d: constraints takes 'line' cells, "
                "not '" +
                std::string(type) + "' (linearize them first)");
        for (std::size_t c = 0; c < cells.NumCells(); ++c) {
            const std::array<std::int64_t, 2> e{detail::read_int(cells.Conn(), 2 * c),
                                                detail::read_int(cells.Conn(), 2 * c + 1)};
            for (const std::int64_t v : e)
                if (v < 0 || static_cast<std::size_t>(v) >= rMesh.NumPoints())
                    throw std::invalid_argument("meshio++: delaunay_2d: line cell " +
                                                std::to_string(c) + " of block " +
                                                std::to_string(b) + " names a point out of range");
            out.push_back(e);
        }
    }
    return out;
}

/// The pieces of the segment between two vertices: the constrained edges a
/// segment through other vertices was split into are found again by walking
/// from one end along the edges that lie on it.
struct HullSegments {
    detail::Cdt2d& mCdt;
    std::vector<std::array<std::int64_t, 2>> mEdges;  // vertices, ascending

    void Recover(std::int64_t A, std::int64_t B, std::size_t Index) {
        if (A == B)
            return;
        if (mCdt.InsertSegment(A, B) != detail::Cdt2dStatus::Ok)
            throw std::invalid_argument("meshio++: delaunay_2d: line cell " +
                                        std::to_string(Index) +
                                        " crosses another constrained edge; split the lines "
                                        "where they cross first");
        while (A != B) {
            std::int64_t next = -1;
            for (const std::int64_t v : mCdt.Neighbours(A)) {
                if (v < detail::Cdt2d::kFirstVertex || !mCdt.IsConstrainedEdge(A, v))
                    continue;
                const double* a = mCdt.Point(A).data();
                const double* b = mCdt.Point(B).data();
                const double* c = mCdt.Point(v).data();
                if (v == B ||
                    (detail::orient2d(a, b, c) == 0.0 && detail::diametral(a, b, c) < 0.0)) {
                    next = v;
                    break;
                }
            }
            if (next < 0)
                throw std::runtime_error(
                    "meshio++: delaunay_2d: internal error: a recovered edge is missing");
            mEdges.push_back({std::min(A, next), std::max(A, next)});
            A = next;
        }
    }
};

/// The pieces refinement left of some constrained edges. A point that split
/// one (an id from @p First on) has two constrained edges, so each edge is
/// followed through such points from one end to the other.
std::vector<std::array<std::int64_t, 2>> hull_split_edges(
    const detail::Cdt2d& rCdt, const std::vector<std::array<std::int64_t, 2>>& rEdges,
    std::int64_t First) {
    std::vector<std::array<std::int64_t, 2>> half;  // each constrained edge both ways
    for (const auto& r_e : rCdt.ConstrainedEdges()) {
        half.push_back(r_e);
        half.push_back({r_e[1], r_e[0]});
    }
    std::sort(half.begin(), half.end());
    const auto from = [&](std::int64_t V) {
        return std::lower_bound(half.begin(), half.end(), std::array<std::int64_t, 2>{V, -1});
    };
    std::vector<std::array<std::int64_t, 2>> out, path;
    for (const auto& r_e : rEdges) {
        for (auto it = from(r_e[0]); it != half.end() && (*it)[0] == r_e[0]; ++it) {
            path.assign(1, *it);
            while (path.back()[1] >= First) {
                const auto [back, v] = path.back();
                const auto next = from(v);
                path.push_back((*next)[1] != back ? *next : *(next + 1));
            }
            if (path.back()[1] == r_e[1])
                break;
        }
        out.insert(out.end(), path.begin(), path.end());
    }
    return out;
}

/// @p rMesh's points and data with @p rAdded points (in `x, y`) after them, each
/// interpolated in the triangle of @p rTris it lies in: `z` and floating-point
/// data by its barycentric coordinates, other data from the nearest corner.
/// @p rFlat the points with `z` = 0.
Mesh hull_extend(const Mesh& rMesh, const std::vector<Vec3>& rFlat,
                 const std::vector<std::array<std::int64_t, 3>>& rTris,
                 const std::vector<std::array<double, 2>>& rAdded) {
    const std::size_t np = rFlat.size(), na = rAdded.size();
    Mesh flat;
    NDArray x = NDArray::Uninit(DType::Float64, {np, std::size_t{3}});
    for (std::size_t i = 0; i < np; ++i)
        std::copy(rFlat[i].begin(), rFlat[i].end(), x.As<double>() + 3 * i);
    flat.AssignPoints(std::move(x));
    flat.AddCellBlock("triangle", hull_connectivity<3>(rTris));
    const detail::TriangleSoup soup = detail::build_triangle_soup(flat, "");
    const detail::DistanceQuery query =
        detail::build_distance_query(soup, SurfaceDistanceOptions{});
    std::vector<Vec3> at(na);
    for (std::size_t i = 0; i < na; ++i)
        at[i] = {rAdded[i][0], rAdded[i][1], 0.0};
    const auto hits = detail::query_closest_points(query, at);
    std::vector<std::array<std::int64_t, 3>> corner(na);
    std::vector<std::array<double, 3>> weight(na);
    for (std::size_t i = 0; i < na; ++i) {
        corner[i] = rTris[static_cast<std::size_t>(std::max<std::int64_t>(0, hits[i].mSourceCell))];
        weight[i] = detail::GeometryUtils::TriangleWeights(
            hits[i].mPoint, rFlat[static_cast<std::size_t>(corner[i][0])],
            rFlat[static_cast<std::size_t>(corner[i][1])],
            rFlat[static_cast<std::size_t>(corner[i][2])]);
    }
    const auto extend = [&](const NDArray& rA, bool Coordinates) {
        std::vector<std::size_t> shape = rA.Shape();
        const std::size_t width = np == 0 ? 0 : rA.Size() / np;
        shape[0] = np + na;
        NDArray out = NDArray::Uninit(rA.Dtype(), std::move(shape));
        std::copy_n(rA.Data(), rA.Nbytes(), out.Data());
        const bool real = rA.Dtype() == DType::Float64 || rA.Dtype() == DType::Float32;
        for (std::size_t i = 0; i < na; ++i) {
            const auto& c = corner[i];
            const auto& w = weight[i];
            const std::size_t nearest = w[1] > w[0] ? (w[2] > w[1] ? 2 : 1) : (w[2] > w[0] ? 2 : 0);
            for (std::size_t k = 0; k < width; ++k) {
                const std::size_t to = (np + i) * width + k;
                const auto from = [&](std::size_t C) {
                    return static_cast<std::size_t>(c[C]) * width + k;
                };
                if (Coordinates && k < 2)
                    detail::write_double(out, to, rAdded[i][k]);
                else if (real)
                    detail::write_double(out, to,
                                         w[0] * detail::read_double(rA, from(0)) +
                                             w[1] * detail::read_double(rA, from(1)) +
                                             w[2] * detail::read_double(rA, from(2)));
                else
                    detail::write_int(out, to, detail::read_int(rA, from(nearest)));
            }
        }
        return out;
    };
    Mesh out;
    out.AssignPoints(extend(rMesh.Points(), true));
    for (const std::string& name : rMesh.PointDataNames()) {
        const NDArray& r_a = rMesh.PointData(name);
        out.AddPointData(
            name, detail::rows(r_a) == np ? extend(r_a, false) : detail::data_owned_copy(r_a));
    }
    for (const std::string& name : rMesh.FieldDataNames())
        out.AddFieldData(name, detail::data_owned_copy(rMesh.FieldData(name)));
    return out;
}

}  // namespace

Delaunay2dResult delaunay_2d(const Mesh& rMesh) {
    const std::vector<Vec3> p = hull_points(rMesh, "delaunay_2d");
    hull_check_range(p, 2, "delaunay_2d");
    const HullPlane plane = hull_plane(p);
    const detail::Cdt2d& cdt = plane.mCdt;
    const std::vector<std::int64_t>& input_of = plane.mInputOf;
    Delaunay2dResult result;
    result.mNumDuplicates = plane.mNumDuplicates;
    const std::vector<detail::Cdt2d::Tri> tris = cdt.InsideTriangles();
    NDArray conn(DType::Int64, {tris.size(), std::size_t{3}});
    std::int64_t* pc = conn.As<std::int64_t>();
    for (std::size_t t = 0; t < tris.size(); ++t)
        for (std::size_t k = 0; k < 3; ++k) {
            const std::int64_t v = input_of[static_cast<std::size_t>(tris[t][k])];
            if (v < 0)
                throw std::runtime_error(
                    "meshio++: delaunay_2d: internal error: a triangle uses a point not in the "
                    "input");
            pc[3 * t + k] = v;
        }
    // Boundary points: the ends of the constrained (hull) edges, which the
    // triangulation split at every point on them.
    std::vector<char> on_boundary(p.size(), 0);
    for (const auto& e : cdt.ConstrainedEdges())
        for (const std::int64_t v : e)
            on_boundary[static_cast<std::size_t>(input_of[static_cast<std::size_t>(v)])] = 1;
    for (const char b : on_boundary)
        result.mNumBoundary += b;
    result.mNumTriangles = static_cast<std::int64_t>(tris.size());

    Mesh out = hull_same_points(rMesh);
    out.AddCellBlock("triangle", std::move(conn));
    result.mMesh = std::move(out);
    return result;
}

Delaunay2dOptionsResult delaunay_2d(const Mesh& rMesh, const Delaunay2dOptions& rOptions) {
    using Cdt2d = detail::Cdt2d;
    const Delaunay2dOptions& o = rOptions;
    const auto fail = [](const std::string& rWhy) {
        throw std::invalid_argument("meshio++: delaunay_2d: " + rWhy);
    };
    if (!(std::isfinite(o.mAlpha) && o.mAlpha >= 0.0))
        fail("alpha must be finite and not negative");
    if (!(o.mMinAngle >= 0.0 && o.mMinAngle < 60.0))
        fail("min_angle must lie in [0, 60)");
    if (!(std::isfinite(o.mMaxSize) && o.mMaxSize >= 0.0))
        fail("max_size must be finite and not negative");
    if (o.mMaxPoints < 0)
        fail("max_points must not be negative");
    const std::vector<Vec3> p = hull_points(rMesh, "delaunay_2d");
    hull_check_range(p, 2, "delaunay_2d");
    HullPlane plane = hull_plane(p);
    Delaunay2dOptionsResult result;
    result.mNumDuplicates = plane.mNumDuplicates;

    // The line cells, recovered as edges.
    HullSegments recovered{plane.mCdt, {}};
    if (o.mConstraints) {
        const std::vector<std::array<std::int64_t, 2>> lines = hull_line_cells(rMesh);
        for (std::size_t c = 0; c < lines.size(); ++c)
            recovered.Recover(plane.mVertexOf[static_cast<std::size_t>(lines[c][0])],
                              plane.mVertexOf[static_cast<std::size_t>(lines[c][1])], c);
        std::sort(recovered.mEdges.begin(), recovered.mEdges.end());
        recovered.mEdges.erase(std::unique(recovered.mEdges.begin(), recovered.mEdges.end()),
                               recovered.mEdges.end());
    }

    // The triangles alpha keeps.
    const auto at = [&](std::int64_t V) -> const Vec3& {
        return p[static_cast<std::size_t>(plane.mInputOf[static_cast<std::size_t>(V)])];
    };
    std::vector<Cdt2d::Tri> kept = plane.mCdt.InsideTriangles();
    if (o.mAlpha > 0.0) {
        const std::size_t all = kept.size();
        const double alpha2 = o.mAlpha * o.mAlpha;
        std::erase_if(kept, [&](const Cdt2d::Tri& rT) {
            return !(hull_radius2(at(rT[0]), at(rT[1]), at(rT[2])) <= alpha2);
        });
        result.mNumTrimmed = static_cast<std::int64_t>(all - kept.size());
        if (kept.empty())
            fail("alpha keeps no triangle: every circumradius is larger; raise it");
    }
    // The outline of the triangles kept: the edges one of them has.
    const auto outline_of = [](const std::vector<Cdt2d::Tri>& rTris) {
        detail::EdgeUseTable<std::int64_t> uses;
        for (std::size_t t = 0; t < rTris.size(); ++t)
            for (std::size_t k = 0; k < 3; ++k)
                uses.Add(rTris[t][k], rTris[t][(k + 1) % 3], static_cast<std::int64_t>(t));
        uses.Build();
        std::vector<std::array<std::int64_t, 2>> out;
        for (std::size_t e = 0; e < uses.NumEdges(); ++e)
            if (uses.Count(e) == 1)
                out.push_back({uses.Lo(e), uses.Hi(e)});
        return out;
    };

    // The points of the result: the input's, then the refinement's.
    std::vector<std::array<std::int64_t, 3>> tris;
    std::vector<std::array<std::int64_t, 2>> edges;
    std::vector<Cdt2d::Vec2> added;
    const std::size_t np = p.size();
    if (o.mMinAngle > 0.0 || o.mMaxSize > 0.0) {
        // Refining needs a triangulation whose inside is what alpha kept: its
        // outline bounds a second one of the points in use. (The inside is
        // decided by crossings of the outline, before the recovered edges
        // that lie in it go in.)
        Cdt2d* p_cdt = &plane.mCdt;
        std::vector<std::int64_t> input_of = plane.mInputOf;
        std::vector<std::array<std::int64_t, 2>> held;  // recovered edges, of this one
        Cdt2d trimmed(0.0, 0.0, 1.0, 1.0);
        if (result.mNumTrimmed == 0) {
            held = recovered.mEdges;
        } else {
            std::vector<std::int64_t> used;
            for (const auto& r_t : kept)
                used.insert(used.end(), r_t.begin(), r_t.end());
            std::sort(used.begin(), used.end());
            used.erase(std::unique(used.begin(), used.end()), used.end());
            double lo[2] = {std::numeric_limits<double>::infinity(),
                            std::numeric_limits<double>::infinity()};
            double hi[2] = {-lo[0], -lo[1]};
            std::vector<Cdt2d::Vec2> xy;
            for (const std::int64_t v : used) {
                xy.push_back(plane.mCdt.Point(v));
                for (std::size_t k = 0; k < 2; ++k) {
                    lo[k] = std::min(lo[k], xy.back()[k]);
                    hi[k] = std::max(hi[k], xy.back()[k]);
                }
            }
            trimmed = Cdt2d(lo[0], lo[1], hi[0], hi[1]);
            const std::vector<std::int64_t> ids = trimmed.InsertBatch(xy);
            const auto to = [&](std::int64_t V) {
                return ids[static_cast<std::size_t>(std::lower_bound(used.begin(), used.end(), V) -
                                                    used.begin())];
            };
            input_of.assign(static_cast<std::size_t>(trimmed.NumVertices()), -1);
            for (std::size_t i = 0; i < used.size(); ++i)
                input_of[static_cast<std::size_t>(ids[i])] =
                    plane.mInputOf[static_cast<std::size_t>(used[i])];
            const auto check = [&](detail::Cdt2dStatus Status) {
                if (Status != detail::Cdt2dStatus::Ok)
                    throw std::runtime_error(
                        std::string("meshio++: delaunay_2d: internal error: the trimmed outline "
                                    "was refused (") +
                        detail::cdt2d_status_name(Status) + ")");
            };
            for (const auto& r_e : outline_of(kept))
                check(trimmed.InsertSegment(to(r_e[0]), to(r_e[1])));
            check(trimmed.Classify());
            std::vector<std::array<std::int64_t, 2>> inside;
            for (const auto& r_t : kept)
                for (std::size_t k = 0; k < 3; ++k)
                    inside.push_back(
                        {std::min(r_t[k], r_t[(k + 1) % 3]), std::max(r_t[k], r_t[(k + 1) % 3])});
            std::sort(inside.begin(), inside.end());
            for (const auto& r_e : recovered.mEdges) {
                if (std::binary_search(inside.begin(), inside.end(), r_e)) {
                    const std::int64_t a = to(r_e[0]), b = to(r_e[1]);
                    check(trimmed.InsertSegment(a, b));
                    held.push_back({std::min(a, b), std::max(a, b)});
                } else {
                    // Left dangling by the trim: nothing to refine there.
                    edges.push_back({plane.mInputOf[static_cast<std::size_t>(r_e[0])],
                                     plane.mInputOf[static_cast<std::size_t>(r_e[1])]});
                }
            }
            p_cdt = &trimmed;
        }
        const Cdt2d& cdt = *p_cdt;
        detail::Cdt2dRefineOptions ro;
        ro.mMinAngleDeg = o.mMinAngle > 0.0 ? o.mMinAngle : 1.0;
        ro.mMaxPoints = o.mMaxPoints;
        ro.mMaxSegment = o.mMaxSize;
        const double bound = 1.0 / (2.0 * std::sin(ro.mMinAngleDeg * std::numbers::pi / 180.0));
        const auto shape = [&](const Cdt2d::Tri& rT, double& rRatio, double& rLongest) {
            double e2[3];
            for (std::size_t k = 0; k < 3; ++k) {
                const Cdt2d::Vec2& a = cdt.Point(rT[k]);
                const Cdt2d::Vec2& b = cdt.Point(rT[(k + 1) % 3]);
                e2[k] = (a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]);
            }
            const Cdt2d::Vec2& a = cdt.Point(rT[0]);
            const Cdt2d::Vec2& b = cdt.Point(rT[1]);
            const Cdt2d::Vec2& c = cdt.Point(rT[2]);
            const double twice = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
            rLongest = std::sqrt(std::max({e2[0], e2[1], e2[2]}));
            rRatio = std::sqrt(e2[0]) * std::sqrt(e2[1]) * std::sqrt(e2[2]) /
                     (2.0 * std::fabs(twice) * std::sqrt(std::min({e2[0], e2[1], e2[2]})));
        };
        if (o.mMaxSize > 0.0)
            ro.mRatio = [&](const Cdt2d::Tri& rT) {
                double ratio = 0.0, longest = 0.0;
                shape(rT, ratio, longest);
                if (o.mMinAngle <= 0.0)
                    ratio = 0.0;
                // Too long an edge is as bad as an angle under the bound, the
                // longer the worse.
                return longest > o.mMaxSize ? std::max(ratio, bound * (1.0 + longest / o.mMaxSize))
                                            : ratio;
            };
        const std::int64_t first = cdt.NumVertices();
        const detail::Cdt2dRefineReport r = p_cdt->Refine(ro);
        result.mNumForced = r.mNumForced;
        result.mNumUnresolved = r.mNumUnresolved;
        input_of.resize(static_cast<std::size_t>(first), -1);
        for (std::int64_t v = first; v < cdt.NumVertices(); ++v) {
            input_of.push_back(static_cast<std::int64_t>(np + added.size()));
            added.push_back(cdt.Point(v));
        }
        for (const auto& r_t : cdt.InsideTriangles())
            tris.push_back({input_of[static_cast<std::size_t>(r_t[0])],
                            input_of[static_cast<std::size_t>(r_t[1])],
                            input_of[static_cast<std::size_t>(r_t[2])]});
        if (!held.empty()) {
            for (const auto& r_e : hull_split_edges(cdt, held, first))
                edges.push_back({input_of[static_cast<std::size_t>(r_e[0])],
                                 input_of[static_cast<std::size_t>(r_e[1])]});
        }
    } else {
        for (const auto& r_t : kept)
            tris.push_back({plane.mInputOf[static_cast<std::size_t>(r_t[0])],
                            plane.mInputOf[static_cast<std::size_t>(r_t[1])],
                            plane.mInputOf[static_cast<std::size_t>(r_t[2])]});
        for (const auto& r_e : recovered.mEdges)
            edges.push_back({plane.mInputOf[static_cast<std::size_t>(r_e[0])],
                             plane.mInputOf[static_cast<std::size_t>(r_e[1])]});
    }
    for (auto& r_e : edges)
        if (r_e[0] > r_e[1])
            std::swap(r_e[0], r_e[1]);
    std::sort(edges.begin(), edges.end());

    // The mesh. A point the refinement added lies in a triangle of the
    // triangulation before it: its z and data come from those corners.
    if (added.empty()) {
        result.mMesh = hull_same_points(rMesh);
    } else {
        std::vector<Vec3> flat(np);
        for (std::size_t i = 0; i < np; ++i)
            flat[i] = {p[i][0], p[i][1], 0.0};
        std::vector<std::array<std::int64_t, 3>> before(kept.size());
        for (std::size_t t = 0; t < kept.size(); ++t)
            for (std::size_t k = 0; k < 3; ++k)
                before[t][k] = plane.mInputOf[static_cast<std::size_t>(kept[t][k])];
        result.mMesh = hull_extend(rMesh, flat, before, added);
    }
    result.mMesh.AddCellBlock("triangle", hull_connectivity<3>(tris));
    if (o.mConstraints)
        result.mMesh.AddCellBlock("line", hull_connectivity<2>(edges));

    // The report.
    result.mNumTriangles = static_cast<std::int64_t>(tris.size());
    result.mNumConstraintEdges = static_cast<std::int64_t>(edges.size());
    result.mNumAdded = static_cast<std::int64_t>(added.size());
    std::vector<char> seen(np + added.size(), 0);
    for (const auto& r_e : outline_of(tris))
        for (const std::int64_t v : r_e)
            seen[static_cast<std::size_t>(v)] = 1;
    result.mNumBoundary = std::count(seen.begin(), seen.end(), 1);
    double least = 180.0, longest = 0.0;
    for (const auto& r_t : tris) {
        std::array<Vec3, 3> x{};
        for (std::size_t k = 0; k < 3; ++k) {
            const auto v = static_cast<std::size_t>(r_t[k]);
            seen[v] = 1;
            x[k] = v < np ? Vec3{p[v][0], p[v][1], 0.0}
                          : Vec3{added[v - np][0], added[v - np][1], 0.0};
        }
        for (const double angle : detail::GeometryUtils::TriangleAnglesDeg(x[0], x[1], x[2]))
            least = std::min(least, angle);
        for (std::size_t k = 0; k < 3; ++k)
            longest = std::max(longest, detail::vec3_norm(detail::vec3_sub(x[(k + 1) % 3], x[k])));
    }
    result.mLeastAngle = least;
    result.mLongestEdge = longest;
    result.mNumUnused = static_cast<std::int64_t>(np) - result.mNumDuplicates -
                        std::count(seen.begin(), seen.begin() + static_cast<std::ptrdiff_t>(np), 1);
    if (result.mNumForced > 0)
        result.mWarnings.push_back(
            std::to_string(result.mNumForced) +
            " triangles miss min_angle or max_size because a small angle of the outline or of the "
            "constraints forces them");
    if (result.mNumUnresolved > 0)
        result.mWarnings.push_back(std::to_string(result.mNumUnresolved) +
                                   " triangles miss min_angle or max_size: the refinement stopped "
                                   "after adding " +
                                   std::to_string(result.mNumAdded) + " points (max_points " +
                                   std::to_string(o.mMaxPoints) + ")");
    for (const std::string& r_w : result.mWarnings)
        log::warn("meshio++: delaunay_2d: {}", r_w);
    return result;
}

Delaunay3dResult delaunay_3d(const Mesh& rMesh, const Delaunay3dOptions& rOptions) {
    const auto fail = [](const std::string& rWhy) {
        throw std::invalid_argument("meshio++: delaunay_3d: " + rWhy);
    };
    if (!(std::isfinite(rOptions.mAlpha) && rOptions.mAlpha >= 0.0))
        fail("alpha must be finite and not negative");
    if (rMesh.NumPoints() > 0 && rMesh.PointDim() != 3)
        fail("the points must have three coordinates (delaunay_2d takes two)");
    const std::vector<Vec3> p = hull_points(rMesh, "delaunay_3d");
    hull_check_range(p, 3, "delaunay_3d");
    detail::Dt3d dt;
    if (!dt.Build(p))
        fail(
            "the points all lie in one plane (or are fewer than four), so they span no "
            "tetrahedron; delaunay_2d triangulates points in the x, y plane");
    Delaunay3dResult result;
    result.mNumDuplicates = dt.NumDuplicates();
    for (detail::Dt3d::Cell c = 0; c < dt.NumSlots(); ++c)
        if (dt.Alive(c) && dt.Ghost(c))
            ++result.mNumHullFacets;
    std::vector<std::array<std::int64_t, 4>> tets = dt.CanonicalTets();
    const auto at = [&](std::int64_t I) -> const Vec3& { return p[static_cast<std::size_t>(I)]; };
    if (rOptions.mAlpha > 0.0) {
        const std::size_t all = tets.size();
        const double alpha2 = rOptions.mAlpha * rOptions.mAlpha;
        std::erase_if(tets, [&](const std::array<std::int64_t, 4>& rT) {
            // From the corners in the order of their coordinates, so that the
            // rounding does not depend on the points' ids.
            std::array<Vec3, 4> x{at(rT[0]), at(rT[1]), at(rT[2]), at(rT[3])};
            std::sort(x.begin(), x.end());
            double radius2 = 0.0;
            detail::GeometryUtils::TetCircumcentre(x[0], x[1], x[2], x[3], &radius2);
            return !(radius2 <= alpha2);
        });
        result.mNumTrimmed = static_cast<std::int64_t>(all - tets.size());
        if (tets.empty())
            fail("alpha keeps no tetrahedron: every circumradius is larger; raise it");
    }
    // The boundary of what is kept: the facets of one tetrahedron.
    std::vector<std::array<std::int64_t, 3>> facets;
    facets.reserve(4 * tets.size());
    std::vector<char> used(p.size(), 0);
    double six_volume = 0.0;
    for (const auto& r_t : tets) {
        six_volume += detail::tet_volume6(at(r_t[0]), at(r_t[1]), at(r_t[2]), at(r_t[3]));
        for (std::size_t k = 0; k < 4; ++k) {
            used[static_cast<std::size_t>(r_t[k])] = 1;
            std::array<std::int64_t, 3> f{r_t[(k + 1) % 4], r_t[(k + 2) % 4], r_t[(k + 3) % 4]};
            std::sort(f.begin(), f.end());
            facets.push_back(f);
        }
    }
    parallel_sort(facets.begin(), facets.end());
    detail::EdgeUseTable<std::int64_t> edges;
    for (std::size_t i = 0; i < facets.size(); ++i) {
        if (i + 1 < facets.size() && facets[i] == facets[i + 1]) {
            ++i;
            continue;
        }
        for (std::size_t k = 0; k < 3; ++k)
            edges.Add(facets[i][k], facets[i][(k + 1) % 3], result.mNumBoundaryFacets);
        ++result.mNumBoundaryFacets;
    }
    edges.Build();
    for (std::size_t e = 0; e < edges.NumEdges(); ++e) {
        result.mNumOpenEdges += edges.Count(e) == 1;
        result.mNumNonManifoldEdges += edges.Count(e) > 2;
    }
    result.mVolume = six_volume / 6.0;
    result.mNumTetrahedra = static_cast<std::int64_t>(tets.size());
    result.mNumUnused = static_cast<std::int64_t>(p.size()) - result.mNumDuplicates -
                        std::count(used.begin(), used.end(), 1);
    if (result.mNumNonManifoldEdges > 0) {
        result.mWarnings.push_back("the tetrahedra alpha keeps have " +
                                   std::to_string(result.mNumNonManifoldEdges) +
                                   " non-manifold boundary edges: their boundary touches itself");
        log::warn("meshio++: delaunay_3d: {}", result.mWarnings.back());
    }
    result.mMesh = hull_same_points(rMesh);
    result.mMesh.AddCellBlock("tetra", hull_connectivity<4>(tets));
    return result;
}

}  // namespace meshioplusplus
