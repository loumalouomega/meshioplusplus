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
// Insert a sheet of hexahedra under a skin (roadmap 16.4.2). See
// operations/pillow_hex.hpp.

// System includes
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/cell_faces.hpp"
#include "meshioplusplus/detail/cell_index.hpp"
#include "meshioplusplus/detail/facet_index.hpp"
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/operations/pillow_hex.hpp"
#include "meshioplusplus/region.hpp"

// Project includes (private, not installed)
#include "../detail/cell_region_mask.hpp"
#include "../detail/edge_use_table.hpp"
#include "../detail/hex_fit.hpp"
#include "../detail/mesh_edit.hpp"
#include "../detail/offset_normals.hpp"
#include "../detail/typed_view.hpp"

namespace meshioplusplus {

namespace {

using detail::Vec3;
using PhHex = std::array<std::int64_t, 8>;
using PhQuad = std::array<std::int64_t, 4>;

/// Two unit normals this close lie on one plane.
constexpr double kPhFlat = 1e-8;
/// Normals within about 30 degrees count as one surface where a sheet ends.
constexpr double kPhSameSurface = 0.87;
constexpr int kPhSweepsPerRound = 30;

[[noreturn]] void ph_fail(const std::string& rWhat) {
    throw std::invalid_argument("meshio++: pillow_hex: " + rWhat);
}

/// The hexahedra of the mesh, block after block.
struct PhMesh {
    std::vector<PhHex> mHexes;
    std::vector<std::int64_t> mGlobal;  ///< per hexahedron, its global cell
    std::vector<std::int64_t> mOf;      ///< per global cell, its hexahedron or -1
    std::vector<std::size_t> mBlock;
    std::vector<Vec3> mX;
};

/// A face of the skin: the hexahedron behind it and which of its faces.
struct PhFace {
    std::int64_t mHex;
    std::int64_t mFacet;
};

/// The four corners of face Facet, seen from outside turning left.
PhQuad ph_corners(const PhHex& rHex, std::int64_t Facet) {
    const auto& def = detail::cell_faces(CellType::Hexahedron)[static_cast<std::size_t>(Facet)];
    return {rHex[def.mNodes[0]], rHex[def.mNodes[1]], rHex[def.mNodes[2]], rHex[def.mNodes[3]]};
}

Vec3 ph_unit_normal(const std::vector<Vec3>& rX, const PhQuad& rQ) {
    const auto p = [&](std::size_t I) { return rX[static_cast<std::size_t>(rQ[I])]; };
    return detail::vec3_normalize(
        detail::vec3_cross(detail::vec3_sub(p(2), p(0)), detail::vec3_sub(p(3), p(1))));
}

PhMesh ph_gather(const Mesh& rMesh) {
    PhMesh m;
    const std::vector<double> x = detail::mesh_edit_points(rMesh);
    m.mX.resize(rMesh.NumPoints());
    for (std::size_t i = 0; i < m.mX.size(); ++i)
        m.mX[i] = {x[3 * i], x[3 * i + 1], x[3 * i + 2]};
    const std::vector<std::int64_t> bases = detail::block_bases(rMesh);
    m.mOf.assign(static_cast<std::size_t>(bases.back()), -1);
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const auto cells = rMesh.Cells(b);
        if (cells.IsRagged() || cell_type_from_name(cells.Type()) != CellType::Hexahedron)
            continue;
        const detail::Int64View conn(cells.Conn());
        for (std::size_t c = 0; c < cells.NumCells(); ++c) {
            PhHex h{};
            for (std::size_t i = 0; i < 8; ++i) {
                h[i] = conn[8 * c + i];
                if (h[i] < 0 || static_cast<std::size_t>(h[i]) >= m.mX.size())
                    ph_fail("a cell names a point the mesh does not have");
            }
            const std::int64_t global = bases[b] + static_cast<std::int64_t>(c);
            m.mOf[static_cast<std::size_t>(global)] = static_cast<std::int64_t>(m.mHexes.size());
            m.mHexes.push_back(h);
            m.mGlobal.push_back(global);
            m.mBlock.push_back(b);
        }
    }
    if (m.mHexes.empty())
        ph_fail("the mesh has no hexahedra");
    return m;
}

const detail::FacetHit* ph_owners(const detail::FacetIndex& rIndex, const PhQuad& rQ) {
    return rIndex.Find(rQ.data(), 4);
}

/// The faces between the hexahedra marked in rIn and the rest, or outside.
std::vector<PhFace> ph_skin(const PhMesh& rM, const detail::FacetIndex& rIndex,
                            const std::vector<std::uint8_t>& rIn) {
    std::vector<PhFace> skin;
    for (std::size_t h = 0; h < rM.mHexes.size(); ++h) {
        if (!rIn[h])
            continue;
        for (std::int64_t f = 0; f < 6; ++f) {
            const detail::FacetHit* hit = ph_owners(rIndex, ph_corners(rM.mHexes[h], f));
            if (hit == nullptr)
                ph_fail("a hexahedron has a face with a repeated corner");
            if (hit->mCount > 2)
                ph_fail("a face is used by more than two cells");
            std::int64_t other = -1;
            if (hit->mCount == 2)
                other = hit->mFirst.mCell == rM.mGlobal[h] ? hit->mSecond.mCell : hit->mFirst.mCell;
            const std::int64_t o = other < 0 ? -1 : rM.mOf[static_cast<std::size_t>(other)];
            if (o < 0 || !rIn[static_cast<std::size_t>(o)])
                skin.push_back({static_cast<std::int64_t>(h), f});
        }
    }
    return skin;
}

detail::EdgeUseTable<std::int64_t> ph_edges(const PhMesh& rM, const std::vector<PhFace>& rSkin) {
    detail::EdgeUseTable<std::int64_t> edges;
    edges.Reserve(4 * rSkin.size());
    for (std::size_t s = 0; s < rSkin.size(); ++s) {
        const PhQuad q =
            ph_corners(rM.mHexes[static_cast<std::size_t>(rSkin[s].mHex)], rSkin[s].mFacet);
        for (std::size_t i = 0; i < 4; ++i)
            edges.Add(q[i], q[(i + 1) % 4], static_cast<std::int64_t>(s));
    }
    edges.Build();
    return edges;
}

/// Add to rIn the hexahedra around each edge its skin meets itself along.
std::int64_t ph_grow(const PhMesh& rM, const detail::FacetIndex& rIndex,
                     std::vector<std::uint8_t>& rIn, std::vector<PhFace>& rSkin) {
    std::int64_t added = 0;
    for (;;) {
        rSkin = ph_skin(rM, rIndex, rIn);
        const auto edges = ph_edges(rM, rSkin);
        std::vector<std::array<std::int64_t, 2>> bad;
        for (std::size_t e = 0; e < edges.NumEdges(); ++e)
            if (edges.Count(e) > 2)
                bad.push_back({edges.Lo(e), edges.Hi(e)});
        if (bad.empty())
            return added;
        std::int64_t round = 0;
        for (std::size_t h = 0; h < rM.mHexes.size(); ++h) {
            if (rIn[h])
                continue;
            for (std::int64_t f = 0; f < 6 && !rIn[h]; ++f) {
                const PhQuad q = ph_corners(rM.mHexes[h], f);
                for (std::size_t i = 0; i < 4; ++i) {
                    const std::array<std::int64_t, 2> e{std::min(q[i], q[(i + 1) % 4]),
                                                        std::max(q[i], q[(i + 1) % 4])};
                    if (std::binary_search(bad.begin(), bad.end(), e))
                        rIn[h] = 1;
                }
            }
            round += rIn[h] ? 1 : 0;
        }
        if (round == 0)
            ph_fail("the skin meets itself along the edge between points " +
                    std::to_string(bad.front()[0]) + " and " + std::to_string(bad.front()[1]) +
                    "; a sheet cannot pass there");
        added += round;
    }
}

/// The skin with its points doubled.
struct PhSheet {
    std::vector<PhFace> mSkin;
    std::vector<PhHex> mConn;             ///< the old hexahedra on the inner points
    std::vector<std::int64_t> mSource;    ///< per inner point, the skin point
    std::vector<std::uint8_t> mFacetOn;   ///< per hexahedron, a bit per skin face
    std::vector<double> mShortest;        ///< per inner point, its shortest edge
    std::vector<Vec3> mInward;            ///< per inner point, towards its cells
    std::vector<std::vector<Vec3>> mEnd;  ///< per inner point, normals it slides on
};

/// Double the skin's points: one inner point per group of marked hexahedra
/// joined through the faces around it.
PhSheet ph_double(const PhMesh& rM, const detail::FacetIndex& rIndex, std::vector<PhFace> Skin,
                  const std::vector<std::uint8_t>& rIn) {
    PhSheet sheet;
    sheet.mSkin = std::move(Skin);
    sheet.mConn = rM.mHexes;
    sheet.mFacetOn.assign(rM.mHexes.size(), 0);
    const std::size_t np = rM.mX.size();
    std::vector<std::uint8_t> on_skin(np, 0);
    for (const PhFace& f : sheet.mSkin) {
        const auto h = static_cast<std::size_t>(f.mHex);
        sheet.mFacetOn[h] = static_cast<std::uint8_t>(sheet.mFacetOn[h] | (1U << f.mFacet));
        for (const std::int64_t p : ph_corners(rM.mHexes[h], f.mFacet))
            on_skin[static_cast<std::size_t>(p)] = 1;
    }
    std::vector<std::vector<std::int64_t>> at(np);
    for (std::size_t h = 0; h < rM.mHexes.size(); ++h)
        if (rIn[h])
            for (const std::int64_t p : rM.mHexes[h])
                if (on_skin[static_cast<std::size_t>(p)])
                    at[static_cast<std::size_t>(p)].push_back(static_cast<std::int64_t>(h));
    for (std::size_t p = 0; p < np; ++p) {
        if (!on_skin[p])
            continue;
        const std::vector<std::int64_t>& cells = at[p];
        std::vector<std::size_t> root(cells.size());
        const auto find = [&](std::size_t I) {
            while (root[I] != I)
                I = root[I];
            return I;
        };
        std::map<PhQuad, std::size_t> met;
        for (std::size_t c = 0; c < cells.size(); ++c) {
            root[c] = c;
            const auto h = static_cast<std::size_t>(cells[c]);
            for (std::int64_t f = 0; f < 6; ++f) {
                PhQuad q = ph_corners(rM.mHexes[h], f);
                if (std::find(q.begin(), q.end(), static_cast<std::int64_t>(p)) == q.end())
                    continue;
                std::sort(q.begin(), q.end());
                const auto [it, fresh] = met.emplace(q, c);
                if (!fresh) {
                    const std::size_t a = find(c);
                    const std::size_t b = find(it->second);
                    root[std::max(a, b)] = std::min(a, b);
                }
            }
        }
        for (std::size_t r = 0; r < cells.size(); ++r) {
            if (root[r] != r)
                continue;
            bool touches = false;
            double shortest = std::numeric_limits<double>::infinity();
            Vec3 inward{0.0, 0.0, 0.0};
            std::vector<Vec3> end;
            const auto id = static_cast<std::int64_t>(np + sheet.mSource.size());
            for (std::size_t c = r; c < cells.size(); ++c) {
                if (find(c) != r)
                    continue;
                const auto h = static_cast<std::size_t>(cells[c]);
                const PhHex& hex = rM.mHexes[h];
                Vec3 centre{0.0, 0.0, 0.0};
                for (const std::int64_t i : hex)
                    centre = detail::vec3_add(centre, rM.mX[static_cast<std::size_t>(i)]);
                inward = detail::vec3_add(
                    inward, detail::vec3_sub(detail::vec3_scale(centre, 0.125), rM.mX[p]));
                for (std::int64_t f = 0; f < 6; ++f) {
                    const PhQuad q = ph_corners(hex, f);
                    const auto it = std::find(q.begin(), q.end(), static_cast<std::int64_t>(p));
                    if (it == q.end())
                        continue;
                    const Vec3& next = rM.mX[static_cast<std::size_t>(
                        q[static_cast<std::size_t>(((it - q.begin()) + 1) % 4)])];
                    shortest =
                        std::min(shortest, detail::vec3_norm(detail::vec3_sub(next, rM.mX[p])));
                    if ((sheet.mFacetOn[h] >> f) & 1U)
                        touches = true;
                    else if (ph_owners(rIndex, q)->mCount == 1)
                        end.push_back(ph_unit_normal(rM.mX, q));
                }
            }
            if (!touches)
                continue;
            for (std::size_t c = r; c < cells.size(); ++c)
                if (find(c) == r)
                    for (std::int64_t& i : sheet.mConn[static_cast<std::size_t>(cells[c])])
                        if (i == static_cast<std::int64_t>(p))
                            i = id;
            sheet.mSource.push_back(static_cast<std::int64_t>(p));
            sheet.mShortest.push_back(shortest);
            sheet.mInward.push_back(inward);
            sheet.mEnd.push_back(std::move(end));
        }
    }
    return sheet;
}

/// rD without its parts along the surfaces' normals: a unit direction in all of
/// them, or zero.
Vec3 ph_along(Vec3 D, const std::vector<Vec3>& rNormals) {
    std::vector<std::pair<Vec3, Vec3>> groups;  // the first normal, the sum
    for (const Vec3& n : rNormals) {
        bool found = false;
        for (auto& g : groups)
            if (!found && detail::vec3_dot(n, g.first) > kPhSameSurface) {
                g.second = detail::vec3_add(g.second, n);
                found = true;
            }
        if (!found)
            groups.emplace_back(n, n);
    }
    std::vector<Vec3> axes;
    for (const auto& g : groups) {
        Vec3 n = detail::vec3_normalize(g.second);
        for (const Vec3& a : axes)
            n = detail::vec3_sub(n, detail::vec3_scale(a, detail::vec3_dot(n, a)));
        if (detail::vec3_norm(n) < 0.1)
            continue;  // a third plane through a line already found
        axes.push_back(detail::vec3_normalize(n));
        D = detail::vec3_sub(D, detail::vec3_scale(axes.back(), detail::vec3_dot(D, axes.back())));
    }
    return D;
}

/// Place the inner points. Returns the number where the sheet ends on a surface
/// it does not cross.
std::int64_t ph_place(const PhMesh& rM, const PhSheet& rSheet, double Thickness,
                      std::vector<double>& rX) {
    const std::size_t np = rM.mX.size();
    for (const std::int64_t s : rSheet.mSource)
        for (const double v : rM.mX[static_cast<std::size_t>(s)])
            rX.push_back(v);
    std::vector<PhQuad> faces;
    faces.reserve(rSheet.mSkin.size());
    for (const PhFace& f : rSheet.mSkin)
        faces.push_back(ph_corners(rSheet.mConn[static_cast<std::size_t>(f.mHex)], f.mFacet));
    const detail::OffsetNormals normals = detail::offset_normals(rX, faces, -1.0, 0);
    std::int64_t flat = 0;
    for (std::size_t i = 0; i < rSheet.mSource.size(); ++i) {
        const std::size_t p = np + i;
        Vec3 d = normals.mDirections[p];
        double stretch = std::min(normals.mStretch[p], 1.75);
        if (normals.mNotVisible[p] || !(stretch > 0.0)) {
            d = detail::vec3_normalize(rSheet.mInward[i]);
            stretch = 1.0;
        }
        if (!rSheet.mEnd[i].empty()) {
            const Vec3 along = ph_along(d, rSheet.mEnd[i]);
            if (detail::vec3_norm(along) > 0.3) {
                d = detail::vec3_normalize(along);
            } else {
                d = detail::vec3_normalize(ph_along(rSheet.mInward[i], rSheet.mEnd[i]));
                ++flat;
            }
        }
        const double h = Thickness * stretch * rSheet.mShortest[i];
        for (std::size_t k = 0; k < 3; ++k)
            rX[3 * p + k] += h * d[k];
    }
    return flat;
}

/// The least corner scaled Jacobian.
double ph_quality(const std::vector<Vec3>& rX, const std::vector<PhHex>& rHexes) {
    double least = 1.0;
    for (const PhHex& h : rHexes)
        least = std::min(least, detail::hex_min_scaled_jacobian(rX, h));
    return least;
}

/// Mark the points that may not move, and give the sliding ones their plane.
struct PhMotion {
    std::vector<detail::HexNodeMode> mMode;
    std::vector<Vec3> mNormal;
};

PhMotion ph_motion(const Mesh& rOut, const PhMesh& rNew, const detail::FacetIndex& rIndex,
                   const std::vector<std::uint8_t>& rReached, bool HoldInterfaces) {
    const std::vector<Vec3>& x = rNew.mX;
    const std::size_t np = x.size();
    PhMotion motion;
    motion.mMode.assign(np, detail::HexNodeMode::Fixed);
    motion.mNormal.assign(np, Vec3{0.0, 0.0, 0.0});
    for (std::size_t p = 0; p < np; ++p)
        if (rReached[p])
            motion.mMode[p] = detail::HexNodeMode::Free;
    const auto fix = [&](std::int64_t P) {
        if (P >= 0 && static_cast<std::size_t>(P) < np)
            motion.mMode[static_cast<std::size_t>(P)] = detail::HexNodeMode::Fixed;
    };
    // The kind of a cell (its block and cell regions) and of a face (its side
    // regions): a point between two kinds stays.
    std::vector<std::int64_t> kind(rNew.mBlock.begin(), rNew.mBlock.end());
    std::map<std::array<std::int64_t, 2>, std::int64_t> sides;
    for (std::size_t r = 0; r < rOut.NumRegions(); ++r) {
        const Region& region = rOut.Region(r);
        const detail::Int64View entries(region.mEntries);
        for (std::size_t e = 0; e < region.NumEntries(); ++e) {
            if (region.mKind == RegionKind::Point) {
                fix(entries[e]);
                continue;
            }
            const std::int64_t cell = entries[region.Stride() * e];
            const std::int64_t h = cell >= 0 && static_cast<std::size_t>(cell) < rNew.mOf.size()
                                       ? rNew.mOf[static_cast<std::size_t>(cell)]
                                       : -1;
            if (h < 0)
                continue;
            const auto tag = static_cast<std::int64_t>(r) + 1;
            if (region.mKind == RegionKind::Cell) {
                std::int64_t& k = kind[static_cast<std::size_t>(h)];
                k = static_cast<std::int64_t>(static_cast<std::uint64_t>(k) * 1000003U) + tag;
            } else {
                std::int64_t& k = sides[{h, entries[2 * e + 1]}];
                k = static_cast<std::int64_t>(static_cast<std::uint64_t>(k) * 1000003U) + tag;
            }
        }
    }
    for (std::size_t b = 0; b < rOut.NumCellBlocks(); ++b) {
        const auto cells = rOut.Cells(b);
        if (cells.IsPolyhedron()) {
            for (std::size_t c = 0; c < cells.NumCells(); ++c)
                for (std::size_t f = 0; f < cells.NumFaces(c); ++f) {
                    const auto [face, size] = cells.Face(c, f);
                    for (std::size_t i = 0; i < size; ++i)
                        fix(face[i]);
                }
        } else if (!cells.IsRagged() && detail::skin_supported(cell_type_from_name(cells.Type())) &&
                   cell_type_from_name(cells.Type()) != CellType::Hexahedron) {
            const detail::Int64View conn(cells.Conn());
            for (std::size_t i = 0; i < cells.NumCells() * cells.NodesPerCell(); ++i)
                fix(conn[i]);
        }
    }
    std::vector<std::int64_t> side_kind(np, -1);
    for (std::size_t h = 0; h < rNew.mHexes.size(); ++h) {
        for (std::int64_t f = 0; f < 6; ++f) {
            const PhQuad q = ph_corners(rNew.mHexes[h], f);
            if (std::none_of(q.begin(), q.end(), [&](std::int64_t P) {
                    return motion.mMode[static_cast<std::size_t>(P)] != detail::HexNodeMode::Fixed;
                }))
                continue;
            const detail::FacetHit* hit = ph_owners(rIndex, q);
            if (hit == nullptr)
                continue;
            if (hit->mCount > 1) {
                const std::int64_t other =
                    hit->mFirst.mCell == rNew.mGlobal[h] ? hit->mSecond.mCell : hit->mFirst.mCell;
                const std::int64_t o = rNew.mOf[static_cast<std::size_t>(other)];
                if (o < 0 || (HoldInterfaces && kind[static_cast<std::size_t>(o)] != kind[h]))
                    for (const std::int64_t p : q)
                        fix(p);
                continue;
            }
            const Vec3 n = ph_unit_normal(x, q);
            const auto it = sides.find({static_cast<std::int64_t>(h), f});
            const std::int64_t s = it == sides.end() ? 0 : it->second;
            for (const std::int64_t i : q) {
                const auto p = static_cast<std::size_t>(i);
                if (motion.mMode[p] == detail::HexNodeMode::Free) {
                    motion.mMode[p] = detail::HexNodeMode::Slide;
                    motion.mNormal[p] = n;
                    side_kind[p] = s;
                } else if (motion.mMode[p] == detail::HexNodeMode::Slide &&
                           (side_kind[p] != s ||
                            !(detail::vec3_dot(n, motion.mNormal[p]) > 1.0 - kPhFlat))) {
                    motion.mMode[p] = detail::HexNodeMode::Fixed;
                }
            }
        }
    }
    return motion;
}

/// The points within Rings edges of the inner points.
std::vector<std::uint8_t> ph_reach(const std::vector<PhHex>& rHexes, std::size_t NumPoints,
                                   std::size_t FirstInner, std::int32_t Rings) {
    std::vector<std::uint8_t> reached(NumPoints, 0);
    std::fill(reached.begin() + static_cast<std::ptrdiff_t>(FirstInner), reached.end(), 1);
    constexpr int hex_edges[12][2] = {{0, 1}, {1, 2}, {2, 3}, {3, 0}, {4, 5}, {5, 6},
                                      {6, 7}, {7, 4}, {0, 4}, {1, 5}, {2, 6}, {3, 7}};
    for (std::int32_t r = 0; r < Rings; ++r) {
        std::vector<std::uint8_t> next(reached);
        for (const PhHex& h : rHexes)
            for (const auto& e : hex_edges) {
                const auto a = static_cast<std::size_t>(h[static_cast<std::size_t>(e[0])]);
                const auto b = static_cast<std::size_t>(h[static_cast<std::size_t>(e[1])]);
                next[a] = next[a] || reached[b];
                next[b] = next[b] || reached[a];
            }
        if (next == reached)
            break;
        reached.swap(next);
    }
    return reached;
}

/// The skin faces a `Side` region names.
std::vector<PhFace> ph_side_faces(const Mesh& rMesh, std::size_t Region, const PhMesh& rM,
                                  const detail::FacetIndex& rIndex) {
    const auto& region = rMesh.Region(Region);
    const detail::Int64View entries(region.mEntries);
    std::vector<PhFace> skin;
    std::vector<std::uint8_t> on(rM.mX.size(), 0);
    for (std::size_t e = 0; e < region.NumEntries(); ++e) {
        const std::int64_t cell = entries[2 * e];
        const std::int64_t f = entries[2 * e + 1];
        const std::int64_t h = cell >= 0 && static_cast<std::size_t>(cell) < rM.mOf.size()
                                   ? rM.mOf[static_cast<std::size_t>(cell)]
                                   : -1;
        if (h < 0 || f < 0 || f > 5)
            ph_fail("side region '" + region.mName +
                    "' names a face of a cell that is not a hexahedron");
        const PhQuad q = ph_corners(rM.mHexes[static_cast<std::size_t>(h)], f);
        const detail::FacetHit* hit = ph_owners(rIndex, q);
        if (hit == nullptr || hit->mCount != 1)
            ph_fail("side region '" + region.mName + "' names a face inside the mesh");
        skin.push_back({h, f});
        for (const std::int64_t p : q)
            on[static_cast<std::size_t>(p)] = 1;
    }
    if (skin.empty())
        ph_fail("side region '" + region.mName + "' is empty");
    const auto check = [&](std::int64_t P) {
        if (P >= 0 && static_cast<std::size_t>(P) < on.size() && on[static_cast<std::size_t>(P)])
            ph_fail("side region '" + region.mName + "' touches cells that are not hexahedra");
    };
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const auto cells = rMesh.Cells(b);
        const CellType type = cell_type_from_name(cells.Type());
        if (cells.IsPolyhedron()) {
            for (std::size_t c = 0; c < cells.NumCells(); ++c)
                for (std::size_t f = 0; f < cells.NumFaces(c); ++f)
                    for (std::size_t i = 0; i < cells.Face(c, f).second; ++i)
                        check(cells.Face(c, f).first[i]);
        } else if (!cells.IsRagged() && detail::skin_supported(type) &&
                   type != CellType::Hexahedron) {
            const detail::Int64View conn(cells.Conn());
            for (std::size_t i = 0; i < cells.NumCells() * cells.NodesPerCell(); ++i)
                check(conn[i]);
        }
    }
    return skin;
}

/// The sheet's cells: where each stands in the output, and the skin faces they
/// border at the sheet's end.
struct PhPillows {
    std::vector<detail::EditBlock> mBlocks;
    std::vector<std::int64_t> mOf;  ///< per skin face, its pillow's global cell
    /// Boundary faces next to the sheet's end -> (pillow, facet) beside them.
    std::map<std::array<std::int64_t, 2>, std::vector<std::int64_t>> mBeside;
};

PhPillows ph_blocks(const Mesh& rMesh, const PhMesh& rM, const detail::FacetIndex& rIndex,
                    const PhSheet& rSheet, const std::vector<std::uint8_t>& rIn) {
    PhPillows out;
    std::size_t first = 0;
    std::int64_t global = 0;
    std::vector<std::vector<std::size_t>> faces_of(rMesh.NumCellBlocks());
    for (std::size_t s = 0; s < rSheet.mSkin.size(); ++s)
        faces_of[rM.mBlock[static_cast<std::size_t>(rSheet.mSkin[s].mHex)]].push_back(s);
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const auto cells = rMesh.Cells(b);
        const std::size_t nc = cells.NumCells();
        detail::EditBlock block;
        block.mParentBlock = b;
        global += static_cast<std::int64_t>(nc);
        const CellType type =
            cells.IsRagged() ? CellType::Custom : cell_type_from_name(cells.Type());
        if (type == CellType::Hexahedron || type == CellType::Quad) {
            block.mVerbatim = false;
            block.mType = std::string(cells.Type());
            block.mNodesPerCell = cells.NodesPerCell();
            for (std::size_t c = 0; c < nc; ++c)
                block.mParents.push_back(static_cast<std::int64_t>(c));
        }
        if (type == CellType::Hexahedron) {
            for (std::size_t c = 0; c < nc; ++c, ++first)
                block.mConn.insert(block.mConn.end(), rSheet.mConn[first].begin(),
                                   rSheet.mConn[first].end());
        } else if (type == CellType::Quad) {
            // A surface cell on a face behind the sheet goes with that face.
            const detail::Int64View conn(cells.Conn());
            for (std::size_t c = 0; c < nc; ++c) {
                PhQuad q{conn[4 * c], conn[4 * c + 1], conn[4 * c + 2], conn[4 * c + 3]};
                const detail::FacetHit* hit = ph_owners(rIndex, q);
                const std::int64_t h =
                    hit == nullptr ? -1 : rM.mOf[static_cast<std::size_t>(hit->mFirst.mCell)];
                const auto hi = static_cast<std::size_t>(h);
                const bool both_in =
                    h >= 0 && rIn[hi] && !((rSheet.mFacetOn[hi] >> hit->mFirst.mFacet) & 1U);
                if (both_in)
                    for (std::int64_t& p : q)
                        for (std::size_t i = 0; i < 8; ++i)
                            if (rM.mHexes[hi][i] == p) {
                                p = rSheet.mConn[hi][i];
                                break;
                            }
                block.mConn.insert(block.mConn.end(), q.begin(), q.end());
            }
        }
        out.mBlocks.push_back(std::move(block));
    }
    const std::vector<std::int64_t> bases = detail::block_bases(rMesh);
    out.mOf.assign(rSheet.mSkin.size(), -1);
    for (std::size_t b = 0; b < faces_of.size(); ++b) {
        if (faces_of[b].empty())
            continue;
        detail::EditBlock block;
        block.mParentBlock = b;
        block.mVerbatim = false;
        block.mType = "hexahedron";
        block.mNodesPerCell = 8;
        for (const std::size_t s : faces_of[b]) {
            const PhFace& f = rSheet.mSkin[s];
            const auto h = static_cast<std::size_t>(f.mHex);
            const PhQuad inner = ph_corners(rSheet.mConn[h], f.mFacet);
            const PhQuad outer = ph_corners(rM.mHexes[h], f.mFacet);
            block.mConn.insert(block.mConn.end(), inner.begin(), inner.end());
            block.mConn.insert(block.mConn.end(), outer.begin(), outer.end());
            block.mParents.push_back(rM.mGlobal[h] - bases[b]);
            out.mOf[s] = global++;
        }
        out.mBlocks.push_back(std::move(block));
    }
    // Where the sheet ends, the faces it shows belong with the boundary beside.
    const auto edges = ph_edges(rM, rSheet.mSkin);
    std::map<std::array<std::int64_t, 2>, std::array<std::int64_t, 2>> ends;
    for (std::size_t e = 0; e < edges.NumEdges(); ++e) {
        if (edges.Count(e) != 1)
            continue;
        const auto s = static_cast<std::size_t>(edges.At(e, 0).mFace);
        const PhQuad q = ph_corners(rM.mHexes[static_cast<std::size_t>(rSheet.mSkin[s].mHex)],
                                    rSheet.mSkin[s].mFacet);
        for (int i = 0; i < 4; ++i) {
            const std::int64_t a = q[static_cast<std::size_t>(i)];
            const std::int64_t c = q[static_cast<std::size_t>((i + 1) % 4)];
            if (std::min(a, c) == edges.Lo(e) && std::max(a, c) == edges.Hi(e))
                ends[{edges.Lo(e), edges.Hi(e)}] = {
                    out.mOf[s],
                    detail::mesh_edit_local_facet(CellType::Hexahedron,
                                                  {i, (i + 1) % 4, i + 4, (i + 1) % 4 + 4})};
        }
    }
    if (ends.empty())
        return out;
    for (std::size_t h = 0; h < rM.mHexes.size(); ++h)
        for (std::int64_t f = 0; f < 6; ++f) {
            if ((rSheet.mFacetOn[h] >> f) & 1U)
                continue;
            const PhQuad q = ph_corners(rM.mHexes[h], f);
            for (std::size_t i = 0; i < 4; ++i) {
                const auto it =
                    ends.find({std::min(q[i], q[(i + 1) % 4]), std::max(q[i], q[(i + 1) % 4])});
                if (it != ends.end() && ph_owners(rIndex, q)->mCount == 1) {
                    auto& beside = out.mBeside[{rM.mGlobal[h], f}];
                    beside.insert(beside.end(), it->second.begin(), it->second.end());
                }
            }
        }
    return out;
}

/// Move the points around the sheet to raise the worst corners.
void ph_optimise(Mesh& rOut, PhMesh& rNew, const detail::FacetIndex& rIndex, std::size_t FirstInner,
                 const PillowHexOptions& rOptions) {
    const std::vector<std::uint8_t> reached =
        ph_reach(rNew.mHexes, rNew.mX.size(), FirstInner, rOptions.mRings);
    const PhMotion motion = ph_motion(rOut, rNew, rIndex, reached, rOptions.mHoldInterfaces);
    std::vector<PhHex> near;
    for (const PhHex& h : rNew.mHexes)
        if (std::any_of(h.begin(), h.end(), [&](std::int64_t P) {
                return motion.mMode[static_cast<std::size_t>(P)] != detail::HexNodeMode::Fixed;
            }))
            near.push_back(h);
    const std::vector<Vec3> from(rNew.mX);
    const auto project = [&](std::size_t Node, const Vec3& rP) {
        const Vec3& n = motion.mNormal[Node];
        const double off = detail::vec3_dot(n, detail::vec3_sub(rP, from[Node]));
        return detail::vec3_sub(rP, detail::vec3_scale(n, off));
    };
    detail::HexUntangleOptions options;
    options.mIterations = kPhSweepsPerRound;
    options.mRobust = true;
    for (std::int32_t i = 0; i < rOptions.mIterations; ++i)
        if (detail::hex_untangle(rNew.mX, near, motion.mMode, project, options).mMoves == 0)
            break;
    const std::size_t n = rNew.mX.size();
    NDArray points = NDArray::Uninit(rOut.Points().Dtype(), {n, 3});
    detail::DoubleSink sink(points, 0, 3 * n);
    for (std::size_t p = 0; p < n; ++p)
        std::copy(rNew.mX[p].begin(), rNew.mX[p].end(), sink.Data() + 3 * p);
    sink.Commit();
    rOut.AssignPoints(std::move(points));
}

}  // namespace

PillowHexResult pillow_hex(const Mesh& rMesh, const PillowHexOptions& rOptions) {
    if (!(rOptions.mThickness > 0.0 && rOptions.mThickness < 0.5))
        ph_fail("the thickness must be in (0, 0.5)");
    if (rOptions.mIterations < 0)
        ph_fail("the number of iterations cannot be negative");
    if (rOptions.mRings < 1)
        ph_fail("the optimisation must reach at least one ring");
    if (rMesh.PointDim() != 3)
        ph_fail("the mesh must have three coordinates per point");
    const PhMesh m = ph_gather(rMesh);
    const detail::FacetIndex index(rMesh, {true, false, false});
    PillowHexResult result;
    std::vector<std::uint8_t> in(m.mHexes.size(), 1);
    std::vector<PhFace> skin;
    const std::size_t side =
        rOptions.mRegion.empty() ||
                rMesh.FindRegion(rOptions.mRegion, RegionKind::Cell) != Mesh::npos
            ? Mesh::npos
            : rMesh.FindRegion(rOptions.mRegion, RegionKind::Side);
    if (side != Mesh::npos) {
        skin = ph_side_faces(rMesh, side, m, index);
        const auto edges = ph_edges(m, skin);
        for (std::size_t e = 0; e < edges.NumEdges(); ++e)
            if (edges.Count(e) > 2)
                ph_fail("the skin meets itself along the edge between points " +
                        std::to_string(edges.Lo(e)) + " and " + std::to_string(edges.Hi(e)) +
                        "; a sheet cannot pass there");
    } else {
        const std::vector<std::uint8_t> mask = detail::cell_region_mask(
            rMesh, rOptions.mRegion, m.mOf.size(), "meshio++: pillow_hex: ");
        for (std::size_t h = 0; h < in.size(); ++h)
            in[h] = mask[static_cast<std::size_t>(m.mGlobal[h])];
        if (std::none_of(in.begin(), in.end(), [](std::uint8_t I) { return I != 0; }))
            ph_fail("the region '" + rOptions.mRegion + "' has no hexahedra");
        result.mNumAdded = ph_grow(m, index, in, skin);
    }
    result.mMinScaledJacobianBefore = ph_quality(m.mX, m.mHexes);
    const PhSheet sheet = ph_double(m, index, std::move(skin), in);
    for (const std::uint8_t on : sheet.mFacetOn)
        result.mNumMultiFaceBefore += std::popcount(on) > 1 ? 1 : 0;
    result.mNumPillows = static_cast<std::int64_t>(sheet.mSkin.size());
    result.mNumNewPoints = static_cast<std::int64_t>(sheet.mSource.size());

    std::vector<double> x = detail::mesh_edit_points(rMesh);
    const std::int64_t flat = ph_place(m, sheet, rOptions.mThickness, x);
    if (flat > 0) {
        result.mWarnings.push_back(
            "the sheet ends on a surface that goes on past it at " + std::to_string(flat) +
            " point(s); the hexahedra there are flat: end the region at an edge of the body");
        log::warn("pillow_hex: {}", result.mWarnings.back());
    }
    const PhPillows pillows = ph_blocks(rMesh, m, index, sheet, in);
    std::vector<std::int64_t> source(m.mX.size() + sheet.mSource.size());
    for (std::size_t p = 0; p < m.mX.size(); ++p)
        source[p] = static_cast<std::int64_t>(p);
    std::copy(sheet.mSource.begin(), sheet.mSource.end(),
              source.begin() + static_cast<std::ptrdiff_t>(m.mX.size()));
    std::vector<std::int64_t> point_region(source);
    std::fill(point_region.begin() + static_cast<std::ptrdiff_t>(m.mX.size()), point_region.end(),
              -1);
    // The outer face of a pillow is the one its last four corners make.
    const std::int64_t top = detail::mesh_edit_local_facet(CellType::Hexahedron, {4, 5, 6, 7});
    std::map<std::array<std::int64_t, 2>, std::int64_t> pillow_at;
    for (std::size_t s = 0; s < sheet.mSkin.size(); ++s)
        pillow_at[{m.mGlobal[static_cast<std::size_t>(sheet.mSkin[s].mHex)],
                   sheet.mSkin[s].mFacet}] = pillows.mOf[s];
    const auto sides = [&](std::int64_t Cell, std::int64_t Facet, std::vector<std::int64_t>& rTo) {
        const auto it = pillow_at.find({Cell, Facet});
        if (it != pillow_at.end()) {
            rTo.insert(rTo.end(), {it->second, top});
            return;
        }
        rTo.insert(rTo.end(), {Cell, Facet});
        const auto beside = pillows.mBeside.find({Cell, Facet});
        if (beside != pillows.mBeside.end())
            rTo.insert(rTo.end(), beside->second.begin(), beside->second.end());
    };
    result.mMesh = detail::mesh_edit_build(rMesh, x, source, point_region, pillows.mBlocks, sides,
                                           "pillow_hex");
    if (rOptions.mRecordLayer) {
        std::vector<NDArray> layer;
        for (std::size_t b = 0; b < pillows.mBlocks.size(); ++b) {
            NDArray a = NDArray::Uninit(DType::Int32, {result.mMesh.Cells(b).NumCells()});
            std::fill_n(a.As<std::int32_t>(), a.Size(), b < rMesh.NumCellBlocks() ? 0 : 1);
            layer.push_back(std::move(a));
        }
        result.mMesh.AddCellData(kPillowLayerName, std::move(layer));
    }

    PhMesh made = ph_gather(result.mMesh);
    for (std::size_t& b : made.mBlock)
        b = pillows.mBlocks[b].mParentBlock;
    const detail::FacetIndex made_index(result.mMesh, {true, false, false});
    std::vector<std::uint8_t> faces_on(made.mHexes.size(), 0);
    for (const PhFace& f : sheet.mSkin) {
        const detail::FacetHit* hit =
            ph_owners(made_index, ph_corners(m.mHexes[static_cast<std::size_t>(f.mHex)], f.mFacet));
        for (const std::int64_t cell : {hit->mFirst.mCell, hit->mSecond.mCell}) {
            const std::int64_t h = cell < 0 ? -1 : made.mOf[static_cast<std::size_t>(cell)];
            if (h >= 0 &&
                (static_cast<std::size_t>(h) >= in.size() || in[static_cast<std::size_t>(h)]))
                ++faces_on[static_cast<std::size_t>(h)];
        }
    }
    for (const std::uint8_t on : faces_on)
        result.mNumMultiFaceAfter += on > 1 ? 1 : 0;
    if (rOptions.mIterations > 0) {
        ph_optimise(result.mMesh, made, made_index, m.mX.size(), rOptions);
    }
    result.mMinScaledJacobianAfter = ph_quality(made.mX, made.mHexes);
    if (!(result.mMinScaledJacobianAfter > 0.0)) {
        result.mWarnings.emplace_back("a hexahedron still has a corner that is flat or inverted");
        log::warn("pillow_hex: {}", result.mWarnings.back());
    }
    return result;
}

}  // namespace meshioplusplus
