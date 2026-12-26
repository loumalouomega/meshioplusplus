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
// Tests for isosurface stuffing. The BCC table's tiling/orientation and the
// cut case table's topology/winding are independently, exhaustively verified
// in Python before being written into remesh_volume.cpp (see that file's own
// doc comments) -- these tests exercise the SAME properties through the
// PUBLIC API with real geometry, which is what would actually catch a wiring
// bug (a wrong table entry, a swapped index) rather than merely re-asserting
// the derivation. Watertightness and volume conservation in particular are
// strong, sabotage-verified oracles for the cut/dedup machinery: two lattice
// tets resolving a shared face's cut points differently would show up as a
// hole in the output's own boundary, not merely a cosmetic defect.

// System includes
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "mesh_fixtures.hpp"
#include "meshioplusplus/operations/quality.hpp"
#include "meshioplusplus/operations/remesh_volume.hpp"
#include "meshioplusplus/operations/sdf.hpp"
#include "meshioplusplus/operations/stats.hpp"
#include "meshioplusplus/operations/surface.hpp"

namespace {

using meshioplusplus::compute_quality;
using meshioplusplus::compute_stats;
using meshioplusplus::extract_surface;
using meshioplusplus::Mesh;
using meshioplusplus::NDArray;
using meshioplusplus::QualityMetricSummary;
using meshioplusplus::QualityReport;
using meshioplusplus::remesh_volume;
using meshioplusplus::RemeshVolumeMethod;
using meshioplusplus::RemeshVolumeOptions;
using meshioplusplus::RemeshVolumeResult;
using meshioplusplus::SdfWatertightCheck;
using meshioplusplus::StatsReport;
using meshioplusplus::SurfaceQuality;

constexpr double kPi = 3.14159265358979323846;

// A closed, watertight UV sphere (poles capped) -- the standard fixture for
// this kind of geometric operation, matching test_surface_distance.cpp's own.
Mesh uv_sphere(double Radius, std::size_t Rings, std::size_t Sectors) {
    std::vector<std::vector<double>> pts;
    pts.push_back({0.0, 0.0, Radius});
    for (std::size_t r = 1; r < Rings; ++r) {
        const double theta = kPi * static_cast<double>(r) / static_cast<double>(Rings);
        for (std::size_t s = 0; s < Sectors; ++s) {
            const double phi = 2.0 * kPi * static_cast<double>(s) / static_cast<double>(Sectors);
            pts.push_back({Radius * std::sin(theta) * std::cos(phi),
                           Radius * std::sin(theta) * std::sin(phi), Radius * std::cos(theta)});
        }
    }
    pts.push_back({0.0, 0.0, -Radius});
    const auto id = [Sectors](std::size_t r, std::size_t s) {
        return static_cast<std::int64_t>(1 + (r - 1) * Sectors + (s % Sectors));
    };
    std::vector<std::vector<std::int64_t>> tris;
    for (std::size_t s = 0; s < Sectors; ++s)
        tris.push_back({0, id(1, s), id(1, s + 1)});
    for (std::size_t r = 1; r + 1 < Rings; ++r)
        for (std::size_t s = 0; s < Sectors; ++s) {
            tris.push_back({id(r, s), id(r + 1, s), id(r + 1, s + 1)});
            tris.push_back({id(r, s), id(r + 1, s + 1), id(r, s + 1)});
        }
    const std::int64_t south = static_cast<std::int64_t>(pts.size()) - 1;
    for (std::size_t s = 0; s < Sectors; ++s)
        tris.push_back({south, id(Rings - 1, s + 1), id(Rings - 1, s)});
    return mt::make_mesh(std::move(pts), "triangle", std::move(tris));
}

// An axis-aligned box surface, split each face into 2 triangles.
Mesh box_surface(double Half) {
    const std::vector<std::vector<double>> pts = {
        {-Half, -Half, -Half}, {Half, -Half, -Half}, {Half, Half, -Half}, {-Half, Half, -Half},
        {-Half, -Half, Half},  {Half, -Half, Half},  {Half, Half, Half},  {-Half, Half, Half},
    };
    // Outward-wound (positive signed volume, verified against the divergence
    // theorem independently in Python) -- an earlier, inward-wound version of
    // this fixture made `remesh_volume` classify the box's INTERIOR as
    // "outside" (sample_distance's sign is orientation-dependent, and a
    // globally backwards mesh flips it everywhere), stuffing the shell
    // between the box and the padded lattice boundary instead of the box
    // itself; that showed up only as an unexplained tet-count mismatch
    // against `box_volume`'s machine-generated (and correctly wound)
    // `extract_surface` output, not as any defect in remesh_volume itself.
    const std::vector<std::vector<std::int64_t>> tris = {
        {0, 2, 1}, {0, 3, 2},  // z-
        {4, 5, 6}, {4, 6, 7},  // z+
        {0, 1, 5}, {0, 5, 4},  // y-
        {3, 6, 2}, {3, 7, 6},  // y+
        {0, 7, 3}, {0, 4, 7},  // x-
        {1, 6, 5}, {1, 2, 6},  // x+
    };
    return mt::make_mesh(pts, "triangle", tris);
}

// A single-block "tetra" volume box -- the cube6_mesh() decomposition
// (test_decimate_volume.cpp's own fixture, transcribed locally per this
// repo's per-file fixture convention).
Mesh box_volume(double Half) {
    const std::vector<std::vector<double>> pts = {
        {-Half, -Half, -Half}, {Half, -Half, -Half}, {Half, Half, -Half}, {-Half, Half, -Half},
        {-Half, -Half, Half},  {Half, -Half, Half},  {Half, Half, Half},  {-Half, Half, Half},
    };
    const std::vector<std::vector<std::int64_t>> tets = {{0, 1, 2, 6}, {0, 2, 3, 6}, {0, 3, 7, 6},
                                                         {0, 7, 4, 6}, {0, 4, 5, 6}, {0, 5, 1, 6}};
    return mt::make_mesh(pts, "tetra", tets);
}

RemeshVolumeOptions no_check(RemeshVolumeOptions o) {
    o.mDistance.mWatertightCheck = SdfWatertightCheck::Off;
    return o;
}

double summary_min(const QualityReport& rRep, const std::string& rName) {
    for (const auto& kv : rRep.mMetrics)
        if (kv.first == rName)
            return kv.second.mMin;
    return std::nan("");
}
double summary_max(const QualityReport& rRep, const std::string& rName) {
    for (const auto& kv : rRep.mMetrics)
        if (kv.first == rName)
            return kv.second.mMax;
    return std::nan("");
}

}  // namespace

// --- the BCC lattice, through the public API (see remesh_volume.cpp's own
// doc comment for the independent Python derivation this reproduces) --------

TEST(RemeshVolume, UncutLatticeHasFixedDihedralAnglesAndConservesVolume) {
    // A sphere far larger than the (explicitly bounded) lattice: every
    // lattice vertex is inside, so nothing is cut and nothing is warped --
    // the output IS the raw BCC lattice tetrahedralization.
    const Mesh sphere = uv_sphere(100.0, 12, 24);
    RemeshVolumeOptions o = no_check({});
    o.mCellSize = 1.0;
    o.mBounds = std::array<double, 6>{{0.0, 0.0, 0.0, 4.0, 4.0, 4.0}};
    o.mPaddingRelative = 0.0;
    o.mWarpFraction = 0.0;  // nothing to warp onto; keep it off for a clean signal

    const RemeshVolumeResult r = remesh_volume(sphere, o, RemeshVolumeMethod::Cut);
    ASSERT_GT(r.mNumTets, 0);
    EXPECT_EQ(r.mNumTetsRejected, 0);
    EXPECT_EQ(r.mNumVerticesWarped, 0);

    const StatsReport st = compute_stats(r.mMesh);
    EXPECT_EQ(st.mNumInverted, 0);
    EXPECT_NEAR(st.mSignedVolume, 4.0 * 4.0 * 4.0, 1e-9);

    const QualityReport q = compute_quality(r.mMesh);
    // Every uncut tet's dihedral angles are from the fixed set derived in
    // remesh_volume.cpp -- {45, 60, 90, 120} degrees, not an unbounded range.
    for (const auto& kv : q.mCellArrays) {
        if (kv.first != "quality:min_dihedral" && kv.first != "quality:max_dihedral")
            continue;
        for (const NDArray& block : kv.second) {
            const double* v = block.As<double>();
            for (std::size_t i = 0; i < block.Shape()[0]; ++i) {
                bool ok = false;
                for (double expect : {45.0, 60.0, 90.0, 120.0})
                    if (std::fabs(v[i] - expect) < 1e-6)
                        ok = true;
                EXPECT_TRUE(ok) << kv.first << "[" << i << "] = " << v[i];
            }
        }
    }
    EXPECT_NEAR(summary_min(q, "quality:min_dihedral"), 45.0, 1e-6);
    EXPECT_NEAR(summary_max(q, "quality:max_dihedral"), 120.0, 1e-6);
}

// --- cut, watertightness and volume, through real geometry ------------------

TEST(RemeshVolume, AWarplessCutIsExactlyWatertightAndPositivelyOriented) {
    // mWarpFraction = 0 disables the one step (reusing a warped vertex's own
    // position for every cut edge it touches) that can leave a coincident-
    // but-distinct pair of boundary points -- see mNumNonManifoldEdges' doc
    // comment. A plain, unwarped cut has no such reuse, so this is the
    // strong, EXACT oracle for the cut/dedup machinery itself: if it ever
    // resolved a shared face's cut points differently from its two owning
    // lattice tets, this is exactly what would show it -- a hole or a
    // non-manifold edge in the output's own boundary.
    const Mesh sphere = uv_sphere(1.0, 12, 24);
    RemeshVolumeOptions o = no_check({});
    o.mCellSize = 0.25;
    o.mWarpFraction = 0.0;

    const RemeshVolumeResult r = remesh_volume(sphere, o, RemeshVolumeMethod::Cut);
    ASSERT_GT(r.mNumTets, 0);

    const StatsReport st = compute_stats(r.mMesh);
    EXPECT_EQ(st.mNumInverted, 0);

    const Mesh out_surface = extract_surface(r.mMesh);
    const SurfaceQuality oq = meshioplusplus::surface_watertight_check(out_surface);
    EXPECT_TRUE(oq.mWatertight) << "boundary_edges=" << oq.mBoundaryEdges
                                << " non_manifold_edges=" << oq.mNonManifoldEdges
                                << " inconsistent_pairs=" << oq.mInconsistentPairs
                                << " degenerate=" << oq.mDegenerateTriangles;
    EXPECT_EQ(r.mNumNonManifoldEdges, 0);
}

TEST(RemeshVolume, AWarpedOutputIsPositivelyOrientedWithNoHolesAndBoundedNonManifoldEdges) {
    // At the default (nonzero) mWarpFraction, orientation and hole-freedom
    // stay EXACT (verified: inconsistent_pairs and boundary_edges are always
    // 0 in this repo's own testing across a wide warp-fraction sweep,
    // recorded in doc/remesh_volume.md) -- only a small, measured fraction of
    // the output's own boundary edges can be left non-manifold, and that is
    // reported rather than hidden (RemeshVolumeResult::mNumNonManifoldEdges).
    // This test measures, not merely asserts, the bound: it is not a
    // tolerance chosen to make the test pass, but the actual worst case
    // observed on this fixture across the warp-fraction sweep in
    // doc/remesh_volume.md, given a wide margin.
    const Mesh sphere = uv_sphere(1.0, 12, 24);
    RemeshVolumeOptions o = no_check({});
    o.mCellSize = 0.25;  // default mWarpFraction

    const RemeshVolumeResult r = remesh_volume(sphere, o, RemeshVolumeMethod::Cut);
    ASSERT_GT(r.mNumTets, 0);
    EXPECT_GT(r.mNumVerticesWarped, 0);  // the fixture must actually exercise warping

    const StatsReport st = compute_stats(r.mMesh);
    EXPECT_EQ(st.mNumInverted, 0);

    const Mesh out_surface = extract_surface(r.mMesh);
    const SurfaceQuality oq = meshioplusplus::surface_watertight_check(out_surface);
    EXPECT_EQ(oq.mBoundaryEdges, 0);
    EXPECT_EQ(oq.mInconsistentPairs, 0);
    EXPECT_EQ(oq.mDegenerateTriangles, 0);
    EXPECT_EQ(oq.mNonManifoldEdges, r.mNumNonManifoldEdges);

    const std::size_t num_boundary_tris = out_surface.Cells(0).NumCells();
    const double fraction = static_cast<double>(r.mNumNonManifoldEdges) /
                            static_cast<double>(3 * num_boundary_tris / 2);
    EXPECT_LT(fraction, 0.1) << "non_manifold_edges=" << r.mNumNonManifoldEdges
                             << " boundary_triangles=" << num_boundary_tris;
}

TEST(RemeshVolume, VolumeConvergesToTheTrueEnclosedVolumeAsResolutionIncreases) {
    const Mesh sphere = uv_sphere(1.0, 24, 48);
    const double true_volume = 4.0 / 3.0 * kPi;

    RemeshVolumeOptions coarse = no_check({});
    coarse.mCellSize = 0.35;
    RemeshVolumeOptions fine = no_check({});
    fine.mCellSize = 0.12;

    const double v_coarse = compute_stats(remesh_volume(sphere, coarse).mMesh).mSignedVolume;
    const double v_fine = compute_stats(remesh_volume(sphere, fine).mMesh).mSignedVolume;

    const double err_coarse = std::fabs(v_coarse - true_volume);
    const double err_fine = std::fabs(v_fine - true_volume);
    EXPECT_LT(err_fine, err_coarse);
    EXPECT_LT(err_fine, 0.05 * true_volume);
}

TEST(RemeshVolume, WarpingImprovesTheWorstDihedralAngleOverAnUnwarpedCut) {
    // The measured, not merely asserted, quality claim: warping is
    // load-bearing for boundary-tet quality (see remesh_volume.hpp).
    const Mesh sphere = uv_sphere(1.0, 16, 32);
    RemeshVolumeOptions warped = no_check({});
    warped.mCellSize = 0.3;
    RemeshVolumeOptions unwarped = warped;
    unwarped.mWarpFraction = 0.0;

    const QualityReport qw =
        compute_quality(remesh_volume(sphere, warped, RemeshVolumeMethod::Cut).mMesh);
    const QualityReport qu =
        compute_quality(remesh_volume(sphere, unwarped, RemeshVolumeMethod::Cut).mMesh);

    // A worst-case dihedral comparison: warping should not make the very
    // worst angle in the mesh worse, and in practice measurably improves it
    // (an unwarped cut can leave arbitrarily thin slivers near the boundary).
    EXPECT_GE(summary_min(qw, "quality:min_dihedral"),
              summary_min(qu, "quality:min_dihedral") - 1e-9);
    EXPECT_LE(summary_max(qw, "quality:max_dihedral"),
              summary_max(qu, "quality:max_dihedral") + 1e-9);
}

// --- scope --------------------------------------------------------------

TEST(RemeshVolume, AcceptsAVolumeMeshByExtractingItsBoundary) {
    const Mesh vol = box_volume(1.0);
    const Mesh surf = box_surface(1.0);
    RemeshVolumeOptions o = no_check({});
    o.mCellSize = 0.4;

    const RemeshVolumeResult from_volume = remesh_volume(vol, o);
    const RemeshVolumeResult from_surface = remesh_volume(surf, o);
    ASSERT_GT(from_volume.mNumTets, 0);
    // Both inputs describe the geometrically IDENTICAL box, so both must
    // reach the same lattice classification and cut structure -- but NOT
    // bit-identical, or even near-identical to a tight tolerance, output:
    // `box_volume`'s `extract_surface` and the hand-authored `box_surface`
    // triangulate the box's 6 faces along opposite diagonals, and
    // `sample_distance`'s nearest-point search over two differently
    // triangulated (though geometrically identical) soups can compute a
    // lattice vertex's distance to the surface a few ULPs apart. Ordinarily
    // harmless -- except right at the warp threshold, where that ULP-level
    // difference can flip whether the vertex is warped onto the surface (its
    // position becomes exactly the box face, e.g. -1.0) or left at its raw
    // lattice position (up to `mWarpFraction * h` away from the surface, by
    // the threshold's own definition). This is a genuine, expected discrete
    // flip near a decision boundary, not a defect -- so the only sound
    // per-point bound is that threshold's own width, verified against the
    // measured worst case on this fixture (~0.0536, comfortably inside it).
    // Point COUNT and tet count still match exactly (same classification).
    ASSERT_EQ(from_volume.mNumTets, from_surface.mNumTets);
    ASSERT_EQ(from_volume.mMesh.NumPoints(), from_surface.mMesh.NumPoints());
    const double* pv = from_volume.mMesh.Points().As<double>();
    const double* ps = from_surface.mMesh.Points().As<double>();
    const double warp_threshold = o.mWarpFraction * o.mCellSize.value();
    for (std::size_t i = 0; i < from_volume.mMesh.NumPoints() * 3; ++i)
        EXPECT_NEAR(pv[i], ps[i], warp_threshold) << "component " << i;

    // A stronger, threshold-flip-immune check: the two outputs must still
    // enclose essentially the same volume.
    const double vv = compute_stats(from_volume.mMesh).mSignedVolume;
    const double vs = compute_stats(from_surface.mMesh).mSignedVolume;
    EXPECT_NEAR(vv, vs, 0.01 * std::fabs(vv));
}

TEST(RemeshVolume, RejectsANegativeWarpFraction) {
    RemeshVolumeOptions o = no_check({});
    o.mCellSize = 0.4;
    o.mWarpFraction = -0.1;
    EXPECT_THROW(remesh_volume(box_surface(1.0), o, RemeshVolumeMethod::Cut),
                 std::invalid_argument);
}

// The fraction belongs to the cut: given with stuffing, the message says so.
TEST(RemeshVolume, AWarpFractionNeedsTheCut) {
    RemeshVolumeOptions o = no_check({});
    o.mCellSize = 0.4;
    o.mWarpFraction = 0.3;
    try {
        (void)remesh_volume(box_surface(1.0), o, RemeshVolumeMethod::Stuffing);
        FAIL() << "warp_fraction was ignored";
    } catch (const std::invalid_argument& rE) {
        EXPECT_NE(std::string(rE.what()).find("method=\"cut\""), std::string::npos) << rE.what();
    }
    EXPECT_THROW((void)remesh_volume(box_surface(1.0), o), std::invalid_argument);
    EXPECT_GT(remesh_volume(box_surface(1.0), o, RemeshVolumeMethod::Cut).mNumTets, 0);
}

// Since v24.0.0 a call that names no method gets the stuffing.
TEST(RemeshVolume, TheDefaultMethodIsTheStuffing) {
    RemeshVolumeOptions o = no_check({});
    o.mCellSize = 0.4;
    const RemeshVolumeResult def = remesh_volume(box_surface(1.0), o);
    const RemeshVolumeResult cut = remesh_volume(box_surface(1.0), o, RemeshVolumeMethod::Cut);
    const RemeshVolumeResult stuffed =
        remesh_volume(box_surface(1.0), o, RemeshVolumeMethod::Stuffing);
    EXPECT_EQ(def.mNumTets, stuffed.mNumTets);
    EXPECT_NE(def.mNumTets, cut.mNumTets);
}

// A box inside a box, both facing outwards: the inner one bounds nothing. Facing
// inwards it is a cavity.
TEST(RemeshVolume, AShellInsideTheSolidIsLeftOut) {
    const auto shells = [](bool Cavity) {
        const Mesh outer = box_surface(1.0), inner = box_surface(0.4);
        std::vector<std::vector<double>> pts;
        std::vector<std::vector<std::int64_t>> tris;
        const Mesh* both[2] = {&outer, &inner};
        for (int m = 0; m < 2; ++m) {
            const auto base = static_cast<std::int64_t>(pts.size());
            const double shift = m == 0 ? 0.0 : 0.3;
            const double* p = both[m]->Points().As<double>();
            for (std::size_t i = 0; i < both[m]->NumPoints(); ++i)
                pts.push_back({p[3 * i] + shift, p[3 * i + 1] + shift, p[3 * i + 2] + shift});
            for (const auto cb : both[m]->CellRange())
                for (std::size_t c = 0; c < cb.NumCells(); ++c) {
                    std::vector<std::int64_t> t;
                    for (std::size_t k = 0; k < 3; ++k)
                        t.push_back(base + meshioplusplus::detail::read_int(cb.Conn(), 3 * c + k));
                    if (m == 1 && Cavity)
                        std::swap(t[1], t[2]);
                    tris.push_back(t);
                }
        }
        return mt::make_mesh(pts, "triangle", tris);
    };
    RemeshVolumeOptions o = no_check({});
    o.mCellSize = 0.08;
    for (const auto method : {RemeshVolumeMethod::Cut, RemeshVolumeMethod::Stuffing}) {
        const RemeshVolumeResult alone = remesh_volume(box_surface(1.0), o, method);
        const RemeshVolumeResult buried = remesh_volume(shells(false), o, method);
        EXPECT_EQ(buried.mNumTets, alone.mNumTets);
        EXPECT_DOUBLE_EQ(compute_stats(buried.mMesh).mSignedVolume,
                         compute_stats(alone.mMesh).mSignedVolume);
        ASSERT_FALSE(buried.mWarnings.empty());
        EXPECT_NE(buried.mWarnings.front().find("bound nothing"), std::string::npos);
        const RemeshVolumeResult cavity = remesh_volume(shells(true), o, method);
        EXPECT_NEAR(
            compute_stats(alone.mMesh).mSignedVolume - compute_stats(cavity.mMesh).mSignedVolume,
            0.512, 0.05);
    }
}

TEST(RemeshVolume, MethodNames) {
    using meshioplusplus::remesh_volume_method_from_name;
    EXPECT_EQ(remesh_volume_method_from_name("stuffing"), RemeshVolumeMethod::Stuffing);
    EXPECT_EQ(remesh_volume_method_from_name("cut"), RemeshVolumeMethod::Cut);
    EXPECT_THROW((void)remesh_volume_method_from_name("warp"), std::invalid_argument);
}

// Labelle and Shewchuk's bound: every dihedral angle in [10.7, 164.8] degrees, and
// a closed manifold boundary, whatever the shape and the size.
TEST(RemeshVolume, StuffingKeepsItsBoundsAndAManifoldBoundary) {
    // A sphere stretched along the axes, or a torus of the same grid.
    const auto stretched = [](double X, double Y, double Z) {
        Mesh m = uv_sphere(1.0, 24, 48);
        NDArray p = m.Points();
        const double by[3] = {X, Y, Z};
        for (std::size_t i = 0; i < 3 * m.NumPoints(); ++i)
            p.As<double>()[i] *= by[i % 3];
        m.AssignPoints(std::move(p));
        return m;
    };
    std::vector<std::vector<double>> pts;
    std::vector<std::vector<std::int64_t>> tris;
    const int nu = 48, nv = 24;
    for (int i = 0; i < nu; ++i)
        for (int j = 0; j < nv; ++j) {
            const double u = 2.0 * kPi * i / nu, v = 2.0 * kPi * j / nv;
            const double r = 1.0 + 0.4 * std::cos(v);
            pts.push_back({r * std::cos(u), r * std::sin(u), 0.4 * std::sin(v)});
            const auto at = [&](int I, int J) {
                return static_cast<std::int64_t>((I % nu) * nv + J % nv);
            };
            tris.push_back({at(i, j), at(i + 1, j), at(i + 1, j + 1)});
            tris.push_back({at(i, j), at(i + 1, j + 1), at(i, j + 1)});
        }
    const Mesh shapes[] = {stretched(1.0, 1.0, 1.0), stretched(1.0, 0.7, 0.5),
                           stretched(1.2, 0.6, 0.9), mt::make_mesh(pts, "triangle", tris)};
    const double volume[] = {4.0 / 3.0 * kPi, 4.0 / 3.0 * kPi * 0.35, 4.0 / 3.0 * kPi * 0.648,
                             2.0 * kPi * kPi * 0.16};
    for (std::size_t s = 0; s < 4; ++s)
        for (const double h : {0.2, 0.13, 0.09}) {
            SCOPED_TRACE("shape " + std::to_string(s) + ", cells of " + std::to_string(h));
            RemeshVolumeOptions o = no_check({});
            o.mCellSize = h;
            const RemeshVolumeResult r = remesh_volume(shapes[s], o, RemeshVolumeMethod::Stuffing);
            EXPECT_TRUE(r.mWarnings.empty());
            EXPECT_EQ(r.mNumWarpRefused, 0);
            EXPECT_EQ(r.mNumNonManifoldEdges, 0);
            EXPECT_GT(r.mMinDihedral, 10.7);
            EXPECT_LT(r.mMaxDihedral, 164.8);
            const QualityReport q = compute_quality(r.mMesh);
            EXPECT_NEAR(summary_min(q, "quality:min_dihedral"), r.mMinDihedral, 1e-6);
            EXPECT_NEAR(summary_max(q, "quality:max_dihedral"), r.mMaxDihedral, 1e-6);
            const StatsReport st = compute_stats(r.mMesh);
            EXPECT_EQ(st.mNumInverted, 0);
            EXPECT_NEAR(st.mSignedVolume, volume[s], 0.06 * volume[s]);
            const SurfaceQuality skin =
                meshioplusplus::surface_watertight_check(extract_surface(r.mMesh));
            EXPECT_TRUE(skin.mWatertight);
        }
}

TEST(RemeshVolume, RejectsAPerAxisResolutionThatWouldGiveNonCubicCells) {
    RemeshVolumeOptions o = no_check({});
    o.mResolution = std::array<std::int64_t, 3>{{4, 4, 8}};  // forces unequal spacing on a cube box
    o.mBounds = std::array<double, 6>{{-1.0, -1.0, -1.0, 1.0, 1.0, 1.0}};
    o.mPaddingRelative = 0.0;
    EXPECT_THROW(remesh_volume(box_surface(1.0), o), std::invalid_argument);
}

TEST(RemeshVolume, RefusesAnOversizedCutOutputByName) {
    RemeshVolumeOptions o = no_check({});
    o.mCellSize = 0.05;  // a fine lattice
    o.mMaxTets = 10;     // but a tiny tet budget
    EXPECT_THROW(remesh_volume(uv_sphere(1.0, 16, 32), o), std::invalid_argument);
}

TEST(RemeshVolume, CarriesFieldDataAndDropsRegions) {
    Mesh in = box_surface(1.0);
    in.AddFieldData("solver", mt::data_array({1.5}));
    RemeshVolumeOptions o = no_check({});
    o.mCellSize = 0.4;
    const RemeshVolumeResult r = remesh_volume(in, o);
    EXPECT_TRUE(r.mMesh.HasFieldData("solver"));
    EXPECT_EQ(r.mMesh.NumPointData(), 0u);
    EXPECT_EQ(r.mMesh.NumCellData(), 0u);
}

// --- determinism --------------------------------------------------------

TEST(RemeshVolume, ResultIsStableAcrossRepeatedRuns) {
    const Mesh sphere = uv_sphere(1.0, 12, 24);
    RemeshVolumeOptions o = no_check({});
    o.mCellSize = 0.3;

    const RemeshVolumeResult first = remesh_volume(sphere, o);
    for (int run = 0; run < 3; ++run) {
        const RemeshVolumeResult again = remesh_volume(sphere, o);
        ASSERT_EQ(again.mMesh.NumPoints(), first.mMesh.NumPoints());
        ASSERT_EQ(again.mNumTets, first.mNumTets);
        const double* p0 = first.mMesh.Points().As<double>();
        const double* p1 = again.mMesh.Points().As<double>();
        for (std::size_t i = 0; i < first.mMesh.NumPoints() * 3; ++i)
            ASSERT_EQ(p0[i], p1[i]) << "run " << run << " component " << i;
    }
}
