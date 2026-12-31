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
// mesh_cad_surface and triangulate_polygon_2d: see operations/mesh_cad.hpp
// for the contract and doc/mesh_cad.md for the algorithm. Anonymous-namespace
// helpers are prefixed `mcad_` (the amalgamation concatenates every
// translation unit into one).

// System includes
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <initializer_list>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

// Project includes
#include "../detail/cdt2d.hpp"
#include "../detail/math_utils.hpp"
#include "../detail/geometry_utils.hpp"
#include "../detail/mesh_cad_size.hpp"
#include "mesh_cad_testing.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/operations/hessian.hpp"
#include "meshioplusplus/operations/mesh_cad.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/detail/geometry.hpp"

#include "mesh_cad_internal.hpp"

namespace meshioplusplus::detail::mcad_detail {

void McadSurfaceRun::Warn(const std::string& rMessage) {
    log::warn("mesh_cad_surface: {}", rMessage);
    mResult.mWarnings.push_back(rMessage);
}

MeshCadSurfaceResult McadSurfaceRun::Run() {
    if (mrBrep.mFaces.empty())
        mcad_fail("the B-rep has no faces");
    SetTolerance();
    ReadFaces();
    ReadEdges();
    ReadModelTolerance();
    PairTrims();
    DeclaredTolerances();
    RotateClosedEdges();
    JoinCorners();
    SampleEdges();
    SuppressCorners();
    SeparateLoops();
    SetQuality();
    MeshFaces(true, false);
    MergeSlivers();
    RefineBoundary();
    McadAssembleInput assemble_in{mrBrep,
                                  mrOptions,
                                  mExtras,
                                  mpExtrasReport,
                                  mpMetric,
                                  mQuadOrder,
                                  mResult,
                                  mFaces,
                                  mUses,
                                  mTraces,
                                  mEdges,
                                  mBoundary,
                                  mSuppressed,
                                  mMergedFound,
                                  mBoundaryRefinement,
                                  mTol,
                                  mpSize,
                                  mpSamples,
                                  mpChains,
                                  mEdgeTol,
                                  mTolAccepted,
                                  mProjectionAccepted,
                                  mpFolds ? &mpFolds->mFolds : nullptr};
    return mcad_assemble_and_curve(assemble_in);
}

}  // namespace meshioplusplus::detail::mcad_detail

namespace meshioplusplus {

using namespace detail::mcad_detail;

const char* mesh_cad_face_status_name(MeshCadFaceStatus Status) {
    switch (Status) {
        case MeshCadFaceStatus::Ok:
            return "ok";
        case MeshCadFaceStatus::Empty:
            return "empty";
        case MeshCadFaceStatus::OpenLoop:
            return "open_loop";
        case MeshCadFaceStatus::SelfIntersecting:
            return "self_intersecting";
        case MeshCadFaceStatus::Degenerate:
            return "degenerate";
        case MeshCadFaceStatus::ProjectionFailed:
            return "projection_failed";
        case MeshCadFaceStatus::BudgetExceeded:
            return "budget_exceeded";
        case MeshCadFaceStatus::Unsupported:
            return "unsupported";
        case MeshCadFaceStatus::Other:
            return "other";
    }
    return "other";
}

void detail::mesh_cad_set_face_order_seed(std::uint64_t Seed) {
    g_mcad_face_order_seed.store(Seed);
}

const char* mesh_cad_smoothing_name(MeshCadSmoothing Method) {
    return Method == MeshCadSmoothing::Odt ? "odt" : "laplacian";
}

namespace {

/// Meshing with the folded elements noted, and some faces meshed smaller.
/// One meshing of the model: with @p pSize, sized by that field; with
/// @p pSamples, the size samples of every face appended in face order.
/// The given sizes' refusals (6.3.1).
void mcad_check_sources(const BrepInfo& rBrep, const MeshCadSurfaceOptions& rOptions,
                        const MeshCadSizeSources& rSources) {
    if (rSources.mVirtualEdges && rOptions.mOrder > 1)
        mcad_fail(
            "virtual_edges: curved elements (order 2 or 3) follow each edge's own "
            "curve, so a chord across a suppressed corner cannot be curved; use order 1");
    const auto size_ok = [](double S) { return std::isfinite(S) && S > 0.0; };
    for (const auto& [f, s] : rSources.mFaceSizes) {
        if (f < 0 || static_cast<std::size_t>(f) >= rBrep.mFaces.size())
            mcad_fail("face_sizes: face " + std::to_string(f) + " is not a face of the B-rep");
        if (!size_ok(s))
            mcad_fail("face_sizes: the size of face " + std::to_string(f) +
                      " must be finite and positive");
    }
    for (const auto& [e, s] : rSources.mEdgeSizes) {
        if (e < 0 || static_cast<std::size_t>(e) >= rBrep.mEdges.size())
            mcad_fail("edge_sizes: edge " + std::to_string(e) + " is not an edge of the B-rep");
        if (!size_ok(s))
            mcad_fail("edge_sizes: the size of edge " + std::to_string(e) +
                      " must be finite and positive");
    }
    if (rSources.pBackground) {
        const Mesh& r_bg = *rSources.pBackground;
        if (!r_bg.HasPointData(rSources.mBackgroundArray))
            mcad_fail("background: it has no point_data '" + rSources.mBackgroundArray + "'");
        const NDArray& r_a = r_bg.PointData(rSources.mBackgroundArray);
        if (r_a.Size() != r_bg.NumPoints())
            mcad_fail("background: its point_data '" + rSources.mBackgroundArray +
                      "' must have one component");
    }
    if (rSources.pMetricBackground) {
        const Mesh& r_bg = *rSources.pMetricBackground;
        if (rSources.mMetricArray.empty() || !r_bg.HasPointData(rSources.mMetricArray))
            mcad_fail("metric_background: it has no point_data '" + rSources.mMetricArray + "'");
        const NDArray& r_a = r_bg.PointData(rSources.mMetricArray);
        if (r_a.Size() != 9 * r_bg.NumPoints() && r_a.Size() != r_bg.NumPoints())
            mcad_fail("metric_background: its point_data '" + rSources.mMetricArray +
                      "' must have nine components (a Hessian, as hessian writes it) or one "
                      "(a field, whose Hessian is then taken)");
        if (!size_ok(rSources.mMetricError))
            mcad_fail("metric_error must be finite and positive");
    } else if (rSources.mMetricError != 0.0 || !rSources.mMetricArray.empty()) {
        mcad_fail("metric_array and metric_error need a metric_background");
    }
}

MeshCadSurfaceResult mcad_surface_run(const BrepInfo& rBrep, const MeshCadSurfaceOptions& rOptions,
                                      const detail::MeshCadSizeField* pSize,
                                      std::vector<detail::MeshCadSizeSample>* pSamples,
                                      bool VirtualEdges = false,
                                      std::vector<std::vector<std::int64_t>>* pChains = nullptr,
                                      const MeshCadSurfaceExtras* pExtras = nullptr,
                                      MeshCadSurfaceExtrasReport* pExtrasReport = nullptr,
                                      const detail::MeshCadMetricField* pMetric = nullptr,
                                      int QuadOrder = 1, McadFoldRun* pFolds = nullptr) {
    McadSurfaceRun run(rBrep, rOptions, pExtras ? *pExtras : MeshCadSurfaceExtras{});
    run.mpSize = pSize;
    run.mpSamples = pSamples;
    run.mVirtualEdges = VirtualEdges;
    run.mpChains = pChains;
    run.mpExtrasReport = pExtrasReport;
    run.mpMetric = pMetric;
    run.mQuadOrder = QuadOrder;
    run.mpFolds = pFolds;
    run.mpFiner = pFolds ? pFolds->pSize : nullptr;
    return run.Run();
}

/// The times a model is meshed again for the elements untangling left folded.
constexpr int kMcadFoldRounds = 3;
/// The size asked for at such an element, over its longest side.
constexpr double kMcadFoldSize = 0.35;

/// One meshing of the model as asked, and with `mUntangle` up to
/// `kMcadFoldRounds` more (roadmap 16.1.3): an element that spans too much of a
/// curved face to be valid whatever its nodes do is straightened, and only
/// smaller ones can keep the curve, so the faces that hold one are meshed again
/// with a size field that asks for them there. A face that comes out no better
/// goes back to its first size; a round is kept when it straightens fewer
/// elements and no more faces fail.
MeshCadSurfaceResult mcad_run_unfolded(const BrepInfo& rBrep, const MeshCadSurfaceOptions& rOptions,
                                       const detail::MeshCadSizeField* pSize, double Scale,
                                       bool VirtualEdges,
                                       std::vector<std::vector<std::int64_t>>* pChains,
                                       const MeshCadSurfaceExtras& rExtras,
                                       MeshCadSurfaceExtrasReport* pExtrasReport,
                                       const detail::MeshCadMetricField* pMetric, int QuadOrder) {
    const MeshCadSurfaceExtrasReport before =
        pExtrasReport ? *pExtrasReport : MeshCadSurfaceExtrasReport{};
    McadFoldRun run;
    MeshCadSurfaceResult best =
        mcad_surface_run(rBrep, rOptions, pSize, nullptr, VirtualEdges, pChains, &rExtras,
                         pExtrasReport, pMetric, QuadOrder, rExtras.mUntangle ? &run : nullptr);
    if (!rExtras.mUntangle)
        return best;
    const std::size_t nf = rBrep.mFaces.size();
    const double h = rOptions.mTargetSize / Scale;
    std::vector<std::size_t> least(nf, 0);  // the fewest folds a face had
    std::vector<std::vector<McadFold>> wanted(nf);
    std::vector<char> given_up(nf, 0);
    for (int round = 0; round < kMcadFoldRounds && !run.mFolds.empty(); ++round) {
        std::vector<std::vector<McadFold>> found(nf);
        for (const McadFold& r_f : run.mFolds)
            found[r_f.mFace].push_back(r_f);
        run.mFiner.assign(nf, 0);
        std::vector<Vec3> xs;
        std::vector<double> sizes;
        for (std::size_t f = 0; f < nf; ++f) {
            const std::size_t n = found[f].size();
            if (!wanted[f].empty() && n > 0 && n >= least[f]) {
                given_up[f] = 1;
                wanted[f].clear();
            }
            if (given_up[f])
                continue;
            least[f] = n;
            wanted[f].insert(wanted[f].end(), found[f].begin(), found[f].end());
            for (const McadFold& r_f : wanted[f]) {
                xs.push_back(r_f.mX);
                sizes.push_back(kMcadFoldSize * r_f.mSize);
                run.mFiner[f] = 1;
            }
        }
        if (xs.empty())
            break;
        detail::MeshCadSizeField finer(h, h / 64.0, 0.5, 0.0, xs, sizes);
        finer.SetScale(Scale);
        finer.SetWithin(pSize);
        run.pSize = &finer;
        run.mFolds.clear();
        MeshCadSurfaceExtrasReport report = before;
        MeshCadSurfaceResult again =
            mcad_surface_run(rBrep, rOptions, pSize, nullptr, VirtualEdges, nullptr, &rExtras,
                             pExtrasReport ? &report : nullptr, pMetric, QuadOrder, &run);
        run.pSize = nullptr;
        if (again.mNumFailed > best.mNumFailed ||
            again.mNumCurvedStraightened >= best.mNumCurvedStraightened)
            continue;
        best = std::move(again);
        if (pExtrasReport)
            *pExtrasReport = std::move(report);
    }
    return best;
}

}  // namespace

MeshCadSurfaceResult mesh_cad_surface(const BrepInfo& rBrep,
                                      const MeshCadSurfaceOptions& rOptions) {
    return mesh_cad_surface(rBrep, rOptions, MeshCadSizeSources{}, nullptr);
}

MeshCadSurfaceResult mesh_cad_surface(const BrepInfo& rBrep, const MeshCadSurfaceOptions& rOptions,
                                      const MeshCadSizeSources& rSources,
                                      MeshCadSizeReport* pReport) {
    return mesh_cad_surface(rBrep, rOptions, rSources, MeshCadSurfaceExtras{}, pReport, nullptr);
}

MeshCadSurfaceResult mesh_cad_surface(const BrepInfo& rBrep, const MeshCadSurfaceOptions& rOptions,
                                      const MeshCadSizeSources& rSources,
                                      const MeshCadSurfaceExtras& rExtras,
                                      MeshCadSizeReport* pReport,
                                      MeshCadSurfaceExtrasReport* pExtrasReport) {
    mcad_check_options(rOptions);
    mcad_check_sources(rBrep, rOptions, rSources);
    if (rExtras.mUntangle && rOptions.mOrder < 2)
        mcad_fail("untangle needs curved elements (order 2 or 3; roadmap 6.6.3)");
    if (rExtras.mQuads != MeshCadQuads::None && rExtras.mQuads != MeshCadQuads::Dominant &&
        rExtras.mQuads != MeshCadQuads::All)
        mcad_fail("quads must be none, dominant or all");
    if (rExtras.mQuadPairs != MeshCadQuadPairs::Matching &&
        rExtras.mQuadPairs != MeshCadQuadPairs::Greedy)
        mcad_fail("quad_pairs must be matching or greedy");
    const std::size_t nf = rBrep.mFaces.size();
    if (pReport) {
        *pReport = MeshCadSizeReport{};
        pReport->mLimitedByEdges.resize(nf);
    }
    if (pExtrasReport)
        *pExtrasReport = MeshCadSurfaceExtrasReport{};
    const bool given = !rSources.mFaceSizes.empty() || !rSources.mEdgeSizes.empty() ||
                       rSources.pBackground || rSources.pMetricBackground;
    std::vector<std::vector<std::int64_t>>* p_chains = pReport ? &pReport->mVirtualEdges : nullptr;
    // All-quad (6.8): the quad-dominant mesh of twice the size, meshed at
    // order 2 for its edges' midpoints, then split; a size field is asked
    // for twice its size too (6.8.3). Order 2 writes quad9 (6.8.3).
    const bool all_quads = rExtras.mQuads == MeshCadQuads::All;
    MeshCadSurfaceOptions twice = rOptions;
    if (all_quads) {
        if (rSources.mVirtualEdges)
            mcad_fail(
                "quads=\"all\" takes no virtual_edges: its split meshes at order 2, and curved "
                "elements follow each edge's own curve, so a chord across a suppressed corner "
                "cannot be curved");
        twice.mTargetSize = 2.0 * rOptions.mTargetSize;
        twice.mOrder = 2;
    }
    const int quad_order = all_quads ? rOptions.mOrder : 1;
    if (all_quads &&
        !(rOptions.mCurvatureDeviation > 0.0 || rOptions.mCellsAcrossGaps > 0.0 || given))
        return mcad_run_unfolded(rBrep, twice, nullptr, 2.0, false, p_chains, rExtras,
                                 pExtrasReport, nullptr, quad_order);
    if (!(rOptions.mCurvatureDeviation > 0.0 || rOptions.mCellsAcrossGaps > 0.0 || given))
        return mcad_run_unfolded(rBrep, rOptions, nullptr, 1.0, rSources.mVirtualEdges, p_chains,
                                 rExtras, pExtrasReport, nullptr, 1);
    // A sized run (6.3): a first, uniform meshing at target_size gives the
    // samples (every point on every face it lies on, with the surface's
    // normal and curvature there, and the edges' points); the field they
    // make sizes the second, which is the result.
    MeshCadSurfaceOptions first = rOptions;
    first.mCurvatureDeviation = 0.0;
    first.mCellsAcrossGaps = 0.0;
    first.mGrading = 0.0;
    first.mOrder = 1;
    first.mSmoothIterations = 0;
    first.mRecordFaceIds = true;
    first.mEdges = true;
    first.mStrict = false;
    std::vector<detail::MeshCadSizeSample> samples;
    // Its triangles are what the samples read: no quads.
    MeshCadSurfaceExtras first_extras = rExtras;
    first_extras.mQuads = MeshCadQuads::None;
    const MeshCadSurfaceResult uniform = mcad_surface_run(
        rBrep, first, nullptr, &samples, rSources.mVirtualEdges, nullptr, &first_extras, nullptr);
    const Mesh& r_first = uniform.mMesh;
    // The faces at each point of the first mesh, from its triangles; faces
    // are neighbours where both touch a point: a gap is measured to neither
    // a point's own face nor those.
    std::vector<std::vector<std::int64_t>> at(r_first.NumPoints());
    for (std::size_t b = 0; b < r_first.NumCellBlocks(); ++b) {
        const auto cells = r_first.Cells(b);
        if (cells.Type() != "triangle" || !r_first.HasCellData(kMeshCadFaceName))
            continue;
        const NDArray& face = r_first.CellData(kMeshCadFaceName, b);
        const NDArray& conn = cells.Conn();
        for (std::size_t c = 0; c < cells.NumCells(); ++c) {
            const std::int64_t f = detail::read_int(face, c);
            for (std::size_t k = 0; k < 3; ++k)
                at[static_cast<std::size_t>(detail::read_int(conn, 3 * c + k))].push_back(f);
        }
    }
    std::vector<std::vector<std::int64_t>> adjacent(nf);
    for (auto& r_faces : at) {
        std::sort(r_faces.begin(), r_faces.end());
        r_faces.erase(std::unique(r_faces.begin(), r_faces.end()), r_faces.end());
        for (const std::int64_t a : r_faces)
            for (const std::int64_t b : r_faces)
                if (a != b && a >= 0 && static_cast<std::size_t>(a) < nf)
                    adjacent[static_cast<std::size_t>(a)].push_back(b);
    }
    for (auto& r_adj : adjacent) {
        std::sort(r_adj.begin(), r_adj.end());
        r_adj.erase(std::unique(r_adj.begin(), r_adj.end()), r_adj.end());
    }
    // Each edge's points on the first mesh, in the order its line cells run,
    // by BrepEdge index.
    std::map<std::int64_t, std::vector<std::array<std::int64_t, 2>>> edge_cells;
    for (std::size_t b = 0; b < r_first.NumCellBlocks(); ++b) {
        const auto cells = r_first.Cells(b);
        if (cells.Type() != "line" || !r_first.HasCellData(kMeshCadEdgeName))
            continue;
        const NDArray& edge = r_first.CellData(kMeshCadEdgeName, b);
        const NDArray& conn = cells.Conn();
        for (std::size_t c = 0; c < cells.NumCells(); ++c) {
            const std::int64_t e = detail::read_int(edge, c);
            if (e >= 0)
                edge_cells[e].push_back(
                    {detail::read_int(conn, 2 * c), detail::read_int(conn, 2 * c + 1)});
        }
    }
    const double h = rOptions.mTargetSize;
    // At most six halvings below target_size.
    const double floor = h / 64.0;
    std::vector<double> sizes =
        detail::mesh_cad_sample_sizes(samples, r_first, adjacent, h, floor,
                                      rOptions.mCurvatureDeviation, rOptions.mCellsAcrossGaps);
    std::vector<Vec3> xs;
    xs.reserve(samples.size());
    for (const detail::MeshCadSizeSample& r_s : samples)
        xs.push_back(r_s.mX);
    // Given sizes (6.3.1): a face's at every point of the face; an edge's,
    // and its own curvature's, at every point of the edge (added samples).
    std::vector<double> face_size(nf, std::numeric_limits<double>::infinity());
    for (const auto& [f, s] : rSources.mFaceSizes)
        face_size[static_cast<std::size_t>(f)] =
            std::min(face_size[static_cast<std::size_t>(f)], s);
    for (std::size_t i = 0; i < samples.size(); ++i) {
        const std::int64_t f = samples[i].mFace;
        if (f >= 0 && static_cast<std::size_t>(f) < nf)
            sizes[i] = std::min(sizes[i], face_size[static_cast<std::size_t>(f)]);
    }
    std::map<std::int64_t, double> edge_size;
    for (const auto& [e, s] : rSources.mEdgeSizes) {
        auto [it, fresh] = edge_size.emplace(e, s);
        if (!fresh)
            it->second = std::min(it->second, s);
    }
    const NDArray& r_points = r_first.Points();
    const std::size_t dim = r_first.PointDim();
    const auto point_of = [&](std::int64_t P) {
        Vec3 x{0.0, 0.0, 0.0};
        for (std::size_t k = 0; k < std::min<std::size_t>(dim, 3); ++k)
            x[k] = detail::read_double(r_points, static_cast<std::size_t>(P) * dim + k);
        return x;
    };
    for (const auto& [e, r_cells] : edge_cells) {
        const auto given_it = edge_size.find(e);
        if (given_it != edge_size.end())
            for (const auto& r_c : r_cells)
                for (const std::int64_t p : r_c) {
                    xs.push_back(point_of(p));
                    sizes.push_back(given_it->second);
                }
        if (!(rOptions.mCurvatureDeviation > 0.0))
            continue;
        // The edge's own bend: at a point between two of its cells, the
        // circle through it and its two neighbours, whose radius is the
        // curve's where they lie on a circle (6.3.1).
        std::map<std::int64_t, std::vector<std::int64_t>> next;
        for (const auto& r_c : r_cells) {
            next[r_c[0]].push_back(r_c[1]);
            next[r_c[1]].push_back(r_c[0]);
        }
        const double d = rOptions.mCurvatureDeviation;
        for (const auto& [p, r_n] : next) {
            if (r_n.size() != 2)
                continue;
            const Vec3 a = point_of(r_n[0]);
            const Vec3 b = point_of(p);
            const Vec3 c = point_of(r_n[1]);
            const double ab = detail::vec3_norm(detail::vec3_sub(a, b)),
                         bc = detail::vec3_norm(detail::vec3_sub(b, c)),
                         ca = detail::vec3_norm(detail::vec3_sub(c, a));
            const double twice_area = detail::GeometryUtils::TriangleTwiceArea(a, b, c);
            if (!(twice_area > 0.0))
                continue;
            const double k = 2.0 * twice_area / (ab * bc * ca);  // 1 / circumradius
            const double q = 2.0 * d / k - d * d;
            if (q > 0.0) {
                xs.push_back(b);
                sizes.push_back(2.0 * std::sqrt(q) / detail::kMeshCadSizeSlack);
            }
        }
    }
    for (double& r_s : sizes)
        r_s = std::max(floor, std::min(h, r_s));
    const double slope = rOptions.mGrading > 0.0 ? rOptions.mGrading - 1.0 : 0.5;
    // The first mesh's points are about h apart: each sample's size holds
    // over the patch of surface around it, three quarters of h out.
    detail::MeshCadSizeField field(h, floor, slope, 0.75 * h, xs, sizes);
    // A background's size is read at every point the field is (6.3.1): it
    // is a size function already, so it is taken as given, not sampled.
    std::unique_ptr<detail::MeshCadBackgroundSize> background;
    if (rSources.pBackground) {
        background = std::make_unique<detail::MeshCadBackgroundSize>(*rSources.pBackground,
                                                                     rSources.mBackgroundArray);
        field.SetBackground(background.get());
    }
    // Who decided (6.3.8): an edge of a face given a size, along which the
    // field is finer than that size allows, limits the face.
    if (pReport) {
        // The faces of each edge, by its topology (ids to indices).
        std::unordered_map<std::int64_t, std::int64_t> face_of_id;
        for (std::size_t f = 0; f < nf; ++f)
            face_of_id.emplace(rBrep.mFaces[f].mId, static_cast<std::int64_t>(f));
        for (const auto& [e, r_cells] : edge_cells) {
            std::set<std::int64_t> faces;
            for (const BrepRef& r_ref : rBrep.mEdges[static_cast<std::size_t>(e)].mTopology) {
                const auto it = face_of_id.find(r_ref.mId);
                if (it != face_of_id.end())
                    faces.insert(it->second);
            }
            // The field's median along the edge: a corner a finer face
            // reaches does not make the whole edge fine.
            std::vector<double> along;
            for (const auto& r_c : r_cells)
                for (const std::int64_t p : r_c)
                    along.push_back(field.At(point_of(p)));
            const double finest = detail::MathUtils::MedianUpper(along);
            for (const std::int64_t f : faces)
                if (f >= 0 && static_cast<std::size_t>(f) < nf &&
                    std::isfinite(face_size[static_cast<std::size_t>(f)]) &&
                    finest * detail::kMeshCadSizeSlack < face_size[static_cast<std::size_t>(f)])
                    pReport->mLimitedByEdges[static_cast<std::size_t>(f)].push_back(e);
        }
    }
    // A metric (6.10.2), within the field's floor and the local size.
    // A one-component array is a field (6.10.2): its Hessian at the points,
    // as hessian takes it, is the metric's.
    std::unique_ptr<detail::MeshCadMetricField> metric;
    if (rSources.pMetricBackground) {
        const Mesh& r_bg = *rSources.pMetricBackground;
        if (r_bg.PointData(rSources.mMetricArray).Size() == r_bg.NumPoints() &&
            r_bg.NumPoints() > 0) {
            HessianOptions ho;
            ho.mArrayName = rSources.mMetricArray;
            ho.mLocation = DataLocation::Point;
            ho.mOutputName = "mesh_cad:metric_hessian";
            ho.mOverwrite = true;
            const Mesh hm = hessian(r_bg, ho).mMesh;
            metric = std::make_unique<detail::MeshCadMetricField>(hm, ho.mOutputName,
                                                                  rSources.mMetricError, floor);
        } else {
            metric = std::make_unique<detail::MeshCadMetricField>(r_bg, rSources.mMetricArray,
                                                                  rSources.mMetricError, floor);
        }
    }
    // No sample asks for less than h (a flat model with no thin part): the
    // uniform mesh, byte for byte.
    // All-quad asks the field for twice its size, at every point (6.8.3).
    if (all_quads) {
        field.SetScale(2.0);
        if (metric)
            metric->SetScale(2.0);
    }
    MeshCadSurfaceResult r = mcad_run_unfolded(
        rBrep, all_quads ? twice : rOptions,
        field.NumSamples() > 0 || field.HasBackground() ? &field : nullptr, all_quads ? 2.0 : 1.0,
        rSources.mVirtualEdges, p_chains, rExtras, pExtrasReport, metric.get(), quad_order);
    if (pReport)
        for (std::size_t f = 0; f < nf; ++f)
            for (const std::int64_t e : pReport->mLimitedByEdges[f])
                r.mWarnings.push_back("face " + std::to_string(f) +
                                      ": its size is limited by edge " + std::to_string(e));
    return r;
}

Mesh triangulate_polygon_2d(const std::vector<std::vector<std::array<double, 2>>>& rLoops,
                            double target_size) {
    TriangulatePolygon2dOptions o;
    o.mTargetSize = target_size;
    return triangulate_polygon_2d(rLoops, o);
}

Mesh triangulate_polygon_2d(const std::vector<std::vector<std::array<double, 2>>>& rLoops,
                            const TriangulatePolygon2dOptions& rOptions) {
    const double target_size = rOptions.mTargetSize;
    if (!(std::isfinite(target_size) && target_size >= 0.0))
        throw std::invalid_argument(
            "meshio++: triangulate_polygon_2d: target_size must be finite and not negative");
    if (!(std::isfinite(rOptions.mMinAngleDeg) && rOptions.mMinAngleDeg >= 0.0 &&
          rOptions.mMinAngleDeg < 60.0))
        throw std::invalid_argument(
            "meshio++: triangulate_polygon_2d: min_angle must lie in [0, 60) degrees");
    if (rOptions.mMaxPoints < 0)
        throw std::invalid_argument(
            "meshio++: triangulate_polygon_2d: max_points must not be negative");
    detail::Cdt2dPolygonQuality quality;
    quality.mMinAngleDeg = rOptions.mMinAngleDeg;
    quality.mMaxPoints = rOptions.mMaxPoints;
    const detail::Cdt2dPolygon t =
        detail::cdt2d_triangulate_polygon(rLoops, target_size, -1.0, quality);
    if (t.mStatus != detail::Cdt2dStatus::Ok)
        throw std::invalid_argument("meshio++: triangulate_polygon_2d: " + t.mWhy);
    Mesh m;
    NDArray points = NDArray::Uninit(DType::Float64, {t.mPoints.size(), std::size_t{3}});
    double* px = points.As<double>();
    for (std::size_t i = 0; i < t.mPoints.size(); ++i) {
        px[3 * i] = t.mPoints[i][0];
        px[3 * i + 1] = t.mPoints[i][1];
        px[3 * i + 2] = 0.0;
    }
    m.AssignPoints(std::move(points));
    NDArray conn = NDArray::Uninit(DType::Int64, {t.mTriangles.size(), std::size_t{3}});
    std::int64_t* pc = conn.As<std::int64_t>();
    for (std::size_t i = 0; i < t.mTriangles.size(); ++i)
        for (int k = 0; k < 3; ++k)
            pc[3 * i + static_cast<std::size_t>(k)] = t.mTriangles[i][static_cast<std::size_t>(k)];
    m.AddCellBlock("triangle", std::move(conn));
    return m;
}

}  // namespace meshioplusplus
