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
#include <exception>
#include <functional>
#include <initializer_list>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

// Project includes
#include "../detail/cdt2d.hpp"
#include "../detail/union_find.hpp"
#include "../detail/math_utils.hpp"
#include "../detail/curved_triangle.hpp"
#include "../detail/curved_quad.hpp"
#include "../detail/curved_untangle.hpp"
#include "../detail/edge_sampler.hpp"
#include "../detail/geometry_utils.hpp"
#include "../detail/json_value.hpp"
#include "../detail/mesh_cad_reparam.hpp"
#include "../detail/mesh_cad_size.hpp"
#include "../detail/quad_recombine.hpp"
#include "mesh_cad_testing.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/operations/hessian.hpp"
#include "meshioplusplus/operations/mesh_cad.hpp"
#include "meshioplusplus/parallel.hpp"
#include "meshioplusplus/region.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/detail/geometry.hpp"

#include "mesh_cad_internal.hpp"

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
struct McadFoldRun {
    std::vector<McadFold> mFolds;                     ///< out: the elements straightened
    std::vector<char> mFiner;                         ///< the faces meshed by `pSize`
    const detail::MeshCadSizeField* pSize = nullptr;  ///< and the edges about them; null for none
};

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
    if (rBrep.mFaces.empty())
        mcad_fail("the B-rep has no faces");
    const MeshCadSurfaceExtras extras = pExtras ? *pExtras : MeshCadSurfaceExtras{};
    const double h = rOptions.mTargetSize;
    MeshCadSurfaceResult result;
    const auto warn = [&](const std::string& rMsg) {
        log::warn("mesh_cad_surface: {}", rMsg);
        result.mWarnings.push_back(rMsg);
    };

    // The tolerance: relative to the control nets' box unless given.
    double lo[3] = {std::numeric_limits<double>::infinity(),
                    std::numeric_limits<double>::infinity(),
                    std::numeric_limits<double>::infinity()};
    double hi[3] = {-lo[0], -lo[1], -lo[2]};
    for (const NurbsPatch& r_p : rBrep.mPatches) {
        if (r_p.mControlPoints.Dtype() != DType::Float64 ||
            r_p.mControlPoints.Shape().size() != 2 || r_p.mControlPoints.Shape()[1] != 3)
            continue;
        const double* c = r_p.mControlPoints.As<double>();
        for (std::size_t i = 0; i < r_p.mControlPoints.Shape()[0]; ++i)
            for (int k = 0; k < 3; ++k)
                if (std::isfinite(c[3 * i + static_cast<std::size_t>(k)])) {
                    lo[k] = std::min(lo[k], c[3 * i + static_cast<std::size_t>(k)]);
                    hi[k] = std::max(hi[k], c[3 * i + static_cast<std::size_t>(k)]);
                }
    }
    double diag = 0.0;
    if (lo[0] <= hi[0])
        diag = std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) +
                         (hi[2] - lo[2]) * (hi[2] - lo[2]));
    const double tol = rOptions.mGeometricTolerance > 0.0 ? rOptions.mGeometricTolerance
                                                          : (diag > 0.0 ? 1e-7 * diag : 1e-12);
    result.mTolerance = tol;
    // Two uses of an edge or corner farther apart than this mean the B-rep's
    // topology does not describe its geometry: the faces using them fail.
    const double gap_fail = std::max(0.25 * h, 10.0 * tol);

    // Faces, their surfaces and their trims (one use each).
    const std::size_t nf = rBrep.mFaces.size();
    std::vector<McadFace> faces(nf);
    std::vector<McadUse> uses;
    for (std::size_t f = 0; f < nf; ++f) {
        const BrepFace& r_bf = rBrep.mFaces[f];
        McadFace& r_f = faces[f];
        r_f.mRecord.mFace = static_cast<std::int64_t>(f);
        r_f.mRecord.mId = r_bf.mId;
        const auto unsupported = [&](const std::string& rWhy) {
            r_f.mRecord.mStatus = MeshCadFaceStatus::Unsupported;
            r_f.mRecord.mReason = rWhy;
        };
        if (r_bf.mPatch < 0 || static_cast<std::size_t>(r_bf.mPatch) >= rBrep.mPatches.size()) {
            unsupported("its patch index is out of range");
            continue;
        }
        try {
            r_f.pSurface = std::make_unique<detail::BrepSurfaceEval>(
                rBrep.mPatches[static_cast<std::size_t>(r_bf.mPatch)], r_bf.mRational);
        } catch (const std::invalid_argument& r_e) {
            unsupported(mcad_why(r_e));
            continue;
        }
        const auto add_use = [&](const BrepCurve* pC, bool Forward, std::int64_t TrimIndex) {
            McadUse u;
            u.mFace = f;
            u.pCurve = pC;
            u.mForward = Forward;
            u.mTrimIndex = TrimIndex;
            uses.push_back(std::move(u));
            return uses.size() - 1;
        };
        bool any_trim = false;
        for (const BrepLoop& r_l : r_bf.mLoops)
            any_trim = any_trim || !r_l.mTrims.empty();
        if (!any_trim) {
            // An untrimmed face: its parameter rectangle, counter-clockwise.
            const auto& b = r_f.pSurface->Box();
            r_f.mSynthetic = {mcad_line(b[0], b[2], b[1], b[2]), mcad_line(b[1], b[2], b[1], b[3]),
                              mcad_line(b[1], b[3], b[0], b[3]), mcad_line(b[0], b[3], b[0], b[2])};
            std::vector<std::size_t> loop;
            loop.reserve(r_f.mSynthetic.size());
            for (const BrepCurve& r_c : r_f.mSynthetic)
                loop.push_back(add_use(&r_c, true, -1));
            for (const std::size_t u : loop)
                uses[u].mLoopSize = loop.size();
            r_f.mLoops.push_back(std::move(loop));
        } else {
            for (const BrepLoop& r_l : r_bf.mLoops) {
                std::vector<std::size_t> loop;
                for (const std::size_t k : mcad_chain(r_l))
                    loop.push_back(add_use(&r_l.mTrims[k].mCurve, r_l.mTrims[k].mDirection,
                                           r_l.mTrims[k].mTrimIndex));
                for (const std::size_t u : loop)
                    uses[u].mLoopSize = loop.size();
                if (!loop.empty())
                    r_f.mLoops.push_back(std::move(loop));
            }
        }
        // Embedded edges (a coupling or load curve): uses with no loop,
        // inserted as constrained segments once the loops are classified.
        for (const BrepTrim& r_t : r_bf.mEmbeddedEdges) {
            const std::size_t u = add_use(&r_t.mCurve, r_t.mDirection, r_t.mTrimIndex);
            uses[u].mEmbedded = true;
            r_f.mEmbedded.push_back(u);
        }
        r_f.mUsable = true;
    }
    std::vector<std::optional<detail::TrimTrace>> traces(uses.size());
    std::vector<std::string> trace_why(uses.size());
    parallel_for(
        uses.size(),
        [&](std::size_t u) {
            try {
                traces[u].emplace(faces[uses[u].mFace].pSurface.get(),
                                  detail::BrepCurveEval(*uses[u].pCurve), uses[u].mForward);
            } catch (const std::exception& r_e) {
                trace_why[u] = mcad_why(r_e);
            }
        },
        1);
    for (std::size_t u = 0; u < uses.size(); ++u) {
        McadFace& r_f = faces[uses[u].mFace];
        if (trace_why[u].empty())
            continue;
        if (uses[u].mEmbedded) {
            // An invalid embedded curve is left out; the face is meshed.
            r_f.mSkipped.emplace_back(u, trace_why[u]);
        } else if (r_f.mUsable) {
            r_f.mUsable = false;
            r_f.mRecord.mStatus = MeshCadFaceStatus::Unsupported;
            r_f.mRecord.mReason = trace_why[u];
        }
    }
    const auto live = [&](std::size_t U) {
        return faces[uses[U].mFace].mUsable && traces[U].has_value();
    };

    // Edges: the B-rep's own, then the trims none names (paired when their
    // images coincide), each with its uses in ascending order.
    std::unordered_map<std::int64_t, std::size_t> face_by_id;
    std::unordered_map<std::string, std::size_t> face_by_name;
    for (std::size_t f = 0; f < nf; ++f) {
        if (rBrep.mFaces[f].mId >= 0)
            face_by_id.emplace(rBrep.mFaces[f].mId, f);
        if (!rBrep.mFaces[f].mName.empty())
            face_by_name.emplace(rBrep.mFaces[f].mName, f);
    }
    std::map<std::pair<std::size_t, std::int64_t>, std::size_t> use_by_trim;
    for (std::size_t u = 0; u < uses.size(); ++u)
        if (uses[u].mTrimIndex >= 0)
            use_by_trim.emplace(std::make_pair(uses[u].mFace, uses[u].mTrimIndex), u);
    std::vector<McadEdge> edges;
    for (std::size_t e = 0; e < rBrep.mEdges.size(); ++e) {
        McadEdge ed;
        ed.mBrepEdge = static_cast<std::int64_t>(e);
        for (const BrepRef& r_r : rBrep.mEdges[e].mTopology) {
            std::optional<std::size_t> f;
            if (r_r.mId >= 0) {
                const auto it = face_by_id.find(r_r.mId);
                if (it != face_by_id.end())
                    f = it->second;
            } else if (!r_r.mName.empty()) {
                const auto it = face_by_name.find(r_r.mName);
                if (it != face_by_name.end())
                    f = it->second;
            }
            if (!f) {
                warn("edge " + std::to_string(e) + " refers to a face that does not exist");
                continue;
            }
            // A face already refused has no trims; its refusal says why.
            if (faces[*f].mRecord.mStatus != MeshCadFaceStatus::Ok)
                continue;
            const auto it = use_by_trim.find({*f, r_r.mTrimIndex});
            if (it == use_by_trim.end()) {
                warn("edge " + std::to_string(e) + " refers to trim " +
                     std::to_string(r_r.mTrimIndex) + " of face " + std::to_string(*f) +
                     ", which does not exist");
                continue;
            }
            McadUse& r_u = uses[it->second];
            if (!live(it->second))
                continue;
            if (r_u.mEdge >= 0) {
                warn("trim " + std::to_string(r_r.mTrimIndex) + " of face " + std::to_string(*f) +
                     " is used by two edges; the first is kept");
                continue;
            }
            r_u.mEdge = static_cast<std::int64_t>(edges.size());
            ed.mUses.push_back(it->second);
        }
        if (ed.mUses.empty())
            continue;
        std::sort(ed.mUses.begin(), ed.mUses.end());
        ed.mMaster = ed.mUses.front();
        edges.push_back(std::move(ed));
    }
    // The model's own tolerance at file level (6.5.1): Kratos CAD JSON's
    // `tolerances.model_tolerance`, kept in the B-rep's extra JSON. With
    // `mModelTolerances` it is the floor of every declared tolerance below
    // and pairs the trims no edge names.
    double model_tol = tol;
    if (extras.mModelTolerances && !rBrep.mExtra.empty()) {
        detail::JsonValue doc;
        bool parsed = true;
        try {
            doc = detail::parse_json(rBrep.mExtra, "mesh_cad_surface");
        } catch (const std::exception&) {
            parsed = false;  // not JSON: nothing declared
        }
        const detail::JsonValue* p_tols =
            parsed && doc.IsObject() ? doc.Find("tolerances") : nullptr;
        const detail::JsonValue* p_m =
            p_tols && p_tols->IsObject() ? p_tols->Find("model_tolerance") : nullptr;
        if (p_m) {
            if (p_m->IsNumber() && std::isfinite(p_m->mNumber) && p_m->mNumber >= 0.0)
                model_tol = std::max(tol, p_m->mNumber);
            else
                warn(
                    "the model's declared tolerance is not a finite, non-negative number; the "
                    "global one is used");
        }
    }
    // (edge, gap): trims paired only under the model's tolerance.
    std::vector<std::pair<std::size_t, double>> pairing_accepted;
    {
        std::vector<std::size_t> free_uses;
        for (std::size_t u = 0; u < uses.size(); ++u)
            if (live(u) && uses[u].mEdge < 0)
                free_uses.push_back(u);
        struct Probe {
            Vec3 mStart, mMid, mEnd;
            bool mDegenerate;
        };
        std::vector<Probe> probe(free_uses.size());
        for (std::size_t i = 0; i < free_uses.size(); ++i) {
            const detail::TrimTrace& r_t = *traces[free_uses[i]];
            probe[i] = {r_t.Point(r_t.Start()), r_t.Point(r_t.ParamAtLength(0.5 * r_t.Length())),
                        r_t.Point(r_t.End()), !(r_t.Length() > tol)};
        }
        std::vector<std::uint8_t> taken(free_uses.size(), 0);
        for (std::size_t i = 0; i < free_uses.size(); ++i) {
            if (taken[i])
                continue;
            taken[i] = true;
            McadEdge ed;
            ed.mUses.push_back(free_uses[i]);
            if (rOptions.mMatchUnreferencedTrims && !probe[i].mDegenerate) {
                for (std::size_t j = i + 1; j < free_uses.size(); ++j) {
                    if (taken[j] || probe[j].mDegenerate)
                        continue;
                    const Probe& a = probe[i];
                    const Probe& b = probe[j];
                    // The largest of the three distances, ends either way.
                    const double same =
                        std::max({detail::vec3_norm(detail::vec3_sub(a.mStart, b.mStart)),
                                  detail::vec3_norm(detail::vec3_sub(a.mEnd, b.mEnd)),
                                  detail::vec3_norm(detail::vec3_sub(a.mMid, b.mMid))});
                    const double flipped =
                        std::max({detail::vec3_norm(detail::vec3_sub(a.mStart, b.mEnd)),
                                  detail::vec3_norm(detail::vec3_sub(a.mEnd, b.mStart)),
                                  detail::vec3_norm(detail::vec3_sub(a.mMid, b.mMid))});
                    const double gap = std::min(same, flipped);
                    if (gap <= model_tol) {
                        taken[j] = true;
                        ed.mUses.push_back(free_uses[j]);
                        if (gap > tol)
                            pairing_accepted.emplace_back(edges.size(), gap);
                    }
                }
            }
            for (const std::size_t u : ed.mUses)
                uses[u].mEdge = static_cast<std::int64_t>(edges.size());
            ed.mMaster = ed.mUses.front();
            edges.push_back(std::move(ed));
        }
    }

    // A model's own tolerances (6.5.1): an edge's "tolerance" and its ends'
    // "end_tolerances" in its extra JSON (a STEP or IGES read writes
    // OpenCASCADE's), each taken no smaller than the global one, decide for
    // that edge and its corners where its uses start at one point and how
    // far apart they may lie. Degeneracy and sampling keep the global one:
    // a declared tolerance never makes an edge a pole.
    std::vector<double> edge_tol(edges.size(), model_tol);
    std::vector<double> corner_tol(edges.size(), model_tol);
    // (edge, where): the largest gap a declared tolerance accepted there,
    // and the tolerance that accepted it.
    std::map<std::pair<std::size_t, std::string>, std::pair<double, double>> tol_accepted;
    std::vector<double> projection_accepted(edges.size(), 0.0);
    if (extras.mModelTolerances)
        for (std::size_t e = 0; e < edges.size(); ++e) {
            const std::int64_t be = edges[e].mBrepEdge;
            if (be < 0 || rBrep.mEdges[static_cast<std::size_t>(be)].mExtra.empty())
                continue;
            const std::string& r_extra = rBrep.mEdges[static_cast<std::size_t>(be)].mExtra;
            const auto bad = [&]() {
                warn("edge " + std::to_string(be) +
                     ": its declared tolerance is not a finite, non-negative number; the "
                     "global one is used");
            };
            detail::JsonValue doc;
            try {
                doc = detail::parse_json(r_extra, "mesh_cad_surface");
            } catch (const std::exception&) {
                continue;  // not JSON: nothing declared
            }
            if (!doc.IsObject())
                continue;
            const auto number = [](const detail::JsonValue* pV, double& rOut) {
                if (!pV || !pV->IsNumber() || !std::isfinite(pV->mNumber) || pV->mNumber < 0.0)
                    return false;
                rOut = pV->mNumber;
                return true;
            };
            if (const detail::JsonValue* p_t = doc.Find("tolerance")) {
                double t = 0.0;
                if (number(p_t, t))
                    edge_tol[e] = std::max(model_tol, t);
                else
                    bad();
            }
            corner_tol[e] = edge_tol[e];
            if (const detail::JsonValue* p_ends = doc.Find("end_tolerances")) {
                if (!p_ends->IsArray()) {
                    bad();
                } else {
                    for (const detail::JsonValue& r_v : p_ends->mItems) {
                        double t = 0.0;
                        if (number(&r_v, t))
                            corner_tol[e] = std::max(corner_tol[e], t);
                        else
                            bad();
                    }
                }
            }
        }
    const auto accepted = [&](std::int64_t E, double Gap, const char* pWhere, double Declared) {
        if (E < 0)
            return;
        auto& r_g = tol_accepted[{static_cast<std::size_t>(E), pWhere}];
        r_g.first = std::max(r_g.first, Gap);
        r_g.second = std::max(r_g.second, Declared);
    };
    for (const auto& [e, gap] : pairing_accepted)
        accepted(static_cast<std::int64_t>(e), gap, "pairing", model_tol);
    // The tolerances a model declares at its vertices (6.5.1): a
    // `BrepVertex`'s `"tolerance"` in its extra JSON, at the end of each trim
    // it names nearer its local coordinates (the start without them).
    std::vector<std::pair<std::size_t, double>> vertex_tol;  // (slot, tolerance)
    if (extras.mModelTolerances)
        for (std::size_t v = 0; v < rBrep.mVertices.size(); ++v) {
            const BrepVertex& r_v = rBrep.mVertices[v];
            if (r_v.mExtra.empty())
                continue;
            detail::JsonValue doc;
            try {
                doc = detail::parse_json(r_v.mExtra, "mesh_cad_surface");
            } catch (const std::exception&) {
                continue;  // not JSON: nothing declared
            }
            const detail::JsonValue* p_t = doc.IsObject() ? doc.Find("tolerance") : nullptr;
            if (!p_t)
                continue;
            if (!p_t->IsNumber() || !std::isfinite(p_t->mNumber) || p_t->mNumber < 0.0) {
                warn("vertex " + std::to_string(v) +
                     ": its declared tolerance is not a finite, non-negative number; the global "
                     "one is used");
                continue;
            }
            for (const BrepRef& r_r : r_v.mTopology) {
                std::optional<std::size_t> f;
                if (r_r.mId >= 0) {
                    const auto it = face_by_id.find(r_r.mId);
                    if (it != face_by_id.end())
                        f = it->second;
                } else if (!r_r.mName.empty()) {
                    const auto it = face_by_name.find(r_r.mName);
                    if (it != face_by_name.end())
                        f = it->second;
                }
                if (!f)
                    continue;
                const auto it = use_by_trim.find({*f, r_r.mTrimIndex});
                if (it == use_by_trim.end() || !live(it->second))
                    continue;
                int end = 0;
                if (r_r.mLocalCoordinates.size() >= 2) {
                    const detail::TrimTrace& r_tr = *traces[it->second];
                    const Vec2 a = r_tr.Uv(r_tr.Start());
                    const Vec2 b = r_tr.Uv(r_tr.End());
                    const double u0 = r_r.mLocalCoordinates[0];
                    const double v0 = r_r.mLocalCoordinates[1];
                    const double da = (a[0] - u0) * (a[0] - u0) + (a[1] - v0) * (a[1] - v0);
                    const double db = (b[0] - u0) * (b[0] - u0) + (b[1] - v0) * (b[1] - v0);
                    end = db < da ? 1 : 0;
                }
                vertex_tol.emplace_back(2 * it->second + static_cast<std::size_t>(end),
                                        std::max(model_tol, p_t->mNumber));
            }
        }

    // Closed edges whose uses start at different points (a cap's circle
    // listed from another angle than the cylinder's rim): a use alone in its
    // loop and closed in its face's parameters can start anywhere, so it is
    // rotated onto the corner where the edge's anchor starts. The anchor is
    // the first use that cannot be rotated (its loop has other trims), or the
    // first use. Models whose uses start together are not touched.
    const auto closed_3d = [&](std::size_t U) {
        const detail::TrimTrace& r_t = *traces[U];
        return r_t.Length() > tol && detail::vec3_norm(detail::vec3_sub(
                                         r_t.Point(r_t.Start()), r_t.Point(r_t.End()))) <= tol;
    };
    const auto rotatable = [&](std::size_t U) {
        if (uses[U].mLoopSize != 1 || !closed_3d(U))
            return false;
        const detail::TrimTrace& r_t = *traces[U];
        const Vec2 a = r_t.Uv(r_t.Start());
        const Vec2 b = r_t.Uv(r_t.End());
        const auto& r_box = faces[uses[U].mFace].pSurface->Box();
        const double extent = std::hypot(r_box[1] - r_box[0], r_box[3] - r_box[2]);
        return std::hypot(a[0] - b[0], a[1] - b[1]) <= 1e-9 * extent;
    };
    for (std::size_t e = 0; e < edges.size(); ++e) {
        McadEdge& r_e = edges[e];
        if (r_e.mUses.size() < 2 || !closed_3d(r_e.mUses.front()))
            continue;
        const auto start_of = [&](std::size_t U) { return traces[U]->Point(traces[U]->Start()); };
        const double te = edge_tol[e];
        bool apart = false;
        for (const std::size_t u : r_e.mUses)
            apart = apart || detail::vec3_norm(
                                 detail::vec3_sub(start_of(u), start_of(r_e.mUses.front()))) > tol;
        if (!apart)
            continue;
        std::size_t anchor = r_e.mUses.front();
        for (const std::size_t u : r_e.mUses)
            if (!rotatable(u)) {
                anchor = u;
                break;
            }
        r_e.mMaster = anchor;
        const Vec3 p = start_of(anchor);
        for (const std::size_t u : r_e.mUses) {
            const double d = detail::vec3_norm(detail::vec3_sub(start_of(u), p));
            if (u == anchor || d <= tol)
                continue;
            if (rotatable(u)) {
                uses[u].mStartLength = detail::edge_closest_length(*traces[u], p);
                continue;
            }
            // A use that cannot be rotated starts where the anchor does
            // within the edge's declared tolerance (6.5.1): accepted, and
            // reported, where the global tolerance fails its face.
            if (d <= te) {
                accepted(static_cast<std::int64_t>(e), d, "closed_start", te);
                continue;
            }
            // Its whole face fails with this reason, rather than with the
            // corner gaps it causes along its loop.
            for (const auto& r_loop : faces[uses[u].mFace].mLoops)
                for (const std::size_t l : r_loop)
                    if (uses[l].mFail == MeshCadFaceStatus::Ok) {
                        uses[l].mFail = MeshCadFaceStatus::ProjectionFailed;
                        uses[l].mWhy =
                            "the uses of a closed edge start at different points, and "
                            "this one cannot be started elsewhere (its loop has other "
                            "trims)";
                    }
        }
    }
    // Where a use's ends are: a rotated use starts and ends where it was
    // rotated to.
    const auto end_point = [&](std::size_t U, int End) {
        const detail::TrimTrace& r_t = *traces[U];
        if (uses[U].mStartLength >= 0.0)
            return r_t.Point(r_t.ParamAtLength(uses[U].mStartLength));
        return r_t.Point(End == 0 ? r_t.Start() : r_t.End());
    };

    // Corners from the topology: a trim's end is the next trim's start; an
    // edge's ends are the same at every use; a degenerate edge is one corner.
    const auto slot = [](std::size_t U, int End) { return 2 * U + static_cast<std::size_t>(End); };
    McadUnionFind corners(2 * uses.size());
    for (const McadFace& r_f : faces) {
        if (!r_f.mUsable)
            continue;
        for (const auto& r_loop : r_f.mLoops)
            for (std::size_t k = 0; k < r_loop.size(); ++k)
                corners.Unite(slot(r_loop[k], 1), slot(r_loop[(k + 1) % r_loop.size()], 0));
    }
    for (McadEdge& r_e : edges) {
        const std::size_t m = r_e.mMaster;
        const detail::TrimTrace& r_m = *traces[m];
        const bool degenerate = !(r_m.Length() > tol);
        if (degenerate)
            corners.Unite(slot(m, 0), slot(m, 1));
        for (const std::size_t o : r_e.mUses) {
            if (o == m)
                continue;
            uses[o].mSame =
                degenerate || detail::edge_same_direction(r_m, *traces[o], uses[o].mStartLength);
            corners.Unite(slot(m, 0), slot(o, uses[o].mSame ? 0 : 1));
            corners.Unite(slot(m, 1), slot(o, uses[o].mSame ? 1 : 0));
            if (degenerate)
                corners.Unite(slot(o, 0), slot(o, 1));
        }
    }
    // An embedded edge has no loop to close it: a closed one is one corner,
    // and an end within the tolerance of a corner of its face's loops is that
    // corner (a curve from boundary to boundary).
    for (const McadFace& r_f : faces) {
        if (!r_f.mUsable)
            continue;
        for (const std::size_t u : r_f.mEmbedded) {
            if (!live(u))
                continue;
            if (closed_3d(u))
                corners.Unite(slot(u, 0), slot(u, 1));
            for (int end = 0; end < 2; ++end) {
                const Vec3 p = end_point(u, end);
                bool joined = false;
                for (const auto& r_loop : r_f.mLoops)
                    for (const std::size_t l : r_loop)
                        for (int k = 0; k < 2 && !joined; ++k)
                            if (detail::vec3_norm(detail::vec3_sub(end_point(l, k), p)) <= tol) {
                                corners.Unite(slot(u, end), slot(l, k));
                                joined = true;
                            }
            }
        }
    }
    std::vector<std::int64_t> corner_id(2 * uses.size(), -1);
    std::vector<Vec3> boundary;
    for (std::size_t s = 0; s < 2 * uses.size(); ++s) {
        if (!live(s / 2))
            continue;
        const std::size_t root = corners.Find(s);
        if (corner_id[root] < 0) {
            corner_id[root] = static_cast<std::int64_t>(boundary.size());
            boundary.push_back(end_point(s / 2, static_cast<int>(s % 2)));
        }
        corner_id[s] = corner_id[root];
    }
    // A vertex's declared tolerance holds at every slot of its corner.
    std::vector<double> corner_vertex_tol(boundary.size(), 0.0);
    for (const auto& [sl, t] : vertex_tol)
        if (corner_id[sl] >= 0) {
            double& r_t = corner_vertex_tol[static_cast<std::size_t>(corner_id[sl])];
            r_t = std::max(r_t, t);
        }
    double max_gap = 0.0;
    for (std::size_t s = 0; s < 2 * uses.size(); ++s) {
        if (!live(s / 2))
            continue;
        const double gap =
            detail::vec3_norm(detail::vec3_sub(end_point(s / 2, static_cast<int>(s % 2)),
                                               boundary[static_cast<std::size_t>(corner_id[s])]));
        max_gap = std::max(max_gap, gap);
        const std::int64_t se = uses[s / 2].mEdge;
        const double declared = std::max(se >= 0 ? corner_tol[static_cast<std::size_t>(se)] : 0.0,
                                         corner_vertex_tol[static_cast<std::size_t>(corner_id[s])]);
        const double fail_at = std::max(gap_fail, 10.0 * declared);
        if (gap > gap_fail && gap <= fail_at)
            accepted(se, gap, "corner", declared);
        if (gap > fail_at && uses[s / 2].mFail == MeshCadFaceStatus::Ok) {
            uses[s / 2].mFail = MeshCadFaceStatus::OpenLoop;
            uses[s / 2].mWhy = "a corner of its loop is " + std::to_string(gap) +
                               " from the corner the topology joins it to";
        }
    }

    // Sample each edge once on its master, then carry the samples to the
    // other uses.
    detail::EdgeSampleOptions so;
    so.mTargetSize = h;
    // The faces asked for smaller elements, and every edge, by a field of their own.
    const detail::MeshCadSizeField* p_finer = pFolds ? pFolds->pSize : nullptr;
    if (p_finer)
        so.mSize = [p_finer](const detail::EdgeVec3& rX) { return p_finer->At(rX); };
    else if (pSize)
        so.mSize = [pSize](const detail::EdgeVec3& rX) { return pSize->At(rX); };
    so.mMaxChordalDeviation = rOptions.mMaxChordalDeviation;
    so.mMinSegments = rOptions.mMinPointsPerEdge + 1;
    so.mTolerance = tol;
    so.mMaxSegments = rOptions.mMaxPoints;
    std::vector<double> edge_gap(edges.size(), 0.0);
    const auto carry = [&](std::size_t E) {
        McadEdge& r_e = edges[E];
        const std::size_t m = r_e.mMaster;
        uses[m].mParams = r_e.mSamples.mParams;
        for (const std::size_t o : r_e.mUses) {
            if (o == m)
                continue;
            const detail::EdgeProjection p =
                detail::edge_project(*traces[o], r_e.mSamples, uses[o].mSame, uses[o].mStartLength);
            uses[o].mParams = p.mParams;
            edge_gap[E] = std::max(edge_gap[E], p.mMaxGap);
            const double fail_at = std::max(gap_fail, 10.0 * edge_tol[E]);
            if (p.mMaxGap > gap_fail && p.mMaxGap <= fail_at)
                projection_accepted[E] = std::max(projection_accepted[E], p.mMaxGap);
            if (p.mMaxGap > fail_at && uses[o].mFail == MeshCadFaceStatus::Ok) {
                uses[o].mFail = MeshCadFaceStatus::ProjectionFailed;
                uses[o].mWhy = "the trims of one edge are " + std::to_string(p.mMaxGap) + " apart";
            }
        }
    };
    parallel_for(
        edges.size(),
        [&](std::size_t e) {
            McadEdge& r_e = edges[e];
            try {
                // Enough pieces that every loop through the edge has three
                // points: a closed edge alone in its loop needs three.
                detail::EdgeSampleOptions eo = so;
                // An open embedded curve needs one piece.
                for (const std::size_t u : r_e.mUses) {
                    const std::size_t loop =
                        uses[u].mEmbedded && !closed_3d(u) ? 3 : uses[u].mLoopSize;
                    eo.mMinSegments = std::max<std::int64_t>(
                        eo.mMinSegments, static_cast<std::int64_t>((3 + loop - 1) / loop));
                }
                r_e.mSamples = detail::edge_sample(*traces[r_e.mMaster], eo);
                carry(e);
            } catch (const std::length_error& r_x) {
                r_e.mFail = MeshCadFaceStatus::BudgetExceeded;
                r_e.mWhy = mcad_why(r_x);
            } catch (const std::exception& r_x) {
                r_e.mFail = MeshCadFaceStatus::Other;
                r_e.mWhy = mcad_why(r_x);
            }
        },
        1);

    // Point ids: corners, then each edge's interior samples.
    const std::size_t num_corners = boundary.size();
    const auto assign_ids = [&]() {
        boundary.resize(num_corners);
        for (McadEdge& r_e : edges) {
            r_e.mFirstInterior = static_cast<std::int64_t>(boundary.size());
            if (r_e.mFail != MeshCadFaceStatus::Ok) {
                for (const std::size_t u : r_e.mUses)
                    if (uses[u].mFail == MeshCadFaceStatus::Ok) {
                        uses[u].mFail = r_e.mFail;
                        uses[u].mWhy = r_e.mWhy;
                    }
                continue;
            }
            const auto& r_pts = r_e.mSamples.mPoints;
            if (static_cast<std::int64_t>(boundary.size() + r_pts.size()) > rOptions.mMaxPoints)
                throw std::length_error(std::string(kMcadPrefix) +
                                        "the edges alone need more than " +
                                        std::to_string(rOptions.mMaxPoints) + " points");
            for (std::size_t k = 1; k + 1 < r_pts.size(); ++k)
                boundary.push_back(r_pts[k]);
            const std::size_t n = r_pts.size();
            for (const std::size_t u : r_e.mUses) {
                McadUse& r_u = uses[u];
                r_u.mIds.assign(n, 0);
                r_u.mIds.front() = corner_id[slot(u, 0)];
                r_u.mIds.back() = corner_id[slot(u, 1)];
                for (std::size_t k = 1; k + 1 < n; ++k) {
                    const std::size_t j = r_u.mSame ? k : n - 1 - k;
                    r_u.mIds[k] = r_e.mFirstInterior + static_cast<std::int64_t>(j - 1);
                }
            }
        }
    };
    assign_ids();

    // Virtual edges (6.5.2): a corner where exactly two edges meet, used by
    // the same faces, turning by under 30 degrees, at least one of them
    // shorter than h / 2, is suppressed: no face's loop and no line cell
    // goes through it, so a sliver of an edge forces no tiny triangle. The
    // chord across it stays within a tenth of its length of the corner and
    // within 1.5 h; a corner next to one already suppressed across a single
    // piece is kept, so no chord skips more than one corner. The model is not
    // changed; the chains are reported.
    std::vector<char> suppressed;
    if (VirtualEdges) {
        suppressed.assign(num_corners, 0);
        struct Touch {
            std::size_t mEdge;
            std::size_t mFace;
        };
        std::vector<std::vector<Touch>> touching(num_corners);
        for (std::size_t u = 0; u < uses.size(); ++u) {
            if (!live(u) || uses[u].mEmbedded || uses[u].mEdge < 0)
                continue;
            for (int end = 0; end < 2; ++end)
                touching[static_cast<std::size_t>(corner_id[slot(u, end)])].push_back(
                    {static_cast<std::size_t>(uses[u].mEdge), uses[u].mFace});
        }
        // The sample next to corner C along edge E, and E's other corner.
        const auto beside = [&](std::size_t E, std::int64_t C, Vec3& rNext, std::int64_t& rOther,
                                bool& rOnePiece) {
            const McadEdge& r_e = edges[E];
            const auto& r_pts = r_e.mSamples.mPoints;
            const std::size_t m = r_e.mMaster;
            const bool at_start = corner_id[slot(m, 0)] == C;
            rNext = at_start ? r_pts[1] : r_pts[r_pts.size() - 2];
            rOther = corner_id[slot(m, at_start ? 1 : 0)];
            rOnePiece = r_pts.size() == 2;
        };
        for (std::size_t c = 0; c < num_corners; ++c) {
            const auto& r_t = touching[c];
            std::vector<std::size_t> touched;
            for (const Touch& r_x : r_t)
                touched.push_back(r_x.mEdge);
            std::sort(touched.begin(), touched.end());
            touched.erase(std::unique(touched.begin(), touched.end()), touched.end());
            if (touched.size() != 2)
                continue;
            const std::size_t e1 = touched[0], e2 = touched[1];
            const auto usable = [&](std::size_t E) {
                const McadEdge& r_e = edges[E];
                return r_e.mFail == MeshCadFaceStatus::Ok && !r_e.mSamples.mDegenerate &&
                       r_e.mSamples.mPoints.size() >= 2 &&
                       corner_id[slot(r_e.mMaster, 0)] != corner_id[slot(r_e.mMaster, 1)];
            };
            if (!usable(e1) || !usable(e2))
                continue;
            // The same faces, each using each edge once.
            std::vector<std::size_t> f1, f2;
            for (const std::size_t u : edges[e1].mUses)
                f1.push_back(uses[u].mFace);
            for (const std::size_t u : edges[e2].mUses)
                f2.push_back(uses[u].mFace);
            std::sort(f1.begin(), f1.end());
            std::sort(f2.begin(), f2.end());
            if (f1 != f2 || std::adjacent_find(f1.begin(), f1.end()) != f1.end())
                continue;
            if (!(std::min(edges[e1].mSamples.mLength, edges[e2].mSamples.mLength) < 0.5 * h))
                continue;
            Vec3 p{}, q{};
            std::int64_t o1 = -1, o2 = -1;
            bool one1 = false, one2 = false;
            beside(e1, static_cast<std::int64_t>(c), p, o1, one1);
            beside(e2, static_cast<std::int64_t>(c), q, o2, one2);
            if ((one1 && o1 >= 0 && suppressed[static_cast<std::size_t>(o1)]) ||
                (one2 && o2 >= 0 && suppressed[static_cast<std::size_t>(o2)]))
                continue;
            const Vec3& x = boundary[c];
            const double la = detail::vec3_norm(detail::vec3_sub(p, x)),
                         lb = detail::vec3_norm(detail::vec3_sub(x, q)),
                         chord = detail::vec3_norm(detail::vec3_sub(p, q));
            const double cos_turn =
                detail::MathUtils::Dot(detail::vec3_sub(x, p), detail::vec3_sub(q, x)) / (la * lb);
            if (!(la > 0.0 && lb > 0.0) || !(cos_turn > std::cos(30.0 * kMcadPi / 180.0)))
                continue;
            const Vec3 mid{0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1]), 0.5 * (p[2] + q[2])};
            const double local = pSize ? pSize->At(mid) : h;
            // The corner's distance from the chord p-q.
            const double off = detail::MathUtils::Norm(detail::MathUtils::Cross(
                                   detail::vec3_sub(q, p), detail::vec3_sub(x, p))) /
                               chord;
            if (!(chord <= 1.5 * local) || !(off <= 0.1 * chord))
                continue;
            suppressed[c] = 1;
        }
        bool any = false;
        for (const char r_c : suppressed)
            any = any || r_c;
        if (any) {
            for (McadFace& r_f : faces)
                r_f.pSuppressed = &suppressed;
            // The chains: edges joined through suppressed corners, walked
            // from an end, in edge-index order of their first edge.
            if (pChains) {
                std::map<std::size_t, std::vector<std::size_t>> link;
                for (std::size_t c = 0; c < num_corners; ++c) {
                    if (!suppressed[c])
                        continue;
                    std::vector<std::size_t> touched;
                    for (const Touch& r_x : touching[c])
                        touched.push_back(r_x.mEdge);
                    std::sort(touched.begin(), touched.end());
                    touched.erase(std::unique(touched.begin(), touched.end()), touched.end());
                    link[touched[0]].push_back(touched[1]);
                    link[touched[1]].push_back(touched[0]);
                }
                std::set<std::size_t> done;
                for (const auto& [e, r_n] : link) {
                    if (done.count(e) || r_n.size() != 1)
                        continue;
                    std::vector<std::int64_t> chain;
                    std::size_t at = e, from = edges.size();
                    while (true) {
                        done.insert(at);
                        chain.push_back(edges[at].mBrepEdge);
                        std::size_t next = edges.size();
                        for (const std::size_t n : link[at])
                            if (n != from && !done.count(n))
                                next = n;
                        if (next == edges.size())
                            break;
                        from = at;
                        at = next;
                    }
                    pChains->push_back(std::move(chain));
                }
            }
        }
    }

    // Boundaries that cross at this size: the sampled loops of a face
    // can cross in its parameters where the exact curves do not (two close
    // loops, a thin slot). Every crossing found exactly is separated by
    // halving, by arc length, the master pieces of the edges involved, in
    // every face that uses them, until no face has one. The requests of all
    // faces are merged in (edge, piece) order, so the result does not depend
    // on the thread count. A crossing whose pieces are already within the
    // tolerance is where the curves themselves meet: that face stays
    // self_intersecting, as does one still crossing after the last round.
    const auto fail_face = [&](std::size_t F, MeshCadFaceStatus S, const std::string& rWhy) {
        for (const auto& r_loop : faces[F].mLoops)
            for (const std::size_t u : r_loop)
                if (uses[u].mFail == MeshCadFaceStatus::Ok) {
                    uses[u].mFail = S;
                    uses[u].mWhy = rWhy;
                }
    };
    const auto separate = [&](std::vector<char> check) {
        constexpr int max_rounds = 64;
        for (int round = 0;; ++round) {
            std::vector<McadCrossings> found(nf);
            const std::vector<std::size_t> order = mcad_face_order(nf);
            parallel_for(
                nf,
                [&](std::size_t i) {
                    const std::size_t f = order[i];
                    if (check[f] && faces[f].mUsable)
                        found[f] = mcad_face_crossings(faces[f], uses, traces, edges, tol);
                },
                1);
            std::map<std::size_t, std::vector<std::size_t>> split;
            std::vector<std::size_t> asking;
            std::fill(check.begin(), check.end(), 0);
            for (std::size_t f = 0; f < nf; ++f) {
                const McadCrossings& r_c = found[f];
                if (r_c.mStuck) {
                    fail_face(f, MeshCadFaceStatus::SelfIntersecting,
                              "its boundary meets itself in the face's parameters where the "
                              "curves themselves meet (no split separates them)");
                    continue;
                }
                if (!r_c.mDrop.empty()) {
                    // Left out, then the face is searched again without it.
                    for (const std::size_t u : r_c.mDrop)
                        if (uses[u].mFail == MeshCadFaceStatus::Ok) {
                            uses[u].mFail = MeshCadFaceStatus::SelfIntersecting;
                            uses[u].mWhy =
                                "it crosses or touches the face's boundary or "
                                "another embedded edge at this size";
                        }
                    check[f] = 1;
                    continue;
                }
                if (r_c.mAsks.empty())
                    continue;
                asking.push_back(f);
                for (const auto& r_a : r_c.mAsks)
                    split[r_a[0]].push_back(r_a[1]);
            }
            if (split.empty()) {
                if (std::find(check.begin(), check.end(), 1) == check.end())
                    break;
                continue;
            }
            std::size_t added = 0;
            for (auto& [e, r_pieces] : split) {
                std::sort(r_pieces.begin(), r_pieces.end());
                r_pieces.erase(std::unique(r_pieces.begin(), r_pieces.end()), r_pieces.end());
                added += r_pieces.size();
            }
            if (round >= max_rounds ||
                static_cast<std::int64_t>(boundary.size() + added) > rOptions.mMaxPoints) {
                for (const std::size_t f : asking)
                    if (round >= max_rounds)
                        fail_face(f, MeshCadFaceStatus::SelfIntersecting,
                                  "its boundary still crosses itself in the face's parameters "
                                  "after " +
                                      std::to_string(max_rounds) + " rounds of splits");
                    else
                        fail_face(f, MeshCadFaceStatus::BudgetExceeded,
                                  "separating its crossing boundary would exceed max_points");
                break;
            }
            for (const auto& [e, r_pieces] : split) {
                McadEdge& r_e = edges[e];
                detail::edge_refine(*traces[r_e.mMaster], r_e.mSamples, r_pieces);
                carry(e);
                for (const std::size_t u : r_e.mUses)
                    check[uses[u].mFace] = 1;
            }
            assign_ids();
        }
    };
    separate(std::vector<char>(nf, 1));
    for (const double g : edge_gap)
        max_gap = std::max(max_gap, g);
    result.mMaxEdgeGap = max_gap;
    if (max_gap > 0.01 * h)
        warn("the trims of some edges or corners disagree by up to " + std::to_string(max_gap) +
             " (the mesh shares their points regardless)");

    // Faces, each in its own parameters.
    McadQuality quality;
    quality.mMinAngleDeg = rOptions.mMinAngleDeg;
    quality.mSmoothIterations = rOptions.mSmoothIterations;
    quality.mSmoothMethod = rOptions.mSmoothMethod;
    quality.pSize = pSize;
    quality.pMetric = pMetric;
    quality.mCollectSizes = pSamples != nullptr;
    // Corner lopping (6.2.3): each corner's ball, the smallest radius any
    // face's meshing or any split left, by the corner's position (its id
    // stays, but the position names it whatever is renumbered).
    std::map<Vec3, double> lop_radius;
    quality.mLopCorners = extras.mLopCorners;
    quality.mUntangle = extras.mUntangle && rOptions.mOrder > 1;
    quality.pLopRadius = &lop_radius;
    // A pole is the corner of a degenerate edge; corner ids come first, so
    // they do not move when edges are split.
    quality.mNumFaces = static_cast<std::int64_t>(
        std::count_if(faces.begin(), faces.end(), [](const McadFace& rF) { return rF.mUsable; }));
    quality.mPole.assign(num_corners, 0);
    for (const McadEdge& r_e : edges)
        if (r_e.mFail == MeshCadFaceStatus::Ok && r_e.mSamples.mDegenerate)
            for (const std::size_t u : r_e.mUses)
                if (!uses[u].mIds.empty() && uses[u].mIds.front() >= 0 &&
                    static_cast<std::size_t>(uses[u].mIds.front()) < num_corners)
                    quality.mPole[static_cast<std::size_t>(uses[u].mIds.front())] = 1;
    // A face's state before each meshing.
    const auto reset_face = [&](std::size_t F) {
        McadFace& r_g = faces[F];
        r_g.mSmoothingDeferred = false;
        r_g.mRecord = MeshCadFaceRecord{};
        r_g.mRecord.mFace = static_cast<std::int64_t>(F);
        r_g.mRecord.mId = rBrep.mFaces[F].mId;
        r_g.mInterior.clear();
        r_g.mTriangles.clear();
        r_g.mAsks.clear();
        r_g.mLopAsks.clear();
        r_g.mLopped.clear();
        r_g.mCurvedEdges.clear();
        r_g.mCurvedCentre.clear();
        r_g.mCurvedNormal.clear();
        r_g.mHighOrder.clear();
        r_g.mHighOrderUv.clear();
        r_g.mCurvedCornerUv.clear();
        r_g.mTriOwner.clear();
        r_g.mSizeSamples.clear();
        r_g.mHistogram.fill(0);
        r_g.mNumStretched = 0;
        r_g.mRefineBudgetReached = false;
        // What meshing adds to the skipped embedded edges is added
        // again by the next meshing.
        if (r_g.mSkippedBefore == std::string::npos)
            r_g.mSkippedBefore = r_g.mSkipped.size();
        r_g.mSkipped.resize(r_g.mSkippedBefore);
    };
    // Every usable face, or with `Again` those whose last meshing left its
    // smoothing for the next one, meshed once more from where that one
    // started (the same boundary and refinement budget give the same mesh).
    const auto mesh_faces = [&](bool Defer, bool Again, const std::vector<char>* pOnly = nullptr) {
        const std::vector<std::size_t> order = mcad_face_order(nf);
        McadQuality q = quality;
        q.mDeferSmoothing =
            Defer && (q.mMinAngleDeg > 0.0 || q.pSize || q.pMetric) && q.mSmoothIterations > 0;
        McadQuality q_finer;
        if (p_finer) {
            q_finer = q;
            q_finer.pSize = p_finer;
            q_finer.mDeferSmoothing = Defer && q.mSmoothIterations > 0;
        }
        parallel_for(
            nf,
            [&](std::size_t i) {
                const std::size_t f = order[i];
                McadFace& r_f = faces[f];
                // A merged sliver is meshed by its host's task (6.5.2).
                if (!r_f.mUsable || r_f.mMergedInto >= 0 || (Again && !r_f.mSmoothingDeferred) ||
                    (pOnly && !(*pOnly)[f]))
                    return;
                if (Again)
                    r_f.mRefinedSoFar = r_f.mRefinedBefore;
                r_f.mRefinedBefore = r_f.mRefinedSoFar;
                const auto reset = [&]() { reset_face(f); };
                // A flattening's coarse mesh is the uniform lattice, even in a
                // sized run: it only carries the surface's map, while a lattice
                // at the local size would let the conformal solve, whose
                // iterations grow with the mesh, outweigh the meshing it serves
                // (found by the fuzz target on a roof sized to a quarter of h).
                const auto coarse_quality = [](const McadQuality& rQq) {
                    McadQuality c = rQq;
                    c.pSize = nullptr;
                    c.pMetric = nullptr;
                    return c;
                };
                // The discrete reparametrisation (6.4.4): the face's unrefined
                // lattice is its coarse mesh, measured on its first meshing;
                // a face over the threshold is meshed in the flattening of
                // that mesh, rebuilt each meshing since splits move its
                // boundary, and in its parameters when it cannot be.
                // Virtual faces (6.5.2): a host and its sliver meshed as one,
                // in the flattening of their glued coarse meshes, the merged
                // loop leaving out the edges they share. False (the merge
                // undone, both faces meshed on their own) when they cannot be.
                const auto mesh_merged = [&](const McadQuality& rQq) {
                    std::string why;
                    detail::McadCoarseMesh glued;
                    mcad_mesh_face(r_f, rBrep.mFaces[f], uses, traces, boundary, rOptions,
                                   coarse_quality(rQq), &glued);
                    reset();
                    if (!glued.mFilled)
                        why = "the host has no unrefined triangulation to flatten";
                    else if (!glued.mWhy.empty())
                        why = glued.mWhy;
                    std::vector<const detail::BrepSurfaceEval*> surfaces{r_f.pSurface.get()};
                    // Each sliver glued on in the order it joined, along the
                    // edges it shares with the faces glued before it.
                    for (std::size_t inner_i = 0;
                         inner_i < r_f.mMergedSlivers.size() && why.empty(); ++inner_i) {
                        const std::size_t s = r_f.mMergedSlivers[inner_i];
                        McadFace& r_sl = faces[s];
                        detail::McadCoarseMesh cs;
                        mcad_mesh_face(r_sl, rBrep.mFaces[s], uses, traces, boundary, rOptions,
                                       coarse_quality(rQq), &cs);
                        reset_face(s);
                        if (!cs.mFilled) {
                            why = "a sliver has no unrefined triangulation to flatten";
                            break;
                        }
                        std::set<std::int64_t> shared;
                        for (const std::size_t e : r_f.mSharedEdges[inner_i])
                            for (const std::size_t u : edges[e].mUses)
                                shared.insert(uses[u].mIds.begin(), uses[u].mIds.end());
                        glued = mcad_glue(glued, cs, shared, why);
                        surfaces.push_back(r_sl.pSurface.get());
                    }
                    detail::McadDisc disc;
                    if (why.empty())
                        why = detail::mcad_build_disc(glued, surfaces, disc);
                    if (why.empty()) {
                        std::swap(r_f.mLoops, r_f.mMergedLoops);
                        std::swap(r_f.mLoopReversed, r_f.mMergedReversed);
                        mcad_mesh_face(r_f, rBrep.mFaces[f], uses, traces, boundary, rOptions, rQq,
                                       nullptr, &disc);
                        std::swap(r_f.mLoops, r_f.mMergedLoops);
                        std::swap(r_f.mLoopReversed, r_f.mMergedReversed);
                        const MeshCadFaceStatus st = r_f.mRecord.mStatus;
                        if (st == MeshCadFaceStatus::Ok || r_f.mFolded ||
                            st == MeshCadFaceStatus::BudgetExceeded)
                            return true;
                        why = "meshing their flattening failed: " + r_f.mRecord.mReason;
                        reset();
                    }
                    // The whole group undone: every sliver meshed on its own.
                    const std::vector<std::size_t> slivers = std::move(r_f.mMergedSlivers);
                    r_f.mMergedSlivers.clear();
                    r_f.mSharedEdges.clear();
                    r_f.mMergeWhy = why;
                    for (const std::size_t s : slivers) {
                        faces[s].mMergedInto = -1;
                        reset_face(s);
                        mcad_mesh_face(faces[s], rBrep.mFaces[s], uses, traces, boundary, rOptions,
                                       rQq);
                    }
                    return false;
                };
                const auto mesh_one = [&](const McadQuality& rQq) {
                    if (!r_f.mMergedSlivers.empty() && mesh_merged(rQq))
                        return;
                    const double threshold = rOptions.mReparamConditionNumber;
                    using Route = McadFace::Route;
                    if (!(threshold > 0.0) || r_f.mRoute == Route::Below ||
                        r_f.mRoute == Route::Declined) {
                        mcad_mesh_face(r_f, rBrep.mFaces[f], uses, traces, boundary, rOptions, rQq);
                        return;
                    }
                    detail::McadCoarseMesh coarse;
                    mcad_mesh_face(r_f, rBrep.mFaces[f], uses, traces, boundary, rOptions,
                                   coarse_quality(rQq), &coarse);
                    reset();
                    const auto decline = [&](const std::string& rWhy) {
                        r_f.mRoute = Route::Declined;
                        r_f.mRouteWhy = rWhy;
                        mcad_mesh_face(r_f, rBrep.mFaces[f], uses, traces, boundary, rOptions, rQq);
                    };
                    if (!coarse.mFilled) {
                        // It fails, or has no lattice to flatten, either way.
                        if (r_f.mRoute == Route::Unmeasured)
                            r_f.mRoute = Route::Below;
                        mcad_mesh_face(r_f, rBrep.mFaces[f], uses, traces, boundary, rOptions, rQq);
                        return;
                    }
                    const std::vector<const detail::BrepSurfaceEval*> surfaces{r_f.pSurface.get()};
                    if (r_f.mRoute == Route::Unmeasured) {
                        r_f.mRouteCond = detail::mcad_coarse_condition(
                            coarse, surfaces, coarse.mL11, coarse.mL12, coarse.mL22);
                        if (!(r_f.mRouteCond > threshold)) {
                            r_f.mRoute = Route::Below;
                            mcad_mesh_face(r_f, rBrep.mFaces[f], uses, traces, boundary, rOptions,
                                           rQq);
                            return;
                        }
                        r_f.mRoute = Route::Taken;
                    }
                    if (!coarse.mWhy.empty())
                        return decline(coarse.mWhy);
                    detail::McadDisc disc;
                    const std::string why = detail::mcad_build_disc(coarse, surfaces, disc);
                    if (!why.empty())
                        return decline(why);
                    const double cond_disc = detail::mcad_disc_condition(disc);
                    if (r_f.mRouteMethod == 0) {
                        // The first flattening is judged against the face's
                        // own parameters; later ones only follow its
                        // boundary splits.
                        r_f.mRouteCondDisc = cond_disc;
                        if (!(cond_disc < r_f.mRouteCond))
                            return decline("its flattening is no better than its parameters");
                    }
                    r_f.mRouteMethod = disc.mMethod;
                    mcad_mesh_face(r_f, rBrep.mFaces[f], uses, traces, boundary, rOptions, rQq,
                                   nullptr, &disc);
                    const MeshCadFaceStatus st = r_f.mRecord.mStatus;
                    const bool structural = st != MeshCadFaceStatus::Ok && !r_f.mFolded &&
                                            st != MeshCadFaceStatus::BudgetExceeded;
                    if (structural) {
                        const std::string what = r_f.mRecord.mReason;
                        reset();
                        decline("meshing its flattening failed: " + what);
                    }
                };
                const McadQuality& r_q = p_finer && pFolds->mFiner[f] ? q_finer : q;
                const auto once = [&]() {
                    reset();
                    try {
                        if (r_f.mUnrefined) {
                            McadQuality unrefined = quality;
                            unrefined.pSize = r_q.pSize;
                            unrefined.mMinAngleDeg = 0.0;
                            unrefined.mNoSizeRefine = true;
                            mesh_one(unrefined);
                        } else {
                            mesh_one(r_q);
                        }
                    } catch (const std::exception& r_x) {
                        r_f.mRecord.mStatus = MeshCadFaceStatus::Other;
                        r_f.mRecord.mReason = mcad_why(r_x);
                        r_f.mTriangles.clear();
                        r_f.mInterior.clear();
                        r_f.mAsks.clear();
                        r_f.mLopAsks.clear();
                        r_f.mLopped.clear();
                        r_f.mCurvedEdges.clear();
                        r_f.mCurvedCentre.clear();
                        r_f.mCurvedNormal.clear();
                        r_f.mHighOrder.clear();
                        r_f.mHighOrderUv.clear();
                        r_f.mCurvedCornerUv.clear();
                    }
                };
                once();
                r_f.mFoldStreak = r_f.mFolded ? r_f.mFoldStreak + 1 : 0;
                // Every triangle collapsed: once more with an interior grid
                // (6.5.7), kept for every later meshing of the face.
                // Untangling (6.6.3): a curved element with two sides along
                // one edge folds at their corner whatever its nodes do, so
                // the face takes the interior grid too, which gives every
                // element a corner inside it.
                if ((r_f.mCollapsed || (quality.mUntangle && r_f.mStraightCorner)) &&
                    !r_f.mForceInterior) {
                    r_f.mForceInterior = true;
                    r_f.mRefinedSoFar = r_f.mRefinedBefore;
                    once();
                }
            },
            1);
        // The balls the faces left, after them all (the smallest, so the
        // order does not matter), for the next meshing.
        for (const McadFace& r_f : faces)
            for (const auto& [x, r_c] : r_f.mLopped) {
                auto [it, fresh] = lop_radius.emplace(x, r_c.mLopRadius);
                if (!fresh)
                    it->second = std::min(it->second, r_c.mLopRadius);
            }
    };
    mesh_faces(true, false);

    // Virtual faces (6.5.2): a face narrower than h (twice its area over its
    // perimeter, on its first meshing), which then has no interior point and
    // forces triangles as thin as itself, is meshed with the neighbour it
    // shares the most edge length with, along manifold edges only, when the
    // two meet tangentially there (their normals within 30 degrees at every
    // shared sample, the virtual edges' turn) and the shared edges are one
    // run of each loop. Their glued coarse meshes are flattened as one
    // (6.4.4), so the host's triangulation spans both; each triangle keeps
    // the face its centroid lies in. The model is not changed (Sheffer et
    // al. 2000 build the same virtual topology).
    std::vector<MeshCadMergedFace> merged_found;
    if (extras.mVirtualFaces) {
        const auto point_of = [&](const McadFace& rF, std::int64_t Id) -> const Vec3& {
            return Id >= 0 ? boundary[static_cast<std::size_t>(Id)]
                           : rF.mInterior[static_cast<std::size_t>(-Id - 1)];
        };
        std::vector<double> width(nf, std::numeric_limits<double>::infinity());
        std::vector<char> sliver(nf, 0);
        for (std::size_t f = 0; f < nf; ++f) {
            const McadFace& r_f = faces[f];
            if (!r_f.mUsable || r_f.mRecord.mStatus != MeshCadFaceStatus::Ok ||
                r_f.mTriangles.empty())
                continue;
            double area = 0.0;
            Vec3 centre{0.0, 0.0, 0.0};
            for (const auto& r_t : r_f.mTriangles) {
                const Vec3& a = point_of(r_f, r_t[0]);
                const Vec3& b = point_of(r_f, r_t[1]);
                const Vec3& c = point_of(r_f, r_t[2]);
                const Vec3 e1{b[0] - a[0], b[1] - a[1], b[2] - a[2]};
                const Vec3 e2{c[0] - a[0], c[1] - a[1], c[2] - a[2]};
                const Vec3 n = detail::vec3_cross(e1, e2);
                area += 0.5 * std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
                for (std::size_t k = 0; k < 3; ++k)
                    centre[k] += (a[k] + b[k] + c[k]) / (3.0 * double(r_f.mTriangles.size()));
            }
            double perimeter = 0.0;
            for (const auto& r_loop : r_f.mLoops)
                for (const std::size_t u : r_loop)
                    for (std::size_t k = 0; k + 1 < uses[u].mIds.size(); ++k)
                        perimeter += detail::vec3_norm(detail::vec3_sub(
                            boundary[static_cast<std::size_t>(uses[u].mIds[k])],
                            boundary[static_cast<std::size_t>(uses[u].mIds[k + 1])]));
            if (!(perimeter > 0.0))
                continue;
            width[f] = 2.0 * area / perimeter;
            const double hf = pSize ? pSize->At(centre) : h;
            sliver[f] = width[f] < hf ? 1 : 0;
        }
        // The outward normal of face F at the parameters of use U's sample K.
        const auto normal_at = [&](std::size_t F, std::size_t U, std::size_t K) {
            const Vec2 uv = traces[U]->Uv(uses[U].mParams[K]);
            Vec3 x{}, su{}, sv{};
            faces[F].pSurface->Eval(uv[0], uv[1], x.data(), su.data(), sv.data());
            Vec3 n = detail::vec3_cross(su, sv);
            if (rBrep.mFaces[F].mSwappedNormal)
                n = {-n[0], -n[1], -n[2]};
            return n;
        };
        std::vector<char> hosting(nf, 0);
        // A group (a host and the slivers that joined it) is capped, so a
        // flattening never spans more of the model than a fillet's strips.
        constexpr std::size_t max_group = 8;
        // The group a face is in: its host, or -1.
        const auto group_of = [&](std::size_t G) -> std::int64_t {
            if (hosting[G])
                return static_cast<std::int64_t>(G);
            return faces[G].mMergedInto;
        };
        // Whether use U's edge is a manifold edge whose other use lies in a
        // face `rIn` accepts.
        const auto shares = [&](std::size_t U, const auto& rIn) {
            const std::int64_t e = uses[U].mEdge;
            if (e < 0 || uses[U].mEmbedded)
                return false;
            const McadEdge& r_e = edges[static_cast<std::size_t>(e)];
            if (r_e.mUses.size() != 2 || r_e.mFail != MeshCadFaceStatus::Ok ||
                r_e.mSamples.mDegenerate)
                return false;
            const std::size_t o = r_e.mUses[0] == U ? r_e.mUses[1] : r_e.mUses[0];
            return rIn(uses[o].mFace);
        };
        // The first position of a cyclic run of the uses `rIn` accepts in
        // `rLoop`, and its length; false when they are not one run (or are
        // the whole loop).
        const auto run_of = [&](const std::vector<std::size_t>& rLoop, const auto& rIn,
                                std::size_t& rFirst, std::size_t& rLen) {
            const std::size_t n = rLoop.size();
            std::size_t count = 0, starts = 0;
            for (std::size_t i = 0; i < n; ++i) {
                const bool in = shares(rLoop[i], rIn);
                count += in ? 1 : 0;
                if (in && !shares(rLoop[(i + n - 1) % n], rIn)) {
                    ++starts;
                    rFirst = i;
                }
            }
            rLen = count;
            return starts == 1 && count > 0 && count < n;
        };
        // The widest face of a chain no face but a sliver borders, which
        // hosts the rest (below).
        std::vector<char> seed(nf, 0);
        // One sliver's record, and the slivers declined so far with it; a
        // sliver declined in one round is tried again in the next.
        std::vector<std::int64_t> record_of(nf, -1);
        const auto attempt = [&](std::size_t s, bool First) {
            MeshCadMergedFace rec;
            rec.mSliver = static_cast<std::int64_t>(s);
            rec.mWidth = width[s];
            const McadFace& r_s = faces[s];
            const auto keep = [&]() {
                if (record_of[s] < 0) {
                    record_of[s] = static_cast<std::int64_t>(merged_found.size());
                    merged_found.push_back(rec);
                } else {
                    merged_found[static_cast<std::size_t>(record_of[s])] = rec;
                }
            };
            const auto decline = [&](const std::string& rWhy) {
                if (!First)
                    return;  // the first round's reason stands
                rec.mReason = rWhy;
                keep();
            };
            if (r_s.mLoops.size() != 1 || !r_s.mEmbedded.empty()) {
                decline("it has holes or embedded edges");
                return false;
            }
            // The neighbours across the most edge length: on the first
            // round faces that are neither slivers nor hosts, then the
            // groups formed so far (by their host).
            std::map<std::size_t, double> along;
            for (const std::size_t u : r_s.mLoops[0]) {
                const std::int64_t e = uses[u].mEdge;
                if (e < 0)
                    continue;
                const McadEdge& r_e = edges[static_cast<std::size_t>(e)];
                if (r_e.mUses.size() != 2 || r_e.mFail != MeshCadFaceStatus::Ok ||
                    r_e.mSamples.mDegenerate)
                    continue;
                const std::size_t o = r_e.mUses[0] == u ? r_e.mUses[1] : r_e.mUses[0];
                const std::size_t g = uses[o].mFace;
                if (g == s || uses[o].mEmbedded)
                    continue;
                if (First) {
                    along[g] += r_e.mSamples.mLength;
                } else {
                    const std::int64_t root = group_of(g);
                    if (root >= 0)
                        along[static_cast<std::size_t>(root)] += r_e.mSamples.mLength;
                }
            }
            // The neighbours by the edge length they share, most first (ties
            // to the lower index), each tried until one meets the sliver
            // tangentially along one run of both loops.
            std::vector<std::pair<double, std::size_t>> order;
            for (const auto& [g, len] : along) {
                if (!faces[g].mUsable || faces[g].mRecord.mStatus != MeshCadFaceStatus::Ok)
                    continue;
                if (First ? ((!sliver[g] || seed[g]) && !hosting[g])
                          : faces[g].mMergedSlivers.size() + 1 < max_group)
                    order.emplace_back(-len, g);
            }
            std::sort(order.begin(), order.end());
            if (order.empty()) {
                decline("no neighbour that is not itself a sliver or a host");
                return false;
            }
            // Merge into the group hosted by `G` (G alone when it hosts none)
            // when it can be; otherwise why not.
            const auto try_host = [&](std::size_t G) -> std::string {
                McadFace& r_h = faces[G];
                const bool grouped = !r_h.mMergedSlivers.empty();
                const auto in_group = [&](std::size_t F) {
                    return F == G || (faces[F].mMergedInto == static_cast<std::int64_t>(G));
                };
                const auto is_s = [&](std::size_t F) { return F == s; };
                std::size_t ps = 0, ns = 0;
                if (!run_of(r_s.mLoops[0], in_group, ps, ns))
                    return "the edges it shares with its neighbour are not one run of its loop";
                const auto& r_loops = grouped ? r_h.mMergedLoops : r_h.mLoops;
                std::size_t lh = r_loops.size(), ph = 0, nh = 0;
                for (std::size_t l = 0; l < r_loops.size(); ++l) {
                    std::size_t first = 0, len = 0;
                    if (run_of(r_loops[l], is_s, first, len)) {
                        lh = l;
                        ph = first;
                        nh = len;
                    }
                }
                if (lh == r_loops.size() || nh != ns)
                    return "the edges it shares are not one run of its neighbour's loop";
                const auto reversed = [&](std::size_t L, std::size_t I) {
                    return grouped && r_h.mMergedReversed[L][I] != 0;
                };
                // Tangency at every shared sample.
                std::vector<std::size_t> shared;
                for (std::size_t i = 0; i < ns; ++i) {
                    const std::size_t u = r_s.mLoops[0][(ps + i) % r_s.mLoops[0].size()];
                    const McadEdge& r_e = edges[static_cast<std::size_t>(uses[u].mEdge)];
                    shared.push_back(static_cast<std::size_t>(uses[u].mEdge));
                    const std::size_t o = r_e.mUses[0] == u ? r_e.mUses[1] : r_e.mUses[0];
                    const std::size_t n = uses[u].mIds.size();
                    for (std::size_t k = 0; k < n; ++k) {
                        const std::size_t ko = uses[o].mIds[k] == uses[u].mIds[k] ? k : n - 1 - k;
                        const Vec3 a = normal_at(s, u, k);
                        const Vec3 b = normal_at(uses[o].mFace, o, ko);
                        const double la = std::sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);
                        const double lb = std::sqrt(b[0] * b[0] + b[1] * b[1] + b[2] * b[2]);
                        if (!(la > 0.0) || !(lb > 0.0))
                            continue;
                        if (!((a[0] * b[0] + a[1] * b[1] + a[2] * b[2]) / (la * lb) >
                              std::cos(30.0 * kMcadPi / 180.0)))
                            return "it does not meet its neighbour tangentially (the normals "
                                   "turn 30 degrees or more)";
                    }
                }
                // The merged loop: the host's (or group's) from after the
                // run round to its start (corner B to corner A), then the
                // sliver's other uses from A to B, forwards or backwards.
                const auto& r_hl = r_loops[lh];
                const std::size_t ua = r_hl[ph];
                const std::int64_t corner_a =
                    reversed(lh, ph) ? uses[ua].mIds.back() : uses[ua].mIds.front();
                std::vector<std::size_t> loop;
                std::vector<char> back;
                for (std::size_t i = nh; i < r_hl.size(); ++i) {
                    const std::size_t k = (ph + i) % r_hl.size();
                    loop.push_back(r_hl[k]);
                    back.push_back(reversed(lh, k) ? 1 : 0);
                }
                const auto& r_sl = r_s.mLoops[0];
                const std::size_t rest = r_sl.size() - ns;
                const std::size_t after = (ps + ns) % r_sl.size();
                const std::size_t before = (ps + r_sl.size() - 1) % r_sl.size();
                if (uses[r_sl[after]].mIds.front() == corner_a) {
                    for (std::size_t i = 0; i < rest; ++i) {
                        loop.push_back(r_sl[(after + i) % r_sl.size()]);
                        back.push_back(0);
                    }
                } else if (uses[r_sl[before]].mIds.back() == corner_a) {
                    for (std::size_t i = 0; i < rest; ++i) {
                        loop.push_back(r_sl[(before + r_sl.size() - i) % r_sl.size()]);
                        back.push_back(1);
                    }
                } else {
                    return "the edges it shares do not end at its neighbour's corners";
                }
                if (!grouped) {
                    r_h.mMergedLoops = r_h.mLoops;
                    r_h.mMergedReversed.assign(r_h.mLoops.size(), {});
                    for (std::size_t l = 0; l < r_h.mLoops.size(); ++l)
                        r_h.mMergedReversed[l].assign(r_h.mLoops[l].size(), 0);
                }
                r_h.mMergedLoops[lh] = std::move(loop);
                r_h.mMergedReversed[lh] = std::move(back);
                r_h.mMergedSlivers.push_back(s);
                r_h.mSharedEdges.push_back(shared);
                faces[s].mMergedInto = static_cast<std::int64_t>(G);
                hosting[G] = 1;
                rec.mHost = static_cast<std::int64_t>(G);
                for (const std::size_t e : shared)
                    rec.mEdges.push_back(edges[e].mBrepEdge);
                return {};
            };
            std::string why;
            for (const auto& r_o : order) {
                why = try_host(r_o.second);
                if (why.empty())
                    break;
            }
            if (!why.empty()) {
                decline(why);
                return false;
            }
            rec.mMerged = true;
            keep();
            return true;
        };
        for (std::size_t s = 0; s < nf; ++s)
            if (sliver[s])
                attempt(s, true);
        // Chains (a fillet split into strips) and slivers between two faces
        // already merged: a sliver left over joins a group it borders, in
        // rounds until none joins.
        const auto free_sliver = [&](std::size_t F) {
            return sliver[F] && !hosting[F] && faces[F].mMergedInto < 0 &&
                   faces[F].mLoops.size() == 1 && faces[F].mEmbedded.empty();
        };
        const auto chain_rounds = [&]() {
            for (bool joined = true; joined;) {
                joined = false;
                for (std::size_t s = 0; s < nf; ++s)
                    if (free_sliver(s))
                        joined = attempt(s, false) || joined;
            }
        };
        chain_rounds();
        // A chain all of whose faces are slivers (a fillet narrower than h
        // split into strips, with nothing wider beside it along an edge): no
        // round above finds it a host. Its widest face hosts it (ties to the
        // lower index), and the rest join in the same rounds, so the strips
        // are meshed as one face where the model has them, up to the cap.
        {
            // The faces across use U's manifold edge.
            const auto across = [&](std::size_t U) -> std::int64_t {
                const std::int64_t e = uses[U].mEdge;
                if (e < 0 || uses[U].mEmbedded)
                    return -1;
                const McadEdge& r_e = edges[static_cast<std::size_t>(e)];
                if (r_e.mUses.size() != 2 || r_e.mFail != MeshCadFaceStatus::Ok ||
                    r_e.mSamples.mDegenerate)
                    return -1;
                const std::size_t o = r_e.mUses[0] == U ? r_e.mUses[1] : r_e.mUses[0];
                if (uses[o].mEmbedded || uses[o].mFace == uses[U].mFace)
                    return -1;
                return static_cast<std::int64_t>(uses[o].mFace);
            };
            std::vector<char> seen(nf, 0);
            std::vector<std::size_t> seeds;
            for (std::size_t s = 0; s < nf; ++s) {
                if (seen[s] || !free_sliver(s))
                    continue;
                std::vector<std::size_t> chain{s};
                seen[s] = 1;
                bool bordered = false;
                for (std::size_t i = 0; i < chain.size(); ++i)
                    for (const std::size_t u : faces[chain[i]].mLoops[0]) {
                        const std::int64_t g = across(u);
                        if (g < 0)
                            continue;
                        const auto gg = static_cast<std::size_t>(g);
                        if (!faces[gg].mUsable ||
                            faces[gg].mRecord.mStatus != MeshCadFaceStatus::Ok)
                            continue;
                        if (!free_sliver(gg)) {
                            bordered = true;
                        } else if (!seen[gg]) {
                            seen[gg] = 1;
                            chain.push_back(gg);
                        }
                    }
                if (bordered || chain.size() < 2)
                    continue;
                // Widths within round-off of each other tie.
                std::size_t w = chain.front();
                for (const std::size_t f : chain) {
                    const double tie = 1e-9 * std::max(width[f], width[w]);
                    if (width[f] > width[w] + tie || (width[f] >= width[w] - tie && f < w))
                        w = f;
                }
                seed[w] = 1;
                seeds.push_back(w);
            }
            if (!seeds.empty()) {
                for (std::size_t s = 0; s < nf; ++s)
                    if (free_sliver(s) && !seed[s])
                        attempt(s, true);
                chain_rounds();
                for (const std::size_t w : seeds) {
                    if (!hosting[w] || record_of[w] < 0)
                        continue;
                    MeshCadMergedFace& r_rec = merged_found[static_cast<std::size_t>(record_of[w])];
                    r_rec.mHost = static_cast<std::int64_t>(w);
                    r_rec.mMerged = true;
                    r_rec.mReason.clear();
                }
            }
        }
        std::vector<char> again(nf, 0);
        bool any = false;
        for (std::size_t f = 0; f < nf; ++f)
            if (!faces[f].mMergedSlivers.empty()) {
                again[f] = 1;
                any = true;
            }
        if (any)
            mesh_faces(true, false, &again);
    }

    // Boundary splits refinement asks for (6.2.2): a boundary piece is an
    // edge's, shared with its neighbours, so it is halved by arc length in
    // every use (at a power-of-two distance from a sharp corner: concentric
    // shells), the crossings are searched again, and every face is meshed
    // again, until none asks. The requests of all faces are merged in
    // (edge, piece) order, so the result does not depend on the thread
    // count. A piece within the tolerance, or a degenerate edge, is not
    // split: its face keeps the triangles it has and reports them.
    std::int64_t boundary_refinement = 0;
    // A face that folds asks for splits as refinement does (6.4.3).
    const bool any_fold =
        std::any_of(faces.begin(), faces.end(), [](const McadFace& rF) { return rF.mNeedsRounds; });
    if (rOptions.mMinAngleDeg > 0.0 || pSize || p_finer || pMetric || any_fold) {
        constexpr int max_refine_rounds = 16;
        // Folded in the varying metric (6.4.1) for `Streak` meshings in a
        // row, or when no split is left to make: the metric at an edge's
        // midpoint is the surface's to first order only, and on a small,
        // strongly curved face it can keep a diagonal that lifts backwards
        // whatever the boundary. Such a face is meshed again in its mean
        // metric, kept for every later meshing of it, and the rounds go on.
        const auto to_mean = [&](int Streak) {
            if (rOptions.mMetric != MeshCadMetric::Varying && !pMetric)
                return false;
            std::vector<char> again(nf, 0);
            bool any = false;
            for (std::size_t f = 0; f < nf; ++f)
                if (faces[f].mFolded && !faces[f].mMeanMetric && faces[f].mFoldStreak >= Streak) {
                    faces[f].mMeanMetric = true;
                    again[f] = 1;
                    any = true;
                }
            if (any)
                mesh_faces(true, false, &again);
            return any;
        };
        // A host and its sliver (6.5.2) folded in their flattening for
        // `Streak` meshings in a row, or when no split is left: the merge is
        // undone, both faces are meshed on their own from then on, and the
        // rounds go on, so a pair is not failed that apart would mesh.
        const auto unmerge = [&](int Streak) {
            std::vector<char> again(nf, 0);
            bool any = false;
            for (std::size_t f = 0; f < nf; ++f) {
                McadFace& r_h = faces[f];
                if (r_h.mMergedSlivers.empty() || !r_h.mFolded || r_h.mFoldStreak < Streak)
                    continue;
                for (const std::size_t s : r_h.mMergedSlivers) {
                    faces[s].mMergedInto = -1;
                    again[s] = 1;
                }
                r_h.mMergedSlivers.clear();
                r_h.mSharedEdges.clear();
                r_h.mMergeWhy = "their flattening kept a triangle folded";
                again[f] = 1;
                any = true;
            }
            if (any)
                mesh_faces(true, false, &again);
            return any;
        };
        for (int round = 0;; ++round) {
            // A face whose refinement spent its points is not refined
            // further, since every round would spend them again: it is
            // meshed unrefined on its current boundary, which stays shared,
            // and warned; the rounds go on for the others, whose asks are
            // still to be split (a fold's among them).
            bool spent = false;
            for (std::size_t f = 0; f < nf; ++f)
                if (faces[f].mRefineBudgetReached && !faces[f].mUnrefined) {
                    faces[f].mUnrefined = true;
                    spent = true;
                    warn("face " + std::to_string(f) +
                         ": refinement did not finish within its points (its share of "
                         "max_points, at most twice its unrefined ones); the face is "
                         "meshed unrefined");
                }
            if (spent) {
                mesh_faces(true, false);
                continue;
            }
            if (to_mean(3) || unmerge(3))
                continue;
            std::map<std::size_t, std::map<std::size_t, std::size_t>> split;
            for (std::size_t f = 0; f < nf; ++f)
                for (const auto& r_a : faces[f].mAsks) {
                    const McadEdge& r_e = edges[r_a[0]];
                    if (r_e.mFail != MeshCadFaceStatus::Ok || r_e.mSamples.mDegenerate ||
                        !(detail::vec3_norm(detail::vec3_sub(r_e.mSamples.mPoints[r_a[1]],
                                                             r_e.mSamples.mPoints[r_a[1] + 1])) >
                          tol))
                        continue;
                    split[r_a[0]][r_a[1]] |= r_a[2];
                }
            // Corner lopping (6.2.3): a piece is split where it leaves a
            // corner's ball (the smallest radius asked at the start's end,
            // else at the end's), and a piece turning more than pi / 3, past
            // what Pav and Walkington assume of a curve, at its midpoint.
            std::map<std::size_t, std::map<std::size_t, McadLopAsk>> lop_split;
            if (extras.mLopCorners) {
                for (std::size_t f = 0; f < nf; ++f)
                    for (const McadLopAsk& r_a : faces[f].mLopAsks) {
                        const McadEdge& r_e = edges[r_a.mEdge];
                        if (r_e.mFail != MeshCadFaceStatus::Ok || r_e.mSamples.mDegenerate ||
                            r_a.mPiece + 1 >= r_e.mSamples.mPoints.size() ||
                            (r_a.mEnd != 1 && r_a.mEnd != 2))
                            continue;
                        split[r_a.mEdge][r_a.mPiece] |= 0;
                        auto [it, fresh] = lop_split[r_a.mEdge].emplace(r_a.mPiece, r_a);
                        if (!fresh &&
                            (r_a.mEnd < it->second.mEnd ||
                             (r_a.mEnd == it->second.mEnd && r_a.mDistance < it->second.mDistance)))
                            it->second = r_a;
                    }
                for (std::size_t e = 0; e < edges.size(); ++e) {
                    const McadEdge& r_e = edges[e];
                    if (r_e.mFail != MeshCadFaceStatus::Ok || r_e.mSamples.mDegenerate ||
                        !traces[r_e.mMaster])
                        continue;
                    const auto& r_p = r_e.mSamples.mParams;
                    for (std::size_t k = 0; k + 1 < r_p.size(); ++k)
                        if (mcad_piece_turning(*traces[r_e.mMaster], r_p[k], r_p[k + 1]) >
                                kMcadPi / 3.0 &&
                            detail::vec3_norm(detail::vec3_sub(r_e.mSamples.mPoints[k],
                                                               r_e.mSamples.mPoints[k + 1])) > tol)
                            split[e][k] |= 0;
                }
            }
            if (split.empty()) {
                if (!to_mean(1) && !unmerge(1))
                    break;
                continue;
            }
            std::size_t added = 0;
            for (const auto& [e, r_pieces] : split)
                added += r_pieces.size();
            if (round >= max_refine_rounds) {
                warn("refinement stopped after " + std::to_string(max_refine_rounds) +
                     " rounds of boundary splits");
                unmerge(1);
                break;
            }
            if (static_cast<std::int64_t>(boundary.size() + added) > rOptions.mMaxPoints) {
                warn("refinement stopped: its boundary splits would exceed max_points");
                unmerge(1);
                break;
            }
            for (const auto& [e, r_pieces] : split) {
                McadEdge& r_e = edges[e];
                std::vector<std::size_t> pieces;
                std::vector<double> at;
                const auto lop_it = lop_split.find(e);
                for (const auto& [piece, end] : r_pieces) {
                    double a = 0.5;
                    const McadLopAsk* p_lop = nullptr;
                    if (lop_it != lop_split.end()) {
                        const auto it = lop_it->second.find(piece);
                        if (it != lop_it->second.end())
                            p_lop = &it->second;
                    }
                    if (p_lop) {
                        // Where the 3-D distance from the corner is the
                        // ball's radius: bisected along the trace, then the
                        // corner's radius is that split's own distance.
                        const detail::TrimTrace& r_tr = *traces[r_e.mMaster];
                        const auto& r_fr = r_e.mSamples.mFractions;
                        const std::int64_t inner_corner_id =
                            uses[r_e.mMaster].mIds[p_lop->mEnd == 1 ? piece : piece + 1];
                        const Vec3 corner = boundary[static_cast<std::size_t>(inner_corner_id)];
                        const auto at_fraction = [&](double A) {
                            const double f = (1.0 - A) * r_fr[piece] + A * r_fr[piece + 1];
                            return r_tr.Point(r_tr.ParamAtLength(f * r_e.mSamples.mLength));
                        };
                        const auto from_corner = [&](double A) {
                            return detail::vec3_norm(detail::vec3_sub(
                                corner, at_fraction(p_lop->mEnd == 1 ? A : 1.0 - A)));
                        };
                        // A piece that ends inside the ball is the shrink
                        // rule's, not split here.
                        if (!(from_corner(1.0) > p_lop->mDistance))
                            continue;
                        double inner_lo = 0.0;
                        double inner_hi = 1.0;
                        for (int k = 0; k < 64 && inner_hi - inner_lo > 1e-15; ++k) {
                            const double mid = 0.5 * (inner_lo + inner_hi);
                            (from_corner(mid) < p_lop->mDistance ? inner_lo : inner_hi) = mid;
                        }
                        const double b = 0.5 * (inner_lo + inner_hi);
                        a = p_lop->mEnd == 1 ? b : 1.0 - b;
                        const double d = from_corner(b);
                        auto [it, fresh] = lop_radius.emplace(corner, d);
                        if (!fresh)
                            it->second = std::min(it->second, d);
                        pieces.push_back(piece);
                        at.push_back(a);
                        continue;
                    }
                    if (end == 1 || end == 2) {
                        // A power of two in (L / 3, 2 L / 3] from the corner.
                        const double len =
                            (r_e.mSamples.mFractions[piece + 1] - r_e.mSamples.mFractions[piece]) *
                            r_e.mSamples.mLength;
                        int ex = 0;
                        std::frexp(2.0 * len / 3.0, &ex);
                        const double r = std::ldexp(1.0, ex - 1);
                        if (len > 0.0 && r > len / 3.0 && r <= 2.0 * len / 3.0)
                            a = end == 1 ? r / len : 1.0 - r / len;
                    }
                    pieces.push_back(piece);
                    at.push_back(a);
                }
                detail::edge_refine(*traces[r_e.mMaster], r_e.mSamples, pieces, at);
                carry(e);
            }
            boundary_refinement += static_cast<std::int64_t>(added);
            assign_ids();
            std::vector<char> check(nf, 0);
            for (const auto& [e, r_pieces] : split)
                for (const std::size_t u : edges[e].mUses)
                    check[uses[u].mFace] = 1;
            separate(check);
            mesh_faces(true, false);
        }
        // The rounds stopped: a face that asked for splits none made (or
        // after the last round) is meshed again, smoothed.
        mesh_faces(false, true);
    }

    McadAssembleInput assemble_in{rBrep,
                                  rOptions,
                                  extras,
                                  pExtrasReport,
                                  pMetric,
                                  QuadOrder,
                                  result,
                                  faces,
                                  uses,
                                  traces,
                                  edges,
                                  boundary,
                                  suppressed,
                                  merged_found,
                                  boundary_refinement,
                                  tol,
                                  pSize,
                                  pSamples,
                                  pChains,
                                  edge_tol,
                                  tol_accepted,
                                  projection_accepted,
                                  pFolds ? &pFolds->mFolds : nullptr};
    return mcad_assemble_and_curve(assemble_in);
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
