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
// mesh_cad_surface's boundary: the faces and trims of the B-rep, its edges, the corners the
// topology joins, their samples and the splits that keep the loops from crossing.

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <functional>
#include <initializer_list>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

// Project includes
#include "../detail/math_utils.hpp"
#include "../detail/edge_sampler.hpp"
#include "../detail/json_value.hpp"
#include "../detail/mesh_cad_size.hpp"
#include "meshioplusplus/operations/mesh_cad.hpp"
#include "meshioplusplus/parallel.hpp"
#include "meshioplusplus/detail/geometry.hpp"

#include "mesh_cad_internal.hpp"

namespace meshioplusplus::detail::mcad_detail {

namespace {

/// The slot of an end (0 or 1) of use `U`.
std::size_t mcad_slot(std::size_t U, int End) {
    return 2 * U + static_cast<std::size_t>(End);
}

}  // namespace

/// The tolerance: relative to the control nets' box unless given.
void McadSurfaceRun::SetTolerance() {
    double lo[3] = {std::numeric_limits<double>::infinity(),
                    std::numeric_limits<double>::infinity(),
                    std::numeric_limits<double>::infinity()};
    double hi[3] = {-lo[0], -lo[1], -lo[2]};
    for (const NurbsPatch& r_p : mrBrep.mPatches) {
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
    mTol = mrOptions.mGeometricTolerance > 0.0 ? mrOptions.mGeometricTolerance
                                               : (diag > 0.0 ? 1e-7 * diag : 1e-12);
    mResult.mTolerance = mTol;
    // Two uses of an edge or corner farther apart than this mean the B-rep's
    // topology does not describe its geometry: the faces using them fail.
    mGapFail = std::max(0.25 * mTargetSize, 10.0 * mTol);
}

/// Faces, their surfaces and their trims (one use each).
void McadSurfaceRun::ReadFaces() {
    const std::size_t nf = mrBrep.mFaces.size();
    mFaces.resize(nf);
    for (std::size_t f = 0; f < nf; ++f) {
        const BrepFace& r_bf = mrBrep.mFaces[f];
        McadFace& r_f = mFaces[f];
        r_f.mRecord.mFace = static_cast<std::int64_t>(f);
        r_f.mRecord.mId = r_bf.mId;
        const auto unsupported = [&](const std::string& rWhy) {
            r_f.mRecord.mStatus = MeshCadFaceStatus::Unsupported;
            r_f.mRecord.mReason = rWhy;
        };
        if (r_bf.mPatch < 0 || static_cast<std::size_t>(r_bf.mPatch) >= mrBrep.mPatches.size()) {
            unsupported("its patch index is out of range");
            continue;
        }
        try {
            r_f.pSurface = std::make_unique<detail::BrepSurfaceEval>(
                mrBrep.mPatches[static_cast<std::size_t>(r_bf.mPatch)], r_bf.mRational);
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
            mUses.push_back(std::move(u));
            return mUses.size() - 1;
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
                mUses[u].mLoopSize = loop.size();
            r_f.mLoops.push_back(std::move(loop));
        } else {
            for (const BrepLoop& r_l : r_bf.mLoops) {
                std::vector<std::size_t> loop;
                for (const std::size_t k : mcad_chain(r_l))
                    loop.push_back(add_use(&r_l.mTrims[k].mCurve, r_l.mTrims[k].mDirection,
                                           r_l.mTrims[k].mTrimIndex));
                for (const std::size_t u : loop)
                    mUses[u].mLoopSize = loop.size();
                if (!loop.empty())
                    r_f.mLoops.push_back(std::move(loop));
            }
        }
        // Embedded edges (a coupling or load curve): uses with no loop,
        // inserted as constrained segments once the loops are classified.
        for (const BrepTrim& r_t : r_bf.mEmbeddedEdges) {
            const std::size_t u = add_use(&r_t.mCurve, r_t.mDirection, r_t.mTrimIndex);
            mUses[u].mEmbedded = true;
            r_f.mEmbedded.push_back(u);
        }
        r_f.mUsable = true;
    }
    mTraces.resize(mUses.size());
    std::vector<std::string> trace_why(mUses.size());
    parallel_for(
        mUses.size(),
        [&](std::size_t u) {
            try {
                mTraces[u].emplace(mFaces[mUses[u].mFace].pSurface.get(),
                                   detail::BrepCurveEval(*mUses[u].pCurve), mUses[u].mForward);
            } catch (const std::exception& r_e) {
                trace_why[u] = mcad_why(r_e);
            }
        },
        1);
    for (std::size_t u = 0; u < mUses.size(); ++u) {
        McadFace& r_f = mFaces[mUses[u].mFace];
        if (trace_why[u].empty())
            continue;
        if (mUses[u].mEmbedded) {
            // An invalid embedded curve is left out; the face is meshed.
            r_f.mSkipped.emplace_back(u, trace_why[u]);
        } else if (r_f.mUsable) {
            r_f.mUsable = false;
            r_f.mRecord.mStatus = MeshCadFaceStatus::Unsupported;
            r_f.mRecord.mReason = trace_why[u];
        }
    }
}

/// Edges: the B-rep's own, then the trims none names (paired when their
/// images coincide), each with its uses in ascending order.
void McadSurfaceRun::ReadEdges() {
    const std::size_t nf = mFaces.size();
    for (std::size_t f = 0; f < nf; ++f) {
        if (mrBrep.mFaces[f].mId >= 0)
            mFaceById.emplace(mrBrep.mFaces[f].mId, f);
        if (!mrBrep.mFaces[f].mName.empty())
            mFaceByName.emplace(mrBrep.mFaces[f].mName, f);
    }
    for (std::size_t u = 0; u < mUses.size(); ++u)
        if (mUses[u].mTrimIndex >= 0)
            mUseByTrim.emplace(std::make_pair(mUses[u].mFace, mUses[u].mTrimIndex), u);
    for (std::size_t e = 0; e < mrBrep.mEdges.size(); ++e) {
        McadEdge ed;
        ed.mBrepEdge = static_cast<std::int64_t>(e);
        for (const BrepRef& r_r : mrBrep.mEdges[e].mTopology) {
            std::optional<std::size_t> f;
            if (r_r.mId >= 0) {
                const auto it = mFaceById.find(r_r.mId);
                if (it != mFaceById.end())
                    f = it->second;
            } else if (!r_r.mName.empty()) {
                const auto it = mFaceByName.find(r_r.mName);
                if (it != mFaceByName.end())
                    f = it->second;
            }
            if (!f) {
                Warn("edge " + std::to_string(e) + " refers to a face that does not exist");
                continue;
            }
            // A face already refused has no trims; its refusal says why.
            if (mFaces[*f].mRecord.mStatus != MeshCadFaceStatus::Ok)
                continue;
            const auto it = mUseByTrim.find({*f, r_r.mTrimIndex});
            if (it == mUseByTrim.end()) {
                Warn("edge " + std::to_string(e) + " refers to trim " +
                     std::to_string(r_r.mTrimIndex) + " of face " + std::to_string(*f) +
                     ", which does not exist");
                continue;
            }
            McadUse& r_u = mUses[it->second];
            if (!Live(it->second))
                continue;
            if (r_u.mEdge >= 0) {
                Warn("trim " + std::to_string(r_r.mTrimIndex) + " of face " + std::to_string(*f) +
                     " is used by two edges; the first is kept");
                continue;
            }
            r_u.mEdge = static_cast<std::int64_t>(mEdges.size());
            ed.mUses.push_back(it->second);
        }
        if (ed.mUses.empty())
            continue;
        std::sort(ed.mUses.begin(), ed.mUses.end());
        ed.mMaster = ed.mUses.front();
        mEdges.push_back(std::move(ed));
    }
}

/// The model's own tolerance at file level (6.5.1): Kratos CAD JSON's
/// `tolerances.model_tolerance`, kept in the B-rep's extra JSON. With
/// `mModelTolerances` it is the floor of every declared tolerance below
/// and pairs the trims no edge names.
void McadSurfaceRun::ReadModelTolerance() {
    mModelTol = mTol;
    if (mExtras.mModelTolerances && !mrBrep.mExtra.empty()) {
        detail::JsonValue doc;
        bool parsed = true;
        try {
            doc = detail::parse_json(mrBrep.mExtra, "mesh_cad_surface");
        } catch (const std::exception&) {
            parsed = false;  // not JSON: nothing declared
        }
        const detail::JsonValue* p_tols =
            parsed && doc.IsObject() ? doc.Find("tolerances") : nullptr;
        const detail::JsonValue* p_m =
            p_tols && p_tols->IsObject() ? p_tols->Find("model_tolerance") : nullptr;
        if (p_m) {
            if (p_m->IsNumber() && std::isfinite(p_m->mNumber) && p_m->mNumber >= 0.0)
                mModelTol = std::max(mTol, p_m->mNumber);
            else
                Warn(
                    "the model's declared tolerance is not a finite, non-negative number; the "
                    "global one is used");
        }
    }
}

/// The trims no edge names, paired when their images coincide.
void McadSurfaceRun::PairTrims() {
    {
        std::vector<std::size_t> free_uses;
        for (std::size_t u = 0; u < mUses.size(); ++u)
            if (Live(u) && mUses[u].mEdge < 0)
                free_uses.push_back(u);
        struct Probe {
            Vec3 mStart, mMid, mEnd;
            bool mDegenerate;
        };
        std::vector<Probe> probe(free_uses.size());
        for (std::size_t i = 0; i < free_uses.size(); ++i) {
            const detail::TrimTrace& r_t = Trace(free_uses[i]);
            probe[i] = {r_t.Point(r_t.Start()), r_t.Point(r_t.ParamAtLength(0.5 * r_t.Length())),
                        r_t.Point(r_t.End()), !(r_t.Length() > mTol)};
        }
        std::vector<std::uint8_t> taken(free_uses.size(), 0);
        for (std::size_t i = 0; i < free_uses.size(); ++i) {
            if (taken[i])
                continue;
            taken[i] = true;
            McadEdge ed;
            ed.mUses.push_back(free_uses[i]);
            if (mrOptions.mMatchUnreferencedTrims && !probe[i].mDegenerate) {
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
                    if (gap <= mModelTol) {
                        taken[j] = true;
                        ed.mUses.push_back(free_uses[j]);
                        if (gap > mTol)
                            mPairingAccepted.emplace_back(mEdges.size(), gap);
                    }
                }
            }
            for (const std::size_t u : ed.mUses)
                mUses[u].mEdge = static_cast<std::int64_t>(mEdges.size());
            ed.mMaster = ed.mUses.front();
            mEdges.push_back(std::move(ed));
        }
    }
}

/// A model's own tolerances (6.5.1): an edge's "tolerance" and its ends'
/// "end_tolerances" in its extra JSON (a STEP or IGES read writes
/// OpenCASCADE's), each taken no smaller than the global one, decide for
/// that edge and its corners where its uses start at one point and how
/// far apart they may lie. Degeneracy and sampling keep the global one:
/// a declared tolerance never makes an edge a pole.
void McadSurfaceRun::DeclaredTolerances() {
    mEdgeTol.assign(mEdges.size(), mModelTol);
    mCornerTol.assign(mEdges.size(), mModelTol);
    mProjectionAccepted.assign(mEdges.size(), 0.0);
    if (mExtras.mModelTolerances)
        for (std::size_t e = 0; e < mEdges.size(); ++e) {
            const std::int64_t be = mEdges[e].mBrepEdge;
            if (be < 0 || mrBrep.mEdges[static_cast<std::size_t>(be)].mExtra.empty())
                continue;
            const std::string& r_extra = mrBrep.mEdges[static_cast<std::size_t>(be)].mExtra;
            const auto bad = [&]() {
                Warn("edge " + std::to_string(be) +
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
                    mEdgeTol[e] = std::max(mModelTol, t);
                else
                    bad();
            }
            mCornerTol[e] = mEdgeTol[e];
            if (const detail::JsonValue* p_ends = doc.Find("end_tolerances")) {
                if (!p_ends->IsArray()) {
                    bad();
                } else {
                    for (const detail::JsonValue& r_v : p_ends->mItems) {
                        double t = 0.0;
                        if (number(&r_v, t))
                            mCornerTol[e] = std::max(mCornerTol[e], t);
                        else
                            bad();
                    }
                }
            }
        }
    for (const auto& [e, gap] : mPairingAccepted)
        Accepted(static_cast<std::int64_t>(e), gap, "pairing", mModelTol);
    // The tolerances a model declares at its vertices (6.5.1): a
    // `BrepVertex`'s `"tolerance"` in its extra JSON, at the end of each trim
    // it names nearer its local coordinates (the start without them).
    if (mExtras.mModelTolerances)
        for (std::size_t v = 0; v < mrBrep.mVertices.size(); ++v) {
            const BrepVertex& r_v = mrBrep.mVertices[v];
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
                Warn("vertex " + std::to_string(v) +
                     ": its declared tolerance is not a finite, non-negative number; the global "
                     "one is used");
                continue;
            }
            for (const BrepRef& r_r : r_v.mTopology) {
                std::optional<std::size_t> f;
                if (r_r.mId >= 0) {
                    const auto it = mFaceById.find(r_r.mId);
                    if (it != mFaceById.end())
                        f = it->second;
                } else if (!r_r.mName.empty()) {
                    const auto it = mFaceByName.find(r_r.mName);
                    if (it != mFaceByName.end())
                        f = it->second;
                }
                if (!f)
                    continue;
                const auto it = mUseByTrim.find({*f, r_r.mTrimIndex});
                if (it == mUseByTrim.end() || !Live(it->second))
                    continue;
                int end = 0;
                if (r_r.mLocalCoordinates.size() >= 2) {
                    const detail::TrimTrace& r_tr = Trace(it->second);
                    const Vec2 a = r_tr.Uv(r_tr.Start());
                    const Vec2 b = r_tr.Uv(r_tr.End());
                    const double u0 = r_r.mLocalCoordinates[0];
                    const double v0 = r_r.mLocalCoordinates[1];
                    const double da = (a[0] - u0) * (a[0] - u0) + (a[1] - v0) * (a[1] - v0);
                    const double db = (b[0] - u0) * (b[0] - u0) + (b[1] - v0) * (b[1] - v0);
                    end = db < da ? 1 : 0;
                }
                mVertexTol.emplace_back(2 * it->second + static_cast<std::size_t>(end),
                                        std::max(mModelTol, p_t->mNumber));
            }
        }
}

void McadSurfaceRun::Accepted(std::int64_t E, double Gap, const char* pWhere, double Declared) {
    if (E < 0)
        return;
    auto& r_g = mTolAccepted[{static_cast<std::size_t>(E), pWhere}];
    r_g.first = std::max(r_g.first, Gap);
    r_g.second = std::max(r_g.second, Declared);
}

bool McadSurfaceRun::Closed3d(std::size_t U) const {
    const detail::TrimTrace& r_t = Trace(U);
    return r_t.Length() > mTol && detail::vec3_norm(detail::vec3_sub(r_t.Point(r_t.Start()),
                                                                     r_t.Point(r_t.End()))) <= mTol;
}

/// Where a use's ends are: a rotated use starts and ends where it was
/// rotated to.
Vec3 McadSurfaceRun::EndPoint(std::size_t U, int End) const {
    const detail::TrimTrace& r_t = Trace(U);
    if (mUses[U].mStartLength >= 0.0)
        return r_t.Point(r_t.ParamAtLength(mUses[U].mStartLength));
    return r_t.Point(End == 0 ? r_t.Start() : r_t.End());
}

/// Closed edges whose uses start at different points (a cap's circle
/// listed from another angle than the cylinder's rim): a use alone in its
/// loop and closed in its face's parameters can start anywhere, so it is
/// rotated onto the corner where the edge's anchor starts. The anchor is
/// the first use that cannot be rotated (its loop has other trims), or the
/// first use. Models whose uses start together are not touched.
void McadSurfaceRun::RotateClosedEdges() {
    const auto rotatable = [&](std::size_t U) {
        if (mUses[U].mLoopSize != 1 || !Closed3d(U))
            return false;
        const detail::TrimTrace& r_t = Trace(U);
        const Vec2 a = r_t.Uv(r_t.Start());
        const Vec2 b = r_t.Uv(r_t.End());
        const auto& r_box = mFaces[mUses[U].mFace].pSurface->Box();
        const double extent = std::hypot(r_box[1] - r_box[0], r_box[3] - r_box[2]);
        return std::hypot(a[0] - b[0], a[1] - b[1]) <= 1e-9 * extent;
    };
    for (std::size_t e = 0; e < mEdges.size(); ++e) {
        McadEdge& r_e = mEdges[e];
        if (r_e.mUses.size() < 2 || !Closed3d(r_e.mUses.front()))
            continue;
        const auto start_of = [&](std::size_t U) { return Trace(U).Point(Trace(U).Start()); };
        const double te = mEdgeTol[e];
        bool apart = false;
        for (const std::size_t u : r_e.mUses)
            apart = apart || detail::vec3_norm(
                                 detail::vec3_sub(start_of(u), start_of(r_e.mUses.front()))) > mTol;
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
            if (u == anchor || d <= mTol)
                continue;
            if (rotatable(u)) {
                mUses[u].mStartLength = detail::edge_closest_length(Trace(u), p);
                continue;
            }
            // A use that cannot be rotated starts where the anchor does
            // within the edge's declared tolerance (6.5.1): accepted, and
            // reported, where the global tolerance fails its face.
            if (d <= te) {
                Accepted(static_cast<std::int64_t>(e), d, "closed_start", te);
                continue;
            }
            // Its whole face fails with this reason, rather than with the
            // corner gaps it causes along its loop.
            for (const auto& r_loop : mFaces[mUses[u].mFace].mLoops)
                for (const std::size_t l : r_loop)
                    if (mUses[l].mFail == MeshCadFaceStatus::Ok) {
                        mUses[l].mFail = MeshCadFaceStatus::ProjectionFailed;
                        mUses[l].mWhy =
                            "the uses of a closed edge start at different points, and "
                            "this one cannot be started elsewhere (its loop has other "
                            "trims)";
                    }
        }
    }
}

/// Corners from the topology: a trim's end is the next trim's start; an
/// edge's ends are the same at every use; a degenerate edge is one corner.
void McadSurfaceRun::JoinCorners() {
    McadUnionFind corners(2 * mUses.size());
    for (const McadFace& r_f : mFaces) {
        if (!r_f.mUsable)
            continue;
        for (const auto& r_loop : r_f.mLoops)
            for (std::size_t k = 0; k < r_loop.size(); ++k)
                corners.Unite(mcad_slot(r_loop[k], 1),
                              mcad_slot(r_loop[(k + 1) % r_loop.size()], 0));
    }
    for (McadEdge& r_e : mEdges) {
        const std::size_t m = r_e.mMaster;
        const detail::TrimTrace& r_m = Trace(m);
        const bool degenerate = !(r_m.Length() > mTol);
        if (degenerate)
            corners.Unite(mcad_slot(m, 0), mcad_slot(m, 1));
        for (const std::size_t o : r_e.mUses) {
            if (o == m)
                continue;
            mUses[o].mSame =
                degenerate || detail::edge_same_direction(r_m, Trace(o), mUses[o].mStartLength);
            corners.Unite(mcad_slot(m, 0), mcad_slot(o, mUses[o].mSame ? 0 : 1));
            corners.Unite(mcad_slot(m, 1), mcad_slot(o, mUses[o].mSame ? 1 : 0));
            if (degenerate)
                corners.Unite(mcad_slot(o, 0), mcad_slot(o, 1));
        }
    }
    // An embedded edge has no loop to close it: a closed one is one corner,
    // and an end within the tolerance of a corner of its face's loops is that
    // corner (a curve from boundary to boundary).
    for (const McadFace& r_f : mFaces) {
        if (!r_f.mUsable)
            continue;
        for (const std::size_t u : r_f.mEmbedded) {
            if (!Live(u))
                continue;
            if (Closed3d(u))
                corners.Unite(mcad_slot(u, 0), mcad_slot(u, 1));
            for (int end = 0; end < 2; ++end) {
                const Vec3 p = EndPoint(u, end);
                bool joined = false;
                for (const auto& r_loop : r_f.mLoops)
                    for (const std::size_t l : r_loop)
                        for (int k = 0; k < 2 && !joined; ++k)
                            if (detail::vec3_norm(detail::vec3_sub(EndPoint(l, k), p)) <= mTol) {
                                corners.Unite(mcad_slot(u, end), mcad_slot(l, k));
                                joined = true;
                            }
            }
        }
    }
    mCornerId.assign(2 * mUses.size(), -1);
    for (std::size_t s = 0; s < 2 * mUses.size(); ++s) {
        if (!Live(s / 2))
            continue;
        const std::size_t root = corners.Find(s);
        if (mCornerId[root] < 0) {
            mCornerId[root] = static_cast<std::int64_t>(mBoundary.size());
            mBoundary.push_back(EndPoint(s / 2, static_cast<int>(s % 2)));
        }
        mCornerId[s] = mCornerId[root];
    }
    // A vertex's declared tolerance holds at every slot of its corner.
    std::vector<double> corner_vertex_tol(mBoundary.size(), 0.0);
    for (const auto& [sl, t] : mVertexTol)
        if (mCornerId[sl] >= 0) {
            double& r_t = corner_vertex_tol[static_cast<std::size_t>(mCornerId[sl])];
            r_t = std::max(r_t, t);
        }
    for (std::size_t s = 0; s < 2 * mUses.size(); ++s) {
        if (!Live(s / 2))
            continue;
        const double gap =
            detail::vec3_norm(detail::vec3_sub(EndPoint(s / 2, static_cast<int>(s % 2)),
                                               mBoundary[static_cast<std::size_t>(mCornerId[s])]));
        mMaxGap = std::max(mMaxGap, gap);
        const std::int64_t se = mUses[s / 2].mEdge;
        const double declared = std::max(se >= 0 ? mCornerTol[static_cast<std::size_t>(se)] : 0.0,
                                         corner_vertex_tol[static_cast<std::size_t>(mCornerId[s])]);
        const double fail_at = std::max(mGapFail, 10.0 * declared);
        if (gap > mGapFail && gap <= fail_at)
            Accepted(se, gap, "corner", declared);
        if (gap > fail_at && mUses[s / 2].mFail == MeshCadFaceStatus::Ok) {
            mUses[s / 2].mFail = MeshCadFaceStatus::OpenLoop;
            mUses[s / 2].mWhy = "a corner of its loop is " + std::to_string(gap) +
                                " from the corner the topology joins it to";
        }
    }
}

void McadSurfaceRun::Carry(std::size_t E) {
    McadEdge& r_e = mEdges[E];
    const std::size_t m = r_e.mMaster;
    mUses[m].mParams = r_e.mSamples.mParams;
    for (const std::size_t o : r_e.mUses) {
        if (o == m)
            continue;
        const detail::EdgeProjection p =
            detail::edge_project(Trace(o), r_e.mSamples, mUses[o].mSame, mUses[o].mStartLength);
        mUses[o].mParams = p.mParams;
        mEdgeGap[E] = std::max(mEdgeGap[E], p.mMaxGap);
        const double fail_at = std::max(mGapFail, 10.0 * mEdgeTol[E]);
        if (p.mMaxGap > mGapFail && p.mMaxGap <= fail_at)
            mProjectionAccepted[E] = std::max(mProjectionAccepted[E], p.mMaxGap);
        if (p.mMaxGap > fail_at && mUses[o].mFail == MeshCadFaceStatus::Ok) {
            mUses[o].mFail = MeshCadFaceStatus::ProjectionFailed;
            mUses[o].mWhy = "the trims of one edge are " + std::to_string(p.mMaxGap) + " apart";
        }
    }
}

void McadSurfaceRun::AssignIds() {
    mBoundary.resize(mNumCorners);
    for (McadEdge& r_e : mEdges) {
        r_e.mFirstInterior = static_cast<std::int64_t>(mBoundary.size());
        if (r_e.mFail != MeshCadFaceStatus::Ok) {
            for (const std::size_t u : r_e.mUses)
                if (mUses[u].mFail == MeshCadFaceStatus::Ok) {
                    mUses[u].mFail = r_e.mFail;
                    mUses[u].mWhy = r_e.mWhy;
                }
            continue;
        }
        const auto& r_pts = r_e.mSamples.mPoints;
        if (static_cast<std::int64_t>(mBoundary.size() + r_pts.size()) > mrOptions.mMaxPoints)
            throw std::length_error(std::string(kMcadPrefix) + "the edges alone need more than " +
                                    std::to_string(mrOptions.mMaxPoints) + " points");
        for (std::size_t k = 1; k + 1 < r_pts.size(); ++k)
            mBoundary.push_back(r_pts[k]);
        const std::size_t n = r_pts.size();
        for (const std::size_t u : r_e.mUses) {
            McadUse& r_u = mUses[u];
            r_u.mIds.assign(n, 0);
            r_u.mIds.front() = mCornerId[mcad_slot(u, 0)];
            r_u.mIds.back() = mCornerId[mcad_slot(u, 1)];
            for (std::size_t k = 1; k + 1 < n; ++k) {
                const std::size_t j = r_u.mSame ? k : n - 1 - k;
                r_u.mIds[k] = r_e.mFirstInterior + static_cast<std::int64_t>(j - 1);
            }
        }
    }
}

/// Sample each edge once on its master, then carry the samples to the
/// other uses.
void McadSurfaceRun::SampleEdges() {
    detail::EdgeSampleOptions so;
    so.mTargetSize = mTargetSize;
    if (mpFiner)
        so.mSize = [p_field = mpFiner](const detail::EdgeVec3& rX) { return p_field->At(rX); };
    else if (mpSize)
        so.mSize = [p_field = mpSize](const detail::EdgeVec3& rX) { return p_field->At(rX); };
    so.mMaxChordalDeviation = mrOptions.mMaxChordalDeviation;
    so.mMinSegments = mrOptions.mMinPointsPerEdge + 1;
    so.mTolerance = mTol;
    so.mMaxSegments = mrOptions.mMaxPoints;
    mEdgeGap.assign(mEdges.size(), 0.0);
    parallel_for(
        mEdges.size(),
        [&](std::size_t e) {
            McadEdge& r_e = mEdges[e];
            try {
                // Enough pieces that every loop through the edge has three
                // points: a closed edge alone in its loop needs three.
                detail::EdgeSampleOptions eo = so;
                // An open embedded curve needs one piece.
                for (const std::size_t u : r_e.mUses) {
                    const std::size_t loop =
                        mUses[u].mEmbedded && !Closed3d(u) ? 3 : mUses[u].mLoopSize;
                    eo.mMinSegments = std::max<std::int64_t>(
                        eo.mMinSegments, static_cast<std::int64_t>((3 + loop - 1) / loop));
                }
                r_e.mSamples = detail::edge_sample(Trace(r_e.mMaster), eo);
                Carry(e);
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
    mNumCorners = mBoundary.size();
    AssignIds();
}

/// Virtual edges (6.5.2): a corner where exactly two edges meet, used by
/// the same faces, turning by under 30 degrees, at least one of them
/// shorter than h / 2, is suppressed: no face's loop and no line cell
/// goes through it, so a sliver of an edge forces no tiny triangle. The
/// chord across it stays within a tenth of its length of the corner and
/// within 1.5 h; a corner next to one already suppressed across a single
/// piece is kept, so no chord skips more than one corner. The model is not
/// changed; the chains are reported.
void McadSurfaceRun::SuppressCorners() {
    if (!mVirtualEdges)
        return;
    mSuppressed.assign(mNumCorners, 0);
    struct Touch {
        std::size_t mEdge;
        std::size_t mFace;
    };
    std::vector<std::vector<Touch>> touching(mNumCorners);
    for (std::size_t u = 0; u < mUses.size(); ++u) {
        if (!Live(u) || mUses[u].mEmbedded || mUses[u].mEdge < 0)
            continue;
        for (int end = 0; end < 2; ++end)
            touching[static_cast<std::size_t>(mCornerId[mcad_slot(u, end)])].push_back(
                {static_cast<std::size_t>(mUses[u].mEdge), mUses[u].mFace});
    }
    // The sample next to corner C along edge E, and E's other corner.
    const auto beside = [&](std::size_t E, std::int64_t C, Vec3& rNext, std::int64_t& rOther,
                            bool& rOnePiece) {
        const McadEdge& r_e = mEdges[E];
        const auto& r_pts = r_e.mSamples.mPoints;
        const std::size_t m = r_e.mMaster;
        const bool at_start = mCornerId[mcad_slot(m, 0)] == C;
        rNext = at_start ? r_pts[1] : r_pts[r_pts.size() - 2];
        rOther = mCornerId[mcad_slot(m, at_start ? 1 : 0)];
        rOnePiece = r_pts.size() == 2;
    };
    for (std::size_t c = 0; c < mNumCorners; ++c) {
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
            const McadEdge& r_e = mEdges[E];
            return r_e.mFail == MeshCadFaceStatus::Ok && !r_e.mSamples.mDegenerate &&
                   r_e.mSamples.mPoints.size() >= 2 &&
                   mCornerId[mcad_slot(r_e.mMaster, 0)] != mCornerId[mcad_slot(r_e.mMaster, 1)];
        };
        if (!usable(e1) || !usable(e2))
            continue;
        // The same faces, each using each edge once.
        std::vector<std::size_t> f1, f2;
        for (const std::size_t u : mEdges[e1].mUses)
            f1.push_back(mUses[u].mFace);
        for (const std::size_t u : mEdges[e2].mUses)
            f2.push_back(mUses[u].mFace);
        std::sort(f1.begin(), f1.end());
        std::sort(f2.begin(), f2.end());
        if (f1 != f2 || std::adjacent_find(f1.begin(), f1.end()) != f1.end())
            continue;
        if (!(std::min(mEdges[e1].mSamples.mLength, mEdges[e2].mSamples.mLength) <
              0.5 * mTargetSize))
            continue;
        Vec3 p{}, q{};
        std::int64_t o1 = -1, o2 = -1;
        bool one1 = false, one2 = false;
        beside(e1, static_cast<std::int64_t>(c), p, o1, one1);
        beside(e2, static_cast<std::int64_t>(c), q, o2, one2);
        if ((one1 && o1 >= 0 && mSuppressed[static_cast<std::size_t>(o1)]) ||
            (one2 && o2 >= 0 && mSuppressed[static_cast<std::size_t>(o2)]))
            continue;
        const Vec3& x = mBoundary[c];
        const double la = detail::vec3_norm(detail::vec3_sub(p, x)),
                     lb = detail::vec3_norm(detail::vec3_sub(x, q)),
                     chord = detail::vec3_norm(detail::vec3_sub(p, q));
        const double cos_turn =
            detail::MathUtils::Dot(detail::vec3_sub(x, p), detail::vec3_sub(q, x)) / (la * lb);
        if (!(la > 0.0 && lb > 0.0) || !(cos_turn > std::cos(30.0 * kMcadPi / 180.0)))
            continue;
        const Vec3 mid{0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1]), 0.5 * (p[2] + q[2])};
        const double local = mpSize ? mpSize->At(mid) : mTargetSize;
        // The corner's distance from the chord p-q.
        const double off = detail::MathUtils::Norm(detail::MathUtils::Cross(
                               detail::vec3_sub(q, p), detail::vec3_sub(x, p))) /
                           chord;
        if (!(chord <= 1.5 * local) || !(off <= 0.1 * chord))
            continue;
        mSuppressed[c] = 1;
    }
    bool any = false;
    for (const char r_c : mSuppressed)
        any = any || r_c;
    if (any) {
        for (McadFace& r_f : mFaces)
            r_f.pSuppressed = &mSuppressed;
        // The chains: edges joined through suppressed corners, walked
        // from an end, in edge-index order of their first edge.
        if (mpChains) {
            std::map<std::size_t, std::vector<std::size_t>> link;
            for (std::size_t c = 0; c < mNumCorners; ++c) {
                if (!mSuppressed[c])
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
                std::size_t at = e, from = mEdges.size();
                while (true) {
                    done.insert(at);
                    chain.push_back(mEdges[at].mBrepEdge);
                    std::size_t next = mEdges.size();
                    for (const std::size_t n : link[at])
                        if (n != from && !done.count(n))
                            next = n;
                    if (next == mEdges.size())
                        break;
                    from = at;
                    at = next;
                }
                mpChains->push_back(std::move(chain));
            }
        }
    }
}

/// Boundaries that cross at this size: the sampled loops of a face
/// can cross in its parameters where the exact curves do not (two close
/// loops, a thin slot). Every crossing found exactly is separated by
/// halving, by arc length, the master pieces of the edges involved, in
/// every face that uses them, until no face has one. The requests of all
/// faces are merged in (edge, piece) order, so the result does not depend
/// on the thread count. A crossing whose pieces are already within the
/// tolerance is where the curves themselves meet: that face stays
/// self_intersecting, as does one still crossing after the last round.
void McadSurfaceRun::Separate(std::vector<char> check) {
    const std::size_t nf = mFaces.size();
    const auto fail_face = [&](std::size_t F, MeshCadFaceStatus S, const std::string& rWhy) {
        for (const auto& r_loop : mFaces[F].mLoops)
            for (const std::size_t u : r_loop)
                if (mUses[u].mFail == MeshCadFaceStatus::Ok) {
                    mUses[u].mFail = S;
                    mUses[u].mWhy = rWhy;
                }
    };
    constexpr int max_rounds = 64;
    for (int round = 0;; ++round) {
        std::vector<McadCrossings> found(nf);
        const std::vector<std::size_t> order = mcad_face_order(nf);
        parallel_for(
            nf,
            [&](std::size_t i) {
                const std::size_t f = order[i];
                if (check[f] && mFaces[f].mUsable)
                    found[f] = mcad_face_crossings(mFaces[f], mUses, mTraces, mEdges, mTol);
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
                    if (mUses[u].mFail == MeshCadFaceStatus::Ok) {
                        mUses[u].mFail = MeshCadFaceStatus::SelfIntersecting;
                        mUses[u].mWhy =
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
            static_cast<std::int64_t>(mBoundary.size() + added) > mrOptions.mMaxPoints) {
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
            McadEdge& r_e = mEdges[e];
            detail::edge_refine(Trace(r_e.mMaster), r_e.mSamples, r_pieces);
            Carry(e);
            for (const std::size_t u : r_e.mUses)
                check[mUses[u].mFace] = 1;
        }
        AssignIds();
    }
}

void McadSurfaceRun::SeparateLoops() {
    const std::size_t nf = mFaces.size();
    Separate(std::vector<char>(nf, 1));
    for (const double g : mEdgeGap)
        mMaxGap = std::max(mMaxGap, g);
    mResult.mMaxEdgeGap = mMaxGap;
    if (mMaxGap > 0.01 * mTargetSize)
        Warn("the trims of some edges or corners disagree by up to " + std::to_string(mMaxGap) +
             " (the mesh shares their points regardless)");
}

}  // namespace meshioplusplus::detail::mcad_detail
