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
#include <filesystem>
#include <functional>
#include <initializer_list>
#include <ios>
#include <iterator>
#include <limits>
#include <optional>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/formats/mfem.hpp"
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "meshioplusplus/detail/facet_index.hpp"
#include "meshioplusplus/detail/fast_number.hpp"
#include "meshioplusplus/detail/provenance.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/region.hpp"
#include "../detail/reference_element.hpp"
#include "../detail/open_source.hpp"
#include "../detail/text_cursor.hpp"
#include "../detail/typed_view.hpp"
#include "../detail/ghost_names.hpp"
#include "../detail/hash_utils.hpp"
#include "meshioplusplus/detail/geometry.hpp"

#include "mfem_internal.hpp"

namespace meshioplusplus {

using namespace detail::mfem_detail;

namespace {

struct MfOutCell {
    int mGeom;
    std::int64_t mAttribute;
    std::size_t mCell;                 // global meshio++ cell (-1 for side facets)
    std::vector<std::int64_t> mNodes;  // meshio++ order, point indices
    std::string mType;                 // meshio++ type of mNodes
};

void mf_append_real(std::string& rOut, double Value) {
    char buf[40];
    detail::snprintf_c(buf, sizeof(buf), "%.17g", Value);
    rOut += buf;
}

// The weights that express one output dof from mesh points.
using MfWeights = std::vector<std::pair<std::int64_t, double>>;

// The position (as point weights) of the node of a quadratic cell that sits
// between `rSlot` corners, where the cell has no such node itself.
MfWeights mf_centre(const MfOutCell& rCell, const std::vector<int>& rSlot) {
    MfWeights w;
    const std::string& t = rCell.mType;
    const std::size_t n = rSlot.size();
    // Serendipity completion: a quad8 face centre and a hex20 body centre.
    auto mid_of = [&](int a, int b) -> std::int64_t {
        const auto& slots =
            mf_slots(t == "quad8" ? "quad9"
                                  : (t == "hexahedron20" ? "hexahedron27"
                                                         : (t == "wedge15" ? "wedge18" : t)));
        const int nc =
            static_cast<int>(mf_geoms()[static_cast<std::size_t>(rCell.mGeom)].mNumVertices);
        for (std::size_t s = 0; s < slots.size(); ++s)
            if (slots[s].size() == 2 &&
                ((slots[s][0] == a && slots[s][1] == b) || (slots[s][0] == b && slots[s][1] == a)))
                return static_cast<std::int64_t>(nc) + static_cast<std::int64_t>(s);
        return -1;
    };
    const bool serendipity = t == "quad8" || t == "hexahedron20" || t == "wedge15";
    if (serendipity && n == 4) {
        for (std::size_t k = 0; k < 4; ++k) {
            w.emplace_back(rCell.mNodes[static_cast<std::size_t>(rSlot[k])], -0.25);
            const std::int64_t m = mid_of(rSlot[k], rSlot[(k + 1) % 4]);
            w.emplace_back(rCell.mNodes[static_cast<std::size_t>(m)], 0.5);
        }
        return w;
    }
    if (t == "hexahedron20" && n == 8) {
        for (std::size_t k = 0; k < 8; ++k)
            w.emplace_back(rCell.mNodes[k], -0.25);
        for (std::size_t k = 8; k < 20; ++k)
            w.emplace_back(rCell.mNodes[k], 0.25);
        return w;
    }
    for (int k : rSlot)
        w.emplace_back(rCell.mNodes[static_cast<std::size_t>(k)], 1.0 / static_cast<double>(n));
    return w;
}

std::string mf_sanitise(const std::string& rName) {
    std::string out;
    for (char c : rName) {
        const bool keep = (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') ||
                          (c >= '0' && c <= '9') || c == '_' || c == '-' || c == '.';
        out.push_back(keep ? c : '_');
    }
    return out.empty() ? "data" : out;
}

std::string mf_quote(const std::string& rName) {
    std::string out = "\"";
    for (char c : rName) {
        if (c == '"' || c == '\\')
            out.push_back('\\');
        out.push_back(c == '\n' || c == '\r' ? ' ' : c);
    }
    return out + "\"";
}

bool mf_generated_name(const std::string& rName, const char* pPrefix, std::int64_t& rId) {
    const std::string prefix(pPrefix);
    if (!rName.starts_with(prefix))
        return false;
    return detail::parse_int64_strict(rName.substr(prefix.size()), rId) && rId > 0 &&
           rName.substr(prefix.size()) == std::to_string(rId);
}

// --- NURBS (the NurbsInfo side channel) ---------------------------------------

constexpr const char* kMfNurbsMismatch = "the mesh no longer matches its NURBS side channel";

[[noreturn]] void mf_nurbs_bad(const std::string& rWhy) {
    throw WriteError("MFEM NURBS writer: " + rWhy);
}

std::string mf_shape_text(const NDArray& rA) {
    std::string out = "(";
    for (std::size_t i = 0; i < rA.Shape().size(); ++i)
        out += (i ? ", " : "") + std::to_string(rA.Shape()[i]);
    return out + (rA.Shape().size() == 1 ? ",)" : ")");
}

// The shapes and values a side channel must have before anything is built
// from it (the twin of `_check_nurbs_info`).
void mf_check_nurbs_info(const NurbsInfo& rInfo) {
    if (rInfo.mPatches.empty())
        mf_nurbs_bad("the side channel has no patches");
    const NurbsTopology& t = rInfo.mTopology;
    const int dim = t.mDimension;
    if (dim < 1 || dim > 3)
        mf_nurbs_bad("the side channel has no patch topology");
    const std::size_t nnames = rInfo.mFieldNames.size();
    std::size_t sdim = 0;
    std::vector<std::size_t> vdims(nnames, 0);
    for (std::size_t p = 0; p < rInfo.mPatches.size(); ++p) {
        const NurbsPatch& patch = rInfo.mPatches[p];
        const std::string at = "patch " + std::to_string(p);
        if (patch.mDegrees.size() != static_cast<std::size_t>(dim) ||
            patch.mKnots.size() != static_cast<std::size_t>(dim))
            mf_nurbs_bad(at + " has " + std::to_string(patch.mDegrees.size()) + " degrees and " +
                         std::to_string(patch.mKnots.size()) + " knot vectors in a " +
                         std::to_string(dim) + "-D mesh");
        std::size_t ncp = 1;
        for (std::size_t d = 0; d < static_cast<std::size_t>(dim); ++d) {
            const std::vector<double>& k = patch.mKnots[d];
            const std::int64_t deg = patch.mDegrees[d];
            const std::int64_t n = static_cast<std::int64_t>(k.size()) - deg - 1;
            if (deg < 0 || n < deg + 1)
                mf_nurbs_bad(at + ", direction " + std::to_string(d) + ": " +
                             std::to_string(k.size()) + " knots for degree " + std::to_string(deg));
            for (std::size_t i = 0; i < k.size(); ++i)
                if (!std::isfinite(k[i]) || (i && k[i] < k[i - 1]))
                    mf_nurbs_bad(at + ", direction " + std::to_string(d) + ": knots out of order");
            ncp *= static_cast<std::size_t>(n);
        }
        const NDArray& cps = patch.mControlPoints;
        if (cps.Shape().size() != 2 || cps.Shape()[0] != ncp || cps.Shape()[1] < 1 ||
            cps.Shape()[1] > 3)
            mf_nurbs_bad(at + ": control points of shape " + mf_shape_text(cps) + ", not (" +
                         std::to_string(ncp) + ", 1..3)");
        if (!sdim)
            sdim = cps.Shape()[1];
        if (cps.Shape()[1] != sdim)
            mf_nurbs_bad("patches of different space dimensions");
        const NDArray& w = patch.mWeights;
        bool weights_ok = w.Size() == ncp;
        if (weights_ok) {
            const detail::DoubleView wv(w);
            for (std::size_t i = 0; i < ncp; ++i)
                weights_ok = weights_ok && std::isfinite(wv[i]) && wv[i] != 0.0;
        }
        if (!weights_ok)
            mf_nurbs_bad(at + ": " + std::to_string(w.Size()) + " weights for " +
                         std::to_string(ncp) + " control points, or a zero or non-finite one");
        if (patch.mFields.size() != nnames)
            mf_nurbs_bad(at + " has " + std::to_string(patch.mFields.size()) + " fields for " +
                         std::to_string(nnames) + " names");
        for (std::size_t k = 0; k < nnames; ++k) {
            const NDArray& a = patch.mFields[k];
            if (a.Shape().size() != 2 || a.Shape()[0] != ncp)
                mf_nurbs_bad(at + ": field '" + rInfo.mFieldNames[k] + "' of shape " +
                             mf_shape_text(a) + ", not (" + std::to_string(ncp) + ", components)");
            if (!vdims[k])
                vdims[k] = a.Shape()[1];
            if (a.Shape()[1] != vdims[k])
                mf_nurbs_bad("field '" + rInfo.mFieldNames[k] +
                             "' has different components on different patches");
        }
    }
    const std::size_t np = rInfo.mPatches.size();
    const std::size_t pcols = std::size_t{1} << dim, bcols = std::size_t{1} << (dim - 1);
    const NDArray& pv = t.mPatchVertices;
    if (pv.Shape().size() != 2 || pv.Shape()[0] != np || pv.Shape()[1] != pcols ||
        t.mPatchAttributes.Size() != np)
        mf_nurbs_bad("the topology has patch rows of shape " + mf_shape_text(pv) + " for " +
                     std::to_string(np) + " patches");
    const NDArray& bv = t.mBoundaryVertices;
    if (bv.Size() && (bv.Shape().size() != 2 || bv.Shape()[1] != bcols ||
                      t.mBoundaryAttributes.Size() != bv.Shape()[0]))
        mf_nurbs_bad("the topology has boundary rows of shape " + mf_shape_text(bv));
    const std::int64_t nv = t.mNumVertices;
    const auto in_range = [nv](const NDArray& rA, std::size_t First, std::size_t Stride) {
        const detail::Int64View a(rA);
        for (std::size_t i = First; i < rA.Size(); i += Stride)
            if (a[i] < 0 || a[i] >= nv)
                return false;
        return true;
    };
    if (!in_range(pv, 0, 1) || !in_range(bv, 0, 1) || !in_range(t.mEdges, 1, 3) ||
        !in_range(t.mEdges, 2, 3))
        mf_nurbs_bad("a topology vertex out of range (" + std::to_string(nv) + " vertices)");
    if (t.mEdges.Size() % 3)
        mf_nurbs_bad("the topology's edges are not (knot vector, vertex, vertex) rows");
    const detail::Int64View edges(t.mEdges);
    for (std::size_t i = 0; i < t.mEdges.Size(); i += 3)
        if (edges[i] < 0)
            mf_nurbs_bad("a negative knot vector index in the edges");
}

MfKnotVector mf_nurbs_knot(std::int32_t Degree, const std::vector<double>& rKnots) {
    MfKnotVector k;
    k.mOrder = Degree;
    k.mKnots = rKnots;
    k.Finish();
    return k;
}

std::string mf_nurbs_collection(const MfNurbs& rN) {
    std::set<int> orders;
    for (const MfKnotVector& kv : rN.mKvs)
        orders.insert(kv.mOrder);
    return orders.size() == 1 ? "NURBS" + std::to_string(*orders.begin()) : "NURBS";
}

// The global-form NURBS mesh a side channel describes (the twin of
// `Nurbs.from_info`): its topology, one knot vector per edge class (taken from
// a patch that runs along it where one does, so the knots are exact), and the
// control points, weights and fields scattered into MFEM's numbering; the
// fields go to `rFields` (dof-major, `rCols` components each).
MfNurbs mf_nurbs_from_info(const NurbsInfo& rInfo, std::vector<std::vector<double>>& rFields,
                           std::vector<std::size_t>& rCols) {
    const NurbsTopology& t = rInfo.mTopology;
    MfNurbs n;
    n.mPath = "the NURBS side channel";
    n.mDim = t.mDimension;
    const auto rows = [](const NDArray& rVerts, const NDArray& rAttrs, int Geom) {
        std::vector<MfElement> out;
        const std::size_t nr = rAttrs.Size();
        const std::size_t cols = nr ? rVerts.Size() / nr : 0;
        const detail::Int64View v(rVerts);
        const detail::Int64View a(rAttrs);
        for (std::size_t r = 0; r < nr; ++r)
            out.push_back(MfElement{
                a[r], Geom,
                std::vector<std::int64_t>(v.Data() + r * cols, v.Data() + (r + 1) * cols), 0});
        return out;
    };
    n.mPatches = rows(t.mPatchVertices, t.mPatchAttributes, mf_nurbs_geom(n.mDim));
    n.mBPatches = rows(t.mBoundaryVertices, t.mBoundaryAttributes, mf_nurbs_bdr_geom(n.mDim));
    const detail::Int64View edges(t.mEdges);
    for (std::size_t i = 0; i + 2 < t.mEdges.Size(); i += 3)
        n.mEdgeRows.push_back({edges[i], edges[i + 1], edges[i + 2]});
    n.mNumTopoVertices = static_cast<std::size_t>(t.mNumVertices);
    if (rInfo.mPatchTopology.has_value()) {
        n.mNcPatch = true;
        const NurbsPatchTopology& pt = *rInfo.mPatchTopology;
        const std::size_t cols = n.mDim == 3 ? 7 : 4;
        const detail::Int64View vk(pt.mVertexToKnotSpan);
        const std::size_t nvk = cols ? pt.mVertexToKnotSpan.Size() / cols : 0;
        for (std::size_t i = 0; i < nvk; ++i)
            n.mVertexToKnotSpan.emplace_back(vk.Data() + i * cols, vk.Data() + (i + 1) * cols);
        if (pt.mCoordinates.Size() > 0 && pt.mCoordinates.Shape().size() == 2) {
            n.mNcSpaceDim = static_cast<int>(pt.mCoordinates.Shape()[1]);
            const detail::DoubleView coords(pt.mCoordinates);
            n.mNcCoords.assign(coords.Data(), coords.Data() + pt.mCoordinates.Size());
        }
    }
    n.mPatchForm = true;
    std::vector<std::vector<MfKnotVector>> kvs;
    for (const NurbsPatch& patch : rInfo.mPatches) {
        MfNurbsPatchData pd;
        for (std::size_t d = 0; d < patch.mDegrees.size(); ++d)
            pd.mKvs.push_back(mf_nurbs_knot(patch.mDegrees[d], patch.mKnots[d]));
        kvs.push_back(pd.mKvs);
        n.mPatchData.push_back(std::move(pd));
    }
    const auto as_write_error = [](const ReadError& rE) -> WriteError {
        std::string what = rE.what();
        const std::string prefix = "MFEM NURBS mesh: ";
        if (what.starts_with(prefix))
            what = what.substr(prefix.size());
        return WriteError("MFEM NURBS writer: " + what);
    };
    try {
        n.Topology();
        // The knot table: per edge class, a patch that runs along it if any.
        std::vector<MfKnotVector> table = n.mKvs;
        for (std::size_t k = 0; k < table.size(); ++k) {
            bool found = false;
            for (std::size_t p = 0; p < n.mPatches.size() && !found; ++p) {
                const std::vector<int> kvdir = n.KvDir(p);
                const std::vector<std::size_t> dirs = n.DirEdges(p);
                for (std::size_t d = 0; d < dirs.size() && !found; ++d)
                    if (static_cast<std::size_t>(mf_unsign(n.mEdgeToUkv[dirs[d]])) == k &&
                        kvdir[d] == 1) {
                        table[k] = kvs[p][d];
                        found = true;
                    }
            }
        }
        n.mKvs = std::move(table);
        n.mPatchForm = false;
        n.mPatchData.clear();
        n.KnotVectors();
        n.BuildNcMasters();
        n.Offsets();
        n.BuildNcSlots();
    } catch (const ReadError& err) {
        throw as_write_error(err);
    }
    for (std::size_t p = 0; p < kvs.size(); ++p)
        for (std::size_t d = 0; d < kvs[p].size(); ++d) {
            const MfKnotVector& have = kvs[p][d];
            const MfKnotVector& want = n.mCompr[p][d];
            double scale = 1.0, diff = 0.0;
            for (double k : want.mKnots)
                scale = std::max(scale, std::abs(k));
            bool same = have.mOrder == want.mOrder && have.mKnots.size() == want.mKnots.size();
            for (std::size_t i = 0; same && i < have.mKnots.size(); ++i)
                diff = std::max(diff, std::abs(have.mKnots[i] - want.mKnots[i]));
            if (!same || diff > 1e-12 * scale)
                mf_nurbs_bad("patch " + std::to_string(p) + " disagrees in direction " +
                             std::to_string(d) + " with the knot vector its edge shares");
        }

    // Scatter every patch's rows into MFEM's numbering; a control point two
    // patches share must agree.
    const auto ndofs = static_cast<std::size_t>(n.NumDofs());
    const std::size_t sdim = rInfo.mPatches[0].mControlPoints.Shape()[1];
    const std::size_t nfields = rInfo.mFieldNames.size();
    rCols.assign(nfields, 0);
    for (std::size_t k = 0; k < nfields; ++k)
        rCols[k] = rInfo.mPatches[0].mFields[k].Shape()[1];
    const double nan = std::numeric_limits<double>::quiet_NaN();
    std::vector<std::vector<double>> tables;
    tables.emplace_back(ndofs * (sdim + 1), nan);
    for (std::size_t k = 0; k < nfields; ++k)
        tables.emplace_back(ndofs * rCols[k], nan);
    std::vector<std::size_t> cols = {sdim + 1};
    cols.insert(cols.end(), rCols.begin(), rCols.end());
    for (std::size_t p = 0; p < rInfo.mPatches.size(); ++p) {
        const NurbsPatch& patch = rInfo.mPatches[p];
        const detail::DoubleView xyz(patch.mControlPoints);
        const detail::DoubleView w(patch.mWeights);
        std::vector<std::optional<detail::DoubleView>> fv(nfields);
        for (std::size_t k = 0; k < nfields; ++k)
            fv[k].emplace(patch.mFields[k]);
        const MfPatchMap m = n.PatchMap(p, true);
        std::int64_t cnt[3] = {1, 1, 1};
        for (std::size_t d = 0; d < n.mCompr[p].size(); ++d)
            cnt[d] = static_cast<std::int64_t>(n.mCompr[p][d].mNumCp);
        std::size_t r = 0;
        std::vector<double> row;
        for (std::int64_t kk = 0; kk < cnt[2]; ++kk)
            for (std::int64_t j = 0; j < cnt[1]; ++j)
                for (std::int64_t i = 0; i < cnt[0]; ++i, ++r) {
                    const std::int64_t idx[3] = {i, j, kk};
                    const auto g = static_cast<std::size_t>(m.At(idx, n.mDim));
                    for (std::size_t q = 0; q < tables.size(); ++q) {
                        row.assign(cols[q], 0.0);
                        if (q == 0) {
                            for (std::size_t c = 0; c < sdim; ++c)
                                row[c] = xyz[r * sdim + c];
                            row[sdim] = w[r];
                        } else {
                            for (std::size_t c = 0; c < cols[q]; ++c)
                                row[c] = (*fv[q - 1])[r * cols[q] + c];
                        }
                        double* dst = tables[q].data() + g * cols[q];
                        if (std::isnan(dst[0])) {
                            std::copy(row.begin(), row.end(), dst);
                            continue;
                        }
                        for (std::size_t c = 0; c < cols[q]; ++c)
                            if (std::abs(dst[c] - row[c]) > 1e-12 * std::max(1.0, std::abs(row[c])))
                                mf_nurbs_bad("patch " + std::to_string(p) +
                                             " disagrees with a neighbour on a control point "
                                             "they share");
                    }
                }
    }
    n.mWeights.resize(ndofs);
    n.mNodes.resize(ndofs * sdim);
    for (std::size_t g = 0; g < ndofs; ++g) {
        for (std::size_t c = 0; c < sdim; ++c)
            n.mNodes[g * sdim + c] = tables[0][g * (sdim + 1) + c];
        n.mWeights[g] = tables[0][g * (sdim + 1) + sdim];
    }
    n.mHasNodes = true;
    n.mSpace = MfSpace{};
    n.mSpace.mKind = MfSpace::Nurbs;
    n.mSpace.mCollection = mf_nurbs_collection(n);
    n.mSpace.mVDim = static_cast<int>(sdim);
    n.mSpace.mOrdering = 1;
    rFields.assign(tables.begin() + 1, tables.end());
    return n;
}

// The global form of `rN` as MFEM writes it (`NURBSExtension::Print` and the
// NURBS nodes), the twin of `_nurbs_text`.
std::string mf_nurbs_text(const MfNurbs& rN) {
    std::string out = rN.mNcPatch ? "MFEM NURBS NC-patch mesh v1.0\n" : "MFEM NURBS mesh v1.0\n";
    out += detail::provenance_render_lines(detail::SlotTier::Block, "# ");
    out += "\ndimension\n" + std::to_string(rN.mDim) + "\n\nelements\n" +
           std::to_string(rN.mPatches.size()) + "\n";
    const auto append_rows = [&](const std::vector<MfElement>& rRows, bool NcElems) {
        for (const MfElement& el : rRows) {
            if (NcElems)
                out += "0 " + std::to_string(el.mAttribute) + " " + std::to_string(el.mGeom) + " 0";
            else
                out += std::to_string(el.mAttribute) + " " + std::to_string(el.mGeom);
            for (std::int64_t v : el.mVertices)
                out += " " + std::to_string(v);
            out += '\n';
        }
    };
    append_rows(rN.mPatches, rN.mNcPatch);
    out += "\nboundary\n" + std::to_string(rN.mBPatches.size()) + "\n";
    append_rows(rN.mBPatches, false);
    if (rN.mNcPatch) {
        if (!rN.mVertexToKnotSpan.empty()) {
            out += "\nvertex_to_knotspan\n" + std::to_string(rN.mVertexToKnotSpan.size()) + "\n";
            for (const auto& row : rN.mVertexToKnotSpan) {
                for (std::size_t c = 0; c < row.size(); ++c) {
                    if (c)
                        out += ' ';
                    out += std::to_string(row[c]);
                }
                out += '\n';
            }
        }
        if (!rN.mNcCoords.empty() && rN.mNcSpaceDim > 0) {
            const auto sd = static_cast<std::size_t>(rN.mNcSpaceDim);
            out += "\ncoordinates\n" + std::to_string(rN.mNumTopoVertices) + "\n" +
                   std::to_string(rN.mNcSpaceDim) + "\n";
            for (std::size_t v = 0; v < rN.mNumTopoVertices; ++v) {
                for (std::size_t c = 0; c < sd; ++c) {
                    if (c)
                        out += ' ';
                    mf_append_real(out, rN.mNcCoords[v * sd + c]);
                }
                out += '\n';
            }
        } else {
            out += "\nvertices\n" + std::to_string(rN.mNumTopoVertices) + "\n";
        }
        out += "\nedges\n" + std::to_string(rN.mEdgeRows.size()) + "\n";
        for (const auto& e : rN.mEdgeRows)
            out += std::to_string(e[0]) + " " + std::to_string(e[1]) + " " + std::to_string(e[2]) +
                   "\n";
        out += "\nknotvectors\n" + std::to_string(rN.mKvs.size()) + "\n";
    } else {
        out += "\nedges\n" + std::to_string(rN.mEdgeRows.size()) + "\n";
        for (const auto& e : rN.mEdgeRows)
            out += std::to_string(e[0]) + " " + std::to_string(e[1]) + " " + std::to_string(e[2]) +
                   "\n";
        out += "\nvertices\n" + std::to_string(rN.mNumTopoVertices) + "\n\nknotvectors\n" +
               std::to_string(rN.mKvs.size()) + "\n";
    }
    for (const MfKnotVector& kv : rN.mKvs) {
        out += std::to_string(kv.mOrder) + " " + std::to_string(kv.mNumCp);
        for (double k : kv.mKnots) {
            out += ' ';
            mf_append_real(out, k);
        }
        out += '\n';
    }
    if (rN.mNcPatch)
        out += "\nspacing\n0\n";
    out += "\nweights\n";
    for (double w : rN.mWeights) {
        mf_append_real(out, w);
        out += '\n';
    }
    const auto sdim = static_cast<std::size_t>(rN.mSpace.mVDim);
    out += "\nFiniteElementSpace\nFiniteElementCollection: " + rN.mSpace.mCollection +
           "\nVDim: " + std::to_string(sdim) + "\nOrdering: 1\n\n";
    for (std::size_t g = 0; g * sdim < rN.mNodes.size(); ++g) {
        for (std::size_t c = 0; c < sdim; ++c) {
            if (c)
                out += ' ';
            mf_append_real(out, rN.mNodes[g * sdim + c]);
        }
        out += '\n';
    }
    if (rN.mNcPatch)
        out += "mfem_mesh_end\n";
    return out;
}

// The NURBS grid functions a side channel's fields are, on the mesh's own space.
std::vector<MfGridData> mf_nurbs_grid_data(const NurbsInfo& rInfo, const MfNurbs& rN,
                                           const std::vector<std::vector<double>>& rFields,
                                           const std::vector<std::size_t>& rCols) {
    std::vector<MfGridData> gfs;
    for (std::size_t k = 0; k < rFields.size(); ++k) {
        MfGridData g;
        g.mName = rInfo.mFieldNames[k];
        g.mSpace.mKind = MfSpace::Nurbs;
        g.mSpace.mCollection = rN.mSpace.mCollection;
        g.mSpace.mVDim = static_cast<int>(rCols[k]);
        g.mSpace.mOrdering = 1;
        g.mValues = rFields[k];
        gfs.push_back(std::move(g));
    }
    return gfs;
}

// Throws unless `rMesh` is what reading the side channel's NURBS mesh gives:
// the points, the element cells and the fields still present.
void mf_nurbs_match(const Mesh& rMesh, const Mesh& rExpected,
                    const std::vector<std::string>& rNames) {
    const auto mismatch = [](const std::string& rWhat) {
        throw WriteError(std::string("MFEM NURBS writer: ") + kMfNurbsMismatch + " (" + rWhat +
                         "); write with nurbs=False to write the sampled cells");
    };
    const auto close = [](const NDArray& rA, const NDArray& rB) {
        if (rA.Size() != rB.Size())
            return false;
        const detail::DoubleView a(rA);
        const detail::DoubleView b(rB);
        double scale = 1.0, diff = 0.0;
        for (std::size_t i = 0; i < rB.Size(); ++i) {
            scale = std::max(scale, std::abs(b[i]));
            diff = std::max(diff, std::abs(a[i] - b[i]));
        }
        return diff <= 1e-9 * scale;
    };
    if (rMesh.PointDim() != rExpected.PointDim() || !close(rMesh.Points(), rExpected.Points()))
        mismatch("its points differ");
    bool cells = rMesh.NumCellBlocks() >= 1 && rExpected.NumCellBlocks() >= 1;
    if (cells) {
        const auto a = rMesh.Cells(0);
        const auto b = rExpected.Cells(0);
        cells = a.Type() == b.Type() && !a.IsRagged() && a.NumCells() == b.NumCells() &&
                a.NodesPerCell() == b.NodesPerCell() && a.Conn().Size() == b.Conn().Size();
        if (cells) {
            const detail::Int64View ca(a.Conn());
            const detail::Int64View cb(b.Conn());
            for (std::size_t i = 0; cells && i < a.Conn().Size(); ++i)
                cells = ca[i] == cb[i];
        }
    }
    if (!cells)
        mismatch("its element cells differ");
    for (const std::string& name : rNames)
        if (rMesh.HasPointData(name) && !close(rMesh.PointData(name), rExpected.PointData(name)))
            mismatch("its point data '" + name + "' differs");
}

}  // namespace

void write_mfem(const std::string& rPath, const Mesh& rMesh) {
    write_mfem(rPath, rMesh, false);
}

void write_mfem(const std::string& rPath, const Mesh& rMesh, bool GridFunctions) {
    const std::size_t pdim = rMesh.PointDim();
    if (pdim < 1 || pdim > 3)
        throw WriteError("MFEM mesh writer: points of dimension " + std::to_string(pdim) +
                         " (1, 2 or 3)");
    const auto& geoms = mf_geoms();

    // --- classify cells --------------------------------------------------------
    int dim = -1;
    std::vector<int> block_geom(rMesh.NumCellBlocks(), -1);
    // `triangle10`, `tetra20`, ... are Lagrange cells in Gmsh's node order.
    std::vector<lagrange::FixedLagrange> fixed(rMesh.NumCellBlocks());
    std::set<std::string> dropped;
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const auto cb = rMesh.Cells(b);
        const std::string& type = cb.Type();
        const bool is_fixed = !cb.IsRagged() && lagrange::fixed_lagrange(type, fixed[b]);
        int g = -1;
        if (is_fixed)
            g = fixed[b].mVtkType - 67;
        else if (!cb.IsRagged())
            g = mf_geom_of_type(type);
        // A pyramid has no quadratic type here.
        const char* const quadratic_type =
            g >= 0 ? geoms[static_cast<std::size_t>(g)].mQuadratic : nullptr;
        const bool known =
            g >= 0 && (is_fixed || type == geoms[static_cast<std::size_t>(g)].mLinear ||
                       (quadratic_type && type == quadratic_type) || type == "quad8" ||
                       type == "hexahedron20" || type == "wedge15" || type == "pyramid13" ||
                       type == "pyramid14" || type.starts_with("VTK_LAGRANGE_"));
        block_geom[b] = known ? g : -1;
        if (known && cb.NumCells())
            dim = std::max(dim, geoms[static_cast<std::size_t>(g)].mDim);
    }
    if (dim < 1)
        throw WriteError("MFEM mesh writer: no cells MFEM can hold as elements");
    if (pdim < static_cast<std::size_t>(dim))
        throw WriteError("MFEM mesh writer: " + std::to_string(pdim) + "-D points for " +
                         std::to_string(dim) + "-D cells");
    // Types MFEM names but not at the right dimension, and unknown types.
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const int g = block_geom[b];
        if (g < 0 || (geoms[static_cast<std::size_t>(g)].mDim != dim &&
                      geoms[static_cast<std::size_t>(g)].mDim != dim - 1)) {
            if (rMesh.Cells(b).NumCells())
                dropped.insert(std::string(rMesh.Cells(b).Type()));
            block_geom[b] = -1;
        }
    }

    // mfem:attribute, then cell regions, then 1.
    const bool has_attr = rMesh.HasCellData("mfem:attribute");
    std::vector<std::size_t> block_start(rMesh.NumCellBlocks() + 1, 0);
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b)
        block_start[b + 1] = block_start[b] + rMesh.Cells(b).NumCells();
    const std::size_t ncells = block_start.back();
    std::vector<int> cell_dim(ncells, -1);
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b)
        if (block_geom[b] >= 0)
            for (std::size_t g = block_start[b]; g < block_start[b + 1]; ++g)
                cell_dim[g] = geoms[static_cast<std::size_t>(block_geom[b])].mDim;
    std::vector<std::int64_t> attr(ncells, 0);
    if (has_attr) {
        for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
            const detail::Int64View a(rMesh.CellData("mfem:attribute", b));
            for (std::size_t r = 0; r < rMesh.Cells(b).NumCells(); ++r)
                attr[block_start[b] + r] = a[r];
        }
    }
    // Regions: tags become attributes where mfem:attribute is absent; other
    // named regions become attribute sets.
    std::set<std::int64_t> used_attr[2];
    for (std::size_t g = 0; g < ncells; ++g)
        if (attr[g] > 0 && cell_dim[g] >= 0)
            used_attr[cell_dim[g] == dim ? 0 : 1].insert(attr[g]);
    struct NamedSet {
        std::string mName;
        std::vector<std::int64_t> mCells;
    };
    std::vector<NamedSet> named[2];
    std::int64_t next_attr[2] = {1, 1};
    auto fresh_attr = [&](int Which) {
        while (used_attr[Which].count(next_attr[Which]))
            ++next_attr[Which];
        used_attr[Which].insert(next_attr[Which]);
        return next_attr[Which];
    };
    struct SideSet {
        std::int64_t mAttribute;  // 0: a fresh one
        std::vector<std::pair<std::int64_t, std::int64_t>> mFacets;
        std::ptrdiff_t mSet;  // its entry in named[1], or -1
    };
    std::vector<SideSet> sides;
    for (std::size_t r = 0; r < rMesh.NumRegions(); ++r) {
        const Region& reg = rMesh.Region(r);
        const std::int64_t* e = reg.Entries();
        if (reg.mKind == RegionKind::Point)
            continue;
        std::int64_t id = 0;
        const bool generated = mf_generated_name(reg.mName, "attribute_", id) ||
                               mf_generated_name(reg.mName, "boundary_", id);
        if (reg.mKind == RegionKind::Side) {
            SideSet side{generated ? id : reg.mTag, {}, -1};
            for (std::size_t j = 0; j < reg.NumEntries(); ++j)
                side.mFacets.emplace_back(e[2 * j], e[2 * j + 1]);
            if (side.mAttribute <= 0 || used_attr[1].count(side.mAttribute))
                side.mAttribute = 0;
            else
                used_attr[1].insert(side.mAttribute);
            if (!generated) {
                side.mSet = static_cast<std::ptrdiff_t>(named[1].size());
                named[1].push_back({reg.mName, {}});  // filled once the attribute is known
            }
            sides.push_back(std::move(side));
            continue;
        }
        std::vector<std::int64_t> cells(e, e + reg.NumEntries());
        if (!has_attr) {
            // The region's cells of each kind take its tag (or a fresh id) when
            // no earlier region gave them one.
            for (int which = 0; which < 2; ++which) {
                bool any = false;
                for (std::int64_t c : cells) {
                    const std::size_t g = static_cast<std::size_t>(c);
                    if (g < ncells && cell_dim[g] == (which == 0 ? dim : dim - 1) && attr[g] == 0)
                        any = true;
                }
                if (!any)
                    continue;
                std::int64_t a = generated ? id : reg.mTag;
                if (a <= 0 || used_attr[which].count(a))
                    a = fresh_attr(which);
                else
                    used_attr[which].insert(a);
                for (std::int64_t c : cells) {
                    const std::size_t g = static_cast<std::size_t>(c);
                    if (g < ncells && cell_dim[g] == (which == 0 ? dim : dim - 1) && attr[g] == 0)
                        attr[g] = a;
                }
            }
        }
        if (!generated) {
            std::vector<std::int64_t> el, bd;
            for (std::int64_t c : cells) {
                const std::size_t g = static_cast<std::size_t>(c);
                if (g < ncells && cell_dim[g] == dim)
                    el.push_back(c);
                else if (g < ncells && cell_dim[g] == dim - 1)
                    bd.push_back(c);
            }
            if (!el.empty())
                named[0].push_back({reg.mName, el});
            if (!bd.empty())
                named[1].push_back({reg.mName, bd});
        }
    }
    // Cells outside every region: 1, or a number no region has.
    std::int64_t rest[2] = {has_attr ? 1 : 0, has_attr ? 1 : 0};
    for (std::size_t g = 0; g < ncells; ++g)
        if (cell_dim[g] >= 0 && attr[g] <= 0) {
            const int which = cell_dim[g] == dim ? 0 : 1;
            if (rest[which] == 0)
                rest[which] = fresh_attr(which);
            attr[g] = rest[which];
        }
    // A set holds whole attributes: where a region cuts one, its part gets another.
    for (int which = 0; which < 2; ++which) {
        std::unordered_map<std::int64_t, std::size_t> total;
        for (std::size_t g = 0; g < ncells; ++g)
            if (cell_dim[g] == (which == 0 ? dim : dim - 1))
                ++total[attr[g]];
        for (const NamedSet& r_set : named[which]) {
            std::unordered_map<std::int64_t, std::size_t> held;
            for (const std::int64_t c : r_set.mCells)
                ++held[attr[static_cast<std::size_t>(c)]];
            std::unordered_map<std::int64_t, std::int64_t> cut;
            bool warned = false;
            for (const std::int64_t c : r_set.mCells) {
                std::int64_t& r_attr = attr[static_cast<std::size_t>(c)];
                const auto it = held.find(r_attr);
                if (it == held.end() || it->second == total[r_attr])
                    continue;
                if (has_attr) {
                    if (!warned)
                        log::warn(
                            "MFEM mesh writer: region '{}' cuts the cells of an mfem:attribute; "
                            "its attribute set holds them all",
                            r_set.mName);
                    warned = true;
                    continue;
                }
                auto [entry, first] = cut.try_emplace(r_attr, 0);
                if (first)
                    entry->second = fresh_attr(which);
                r_attr = entry->second;
            }
            for (const auto& [from, to] : cut) {
                total[to] = held[from];
                total[from] -= held[from];
            }
        }
    }

    // --- output cells -------------------------------------------------------------
    std::vector<MfOutCell> elements, boundary;
    bool quadratic = false, has_pyramid = false;
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const int g = block_geom[b];
        if (g < 0)
            continue;
        const auto cb = rMesh.Cells(b);
        std::string type = cb.Type();
        std::vector<int> order;
        if (fixed[b].mOrder > 0) {
            type = "VTK_LAGRANGE_" + type;
            order = lagrange::gmsh_to_vtk_order(fixed[b].mShape, fixed[b].mOrder);
        }
        const detail::Int64View conn(cb.Conn());
        const std::size_t k = cb.NodesPerCell();
        quadratic = quadratic || k > geoms[static_cast<std::size_t>(g)].mNumVertices;
        has_pyramid = has_pyramid || g == 7;
        for (std::size_t r = 0; r < cb.NumCells(); ++r) {
            MfOutCell c{g, attr[block_start[b] + r], block_start[b] + r, {}, type};
            for (std::size_t j = 0; j < k; ++j)
                c.mNodes.push_back(
                    conn[r * k + (order.empty() ? j : static_cast<std::size_t>(order[j]))]);
            (geoms[static_cast<std::size_t>(g)].mDim == dim ? elements : boundary)
                .push_back(std::move(c));
        }
    }
    // Side regions: each facet one more boundary element.
    std::size_t bad_facets = 0;
    for (SideSet& side : sides) {
        if (side.mAttribute <= 0)
            side.mAttribute = fresh_attr(1);
        if (side.mSet >= 0)
            named[1][static_cast<std::size_t>(side.mSet)].mCells = {-side.mAttribute};
        for (const auto& [cell, facet] : side.mFacets) {
            CellType ft = CellType::Custom;
            std::vector<std::int64_t> nodes;
            if (!detail::facet_nodes(rMesh, cell, facet, ft, nodes)) {
                ++bad_facets;
                continue;
            }
            const std::string type = cell_type_name(ft);
            const int g = mf_geom_of_type(type);
            if (g < 0 || geoms[static_cast<std::size_t>(g)].mDim != dim - 1) {
                ++bad_facets;
                continue;
            }
            quadratic = quadratic || nodes.size() > geoms[static_cast<std::size_t>(g)].mNumVertices;
            boundary.push_back({g, side.mAttribute, static_cast<std::size_t>(-1), nodes, type});
        }
    }
    // VTK Lagrange cells: the whole mesh is written with order-p H1 nodes, p
    // the highest order among its cells; linear and complete quadratic cells
    // are evaluated at those nodes too, serendipity cells from their corners.
    int high = 0;
    std::size_t serendipity = 0;
    for (const auto* list : {&elements, &boundary})
        for (const MfOutCell& c : *list)
            if (c.mType.starts_with("VTK_LAGRANGE_"))
                high = std::max(high, mf_cell_order(c.mGeom, c.mNodes.size()));
    if (high > 0) {
        for (const auto* list : {&elements, &boundary})
            for (const MfOutCell& c : *list) {
                const int q = mf_cell_order(c.mGeom, c.mNodes.size());
                if (q < 0)
                    ++serendipity;
                high = std::max(high, q);
            }
        quadratic = false;
    }
    if ((quadratic || high > 1) && has_pyramid) {
        log::warn(
            "MFEM mesh writer: MFEM order-{} meshes hold no pyramids here; writing "
            "corners only",
            high > 1 ? high : 2);
        detail::provenance_note("high-order-dropped",
                                "a mesh with pyramids is written with linear MFEM cells");
        quadratic = false;
        high = 0;
    }
    if (high == 1)
        high = 0;  // order-1 Lagrange cells are their corners
    if (high > 0 && serendipity) {
        log::warn(
            "MFEM mesh writer: {} serendipity cell(s) in an order-{} mesh are placed "
            "from their corners",
            serendipity, high);
        detail::provenance_note("high-order-dropped",
                                "serendipity cells in a Lagrange mesh are written from corners");
    }
    for (const std::string& t : dropped) {
        log::warn("MFEM mesh writer: '{}' cells are neither elements nor boundary; dropped", t);
        detail::provenance_note("cells-dropped", "'" + t + "' cells have no MFEM equivalent here");
    }
    std::size_t point_regions = 0;
    for (std::size_t r = 0; r < rMesh.NumRegions(); ++r)
        if (rMesh.Region(r).mKind == RegionKind::Point)
            ++point_regions;
    if (point_regions) {
        log::warn("MFEM mesh writer: MFEM has no node sets; {} point region(s) dropped",
                  point_regions);
        detail::provenance_note("regions-dropped", std::to_string(point_regions) +
                                                       " point region(s) have no MFEM equivalent");
    }
    if (bad_facets) {
        log::warn("MFEM mesh writer: {} side region entr(ies) name no facet and were dropped",
                  bad_facets);
        detail::provenance_note("regions-dropped",
                                std::to_string(bad_facets) + " side region entries name no facet");
    }

    // --- vertices ----------------------------------------------------------------
    // Linear: every point is a vertex. Quadratic: the corners only, renumbered.
    const std::size_t npts = rMesh.NumPoints();
    std::vector<std::int64_t> vertex_of(npts, -1);
    std::vector<std::int64_t> vertex_point;
    auto corners_of = [&](const MfOutCell& c) {
        return geoms[static_cast<std::size_t>(c.mGeom)].mNumVertices;
    };
    if (!quadratic && high == 0) {
        bool all_corners = true;
        for (const auto* list : {&elements, &boundary})
            for (const MfOutCell& c : *list)
                if (c.mNodes.size() > corners_of(c))
                    all_corners = false;
        if (all_corners) {
            for (std::size_t p = 0; p < npts; ++p) {
                vertex_of[p] = static_cast<std::int64_t>(p);
                vertex_point.push_back(static_cast<std::int64_t>(p));
            }
        }
    }
    if (vertex_point.empty()) {
        std::vector<bool> is_corner(npts, false);
        for (const auto* list : {&elements, &boundary})
            for (const MfOutCell& c : *list)
                for (std::size_t j = 0; j < corners_of(c); ++j)
                    is_corner[static_cast<std::size_t>(c.mNodes[j])] = true;
        for (std::size_t p = 0; p < npts; ++p)
            if (is_corner[p]) {
                vertex_of[p] = static_cast<std::int64_t>(vertex_point.size());
                vertex_point.push_back(static_cast<std::int64_t>(p));
            }
    }
    // MFEM vertex lists.
    auto mfem_vertices = [&](const MfOutCell& c) {
        std::vector<std::int64_t> v(corners_of(c));
        for (std::size_t j = 0; j < v.size(); ++j)
            v[mf_vtk_corner(c.mGeom, j)] = vertex_of[static_cast<std::size_t>(c.mNodes[j])];
        return v;
    };

    // --- attribute sets -------------------------------------------------------------
    std::vector<std::pair<std::string, std::vector<std::int64_t>>> sets[2];
    for (int which = 0; which < 2; ++which) {
        for (const NamedSet& s : named[which]) {
            std::set<std::int64_t> attrs;
            for (std::int64_t c : s.mCells) {
                if (c < 0)
                    attrs.insert(-c);
                else
                    attrs.insert(attr[static_cast<std::size_t>(c)]);
            }
            if (attrs.empty())
                continue;
            sets[which].emplace_back(s.mName,
                                     std::vector<std::int64_t>(attrs.begin(), attrs.end()));
        }
    }
    const bool v13 = !sets[0].empty() || !sets[1].empty();

    // --- numbering and dof weights (quadratic) -------------------------------
    std::vector<MfElement> numbered;
    numbered.reserve(elements.size());
    for (const MfOutCell& c : elements)
        numbered.push_back({c.mAttribute, c.mGeom, mfem_vertices(c), 0});
    const std::size_t nv = vertex_point.size();
    MfNumbering numbering;
    std::vector<MfWeights> dof_weights;
    if (quadratic) {
        numbering = mf_number(numbered, dim, nv);
        dof_weights.resize(numbering.Size());
        std::vector<bool> exact(numbering.Size(), false);
        for (std::size_t v = 0; v < nv; ++v) {
            dof_weights[v] = {{vertex_point[v], 1.0}};
            exact[v] = true;
        }
        auto visit = [&](const MfOutCell& c, std::int64_t Element) {
            // The quadratic type whose slots this cell's nodes follow.
            std::string full = geoms[static_cast<std::size_t>(c.mGeom)].mQuadratic;
            const std::size_t nc = corners_of(c);
            const auto& slots = mf_slots(full);
            std::vector<std::int64_t> corner(nc);
            for (std::size_t j = 0; j < nc; ++j)
                corner[j] = vertex_of[static_cast<std::size_t>(c.mNodes[j])];
            for (std::size_t s = 0; s < slots.size(); ++s) {
                std::vector<std::int64_t> sv;
                for (int q : slots[s])
                    sv.push_back(corner[static_cast<std::size_t>(q)]);
                const std::int64_t dof = mf_slot_dof(numbering, dim, sv, nc, Element);
                if (dof < 0 || exact[static_cast<std::size_t>(dof)])
                    continue;
                const std::size_t slot_node = nc + s;
                if (slot_node < c.mNodes.size()) {
                    dof_weights[static_cast<std::size_t>(dof)] = {{c.mNodes[slot_node], 1.0}};
                    exact[static_cast<std::size_t>(dof)] = true;
                } else if (dof_weights[static_cast<std::size_t>(dof)].empty() ||
                           c.mNodes.size() > nc) {
                    dof_weights[static_cast<std::size_t>(dof)] = mf_centre(c, slots[s]);
                    if (c.mNodes.size() > nc)
                        exact[static_cast<std::size_t>(dof)] = true;
                }
            }
        };
        for (std::size_t e = 0; e < elements.size(); ++e)
            visit(elements[e], static_cast<std::int64_t>(e));
        for (const MfOutCell& c : boundary)
            visit(c, -1);
        // Anything no cell placed: the average of its vertices.
        for (std::size_t d = 0; d < numbering.Size(); ++d)
            if (dof_weights[d].empty())
                for (std::int64_t v : numbering.mNodeKeys[d])
                    dof_weights[d].emplace_back(
                        vertex_point[static_cast<std::size_t>(v)],
                        1.0 / static_cast<double>(numbering.mNodeKeys[d].size()));
    }

    // Order-p H1 dofs (VTK Lagrange meshes): each element evaluated at its dofs'
    // positions, a dof shared by several taking the first's value.
    MfFile hf;
    MfEntities hent;
    MfDofs hdofs;
    std::vector<std::vector<std::pair<std::size_t, std::size_t>>> high_map;  // per element
    std::map<std::pair<int, int>, std::vector<double>> matrices;             // (geom, cell order)
    std::vector<const std::vector<double>*> high_matrix;                     // per element
    if (high > 0) {
        hf.mDim = dim;
        hf.mNumVertices = nv;
        hf.mElements = numbered;
        hent = mf_entities(numbered, dim);
        hdofs = mf_dofs(hf, hent, high, MfSpace::Gll);
        std::map<int, std::pair<std::vector<MfPos>, MfPosIndex>> canon;
        std::vector<bool> taken(hdofs.mSize, false);
        std::vector<std::pair<std::size_t, MfPos>> dofs;
        high_map.resize(elements.size());
        for (std::size_t e = 0; e < elements.size(); ++e) {
            const MfOutCell& c = elements[e];
            auto cit = canon.find(c.mGeom);
            if (cit == canon.end()) {
                MfPosIndex index;
                std::vector<MfPos> pos = mf_canonical(c.mGeom, dim, hdofs, index);
                cit =
                    canon.emplace(c.mGeom, std::make_pair(std::move(pos), std::move(index))).first;
            }
            const int q = std::max(1, mf_cell_order(c.mGeom, c.mNodes.size()));
            const auto mkey = std::make_pair(c.mGeom, q);
            if (!matrices.count(mkey))
                matrices[mkey] = lagrange::interpolation_matrix(
                    mf_shape(c.mGeom), q, mf_vtk_positions(c.mGeom, q), cit->second.first);
            mf_element_dofs(numbered[e], dim, &hent, hdofs, e, dofs);
            for (const auto& [dof, pos] : dofs) {
                if (taken[dof])
                    continue;
                const std::size_t k = cit->second.second.Find(pos);
                if (k >= cit->second.first.size())
                    throw WriteError("MFEM mesh writer: a node of element " + std::to_string(e) +
                                     " matches no degree of freedom");
                taken[dof] = true;
                high_map[e].emplace_back(dof, k);
            }
        }
        high_matrix.resize(elements.size());
        for (std::size_t e = 0; e < elements.size(); ++e) {
            const MfOutCell& c = elements[e];
            const int q = std::max(1, mf_cell_order(c.mGeom, c.mNodes.size()));
            high_matrix[e] = &matrices.at(std::make_pair(c.mGeom, q));
        }
    }
    // The order-p dof values of one point array (row-major, dofs x Cols).
    auto high_values = [&](const NDArray& rData, std::size_t Cols) {
        std::vector<double> out(hdofs.mSize * Cols, 0.0);
        const detail::DoubleView data(rData);
        for (std::size_t e = 0; e < elements.size(); ++e) {
            const MfOutCell& c = elements[e];
            const std::size_t n = c.mNodes.size();
            const int q = std::max(1, mf_cell_order(c.mGeom, n));
            const std::size_t used = q == 1 ? corners_of(c) : n;
            for (const auto& [dof, k] : high_map[e]) {
                const double* row = high_matrix[e]->data() + k * used;
                for (std::size_t col = 0; col < Cols; ++col) {
                    double v = 0.0;
                    for (std::size_t m = 0; m < used; ++m)
                        v += row[m] * data[static_cast<std::size_t>(c.mNodes[m]) * Cols + col];
                    out[dof * Cols + col] = v;
                }
            }
        }
        return out;
    };

    // --- data --------------------------------------------------------------------
    const std::size_t data_arrays =
        rMesh.NumPointData() + rMesh.NumCellData() - (has_attr ? 1 : 0) + rMesh.NumFieldData();
    if (!GridFunctions && data_arrays) {
        log::warn("MFEM mesh writer: data arrays are dropped (write grid functions to keep them)");
        detail::provenance_note("data-dropped", "an MFEM mesh holds no data arrays");
    } else if (GridFunctions && rMesh.NumFieldData()) {
        log::warn("MFEM mesh writer: field data has no grid function; dropped");
        detail::provenance_note("data-dropped", "field data has no MFEM grid function");
    }

    // --- mesh file ---------------------------------------------------------------
    auto f = detail::make_classic_ofstream(rPath, std::ios::binary);
    if (!f)
        throw WriteError("Could not open file for writing: " + rPath);
    std::string out = v13 ? "MFEM mesh v1.3\n" : "MFEM mesh v1.0\n";
    out += detail::provenance_render_lines(detail::SlotTier::Block, "# ");
    out += "\ndimension\n" + std::to_string(dim) + "\n\nelements\n" +
           std::to_string(elements.size()) + "\n";
    auto append_cells = [&](const std::vector<MfOutCell>& rList) {
        for (const MfOutCell& c : rList) {
            out += std::to_string(c.mAttribute) + " " + std::to_string(c.mGeom);
            for (std::int64_t v : mfem_vertices(c))
                out += " " + std::to_string(v);
            out += '\n';
        }
    };
    auto append_sets =
        [&](const std::vector<std::pair<std::string, std::vector<std::int64_t>>>& rSets) {
            out += std::to_string(rSets.size()) + "\n";
            for (const auto& [name, attrs] : rSets) {
                out += mf_quote(name) + " " + std::to_string(attrs.size());
                for (std::int64_t a : attrs)
                    out += " " + std::to_string(a);
                out += '\n';
            }
        };
    append_cells(elements);
    if (v13) {
        out += "\nattribute_sets\n";
        append_sets(sets[0]);
    }
    out += "\nboundary\n" + std::to_string(boundary.size()) + "\n";
    append_cells(boundary);
    if (v13) {
        out += "\nbdr_attribute_sets\n";
        append_sets(sets[1]);
    }
    out += "\nvertices\n" + std::to_string(nv) + "\n";
    const NDArray& pts = rMesh.Points();
    const detail::DoubleView pts_values(pts);
    auto evaluate = [&](const MfWeights& rW, const detail::DoubleView& rData, std::size_t Cols,
                        std::size_t C) {
        double sum = 0;
        for (const auto& [p, w] : rW)
            sum += w * rData[static_cast<std::size_t>(p) * Cols + C];
        return sum;
    };
    if (high > 0) {
        out += "\nnodes\nFiniteElementSpace\nFiniteElementCollection: H1_" + std::to_string(dim) +
               "D_P" + std::to_string(high) + "\nVDim: " + std::to_string(pdim) +
               "\nOrdering: 1\n\n";
        const std::vector<double> xyz = high_values(pts, pdim);
        for (std::size_t d = 0; d < hdofs.mSize; ++d) {
            for (std::size_t c = 0; c < pdim; ++c) {
                if (c)
                    out += ' ';
                mf_append_real(out, xyz[d * pdim + c]);
            }
            out += '\n';
        }
    } else if (!quadratic) {
        out += std::to_string(pdim) + "\n";
        for (std::size_t v = 0; v < nv; ++v) {
            for (std::size_t c = 0; c < pdim; ++c) {
                if (c)
                    out += ' ';
                mf_append_real(out,
                               pts_values[static_cast<std::size_t>(vertex_point[v]) * pdim + c]);
            }
            out += '\n';
        }
    } else {
        out += "\nnodes\nFiniteElementSpace\nFiniteElementCollection: H1_" + std::to_string(dim) +
               "D_P2\nVDim: " + std::to_string(pdim) + "\nOrdering: 1\n\n";
        for (std::size_t d = 0; d < numbering.Size(); ++d) {
            for (std::size_t c = 0; c < pdim; ++c) {
                if (c)
                    out += ' ';
                mf_append_real(out, evaluate(dof_weights[d], pts_values, pdim, c));
            }
            out += '\n';
        }
    }
    if (v13)
        out += "\nmfem_mesh_end\n";
    f << out;
    if (!f)
        throw WriteError("MFEM mesh writer: failed writing " + rPath);
    if (!GridFunctions)
        return;

    // --- grid functions ------------------------------------------------------------
    namespace fs = std::filesystem;
    const fs::path mesh_path(rPath);
    const std::string stem = (mesh_path.parent_path() / mesh_path.stem()).string();
    const int order = high > 0 ? high : (quadratic ? 2 : 1);
    const std::size_t ndofs = high > 0 ? hdofs.mSize : (quadratic ? numbering.Size() : nv);
    auto open_gf = [&](const std::string& rName) {
        const std::string path = stem + "." + mf_sanitise(rName) + ".gf";
        auto g = detail::make_classic_ofstream(path, std::ios::binary);
        if (!g)
            throw WriteError("Could not open file for writing: " + path);
        return g;
    };
    for (const std::string& name : rMesh.PointDataNames()) {
        const NDArray& a = rMesh.PointData(name);
        const std::size_t cols = a.Shape().size() > 1 ? detail::cols(a) : 1;
        const detail::DoubleView a_values(a);
        std::string text = "FiniteElementSpace\nFiniteElementCollection: H1_" +
                           std::to_string(dim) + "D_P" + std::to_string(order) +
                           "\nVDim: " + std::to_string(cols) + "\nOrdering: 1\n\n";
        const std::vector<double> hv = high > 0 ? high_values(a, cols) : std::vector<double>();
        for (std::size_t d = 0; d < ndofs; ++d) {
            for (std::size_t c = 0; c < cols; ++c) {
                if (c)
                    text += ' ';
                if (high > 0)
                    mf_append_real(text, hv[d * cols + c]);
                else if (quadratic)
                    mf_append_real(text, evaluate(dof_weights[d], a_values, cols, c));
                else
                    mf_append_real(text,
                                   a_values[static_cast<std::size_t>(vertex_point[d]) * cols + c]);
            }
            text += '\n';
        }
        auto g = open_gf(name);
        g << text;
    }
    for (const std::string& name : rMesh.CellDataNames()) {
        if (name == "mfem:attribute")
            continue;
        std::size_t cols = 1;
        for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
            const NDArray& a = rMesh.CellData(name, b);
            if (a.Shape().size() > 1)
                cols = detail::cols(a);
        }
        std::string text = "FiniteElementSpace\nFiniteElementCollection: L2_" +
                           std::to_string(dim) + "D_P0\nVDim: " + std::to_string(cols) +
                           "\nOrdering: 1\n\n";
        // One view per block of this array, made on first use.
        std::vector<std::optional<detail::DoubleView>> block_values(rMesh.NumCellBlocks());
        for (const MfOutCell& c : elements) {
            std::size_t b = 0;
            while (c.mCell >= block_start[b + 1])
                ++b;
            if (!block_values[b])
                block_values[b].emplace(rMesh.CellData(name, b));
            const detail::DoubleView& a = *block_values[b];
            for (std::size_t k = 0; k < cols; ++k) {
                if (k)
                    text += ' ';
                mf_append_real(text, a[(c.mCell - block_start[b]) * cols + k]);
            }
            text += '\n';
        }
        auto g = open_gf(name);
        g << text;
    }
}

Mesh sample_mfem_nurbs(const NurbsInfo& rInfo, NurbsInfo* pMapped) {
    mf_check_nurbs_info(rInfo);
    std::vector<std::vector<double>> fields;
    std::vector<std::size_t> cols;
    const MfNurbs n = mf_nurbs_from_info(rInfo, fields, cols);
    const std::vector<MfGridData> gfs = mf_nurbs_grid_data(rInfo, n, fields, cols);
    return mf_sample_nurbs(n, gfs, "the NURBS side channel", pMapped);
}

void write_mfem(const std::string& rPath, const Mesh& rMesh, bool GridFunctions,
                const NurbsInfo& rInfo) {
    if (rInfo.mPatches.empty()) {
        write_mfem(rPath, rMesh, GridFunctions);
        return;
    }
    mf_check_nurbs_info(rInfo);
    std::vector<std::vector<double>> fields;
    std::vector<std::size_t> cols;
    const MfNurbs n = mf_nurbs_from_info(rInfo, fields, cols);
    const std::vector<MfGridData> gfs = mf_nurbs_grid_data(rInfo, n, fields, cols);
    const Mesh expected = mf_sample_nurbs(n, gfs, "the NURBS side channel", nullptr);
    mf_nurbs_match(rMesh, expected, rInfo.mFieldNames);

    std::vector<std::string> cell_names;
    for (const std::string& name : rMesh.CellDataNames())
        if (name != "mfem:attribute")
            cell_names.push_back(name);
    if (!GridFunctions && (rMesh.NumPointData() || !cell_names.empty() || rMesh.NumFieldData())) {
        log::warn("MFEM mesh writer: data arrays are dropped (write grid functions to keep them)");
        detail::provenance_note("data-dropped", "an MFEM mesh holds no data arrays");
    } else if (GridFunctions && rMesh.NumFieldData()) {
        log::warn("MFEM mesh writer: field data has no grid function; dropped");
        detail::provenance_note("data-dropped", "field data has no MFEM grid function");
    }
    const auto is_field = [&](const std::string& rName) {
        return std::find(rInfo.mFieldNames.begin(), rInfo.mFieldNames.end(), rName) !=
               rInfo.mFieldNames.end();
    };
    if (GridFunctions)
        for (const std::string& name : rMesh.PointDataNames())
            if (!is_field(name)) {
                log::warn(
                    "MFEM NURBS writer: point data '{}' is not a field of the NURBS side "
                    "channel; dropped",
                    name);
                detail::provenance_note("data-dropped",
                                        "point data '" + name + "' has no NURBS grid function");
            }
    for (std::size_t r = 0; r < rMesh.NumRegions(); ++r) {
        const std::string& name = rMesh.Region(r).mName;
        std::int64_t id = 0;
        if (mf_generated_name(name, "attribute_", id) || mf_generated_name(name, "boundary_", id))
            continue;
        log::warn("MFEM NURBS writer: region '{}' has no place in a NURBS mesh; dropped", name);
        detail::provenance_note("regions-dropped", "region '" + name + "' (NURBS mesh)");
    }

    {
        auto f = detail::make_classic_ofstream(rPath, std::ios::binary);
        if (!f)
            throw WriteError("Could not open file for writing: " + rPath);
        f << mf_nurbs_text(n);
        if (!f)
            throw WriteError("MFEM mesh writer: failed writing " + rPath);
    }
    if (!GridFunctions)
        return;
    namespace fs = std::filesystem;
    const fs::path mesh_path(rPath);
    const std::string stem = (mesh_path.parent_path() / mesh_path.stem()).string();
    const auto write_gf = [&](const std::string& rName, const std::string& rText) {
        const std::string path = stem + "." + mf_sanitise(rName) + ".gf";
        auto g = detail::make_classic_ofstream(path, std::ios::binary);
        if (!g)
            throw WriteError("Could not open file for writing: " + path);
        g << rText;
    };
    for (const MfGridData& g : gfs) {
        if (!rMesh.HasPointData(g.mName))
            continue;
        const auto vdim = static_cast<std::size_t>(g.mSpace.mVDim);
        std::string text = "FiniteElementSpace\nFiniteElementCollection: " + g.mSpace.mCollection +
                           "\nVDim: " + std::to_string(vdim) + "\nOrdering: 1\n\n";
        for (std::size_t i = 0; i < g.mValues.size(); ++i) {
            if (i % vdim)
                text += ' ';
            mf_append_real(text, g.mValues[i]);
            if (i % vdim == vdim - 1)
                text += '\n';
        }
        write_gf(g.mName, text);
    }
    for (const std::string& name : cell_names) {
        const NDArray& a = rMesh.CellData(name, 0);
        const std::size_t cols_k = a.Shape().size() > 1 ? detail::cols(a) : 1;
        std::string text = "FiniteElementSpace\nFiniteElementCollection: L2_" +
                           std::to_string(n.mDim) + "D_P0\nVDim: " + std::to_string(cols_k) +
                           "\nOrdering: 1\n\n";
        const detail::DoubleView v(a);
        for (std::size_t i = 0; i < a.Size(); ++i) {
            if (i % cols_k)
                text += ' ';
            mf_append_real(text, v[i]);
            if (i % cols_k == cols_k - 1)
                text += '\n';
        }
        write_gf(name, text);
    }
}

}  // namespace meshioplusplus
