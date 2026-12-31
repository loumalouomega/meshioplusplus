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

#pragma once

/**
 * @file formats/mfem_internal.hpp
 * @brief Internal types and helpers shared across the MFEM format units.
 *
 * Format-private (not installed).
 */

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

namespace meshioplusplus::detail::mfem_detail {

struct MfGeom {
    const char* mLinear;
    const char* mQuadratic;  // nullptr: no order-2 support
    int mDim;
    std::size_t mNumVertices;
    std::vector<std::array<int, 2>> mEdges;
    std::vector<std::vector<int>> mFaces;
    bool mInterior;  // one order-2 interior dof when this is an element
};

using MfKey = std::vector<std::int64_t>;
using MfKeyHash = detail::SizedVectorHash;
using MfPos = detail::Vec3;

struct MfElement {
    std::int64_t mAttribute = 0;
    int mGeom = 0;
    std::vector<std::int64_t> mVertices;  // MFEM order
    std::size_t mLine = 0;
};

struct MfNumbering {
    std::size_t mNumVertices = 0;
    std::unordered_map<MfKey, std::size_t, MfKeyHash> mEdges;  // key -> dof
    std::unordered_map<MfKey, std::size_t, MfKeyHash> mFaces;  // quad faces only
    std::vector<std::int64_t> mInterior;                       // element -> dof, or -1
    std::vector<MfKey> mNodeKeys;                              // dof -> vertices it averages
    std::size_t Size() const { return mNodeKeys.size(); }
};

struct MfToken {
    std::string mText;
    std::size_t mLine;
    bool mQuoted;
};

class MfLexer {
public:
    MfLexer(std::string What, const std::string& rText) : mWhat(std::move(What)) {
        detail::TextCursor lines(rText);
        std::size_t line_no = 0;
        bool header_seen = false;
        while (!lines.AtEnd()) {
            std::string_view line = lines.Line(true);
            ++line_no;
            const std::size_t first = line.find_first_not_of(" \t");
            if (first == std::string_view::npos || line[first] == '#')
                continue;
            if (!header_seen) {
                const std::size_t last = line.find_last_not_of(" \t");
                mHeader = std::string(line.substr(first, last - first + 1));
                mHeaderLine = line_no;
                header_seen = true;
                continue;
            }
            // A few header-like lines are kept whole.
            std::string_view rest = line.substr(first);
            if (rest.starts_with("FiniteElementCollection:") || rest.starts_with("VDim:") ||
                rest.starts_with("Ordering:")) {
                const std::size_t colon = rest.find(':');
                mTokens.push_back({std::string(rest.substr(0, colon + 1)), line_no, false});
                std::string_view value = rest.substr(colon + 1);
                const std::size_t b = value.find_first_not_of(" \t");
                const std::size_t e = value.find_last_not_of(" \t");
                mTokens.push_back({b == std::string_view::npos
                                       ? std::string()
                                       : std::string(value.substr(b, e - b + 1)),
                                   line_no, true});
                continue;
            }
            std::size_t i = first;
            while (i < line.size()) {
                while (i < line.size() && (line[i] == ' ' || line[i] == '\t'))
                    ++i;
                if (i >= line.size())
                    break;
                if (line[i] == '"') {
                    std::string text;
                    ++i;
                    while (i < line.size() && line[i] != '"') {
                        if (line[i] == '\\' && i + 1 < line.size())
                            ++i;
                        text.push_back(line[i++]);
                    }
                    if (i >= line.size())
                        Fail("unterminated quoted name", line_no);
                    ++i;
                    mTokens.push_back({std::move(text), line_no, true});
                    continue;
                }
                const std::size_t start = i;
                while (i < line.size() && line[i] != ' ' && line[i] != '\t')
                    ++i;
                mTokens.push_back({std::string(line.substr(start, i - start)), line_no, false});
            }
        }
        mEndLine = line_no;
        mCursor = detail::RecordCursor<MfToken>(mTokens);
    }

    MfLexer(const MfLexer&) = delete;
    MfLexer& operator=(const MfLexer&) = delete;

    [[noreturn]] void Fail(const std::string& rWhy, std::size_t Line) const {
        throw ReadError(mWhat + ": " + rWhy + " (line " + std::to_string(Line) + ")");
    }

    bool AtEnd() const { return mCursor.Done(); }
    std::size_t Remaining() const { return mCursor.Remaining(); }
    const MfToken& Peek() const { return mCursor.Peek(); }
    std::size_t Line() const { return AtEnd() ? mEndLine : Peek().mLine; }

    const MfToken& Next(const char* pExpected) {
        if (AtEnd())
            Fail(std::string("the file ends where ") + pExpected + " was expected", mEndLine);
        return mCursor.Next();
    }

    std::int64_t Int(const char* pExpected) {
        const MfToken& t = Next(pExpected);
        std::int64_t value = 0;
        if (!detail::parse_int64_strict(t.mText, value))
            Fail(std::string("expected ") + pExpected + ", found '" + t.mText + "'", t.mLine);
        return value;
    }

    double Real(const char* pExpected) {
        const MfToken& t = Next(pExpected);
        double value = 0;
        if (!ParseReal(t.mText, value))
            Fail(std::string("expected ") + pExpected + ", found '" + t.mText + "'", t.mLine);
        return value;
    }

    // Every number up to the next word (or the end); for a grid function's values.
    std::vector<double> Reals() {
        std::vector<double> out;
        double value = 0;
        while (!AtEnd() && ParseReal(Peek().mText, value)) {
            out.push_back(value);
            mCursor.Next();
        }
        return out;
    }

    static bool ParseReal(const std::string& rText, double& rValue) {
        if (rText.empty())
            return false;
        const char c = rText[0];
        if (!((c >= '0' && c <= '9') || c == '-' || c == '+' || c == '.'))
            return false;
        const char* end = nullptr;
        rValue = detail::parse_double(rText.c_str(), end);
        return end == rText.c_str() + rText.size();
    }

    const std::string& Header() const { return mHeader; }
    std::size_t HeaderLine() const { return mHeaderLine; }

private:
    std::string mWhat;
    std::vector<MfToken> mTokens;
    detail::RecordCursor<MfToken> mCursor;
    std::string mHeader;
    std::size_t mHeaderLine = 0;
    std::size_t mEndLine = 0;
};

struct MfSpace {
    enum Kind { H1, H1Other, L2T1, L2, Nurbs, Other } mKind = Other;
    // An H1 space's nodes: Gauss-Lobatto (the default), equispaced (`H1@U`), or
    // the legacy `Cubic` collection (equispaced, its own hexahedron interior);
    // Bernstein (`H1Pos`: coefficients on the uniform lattice) and serendipity
    // (`H1Ser`: MFEM's serendipity quadrilaterals) are modal, evaluated
    // through their own basis.
    enum Points { Gll, Uniform, Cubic, Bernstein, Serendipity } mPoints = Gll;
    int mOrder = -1;
    std::string mCollection;
    int mVDim = 1;
    int mOrdering = 0;  // 0 byNODES, 1 byVDIM
};

struct MfAttributeSet {
    std::string mName;
    std::vector<std::int64_t> mAttributes;
};

struct MfNurbs;

struct MfFile {
    std::shared_ptr<const MfNurbs> mpNurbs;  // a NURBS mesh: everything is there
    bool mNonConforming = false;
    // A rank of a parallel non-conforming mesh (ParPrint): the vertices its
    // ghost elements share with it, where it meets the other ranks.
    std::vector<std::int64_t> mInterface;  // read from an `MFEM NC mesh`: its leaves
    // One rank of a parallel mesh (ParMesh::Print): its rank (group 0's only
    // member), and per communication group its ranks and shared vertices
    // (local ids, in the order every rank of the group lists them).
    bool mParallel = false;
    std::int64_t mRank = 0;
    std::vector<std::vector<std::int64_t>> mGroups;
    std::vector<std::vector<std::int64_t>> mGroupVertices;
    int mDim = -1;
    std::vector<MfElement> mElements;
    std::vector<MfElement> mBoundary;
    std::vector<MfAttributeSet> mSets, mBdrSets;
    std::size_t mNumVertices = 0;
    int mSpaceDim = 0;
    std::vector<double> mCoords;  // from `vertices`
    bool mHasNodes = false;
    MfSpace mNodesSpace;
    std::vector<double> mNodes;
};

struct MfKnotVector {
    int mOrder = 0;
    std::size_t mNumCp = 0;
    std::vector<double> mKnots;
    std::vector<std::size_t> mSpans;  // the knot spans of nonzero length: the elements

    void Finish() {
        mNumCp = mKnots.size() - static_cast<std::size_t>(mOrder) - 1;
        mSpans.clear();
        for (std::size_t s = static_cast<std::size_t>(mOrder); s < mNumCp; ++s)
            if (mKnots[s + 1] > mKnots[s])
                mSpans.push_back(s);
    }
    std::size_t NumElements() const { return mSpans.size(); }
    MfKnotVector Flipped() const {
        MfKnotVector k = *this;
        const double apb = mKnots.front() + mKnots.back();
        for (std::size_t i = 0; i < mKnots.size(); ++i)
            k.mKnots[i] = apb - mKnots[mKnots.size() - 1 - i];
        k.Finish();
        return k;
    }
    // The order+1 B-spline values at reference R in [0, 1] of knot span Span
    // (Cox-de Boor), for control points Span-order..Span.
    void Basis(std::size_t Span, double R, std::vector<double>& rN) const {
        const std::size_t p = static_cast<std::size_t>(mOrder);
        const double u = mKnots[Span] + R * (mKnots[Span + 1] - mKnots[Span]);
        rN.assign(p + 1, 0.0);
        rN[0] = 1.0;
        std::vector<double> left(p + 1, 0.0), right(p + 1, 0.0);
        for (std::size_t j = 1; j <= p; ++j) {
            left[j] = u - mKnots[Span + 1 - j];
            right[j] = mKnots[Span + j] - u;
            double saved = 0.0;
            for (std::size_t q = 0; q < j; ++q) {
                const double t = rN[q] / (right[q + 1] + left[j - q]);
                rN[q] = saved + right[q + 1] * t;
                saved = left[j - q] * t;
            }
            rN[j] = saved;
        }
    }
};

std::int64_t mf_unsign(std::int64_t K);
std::int64_t mf_or1d(std::int64_t N, std::int64_t BigN, int Or);
std::int64_t mf_or2d(std::int64_t N1, std::int64_t N2, std::int64_t B1, std::int64_t B2, int Or);
int mf_f(std::int64_t N, std::int64_t BigN);

struct MfPatchMap {
    std::vector<std::int64_t> mVerts, mEdges, mFaces;
    std::vector<int> mOEdge, mOFace;
    std::int64_t mPOffset = 0;
    std::int64_t mN[3] = {0, 0, 0};  // interior counts per direction
    int mOPatch = 0;
    std::vector<const std::vector<std::int64_t>*> mEdgeMaps;
    std::vector<const std::vector<std::int64_t>*> mFaceMaps;
    const std::vector<std::int64_t>* mpPatchMap = nullptr;

    std::int64_t Ec(int E, std::int64_t N, std::int64_t BigN, int S = 1) const {
        const auto pos =
            static_cast<std::size_t>(mf_or1d(N, BigN, S * mOEdge[static_cast<std::size_t>(E)]));
        const auto eu = static_cast<std::size_t>(E);
        if (eu < mEdgeMaps.size() && mEdgeMaps[eu] != nullptr)
            return (*mEdgeMaps[eu])[pos];
        return mEdges[eu] + static_cast<std::int64_t>(pos);
    }
    std::int64_t Fc(int F, std::int64_t M, std::int64_t N, std::int64_t BigM,
                    std::int64_t BigN) const {
        const auto pos = static_cast<std::size_t>(
            mf_or2d(M, N, BigM, BigN, mOFace[static_cast<std::size_t>(F)]));
        const auto fu = static_cast<std::size_t>(F);
        if (fu < mFaceMaps.size() && mFaceMaps[fu] != nullptr)
            return (*mFaceMaps[fu])[pos];
        return mFaces[fu] + static_cast<std::int64_t>(pos);
    }
    std::int64_t operator()(std::int64_t I) const {
        const std::int64_t i1 = I - 1;
        switch (mf_f(i1, mN[0])) {
            case 0:
                return mVerts[0];
            case 2:
                return mVerts[1];
            default: {
                const auto pos = static_cast<std::size_t>(mf_or1d(i1, mN[0], mOPatch));
                if (mpPatchMap != nullptr)
                    return (*mpPatchMap)[pos];
                return mPOffset + static_cast<std::int64_t>(pos);
            }
        }
    }
    std::int64_t operator()(std::int64_t I, std::int64_t J) const {
        const std::int64_t i1 = I - 1, j1 = J - 1, bi = mN[0], bj = mN[1];
        switch (3 * mf_f(j1, bj) + mf_f(i1, bi)) {
            case 0:
                return mVerts[0];
            case 1:
                return Ec(0, i1, bi);
            case 2:
                return mVerts[1];
            case 3:
                return Ec(3, j1, bj, -1);
            case 4: {
                const auto pos = static_cast<std::size_t>(mf_or2d(i1, j1, bi, bj, mOPatch));
                if (mpPatchMap != nullptr)
                    return (*mpPatchMap)[pos];
                return mPOffset + static_cast<std::int64_t>(pos);
            }
            case 5:
                return Ec(1, j1, bj);
            case 6:
                return mVerts[3];
            case 7:
                return Ec(2, i1, bi, -1);
            default:
                return mVerts[2];
        }
    }
    std::int64_t operator()(std::int64_t I, std::int64_t J, std::int64_t K) const {
        const std::int64_t i1 = I - 1, j1 = J - 1, k1 = K - 1;
        const std::int64_t bi = mN[0], bj = mN[1], bk = mN[2];
        switch (3 * (3 * mf_f(k1, bk) + mf_f(j1, bj)) + mf_f(i1, bi)) {
            case 0:
                return mVerts[0];
            case 1:
                return Ec(0, i1, bi);
            case 2:
                return mVerts[1];
            case 3:
                return Ec(3, j1, bj);
            case 4:
                return Fc(0, i1, bj - 1 - j1, bi, bj);
            case 5:
                return Ec(1, j1, bj);
            case 6:
                return mVerts[3];
            case 7:
                return Ec(2, i1, bi);
            case 8:
                return mVerts[2];
            case 9:
                return Ec(8, k1, bk);
            case 10:
                return Fc(1, i1, k1, bi, bk);
            case 11:
                return Ec(9, k1, bk);
            case 12:
                return Fc(4, bj - 1 - j1, k1, bj, bk);
            case 13:
                return mPOffset + bi * (bj * k1 + j1) + i1;
            case 14:
                return Fc(2, j1, k1, bj, bk);
            case 15:
                return Ec(11, k1, bk);
            case 16:
                return Fc(3, bi - 1 - i1, k1, bi, bk);
            case 17:
                return Ec(10, k1, bk);
            case 18:
                return mVerts[4];
            case 19:
                return Ec(4, i1, bi);
            case 20:
                return mVerts[5];
            case 21:
                return Ec(7, j1, bj);
            case 22:
                return Fc(5, i1, j1, bi, bj);
            case 23:
                return Ec(5, j1, bj);
            case 24:
                return mVerts[7];
            case 25:
                return Ec(6, i1, bi);
            default:
                return mVerts[6];
        }
    }
    std::int64_t At(const std::int64_t* pIdx, int Dim) const {
        return Dim == 1
                   ? (*this)(pIdx[0])
                   : (Dim == 2 ? (*this)(pIdx[0], pIdx[1]) : (*this)(pIdx[0], pIdx[1], pIdx[2]));
    }
};

struct MfNurbsElement {
    MfElement mElement;
    std::size_t mPatch = 0;
    std::int64_t mSpan[3] = {0, 0, 0};
};

struct MfNurbsPatchData {
    std::vector<MfKnotVector> mKvs;
    int mSpaceDim = 0;
    std::vector<double> mCps;  // homogeneous, (SpaceDim + 1) per point
};

struct MfNurbs {
    std::string mPath;
    int mDim = -1;
    std::vector<MfElement> mPatches, mBPatches;
    std::vector<std::array<std::int64_t, 3>> mEdgeRows;  // (kv, v0, v1) as in the file
    std::size_t mNumTopoVertices = 0;
    std::vector<MfKnotVector> mKvs;
    bool mPatchForm = false;
    std::vector<MfNurbsPatchData> mPatchData;
    std::vector<double> mWeights;
    bool mHasNodes = false;
    MfSpace mSpace;
    std::vector<double> mNodes;

    // Non-conforming patch topology (`MFEM NURBS NC-patch mesh v1.0`).
    bool mNcPatch = false;
    std::vector<std::vector<std::int64_t>> mVertexToKnotSpan;
    std::vector<double> mNcCoords;
    int mNcSpaceDim = 0;
    std::set<std::size_t> mMasterEdges;
    std::set<std::size_t> mMasterFaces;
    // Per master edge: sorted (ks_canon, vertex) along canonical edge (min_v -> max_v).
    std::map<std::size_t, std::vector<std::pair<std::int64_t, std::int64_t>>> mMasterEdgeVerts;
    // Per master face: (u, w) -> vertex in canonical face coordinates.
    std::map<std::size_t, std::map<std::pair<std::int64_t, std::int64_t>, std::int64_t>>
        mMasterFaceVerts;
    // Resolved interior slots for master edges and faces ([0] mesh, [1] space).
    std::map<std::size_t, std::vector<std::int64_t>> mMasterEdgeSlots[2];
    std::map<std::size_t, std::vector<std::int64_t>> mMasterFaceSlots[2];
    std::set<std::int64_t> mHangingVertices;

    // topology
    std::map<std::pair<std::int64_t, std::int64_t>, std::size_t> mEdgeOf;
    std::vector<std::int64_t> mEdgeToUkv;
    std::vector<std::vector<std::size_t>> mPEdges;
    std::vector<std::vector<int>> mPEdgeOr;
    std::vector<std::vector<std::size_t>> mPFaces;
    std::vector<std::vector<int>> mPFaceOr;
    std::vector<std::array<std::int64_t, 4>> mFaceVerts;
    std::map<std::array<std::int64_t, 4>, std::size_t> mFaceIndex;
    std::vector<std::vector<MfKnotVector>> mCompr;
    // numbering: edge, face and patch offsets and the total, of the mesh
    // vertices [0] and of the control points [1]
    std::vector<std::int64_t> mEOff[2], mFOff[2], mPOff[2];
    std::int64_t mTotal[2] = {0, 0};

    std::int64_t NumVertices() const { return mTotal[0]; }
    std::int64_t NumDofs() const { return mTotal[1]; }
    [[noreturn]] void Fail(const std::string& rWhy) const {
        throw ReadError("MFEM NURBS mesh: " + rWhy + " (" + mPath + ")");
    }

    const MfKnotVector& KvOfEdge(std::size_t E) const {
        return mKvs[static_cast<std::size_t>(mf_unsign(mEdgeToUkv[E]))];
    }
    int KvSign(std::size_t E) const { return mEdgeToUkv[E] >= 0 ? 1 : -1; }
    std::size_t EdgeOf(std::int64_t A, std::int64_t B) const {
        const auto it = mEdgeOf.find({std::min(A, B), std::max(A, B)});
        if (it == mEdgeOf.end())
            Fail("the edge " + std::to_string(A) + "-" + std::to_string(B) +
                 " is not in the edges section");
        return it->second;
    }
    std::vector<std::size_t> DirEdges(std::size_t P) const {
        if (mDim == 1)
            return {P};
        const auto& es = mPEdges[P];
        if (mDim == 2)
            return {es[0], es[1]};
        return {es[0], es[3], es[8]};
    }
    // NURBSExtension::CheckKVDirection
    std::vector<int> KvDir(std::size_t P) const {
        if (mDim == 1)
            return {KvSign(P)};
        const auto& pv = mPatches[P].mVertices;
        std::vector<std::pair<std::int64_t, std::int64_t>> pairs = {{pv[0], pv[1]}, {pv[0], pv[3]}};
        if (mDim == 3)
            pairs.emplace_back(pv[0], pv[4]);
        std::vector<int> kvdir(static_cast<std::size_t>(mDim), 0);
        for (std::size_t e : mPEdges[P]) {
            const std::int64_t a = mEdgeRows[e][1], b = mEdgeRows[e][2];
            const int ks = KvSign(e);
            for (std::size_t d = 0; d < pairs.size(); ++d) {
                if (a == pairs[d].first && b == pairs[d].second)
                    kvdir[d] = ks;
                else if (a == pairs[d].second && b == pairs[d].first)
                    kvdir[d] = -ks;
            }
        }
        return kvdir;
    }

    void Topology();
    void BoundaryPatches();
    void KnotVectors();
    void BuildNcMasters();
    void Offsets();
    void BuildNcSlots();
    MfPatchMap PatchMap(std::size_t P, bool Space) const;
    MfPatchMap BdrPatchMap(std::size_t B, std::vector<int>& rOkv,
                           std::vector<const MfKnotVector*>& rKvs) const;
    std::vector<MfNurbsElement> Elements() const;
    std::vector<MfElement> Boundary(std::vector<std::int64_t>* pPatchOf = nullptr) const;
    void ControlPoints(std::vector<double>& rWeights, std::vector<double>& rXyz,
                       int& rSpaceDim) const;
    void Evaluate(const std::vector<double>& rWeights, const std::vector<double>& rTable,
                  std::size_t NumComp, const MfNurbsElement& rEl,
                  const std::vector<std::array<double, 3>>& rRefs, std::vector<double>& rOut) const;
};

struct MfGridData {
    std::string mName;
    MfSpace mSpace;
    std::vector<double> mValues;
};

struct MfEntities {
    std::unordered_map<MfKey, std::size_t, MfKeyHash> mEdges;
    std::unordered_map<MfKey, std::size_t, MfKeyHash> mFaces;
    std::vector<std::vector<std::int64_t>> mFaceVertices;
};

struct MfDofs {
    int mOrder = 1;
    MfSpace::Points mPoints = MfSpace::Gll;
    std::vector<double> mCp;  // the 1-D points
    std::size_t mEdgeBase = 0;
    std::vector<std::size_t> mFaceOffset;      // per face
    std::vector<std::size_t> mInteriorOffset;  // per element
    std::size_t mSize = 0;
};

struct MfPosIndex {
    std::map<std::array<std::int64_t, 3>, std::size_t> mMap;
    static std::array<std::int64_t, 3> Key(const MfPos& rP) {
        return {std::llround(rP[0] * 1e7), std::llround(rP[1] * 1e7), std::llround(rP[2] * 1e7)};
    }
    void Add(const MfPos& rP, std::size_t Index) { mMap.emplace(Key(rP), Index); }
    std::size_t Find(const MfPos& rP) const {
        const auto key = Key(rP);
        for (std::int64_t dx = -1; dx <= 1; ++dx)
            for (std::int64_t dy = -1; dy <= 1; ++dy)
                for (std::int64_t dz = -1; dz <= 1; ++dz) {
                    const auto it = mMap.find({key[0] + dx, key[1] + dy, key[2] + dz});
                    if (it != mMap.end())
                        return it->second;
                }
        return static_cast<std::size_t>(-1);
    }
};

// mfem_parse.cpp
const std::vector<MfGeom>& mf_geoms();
std::size_t mf_vtk_corner(int Geom, std::size_t K);
const std::vector<std::vector<int>>& mf_slots(std::string_view Type);
int mf_geom_of_type(std::string_view Type);
MfKey mf_key(std::vector<std::int64_t> v);
MfNumbering mf_number(const std::vector<MfElement>& rElements, int Dim, std::size_t NumVertices);
std::int64_t mf_slot_dof(const MfNumbering& rN, int Dim, const std::vector<std::int64_t>& rSlot,
                         std::size_t NumCorners, std::int64_t Element);
std::string mf_read_text(const std::string& rPath, const char* pWhat);
MfSpace mf_read_space(MfLexer& rLex);
void mf_read_space_end(MfLexer& rLex);
MfSpace mf_read_space_body(MfLexer& rLex, std::size_t Line);
double mf_value(const std::vector<double>& rValues, const MfSpace& rSpace, std::size_t NumDofs,
                std::size_t Dof, std::size_t Component);
std::vector<MfElement> mf_read_elements(MfLexer& rLex, const char* pWhat);
std::vector<MfAttributeSet> mf_read_sets(MfLexer& rLex);
MfFile mf_parse_nc(MfLexer& rLex, const std::string& rPath, bool Scaled);
void mf_read_groups(MfLexer& rLex, MfFile& rF);

// mfem_nurbs.cpp
int mf_nurbs_geom(int Dim);
int mf_nurbs_bdr_geom(int Dim);
std::int64_t mf_unsign(std::int64_t K);
MfFile mf_parse(const std::string& rPath);
MfGridData mf_parse_gf(const MfemGridFunction& rGf);
Mesh mf_sample_nurbs(const MfNurbs& rN, const std::vector<MfGridData>& rGfs,
                     const std::string& rPath, NurbsInfo* pInfo);
Mesh mf_read_nurbs(const MfNurbs& rN, const std::vector<MfemGridFunction>& rGridFunctions,
                   const std::string& rPath, NurbsInfo* pInfo);
void mf_add_regions(Mesh& rMesh, const MfFile& rF, const std::vector<std::int64_t>& rCellAttr,
                    const std::vector<bool>& rCellIsBoundary);

// mfem.cpp
// One part of the mesh to read: a whole serial file, or one rank of a parallel
// mesh, with its local vertices' output numbers.
struct MfPart {
    const MfFile* mpF = nullptr;
    std::vector<const MfGridData*> mGfs;  // the grid functions, in the caller's order
    bool mNodesH1 = false;                // coordinates from H1 nodes, else the vertices
    std::vector<double> mVertexXyz;       // local vertices, SpaceDim each
    std::vector<std::int64_t> mGlobal;    // local vertex -> output vertex
    // A part whose values it computes itself (a NURBS mesh): per element, every
    // field's values at the cell's lattice nodes (mEvalComponents each).
    std::function<void(std::size_t, std::vector<std::vector<double>>&)> mEval;
    std::vector<std::size_t> mEvalComponents;
};

lagrange::Shape mf_shape(int Geom);
MfEntities mf_entities(const std::vector<MfElement>& rElements, int Dim);
MfDofs mf_dofs(const MfFile& rF, const MfEntities& rEnt, int Q, MfSpace::Points Points);
void mf_element_dofs(const MfElement& rEl, int Dim, const MfEntities* pEnt, const MfDofs& rD,
                     std::size_t Element, std::vector<std::pair<std::size_t, MfPos>>& rOut);
std::vector<MfPos> mf_canonical(int Geom, int Dim, const MfDofs& rD, MfPosIndex& rIndex);
std::vector<MfPos> mf_vtk_positions(int Geom, int Order);
int mf_cell_order(int Geom, std::size_t NumNodes);
Mesh mf_read_parts(const std::vector<MfPart>& rParts, std::size_t NumVertices, int Order,
                   bool Labels, const std::string& rPath);

}  // namespace meshioplusplus::detail::mfem_detail
