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
#include <cmath>
#include <cstddef>
#include <deque>
#include <tuple>
#include <utility>

// Project includes
#include "intrinsic_tri.hpp"
#include "edge_use_table.hpp"
#include "meshioplusplus/detail/geometry.hpp"

namespace meshioplusplus {
namespace detail {

namespace {

// A side is `3 * triangle + k`: the edge opposite corner k, walked from corner
// k + 1 to corner k + 2. Glued sides walk their edge in opposite directions.
constexpr std::int64_t kItriNoTwin = -1;

std::int64_t itri_side(std::size_t Triangle, std::size_t K) {
    return static_cast<std::int64_t>(3 * Triangle + K % 3);
}

class IntrinsicFlipper {
public:
    IntrinsicFlipper(std::vector<SurfaceFemTriangle>& rTriangles, IntrinsicTriReport& rReport)
        : mrTriangles(rTriangles), mrReport(rReport), mrLengths(rReport.mLengths) {}

    void Glue();
    void Run(std::int64_t MaxFlips);
    /// The least interior weight and the number of negative ones.
    std::pair<double, std::int64_t> Weights() const;

private:
    double CotSum(std::int64_t Side, double& rScale) const {
        const std::int64_t twin = mTwin[static_cast<std::size_t>(Side)];
        const double a = mrTriangles[static_cast<std::size_t>(Side / 3)]
                             .mCot[static_cast<std::size_t>(Side % 3)];
        const double b = mrTriangles[static_cast<std::size_t>(twin / 3)]
                             .mCot[static_cast<std::size_t>(twin % 3)];
        rScale = 1.0 + std::fabs(a) + std::fabs(b);
        return a + b;
    }
    /// Negative beyond rounding. The tolerance also keeps four points on one
    /// circle, where both diagonals have weight 0, from flipping forever.
    bool IsNegative(std::int64_t Side) const {
        double scale = 0.0;
        const double sum = CotSum(Side, scale);
        return sum < -1e-13 * scale;
    }
    void Reverse(std::size_t Triangle);
    void Push(std::int64_t Side) {
        if (mTwin[static_cast<std::size_t>(Side)] == kItriNoTwin ||
            mQueued[static_cast<std::size_t>(Side)])
            return;
        mQueued[static_cast<std::size_t>(Side)] = 1;
        mQueue.push_back(Side);
    }
    bool Flip(std::int64_t Side);

    std::vector<SurfaceFemTriangle>& mrTriangles;
    IntrinsicTriReport& mrReport;
    std::vector<std::array<double, 3>>& mrLengths;
    std::vector<std::int64_t> mTwin;
    std::vector<char> mQueued;
    std::deque<std::int64_t> mQueue;
};

void IntrinsicFlipper::Reverse(std::size_t Triangle) {
    SurfaceFemTriangle& r_t = mrTriangles[Triangle];
    std::swap(r_t.mNodes[1], r_t.mNodes[2]);
    std::swap(r_t.mCot[1], r_t.mCot[2]);
    std::swap(mrLengths[Triangle][1], mrLengths[Triangle][2]);
}

void IntrinsicFlipper::Glue() {
    const std::size_t nt = mrTriangles.size();
    EdgeUseTable<std::int64_t> table;
    table.Reserve(3 * nt);
    for (std::size_t t = 0; t < nt; ++t)
        for (std::size_t k = 0; k < 3; ++k)
            table.Add(mrTriangles[t].mNodes[(k + 1) % 3], mrTriangles[t].mNodes[(k + 2) % 3],
                      static_cast<std::int64_t>(t));
    table.Build();

    // The two-triangle edges of each triangle, for the orientation walk.
    std::vector<std::array<std::int64_t, 3>> edges(nt, {-1, -1, -1});
    std::vector<unsigned char> filled(nt, 0);
    for (std::size_t e = 0; e < table.NumEdges(); ++e) {
        if (table.Count(e) == 1)
            ++mrReport.mNumBoundaryEdges;
        else if (table.Count(e) > 2)
            ++mrReport.mNumFixedEdges;
        if (table.Count(e) != 2)
            continue;
        for (std::size_t u = 0; u < 2; ++u) {
            const std::size_t t = static_cast<std::size_t>(table.At(e, u).mFace);
            edges[t][filled[t]++] = static_cast<std::int64_t>(e);
        }
    }

    // One orientation per piece, from its first triangle.
    std::vector<signed char> reversed(nt, -1);
    std::vector<std::size_t> stack;
    for (std::size_t first = 0; first < nt; ++first) {
        if (reversed[first] >= 0)
            continue;
        reversed[first] = 0;
        stack.assign(1, first);
        while (!stack.empty()) {
            const std::size_t t = stack.back();
            stack.pop_back();
            for (std::size_t i = 0; i < filled[t]; ++i) {
                const std::size_t e = static_cast<std::size_t>(edges[t][i]);
                const auto a = table.At(e, 0), b = table.At(e, 1);
                const std::size_t other = static_cast<std::size_t>(
                    static_cast<std::size_t>(a.mFace) == t ? b.mFace : a.mFace);
                if (reversed[other] >= 0)
                    continue;
                const bool same = a.mForward == b.mForward;
                reversed[other] = static_cast<signed char>(same ? 1 - reversed[t] : reversed[t]);
                stack.push_back(other);
            }
        }
    }
    for (std::size_t t = 0; t < nt; ++t)
        if (reversed[t] == 1)
            Reverse(t);

    // Glue the pairs that now walk their edge in opposite directions.
    mTwin.assign(3 * nt, kItriNoTwin);
    mQueued.assign(3 * nt, 0);
    const auto side_of = [&](std::size_t T, std::int64_t Lo, std::int64_t Hi) {
        const auto& r_n = mrTriangles[T].mNodes;
        std::size_t k = 0;
        while (k < 2 && (r_n[k] == Lo || r_n[k] == Hi))
            ++k;
        return itri_side(T, k);
    };
    for (std::size_t e = 0; e < table.NumEdges(); ++e) {
        if (table.Count(e) != 2)
            continue;
        const auto a = table.At(e, 0), b = table.At(e, 1);
        const std::size_t ta = static_cast<std::size_t>(a.mFace);
        const std::size_t tb = static_cast<std::size_t>(b.mFace);
        if ((a.mForward != (reversed[ta] == 1)) == (b.mForward != (reversed[tb] == 1))) {
            ++mrReport.mNumFixedEdges;
            continue;
        }
        const std::int64_t sa = side_of(ta, table.Lo(e), table.Hi(e));
        const std::int64_t sb = side_of(tb, table.Lo(e), table.Hi(e));
        mTwin[static_cast<std::size_t>(sa)] = sb;
        mTwin[static_cast<std::size_t>(sb)] = sa;
        ++mrReport.mNumInteriorEdges;
        Push(sa);
    }
}

std::pair<double, std::int64_t> IntrinsicFlipper::Weights() const {
    double least = 0.0;
    std::int64_t negative = 0;
    bool any = false;
    for (std::size_t s = 0; s < mTwin.size(); ++s) {
        const std::int64_t side = static_cast<std::int64_t>(s);
        if (mTwin[s] < side)  // no twin, or seen from the twin
            continue;
        double scale = 0.0;
        const double w = 0.5 * CotSum(side, scale);
        least = any ? std::min(least, w) : w;
        any = true;
        negative += IsNegative(side) ? 1 : 0;
    }
    return {least, negative};
}

// Replace the edge a-b between the triangles (c, a, b) and (d, b, a) by c-d.
// The two are laid out with a-b on the x axis, c above and d below, from the
// stored areas and cotangents rather than from the lengths: a length keeps
// nothing of a cap flatter than about 1e-8, where Heron's formula cancels.
bool IntrinsicFlipper::Flip(std::int64_t Side) {
    const std::int64_t twin = mTwin[static_cast<std::size_t>(Side)];
    const std::size_t f = static_cast<std::size_t>(Side / 3),
                      g = static_cast<std::size_t>(twin / 3);
    if (f == g)
        return false;
    const std::size_t k = static_cast<std::size_t>(Side % 3);
    const std::size_t m = static_cast<std::size_t>(twin % 3);
    const SurfaceFemTriangle tf = mrTriangles[f], tg = mrTriangles[g];
    const std::array<double, 3> lf = mrLengths[f], lg = mrLengths[g];
    const std::size_t fa = (k + 1) % 3, fb = (k + 2) % 3, gb = (m + 1) % 3, ga = (m + 2) % 3;

    const double length = lf[k];
    const double hc = tf.mDoubleArea / length, hd = tg.mDoubleArea / length;
    // c and d from a, and from b.
    const double ca = hc * tf.mCot[fa], da = hd * tg.mCot[ga];
    const double cb = -hc * tf.mCot[fb], db = -hd * tg.mCot[gb];
    const double dx =
        std::fabs(ca) + std::fabs(da) <= std::fabs(cb) + std::fabs(db) ? ca - da : cb - db;
    const double dy = hc + hd;
    const double diagonal = std::hypot(dx, dy);
    const double area_a = hc * hd * (tf.mCot[fa] + tg.mCot[ga]);
    const double area_b = hc * hd * (tf.mCot[fb] + tg.mCot[gb]);
    const double long_a = std::max({diagonal, lf[fb], lg[gb]});
    const double long_b = std::max({diagonal, lf[fa], lg[ga]});
    if (!(area_a > 1e-14 * long_a * long_a) || !(area_b > 1e-14 * long_b * long_b))
        return false;  // the same rule that leaves an input triangle out

    // f becomes (a, d, c) and g becomes (b, c, d); side 0 of each is c-d.
    SurfaceFemTriangle& r_f = mrTriangles[f];
    SurfaceFemTriangle& r_g = mrTriangles[g];
    r_f.mNodes = {tf.mNodes[fa], tg.mNodes[m], tf.mNodes[k]};
    r_g.mNodes = {tf.mNodes[fb], tf.mNodes[k], tg.mNodes[m]};
    r_f.mDoubleArea = area_a;
    r_g.mDoubleArea = area_b;
    r_f.mCot = {(ca * da - hc * hd) / area_a, (hd * dy - da * dx) / area_a,
                (ca * dx + hc * dy) / area_a};
    r_g.mCot = {(cb * db - hc * hd) / area_b, (cb * dx + hc * dy) / area_b,
                (hd * dy - db * dx) / area_b};
    mrLengths[f] = {diagonal, lf[fb], lg[gb]};
    mrLengths[g] = {diagonal, lg[ga], lf[fa]};

    // The four outer sides, old and new; one may be glued to another of them.
    const std::array<std::int64_t, 4> was = {itri_side(f, fb), itri_side(g, gb), itri_side(g, ga),
                                             itri_side(f, fa)};
    const std::array<std::int64_t, 4> now = {itri_side(f, 1), itri_side(f, 2), itri_side(g, 1),
                                             itri_side(g, 2)};
    std::array<std::int64_t, 4> glued{};
    for (std::size_t i = 0; i < 4; ++i) {
        glued[i] = mTwin[static_cast<std::size_t>(was[i])];
        for (std::size_t j = 0; j < 4; ++j)
            if (glued[i] == was[j]) {
                glued[i] = now[j];
                break;
            }
    }
    for (std::size_t i = 0; i < 4; ++i) {
        mTwin[static_cast<std::size_t>(now[i])] = glued[i];
        if (glued[i] != kItriNoTwin)
            mTwin[static_cast<std::size_t>(glued[i])] = now[i];
    }
    mTwin[static_cast<std::size_t>(itri_side(f, 0))] = itri_side(g, 0);
    mTwin[static_cast<std::size_t>(itri_side(g, 0))] = itri_side(f, 0);
    for (const std::int64_t s : now)
        Push(s);
    return true;
}

void IntrinsicFlipper::Run(std::int64_t MaxFlips) {
    // A queued side names a place, not an edge: a flip queues every place whose
    // edge or whose cotangents it changed, so none is missed.
    while (!mQueue.empty()) {
        const std::int64_t side = mQueue.front();
        mQueue.pop_front();
        mQueued[static_cast<std::size_t>(side)] = 0;
        if (!IsNegative(side))
            continue;
        if (mrReport.mNumFlips >= MaxFlips) {
            mrReport.mConverged = false;
            return;
        }
        if (Flip(side))
            ++mrReport.mNumFlips;
    }
}

}  // namespace

IntrinsicTriReport make_intrinsic_delaunay(SurfaceFem& rFem, std::int64_t MaxFlips) {
    IntrinsicTriReport report;
    report.mLengths.reserve(rFem.mTriangles.size());
    for (const SurfaceFemTriangle& t : rFem.mTriangles) {
        std::array<double, 3> l{};
        for (std::size_t k = 0; k < 3; ++k)
            l[k] =
                vec3_norm(vec3_sub(rFem.mPoints[static_cast<std::size_t>(t.mNodes[(k + 2) % 3])],
                                   rFem.mPoints[static_cast<std::size_t>(t.mNodes[(k + 1) % 3])]));
        report.mLengths.push_back(l);
    }
    if (MaxFlips <= 0)
        MaxFlips = 100000000 + 1000 * static_cast<std::int64_t>(rFem.mTriangles.size());

    IntrinsicFlipper flipper(rFem.mTriangles, report);
    flipper.Glue();
    std::tie(report.mMinWeightBefore, report.mNumNegativeBefore) = flipper.Weights();
    flipper.Run(MaxFlips);
    std::tie(report.mMinWeightAfter, report.mNumNegativeAfter) = flipper.Weights();

    if (report.mNumFlips > 0) {
        double sum = 0.0;
        for (const std::array<double, 3>& r_l : report.mLengths)
            sum += r_l[0] + r_l[1] + r_l[2];
        rFem.mMeanEdge = sum / static_cast<double>(3 * report.mLengths.size());
    }
    return report;
}

std::array<std::array<double, 3>, 3> intrinsic_layout(const SurfaceFemTriangle& rTriangle,
                                                      double Length01) {
    const double h = rTriangle.mDoubleArea / Length01;
    return {{{0.0, 0.0, 0.0}, {Length01, 0.0, 0.0}, {h * rTriangle.mCot[0], h, 0.0}}};
}

}  // namespace detail
}  // namespace meshioplusplus
