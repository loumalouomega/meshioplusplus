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
// The robust predicates of detail/predicates.hpp: a floating-point filter
// with Shewchuk's stage-A error bounds, then exact expansion arithmetic.
// Anonymous-namespace helpers are prefixed `pred_` (the amalgamation
// concatenates every translation unit into one).

// System includes
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

// Project includes
#include "expansion.hpp"
#include "predicates.hpp"
#include "always_inline.hpp"

// The error-free transforms below are exact only when every product is
// rounded on its own: switch floating-point contraction (fused multiply-add)
// off for this file, whatever flags the including translation unit uses.
// MSVC does not contract under its default /fp:precise.
#if defined(__clang__)
#define MESHIOPLUSPLUS_PRED_NO_CONTRACT _Pragma("clang fp contract(off)")
#elif defined(__GNUC__)
#pragma GCC push_options
#pragma GCC optimize("fp-contract=off")
#define MESHIOPLUSPLUS_PRED_NO_CONTRACT
#else
#define MESHIOPLUSPLUS_PRED_NO_CONTRACT
#endif

namespace meshioplusplus::detail {

namespace {

static_assert(std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits == 53,
              "the robust predicates need IEEE-754 binary64");

/// Half an ulp of 1 (2^-53) and Dekker's splitter (2^27 + 1).
constexpr double kPredEps = 1.1102230246251565404236316680908203125e-16;
constexpr double kPredSplitter = 134217729.0;

/// Shewchuk's stage-A bounds, relative to each determinant's permanent.
constexpr double kPredCcwBound = (3.0 + 16.0 * kPredEps) * kPredEps;
constexpr double kPredIccBound = (10.0 + 96.0 * kPredEps) * kPredEps;
constexpr double kPredO3dBound = (7.0 + 56.0 * kPredEps) * kPredEps;
constexpr double kPredIspBound = (16.0 + 224.0 * kPredEps) * kPredEps;

/// An expansion: nonoverlapping components in increasing magnitude, zeros
/// eliminated; empty is zero.
using PredExpansion = std::vector<double>;

inline void pred_two_sum(double A, double B, double& rX, double& rY) {
    MESHIOPLUSPLUS_PRED_NO_CONTRACT
    rX = A + B;
    const double bv = rX - A;
    const double av = rX - bv;
    const double br = B - bv;
    const double ar = A - av;
    rY = ar + br;
}

inline void pred_two_diff(double A, double B, double& rX, double& rY) {
    MESHIOPLUSPLUS_PRED_NO_CONTRACT
    rX = A - B;
    const double bv = A - rX;
    const double av = rX + bv;
    const double br = bv - B;
    const double ar = A - av;
    rY = ar + br;
}

inline void pred_split(double A, double& rHi, double& rLo) {
    MESHIOPLUSPLUS_PRED_NO_CONTRACT
    const double c = kPredSplitter * A;
    const double abig = c - A;
    rHi = c - abig;
    rLo = A - rHi;
}

inline void pred_two_product(double A, double B, double& rX, double& rY) {
    MESHIOPLUSPLUS_PRED_NO_CONTRACT
    rX = A * B;
    double ahi = 0.0;
    double alo = 0.0;
    double bhi = 0.0;
    double blo = 0.0;
    pred_split(A, ahi, alo);
    pred_split(B, bhi, blo);
    const double err1 = rX - (ahi * bhi);
    const double err2 = err1 - (alo * bhi);
    const double err3 = err2 - (ahi * blo);
    rY = (alo * blo) - err3;
}

/// `A - B` exactly, as an expansion.
PredExpansion pred_diff(double A, double B) {
    double x = 0.0;
    double y = 0.0;
    pred_two_diff(A, B, x, y);
    PredExpansion e;
    if (y != 0.0)
        e.push_back(y);
    if (x != 0.0)
        e.push_back(x);
    return e;
}

/// `e + f` (Shewchuk's FAST-EXPANSION-SUM with zero elimination): merge by
/// magnitude, then a chain of two-sums.
PredExpansion pred_sum(const PredExpansion& rE, const PredExpansion& rF) {
    if (rE.empty())
        return rF;
    if (rF.empty())
        return rE;
    std::vector<double> g;
    g.reserve(rE.size() + rF.size());
    std::size_t i = 0;
    std::size_t j = 0;
    while (i < rE.size() && j < rF.size()) {
        if (std::fabs(rE[i]) <= std::fabs(rF[j]))
            g.push_back(rE[i++]);
        else
            g.push_back(rF[j++]);
    }
    while (i < rE.size())
        g.push_back(rE[i++]);
    while (j < rF.size())
        g.push_back(rF[j++]);
    PredExpansion h;
    h.reserve(g.size());
    double q = g[0];
    for (std::size_t k = 1; k < g.size(); ++k) {
        double qnew = 0.0;
        double hh = 0.0;
        pred_two_sum(q, g[k], qnew, hh);
        if (hh != 0.0)
            h.push_back(hh);
        q = qnew;
    }
    if (q != 0.0)
        h.push_back(q);
    return h;
}

PredExpansion pred_negate(PredExpansion E) {
    for (double& r_c : E)
        r_c = -r_c;
    return E;
}

PredExpansion pred_sub(const PredExpansion& rE, const PredExpansion& rF) {
    return pred_sum(rE, pred_negate(rF));
}

/// `e * b` (SCALE-EXPANSION with zero elimination).
PredExpansion pred_scale(const PredExpansion& rE, double B) {
    PredExpansion h;
    if (rE.empty() || B == 0.0)
        return h;
    h.reserve(2 * rE.size());
    double q = 0.0;
    double hh = 0.0;
    pred_two_product(rE[0], B, q, hh);
    if (hh != 0.0)
        h.push_back(hh);
    for (std::size_t i = 1; i < rE.size(); ++i) {
        double p1 = 0.0;
        double p0 = 0.0;
        pred_two_product(rE[i], B, p1, p0);
        double sum = 0.0;
        pred_two_sum(q, p0, sum, hh);
        if (hh != 0.0)
            h.push_back(hh);
        pred_two_sum(p1, sum, q, hh);
        if (hh != 0.0)
            h.push_back(hh);
    }
    if (q != 0.0)
        h.push_back(q);
    return h;
}

/// `e * f`, one scaling per component of `f`.
PredExpansion pred_mul(const PredExpansion& rE, const PredExpansion& rF) {
    PredExpansion acc;
    for (const double c : rF)
        acc = pred_sum(acc, pred_scale(rE, c));
    return acc;
}

/// The expansion's value rounded to a double: its sign is the sign of the
/// largest component, the exact sign of the expansion.
double pred_estimate(const PredExpansion& rE) {
    double s = 0.0;
    for (const double c : rE)
        s += c;
    if (s == 0.0 && !rE.empty())
        return rE.back();
    return s;
}

/// `a * d - b * c` of four expansions.
PredExpansion pred_minor(const PredExpansion& rA, const PredExpansion& rD, const PredExpansion& rB,
                         const PredExpansion& rC) {
    return pred_sub(pred_mul(rA, rD), pred_mul(rB, rC));
}

// The same arithmetic on fixed buffers, for the two predicates that inputs
// on a plane or a line reach constantly (a box's boundary layer, a flat
// section): each function below performs exactly the operations of its
// vector twin above, in the same order, so its components, and the estimate
// taken from them, are bit-identical; the expansions live on the stack, with
// capacities from their bounded lengths (a sum is at most the two lengths, a
// scaling twice the length), instead of a heap allocation per step.

/// `A - B` exactly, into @p pH (at most 2 components); returns the length.
int pred_fdiff(double A, double B, double* pH) {
    double x = 0.0;
    double y = 0.0;
    pred_two_diff(A, B, x, y);
    int n = 0;
    if (y != 0.0)
        pH[n++] = y;
    if (x != 0.0)
        pH[n++] = x;
    return n;
}

/// `e + s f` (s = 1 or -1), pred_sum's merge and chain, into @p pH, which
/// must hold `nE + nF` components and not alias either input; @p pG is
/// scratch of the same size.
int pred_fsum(const double* pE, int nE, const double* pF, int nF, double Sign, double* pH,
              double* pG) {
    if (nE == 0) {
        for (int k = 0; k < nF; ++k)
            pH[k] = Sign * pF[k];
        return nF;
    }
    if (nF == 0) {
        for (int k = 0; k < nE; ++k)
            pH[k] = pE[k];
        return nE;
    }
    int i = 0;
    int j = 0;
    int ng = 0;
    while (i < nE && j < nF) {
        if (std::fabs(pE[i]) <= std::fabs(pF[j]))
            pG[ng++] = pE[i++];
        else
            pG[ng++] = Sign * pF[j++];
    }
    while (i < nE)
        pG[ng++] = pE[i++];
    while (j < nF)
        pG[ng++] = Sign * pF[j++];
    int nh = 0;
    double q = pG[0];
    for (int k = 1; k < ng; ++k) {
        double qnew = 0.0;
        double hh = 0.0;
        pred_two_sum(q, pG[k], qnew, hh);
        if (hh != 0.0)
            pH[nh++] = hh;
        q = qnew;
    }
    if (q != 0.0)
        pH[nh++] = q;
    return nh;
}

/// `e * b`, pred_scale's, into @p pH (at most `2 nE` components).
int pred_fscale(const double* pE, int nE, double B, double* pH) {
    if (nE == 0 || B == 0.0)
        return 0;
    int nh = 0;
    double q = 0.0;
    double hh = 0.0;
    pred_two_product(pE[0], B, q, hh);
    if (hh != 0.0)
        pH[nh++] = hh;
    for (int i = 1; i < nE; ++i) {
        double p1 = 0.0;
        double p0 = 0.0;
        pred_two_product(pE[i], B, p1, p0);
        double sum = 0.0;
        pred_two_sum(q, p0, sum, hh);
        if (hh != 0.0)
            pH[nh++] = hh;
        pred_two_sum(p1, sum, q, hh);
        if (hh != 0.0)
            pH[nh++] = hh;
    }
    if (q != 0.0)
        pH[nh++] = q;
    return nh;
}

/// `e * f`, pred_mul's (one scaling of `e` per component of `f`, summed in
/// order), into @p pH, which must hold `2 nE nF` components; @p pScratch
/// must hold `2 (2 nE nF) + 2 nE`.
int pred_fmul(const double* pE, int nE, const double* pF, int nF, double* pH, double* pScratch) {
    const int cap = 2 * nE * nF;
    double* p_acc = pScratch;
    double* p_merge = p_acc + cap;
    double* p_term = p_merge + cap;
    int nacc = 0;
    // The running sum alternates between @p pH and p_acc (no copy per term);
    // the same sums in the same order.
    const double* p_cur = p_acc;
    for (int k = 0; k < nF; ++k) {
        double* p_out = (p_cur == pH) ? p_acc : pH;
        const int nt = pred_fscale(pE, nE, pF[k], p_term);
        nacc = pred_fsum(p_cur, nacc, p_term, nt, 1.0, p_out, p_merge);
        p_cur = p_out;
    }
    if (p_cur != pH)
        for (int c = 0; c < nacc; ++c)
            pH[c] = p_cur[c];  // NOSONAR(cpp:S836): pred_fsum wrote the first nacc
    return nacc;
}

/// pred_estimate's.
double pred_festimate(const double* pE, int nE) {
    double s = 0.0;
    for (int k = 0; k < nE; ++k)
        s += pE[k];
    if (s == 0.0 && nE > 0)
        return pE[nE - 1];
    return s;
}

/// `a d - b c` of four expansions of at most 2 components (pred_minor's),
/// into @p pH (at most 16).
int pred_fminor2(const double* pA, int nA, const double* pD, int nD, const double* pB, int nB,
                 const double* pC, int nC, double* pH) {
    double ad[8];
    double bc[8];
    double scratch[2 * 8 + 4];
    double merge[16];
    const int nad = pred_fmul(pA, nA, pD, nD, ad, scratch);
    const int nbc = pred_fmul(pB, nB, pC, nC, bc, scratch);
    return pred_fsum(ad, nad, bc, nbc, -1.0, pH, merge);
}

MIO_NOINLINE double pred_orient2d_exact(const double* pA, const double* pB, const double* pC) {
    double acx[2], acy[2], bcx[2], bcy[2];
    const int nacx = pred_fdiff(pA[0], pC[0], acx);
    const int nacy = pred_fdiff(pA[1], pC[1], acy);
    const int nbcx = pred_fdiff(pB[0], pC[0], bcx);
    const int nbcy = pred_fdiff(pB[1], pC[1], bcy);
    double det[16];
    const int n = pred_fminor2(acx, nacx, bcy, nbcy, acy, nacy, bcx, nbcx, det);
    return pred_festimate(det, n);
}

MIO_NOINLINE double pred_incircle_exact(const double* pA, const double* pB, const double* pC,
                                        const double* pD) {
    // The same expansion arithmetic as the PredExpansion form (pred_mul,
    // pred_sum), on stack arrays sized for the worst case: no allocation.
    double d[6][2];
    int nd[6];
    const double* pts[3] = {pA, pB, pC};
    for (int i = 0; i < 3; ++i)
        for (int k = 0; k < 2; ++k)
            nd[2 * i + k] = pred_fdiff(pts[i][k], pD[k], d[2 * i + k]);
    // adx = d[0], ady = d[1], bdx = d[2], bdy = d[3], cdx = d[4], cdy = d[5].
    double sq[2][8];
    double scratch[1100];
    double merge[1536];
    double lift[3][16];
    int nlift[3];
    for (std::size_t i = 0; i < 3; ++i) {
        const std::size_t ix = 2 * i;
        const int nx = pred_fmul(d[ix], nd[ix], d[ix], nd[ix], sq[0], scratch);
        const int ny = pred_fmul(d[ix + 1], nd[ix + 1], d[ix + 1], nd[ix + 1], sq[1], scratch);
        nlift[i] = pred_fsum(sq[0], nx, sq[1], ny, 1.0, lift[i], merge);
    }
    double m[16];
    double term[512];
    double det[1536];
    double next[1536];
    // alift (bdx cdy - cdx bdy) + blift (cdx ady - adx cdy) + clift (adx bdy - bdx ady).
    const int k_ix[3][4] = {{2, 5, 4, 3}, {4, 1, 0, 5}, {0, 3, 2, 1}};
    int n = 0;
    for (int i = 0; i < 3; ++i) {
        const int* r = k_ix[i];
        const int nm = pred_fminor2(d[r[0]], nd[r[0]], d[r[1]], nd[r[1]], d[r[2]], nd[r[2]],
                                    d[r[3]], nd[r[3]], m);
        if (i == 0) {
            n = pred_fmul(lift[0], nlift[0], m, nm, det, scratch);
        } else {
            const int nt = pred_fmul(lift[i], nlift[i], m, nm, term, scratch);
            double* p_in = (i == 1) ? det : next;
            double* p_out = (i == 1) ? next : det;
            n = pred_fsum(p_in, n, term, nt, 1.0, p_out, merge);
        }
    }
    return pred_festimate(det, n);
}

double pred_orient3d_exact(const double* pA, const double* pB, const double* pC, const double* pD) {
    double d[9][2];
    int nd[9];
    const double* pts[3] = {pA, pB, pC};
    for (int i = 0; i < 3; ++i)
        for (int k = 0; k < 3; ++k)
            nd[3 * i + k] = pred_fdiff(pts[i][k], pD[k], d[3 * i + k]);
    // adx = d[0], ady = d[1], adz = d[2], bdx = d[3], ..., cdz = d[8].
    const auto minor = [&](int A, int Dd, int B, int C, double* pH) {
        return pred_fminor2(d[A], nd[A], d[Dd], nd[Dd], d[B], nd[B], d[C], nd[C], pH);
    };
    double m[16];
    double term[64];
    double scratch[2 * 64 + 4];
    double det[192];
    double next[192];
    double merge[192];
    // adz (bdx cdy - cdx bdy) + bdz (cdx ady - adx cdy) + cdz (adx bdy - bdx ady).
    int nm = minor(3, 7, 6, 4, m);
    int n = pred_fmul(d[2], nd[2], m, nm, det, scratch);
    nm = minor(6, 1, 0, 7, m);
    int nt = pred_fmul(d[5], nd[5], m, nm, term, scratch);
    n = pred_fsum(det, n, term, nt, 1.0, next, merge);
    nm = minor(0, 4, 3, 1, m);
    nt = pred_fmul(d[8], nd[8], m, nm, term, scratch);
    n = pred_fsum(next, n, term, nt, 1.0, det, merge);
    return pred_festimate(det, n);
}

/// The insphere determinant on fixed buffers, for a point on or near the
/// sphere (a grid's points are on it constantly). Differences of at most 2
/// components give minors of 16, cofactors of 192, lifts of 24 and products of
/// 9216, so the last ones live in a buffer each thread keeps. Every product
/// scales its longer factor by the components of its shorter one.
MIO_NOINLINE double pred_insphere_exact(const double* pA, const double* pB, const double* pC,
                                        const double* pD, const double* pE) {
    constexpr std::ptrdiff_t product_size = std::ptrdiff_t{2} * 24 * 192;
    static thread_local std::vector<double> buffer;
    if (buffer.empty())
        buffer.resize(static_cast<std::size_t>(13 * product_size + 384));
    double* p_term = buffer.data();
    double* p_half[2] = {p_term + product_size, p_term + 3 * product_size};  // sums of two products
    double* p_det = p_half[1] + 2 * product_size;                            // and of all four
    double* p_merge = p_det + 4 * product_size;                              // and the scratch
    double d[4][3][2];
    int nd[4][3];
    const double* pts[4] = {pA, pB, pC, pD};
    for (int i = 0; i < 4; ++i)
        for (int k = 0; k < 3; ++k)
            nd[i][k] = pred_fdiff(pts[i][k], pE[k], d[i][k]);
    // The 2x2 minors of the (x, y) columns, then the 3x3 cofactors and the
    // lifted determinant in the paper's arrangement:
    // (dlift abc - clift dab) + (blift cda - alift bcd).
    enum { kAb, kBc, kCd, kDa, kAc, kBd };
    constexpr int minor_rows[6][2] = {{0, 1}, {1, 2}, {2, 3}, {3, 0}, {0, 2}, {1, 3}};
    double m[6][16];
    int nm[6];
    for (int k = 0; k < 6; ++k) {
        const int i = minor_rows[k][0], j = minor_rows[k][1];
        nm[k] = pred_fminor2(d[i][0], nd[i][0], d[j][1], nd[j][1], d[j][0], nd[j][0], d[i][1],
                             nd[i][1], m[k]);
    }
    // Each cofactor: three terms (a point's z, a minor, a sign), in the order
    // abc, dab, cda, bcd, with the point whose lift multiplies it.
    struct Term {
        int mPoint, mMinor;
        double mSign;
    };
    constexpr Term cofactor[4][3] = {{{0, kBc, 1.0}, {1, kAc, -1.0}, {2, kAb, 1.0}},
                                     {{3, kAb, 1.0}, {0, kBd, 1.0}, {1, kDa, 1.0}},
                                     {{2, kDa, 1.0}, {3, kAc, 1.0}, {0, kCd, 1.0}},
                                     {{1, kCd, 1.0}, {2, kBd, -1.0}, {3, kBc, 1.0}}};
    constexpr int lift_of[4] = {3, 2, 1, 0};
    int nhalf[2] = {0, 0};
    for (int c = 0; c < 4; ++c) {
        double part[64], sum2[128], cof[192], merge[192], scratch[2 * 64 + 32];
        int n2 = 0, ncof = 0;
        for (int t = 0; t < 3; ++t) {
            const Term& r_t = cofactor[c][t];
            const int np = pred_fmul(m[r_t.mMinor], nm[r_t.mMinor], d[r_t.mPoint][2],
                                     nd[r_t.mPoint][2], part, scratch);
            if (t == 0) {
                std::copy(part, part + np, cof);
                ncof = np;
            } else if (t == 1) {
                n2 = pred_fsum(cof, ncof, part, np, r_t.mSign, sum2, merge);
            } else {
                ncof = pred_fsum(sum2, n2, part, np, r_t.mSign, cof, merge);
            }
        }
        const int l = lift_of[c];
        double sq[3][8], xy[16], lift[24];
        int nsq[3];
        for (int k = 0; k < 3; ++k)
            nsq[k] = pred_fmul(d[l][k], nd[l][k], d[l][k], nd[l][k], sq[k], scratch);
        const int nxy = pred_fsum(sq[0], nsq[0], sq[1], nsq[1], 1.0, xy, merge);
        const int nlift = pred_fsum(xy, nxy, sq[2], nsq[2], 1.0, lift, merge);
        const bool lift_short = nlift <= ncof;
        const int nterm =
            pred_fmul(lift_short ? cof : lift, lift_short ? ncof : nlift, lift_short ? lift : cof,
                      lift_short ? nlift : ncof, p_term, p_merge);
        double* p_out = p_half[c / 2];
        if (c % 2 == 0) {
            std::copy(p_term, p_term + nterm, p_out);
            nhalf[c / 2] = nterm;
        } else {
            nhalf[c / 2] = pred_fsum(p_out, nhalf[c / 2], p_term, nterm, -1.0, p_det, p_merge);
            std::copy(p_det, p_det + nhalf[c / 2], p_out);
        }
    }
    const int n = pred_fsum(p_half[0], nhalf[0], p_half[1], nhalf[1], 1.0, p_det, p_merge);
    return pred_festimate(p_det, n);
}

/// An unevaluated sum of two doubles, and the two operations `insphere`'s
/// middle stage needs. With magnitudes in place of values, each is off by less
/// than 8 eps^2 of its result.
struct PredTwo {
    double mHi, mLo;
};

MIO_ALWAYS_INLINE PredTwo pred_two_add(const PredTwo& rA, const PredTwo& rB) {
    MESHIOPLUSPLUS_PRED_NO_CONTRACT
    double x = 0.0, y = 0.0;
    pred_two_sum(rA.mHi, rB.mHi, x, y);
    PredTwo r{};
    pred_two_sum(x, y + (rA.mLo + rB.mLo), r.mHi, r.mLo);
    return r;
}

MIO_ALWAYS_INLINE PredTwo pred_two_mul(const PredTwo& rA, const PredTwo& rB) {
    MESHIOPLUSPLUS_PRED_NO_CONTRACT
    double x = 0.0, y = 0.0;
    pred_two_product(rA.mHi, rB.mHi, x, y);
    PredTwo r{};
    pred_two_sum(x, y + (rA.mHi * rB.mLo + rA.mLo * rB.mHi), r.mHi, r.mLo);
    return r;
}

MIO_ALWAYS_INLINE PredTwo pred_two_neg(const PredTwo& rA) {
    return {-rA.mHi, -rA.mLo};
}

/// The exponent of the lowest set bit of a normal number: it is a whole
/// multiple of two to that power. Very low for zero's neighbours.
MIO_ALWAYS_INLINE int pred_lowest_bit(double A) {
    const std::uint64_t bits = std::bit_cast<std::uint64_t>(A);
    const int e = static_cast<int>((bits >> 52) & 0x7ffU);
    if (e == 0)
        return -1074;
    return e - 1075 + std::countr_zero(bits | (std::uint64_t{1} << 52));
}

/// Whether each coordinate takes at most two values over the five points. They
/// are corners of one box then, and lie on the sphere around it exactly.
bool pred_on_one_box(const double* pA, const double* pB, const double* pC, const double* pD,
                     const double* pE) {
    for (int k = 0; k < 3; ++k) {
        const double one = pE[k];
        double other = one;
        for (const double* p : {pA, pB, pC, pD}) {
            if (p[k] == one || p[k] == other)
                continue;
            if (other != one)
                return false;
            other = p[k];
        }
    }
    return true;
}

/// `insphere` where the filter cannot tell: the determinant in twice the
/// precision, from differences that are exact. It has ten operations between
/// a difference and the result, so it is off by less than 100 eps^2 of the
/// permanent; the bound takes 1024. What that leaves is mostly an exact zero, of
/// points on a lattice; the corners of one box are told first. All differences are multiples of
/// some 2^k then, and the determinant, a sum of products of five, is one of 2^5k: when it is
/// smaller than that, it is zero. The exact stage has the rest, and all inputs so large or small
/// that a product could overflow or lose bits below the last double.
MIO_NOINLINE double pred_insphere_close(const double* pA, const double* pB, const double* pC,
                                        const double* pD, const double* pE, double Permanent) {
    MESHIOPLUSPLUS_PRED_NO_CONTRACT
    if (pred_on_one_box(pA, pB, pC, pD, pE))
        return 0.0;
    const double* pts[4] = {pA, pB, pC, pD};
    PredTwo d[4][3];
    double largest = 0.0;
    for (int i = 0; i < 4; ++i)
        for (int k = 0; k < 3; ++k) {
            pred_two_diff(pts[i][k], pE[k], d[i][k].mHi, d[i][k].mLo);
            largest = std::max(largest, std::fabs(d[i][k].mHi));
        }
    if (!(largest < 1e50 && Permanent > 1e-100))
        return pred_insphere_exact(pA, pB, pC, pD, pE);
    const auto minor = [&](int I, int J) {
        return pred_two_add(pred_two_mul(d[I][0], d[J][1]),
                            pred_two_neg(pred_two_mul(d[J][0], d[I][1])));
    };
    const auto cofactor = [&](int I, const PredTwo& rI, int J, const PredTwo& rJ, int K,
                              const PredTwo& rK) {
        return pred_two_add(pred_two_add(pred_two_mul(d[I][2], rI), pred_two_mul(d[J][2], rJ)),
                            pred_two_mul(d[K][2], rK));
    };
    const auto lifted = [&](int I, const PredTwo& rCofactor) {
        const PredTwo lift = pred_two_add(
            pred_two_add(pred_two_mul(d[I][0], d[I][0]), pred_two_mul(d[I][1], d[I][1])),
            pred_two_mul(d[I][2], d[I][2]));
        return pred_two_mul(lift, rCofactor);
    };
    const PredTwo ab = minor(0, 1), bc = minor(1, 2), cd = minor(2, 3), da = minor(3, 0),
                  ac = minor(0, 2), bd = minor(1, 3);
    const PredTwo abc = cofactor(0, bc, 1, pred_two_neg(ac), 2, ab);
    const PredTwo bcd = cofactor(1, cd, 2, pred_two_neg(bd), 3, bc);
    const PredTwo cda = cofactor(2, da, 3, ac, 0, cd);
    const PredTwo dab = cofactor(3, ab, 0, bd, 1, da);
    const PredTwo det = pred_two_add(pred_two_add(lifted(3, abc), pred_two_neg(lifted(2, dab))),
                                     pred_two_add(lifted(1, cda), pred_two_neg(lifted(0, bcd))));
    const double bound = 1024.0 * kPredEps * kPredEps * Permanent;
    if (std::fabs(det.mHi) > bound)
        return det.mHi;
    int unit = 1024;
    for (const auto& r_row : d)
        for (const PredTwo& r_x : r_row) {
            if (r_x.mHi != 0.0)
                unit = std::min(unit, pred_lowest_bit(r_x.mHi));
            if (r_x.mLo != 0.0)
                unit = std::min(unit, pred_lowest_bit(r_x.mLo));
        }
    if (unit > -200 && unit < 200 && 2.0 * bound < std::ldexp(1.0, 5 * unit))
        return 0.0;
    return pred_insphere_exact(pA, pB, pC, pD, pE);
}

/// `(a - p) . (b - p)` and `(a - p) x (b - p)` exactly.
void pred_dot_cross_exact(const double* pA, const double* pB, const double* pP, PredExpansion& rDot,
                          PredExpansion& rCross) {
    const PredExpansion apx = pred_diff(pA[0], pP[0]);
    const PredExpansion apy = pred_diff(pA[1], pP[1]);
    const PredExpansion bpx = pred_diff(pB[0], pP[0]);
    const PredExpansion bpy = pred_diff(pB[1], pP[1]);
    rDot = pred_sum(pred_mul(apx, bpx), pred_mul(apy, bpy));
    rCross = pred_minor(apx, bpy, apy, bpx);
}

double pred_diametral_exact(const double* pA, const double* pB, const double* pP) {
    PredExpansion dot;
    PredExpansion cross;
    pred_dot_cross_exact(pA, pB, pP, dot, cross);
    return pred_estimate(dot);
}

double pred_lens_angle_exact(const double* pA, const double* pB, const double* pP) {
    PredExpansion dot;
    PredExpansion cross;
    pred_dot_cross_exact(pA, pB, pP, dot, cross);
    return pred_estimate(pred_sub(pred_scale(pred_mul(dot, dot), 3.0), pred_mul(cross, cross)));
}

}  // namespace

void predicates_two_product(double A, double B, double& rX, double& rY) {
    pred_two_product(A, B, rX, rY);
}

// The expansion arithmetic for exact constructions (detail/expansion.hpp).
Expansion exp_diff(double A, double B) {
    return pred_diff(A, B);
}
Expansion exp_of(double A) {
    return A == 0.0 ? Expansion{} : Expansion{A};
}
Expansion exp_sum(const Expansion& rE, const Expansion& rF) {
    return pred_sum(rE, rF);
}
Expansion exp_sub(const Expansion& rE, const Expansion& rF) {
    return pred_sub(rE, rF);
}
Expansion exp_scale(const Expansion& rE, double B) {
    return pred_scale(rE, B);
}
Expansion exp_mul(const Expansion& rE, const Expansion& rF) {
    // The shorter one scaled by: one scaling per component of `rF`.
    return rE.size() < rF.size() ? pred_mul(rF, rE) : pred_mul(rE, rF);
}
Expansion exp_compress(const Expansion& rE) {
    MESHIOPLUSPLUS_PRED_NO_CONTRACT
    // Not `return rE`: GCC 13 warns (stringop-overflow) on that copy.
    if (rE.size() < 2)
        return rE.empty() ? Expansion{} : Expansion{rE.front()};
    // Down: each component absorbs the ones below it, what is left over goes on.
    Expansion g(rE.size());
    std::size_t bottom = rE.size() - 1;
    double q = rE.back();
    for (std::size_t i = rE.size() - 1; i-- > 0;) {
        const double sum = q + rE[i];
        const double rest = rE[i] - (sum - q);
        if (rest != 0.0) {
            g[bottom--] = sum;
            q = rest;
        } else {
            q = sum;
        }
    }
    g[bottom] = q;
    // And up again, dropping the zeros.
    Expansion out;
    for (std::size_t i = bottom + 1; i < rE.size(); ++i) {
        const double sum = g[i] + q;
        const double rest = q - (sum - g[i]);
        if (rest != 0.0)
            out.push_back(rest);
        q = sum;
    }
    if (q != 0.0)
        out.push_back(q);
    return out;
}
double exp_estimate(const Expansion& rE) {
    return pred_estimate(rE);
}
int exp_sign(const Expansion& rE) {
    // Nonoverlapping and increasing: the largest component has the sign.
    if (rE.empty())
        return 0;
    return rE.back() > 0.0 ? 1 : (rE.back() < 0.0 ? -1 : 0);
}

double orient2d(const double* pA, const double* pB, const double* pC) {
    MESHIOPLUSPLUS_PRED_NO_CONTRACT
    const double detleft = (pA[0] - pC[0]) * (pB[1] - pC[1]);
    const double detright = (pA[1] - pC[1]) * (pB[0] - pC[0]);
    const double det = detleft - detright;
    double detsum = 0.0;
    if (detleft > 0.0) {
        if (detright <= 0.0)
            return det;
        detsum = detleft + detright;
    } else if (detleft < 0.0) {
        if (detright >= 0.0)
            return det;
        detsum = -detleft - detright;
    } else {
        return det;
    }
    const double errbound = kPredCcwBound * detsum;
    if (det >= errbound || -det >= errbound)
        return det;
    return pred_orient2d_exact(pA, pB, pC);
}

double incircle(const double* pA, const double* pB, const double* pC, const double* pD) {
    MESHIOPLUSPLUS_PRED_NO_CONTRACT
    const double adx = pA[0] - pD[0];
    const double bdx = pB[0] - pD[0];
    const double cdx = pC[0] - pD[0];
    const double ady = pA[1] - pD[1];
    const double bdy = pB[1] - pD[1];
    const double cdy = pC[1] - pD[1];
    const double bdxcdy = bdx * cdy;
    const double cdxbdy = cdx * bdy;
    const double alift = adx * adx + ady * ady;
    const double cdxady = cdx * ady;
    const double adxcdy = adx * cdy;
    const double blift = bdx * bdx + bdy * bdy;
    const double adxbdy = adx * bdy;
    const double bdxady = bdx * ady;
    const double clift = cdx * cdx + cdy * cdy;
    const double det =
        alift * (bdxcdy - cdxbdy) + blift * (cdxady - adxcdy) + clift * (adxbdy - bdxady);
    const double permanent = (std::fabs(bdxcdy) + std::fabs(cdxbdy)) * alift +
                             (std::fabs(cdxady) + std::fabs(adxcdy)) * blift +
                             (std::fabs(adxbdy) + std::fabs(bdxady)) * clift;
    const double errbound = kPredIccBound * permanent;
    if (det > errbound || -det > errbound)
        return det;
    return pred_incircle_exact(pA, pB, pC, pD);
}

double orient3d(const double* pA, const double* pB, const double* pC, const double* pD) {
    MESHIOPLUSPLUS_PRED_NO_CONTRACT
    const double adx = pA[0] - pD[0];
    const double bdx = pB[0] - pD[0];
    const double cdx = pC[0] - pD[0];
    const double ady = pA[1] - pD[1];
    const double bdy = pB[1] - pD[1];
    const double cdy = pC[1] - pD[1];
    const double adz = pA[2] - pD[2];
    const double bdz = pB[2] - pD[2];
    const double cdz = pC[2] - pD[2];
    const double bdxcdy = bdx * cdy;
    const double cdxbdy = cdx * bdy;
    const double cdxady = cdx * ady;
    const double adxcdy = adx * cdy;
    const double adxbdy = adx * bdy;
    const double bdxady = bdx * ady;
    const double det = adz * (bdxcdy - cdxbdy) + bdz * (cdxady - adxcdy) + cdz * (adxbdy - bdxady);
    const double permanent = (std::fabs(bdxcdy) + std::fabs(cdxbdy)) * std::fabs(adz) +
                             (std::fabs(cdxady) + std::fabs(adxcdy)) * std::fabs(bdz) +
                             (std::fabs(adxbdy) + std::fabs(bdxady)) * std::fabs(cdz);
    const double errbound = kPredO3dBound * permanent;
    if (det > errbound || -det > errbound)
        return det;
    // Four points in a plane normal to an axis, the case a box is full of: a
    // difference is 0 only between equal coordinates, so this one is exact.
    if ((adx == 0.0 && bdx == 0.0 && cdx == 0.0) || (ady == 0.0 && bdy == 0.0 && cdy == 0.0) ||
        (adz == 0.0 && bdz == 0.0 && cdz == 0.0))
        return 0.0;
    return pred_orient3d_exact(pA, pB, pC, pD);
}

double insphere(const double* pA, const double* pB, const double* pC, const double* pD,
                const double* pE) {
    MESHIOPLUSPLUS_PRED_NO_CONTRACT
    const double aex = pA[0] - pE[0];
    const double bex = pB[0] - pE[0];
    const double cex = pC[0] - pE[0];
    const double dex = pD[0] - pE[0];
    const double aey = pA[1] - pE[1];
    const double bey = pB[1] - pE[1];
    const double cey = pC[1] - pE[1];
    const double dey = pD[1] - pE[1];
    const double aez = pA[2] - pE[2];
    const double bez = pB[2] - pE[2];
    const double cez = pC[2] - pE[2];
    const double dez = pD[2] - pE[2];

    const double aexbey = aex * bey;
    const double bexaey = bex * aey;
    const double ab = aexbey - bexaey;
    const double bexcey = bex * cey;
    const double cexbey = cex * bey;
    const double bc = bexcey - cexbey;
    const double cexdey = cex * dey;
    const double dexcey = dex * cey;
    const double cd = cexdey - dexcey;
    const double dexaey = dex * aey;
    const double aexdey = aex * dey;
    const double da = dexaey - aexdey;
    const double aexcey = aex * cey;
    const double cexaey = cex * aey;
    const double ac = aexcey - cexaey;
    const double bexdey = bex * dey;
    const double dexbey = dex * bey;
    const double bd = bexdey - dexbey;

    const double abc = aez * bc - bez * ac + cez * ab;
    const double bcd = bez * cd - cez * bd + dez * bc;
    const double cda = cez * da + dez * ac + aez * cd;
    const double dab = dez * ab + aez * bd + bez * da;

    const double alift = aex * aex + aey * aey + aez * aez;
    const double blift = bex * bex + bey * bey + bez * bez;
    const double clift = cex * cex + cey * cey + cez * cez;
    const double dlift = dex * dex + dey * dey + dez * dez;

    const double det = (dlift * abc - clift * dab) + (blift * cda - alift * bcd);

    const double ab_p = std::fabs(aexbey) + std::fabs(bexaey);
    const double bc_p = std::fabs(bexcey) + std::fabs(cexbey);
    const double cd_p = std::fabs(cexdey) + std::fabs(dexcey);
    const double da_p = std::fabs(dexaey) + std::fabs(aexdey);
    const double ac_p = std::fabs(aexcey) + std::fabs(cexaey);
    const double bd_p = std::fabs(bexdey) + std::fabs(dexbey);
    const double aezp = std::fabs(aez);
    const double bezp = std::fabs(bez);
    const double cezp = std::fabs(cez);
    const double dezp = std::fabs(dez);
    const double permanent = (aezp * bc_p + bezp * ac_p + cezp * ab_p) * dlift +
                             (dezp * ab_p + aezp * bd_p + bezp * da_p) * clift +
                             (cezp * da_p + dezp * ac_p + aezp * cd_p) * blift +
                             (bezp * cd_p + cezp * bd_p + dezp * bc_p) * alift;
    // Twice the paper's bound: conservative, the next stages decide the rest.
    const double errbound = 2.0 * kPredIspBound * permanent;
    if (det > errbound || -det > errbound)
        return det;
    return pred_insphere_close(pA, pB, pC, pD, pE, permanent);
}

double diametral(const double* pA, const double* pB, const double* pP) {
    MESHIOPLUSPLUS_PRED_NO_CONTRACT
    // orient2d's shape (two products of differences, summed): its bound.
    const double xx = (pA[0] - pP[0]) * (pB[0] - pP[0]);
    const double yy = (pA[1] - pP[1]) * (pB[1] - pP[1]);
    const double dot = xx + yy;
    const double errbound = kPredCcwBound * (std::fabs(xx) + std::fabs(yy));
    if (dot > errbound || -dot > errbound)
        return dot;
    return pred_diametral_exact(pA, pB, pP);
}

double lens_angle(const double* pA, const double* pB, const double* pP) {
    MESHIOPLUSPLUS_PRED_NO_CONTRACT
    const double apx = pA[0] - pP[0];
    const double apy = pA[1] - pP[1];
    const double bpx = pB[0] - pP[0];
    const double bpy = pB[1] - pP[1];
    const double xx = apx * bpx;
    const double yy = apy * bpy;
    const double xy = apx * bpy;
    const double yx = apy * bpx;
    const double dot = xx + yy;
    const double cross = xy - yx;
    const double det = 3.0 * (dot * dot) - cross * cross;
    // The dot and cross products are each within (3 + 16 eps) eps of their
    // permanent P (orient2d's bound), so their squares are within about
    // 6 eps P^2, the weighted sum within 24 eps P^2 and its roundings
    // within 8 eps P^2: 64 eps P^2 bounds the error with room to spare.
    const double permanent = std::fabs(xx) + std::fabs(yy) + std::fabs(xy) + std::fabs(yx);
    const double errbound = 64.0 * kPredEps * (permanent * permanent);
    if (det > errbound || -det > errbound)
        return det;
    return pred_lens_angle_exact(pA, pB, pP);
}

namespace {

// Numbers as unevaluated sums of two doubles. Each operation is within 16 u^2
// of its result, u = 2^-53 (Joldes, Muller and Popescu, ACM TOMS 44(2), 2017).
struct PredPair {
    double mHi, mLo;
};

inline PredPair pred_pair_add(PredPair A, PredPair B) {
    MESHIOPLUSPLUS_PRED_NO_CONTRACT
    double s = 0.0, e = 0.0, t = 0.0, f = 0.0;
    pred_two_sum(A.mHi, B.mHi, s, e);
    pred_two_sum(A.mLo, B.mLo, t, f);
    double hi = 0.0, lo = 0.0;
    pred_two_sum(s, e + t, hi, lo);
    pred_two_sum(hi, lo + f, s, e);
    return {s, e};
}

inline PredPair pred_pair_sub(PredPair A, PredPair B) {
    return pred_pair_add(A, {-B.mHi, -B.mLo});
}

inline PredPair pred_pair_mul(PredPair A, PredPair B) {
    MESHIOPLUSPLUS_PRED_NO_CONTRACT
    double p = 0.0, e = 0.0, hi = 0.0, lo = 0.0;
    pred_two_product(A.mHi, B.mHi, p, e);
    e += A.mHi * B.mLo + A.mLo * B.mHi;
    pred_two_sum(p, e, hi, lo);
    return {hi, lo};
}

struct PredPairRow {
    PredPair mX[3];
};

// The differences from rTo, with the largest of them and of the coordinates on
// each axis.
template <std::size_t N>
void pred_pair_rows(const std::array<const PairPoint*, N>& rFrom, const PairPoint& rTo,
                    std::array<PredPairRow, N>& rRows, std::array<double, 3>& rMost,
                    std::array<double, 3>& rSize) {
    for (std::size_t k = 0; k < 3; ++k) {
        rSize[k] = std::max(rSize[k], std::fabs(rTo.mHi[k]));
        for (std::size_t i = 0; i < N; ++i) {
            rRows[i].mX[k] =
                pred_pair_sub({rFrom[i]->mHi[k], rFrom[i]->mLo[k]}, {rTo.mHi[k], rTo.mLo[k]});
            rMost[k] = std::max(rMost[k], std::fabs(rRows[i].mX[k].mHi));
            rSize[k] = std::max(rSize[k], std::fabs(rFrom[i]->mHi[k]));
        }
    }
}

PredPair pred_pair_det3(const PredPairRow& rA, const PredPairRow& rB, const PredPairRow& rC) {
    PredPair sum{0.0, 0.0};
    for (std::size_t k = 0; k < 3; ++k) {
        const std::size_t u = (k + 1) % 3, v = (k + 2) % 3;
        const PredPair minor =
            pred_pair_sub(pred_pair_mul(rB.mX[u], rC.mX[v]), pred_pair_mul(rB.mX[v], rC.mX[u]));
        sum = pred_pair_add(sum, pred_pair_mul(rA.mX[k], minor));
    }
    return sum;
}

}  // namespace

double orient3d_pairs(const PairPoint& rA, const PairPoint& rB, const PairPoint& rC,
                      const PairPoint& rD) {
    std::array<PredPairRow, 3> m{};
    std::array<double, 3> most{}, size{};
    pred_pair_rows<3>({&rA, &rB, &rC}, rD, m, most, size);
    // A difference is within 36 u^2 of the size on its axis, and `most` at most
    // twice that: the six products of three are within 6 (36 + 2 * 5 * 16) u^2 of
    // the size on one axis times the greatest differences on the others, summed
    // over the axes, below 2^11 u^2 = 2^-95 of it; and what is above 2^-64 is
    // within 2^-31 of itself.
    const double det = pred_pair_det3(m[0], m[1], m[2]).mHi;
    const double scale =
        size[0] * most[1] * most[2] + most[0] * size[1] * most[2] + most[0] * most[1] * size[2];
    return std::fabs(det) > 0x1p-64 * scale ? det : 0.0;
}

int insphere_pairs(const PairPoint& rA, const PairPoint& rB, const PairPoint& rC,
                   const PairPoint& rD, const PairPoint& rE) {
    std::array<PredPairRow, 4> m{};
    std::array<double, 3> mosts{}, sizes{};
    pred_pair_rows<4>({&rA, &rB, &rC, &rD}, rE, m, mosts, sizes);
    const double most = std::max({mosts[0], mosts[1], mosts[2]});
    const double size = std::max({sizes[0], sizes[1], sizes[2]});
    std::array<PredPair, 4> lift{};
    for (std::size_t i = 0; i < 4; ++i)
        lift[i] = pred_pair_add(pred_pair_add(pred_pair_mul(m[i].mX[0], m[i].mX[0]),
                                              pred_pair_mul(m[i].mX[1], m[i].mX[1])),
                                pred_pair_mul(m[i].mX[2], m[i].mX[2]));
    const double det =
        pred_pair_sub(pred_pair_add(pred_pair_mul(lift[1], pred_pair_det3(m[0], m[2], m[3])),
                                    pred_pair_mul(lift[3], pred_pair_det3(m[0], m[1], m[2]))),
                      pred_pair_add(pred_pair_mul(lift[0], pred_pair_det3(m[1], m[2], m[3])),
                                    pred_pair_mul(lift[2], pred_pair_det3(m[0], m[1], m[3]))))
            .mHi;
    // As above: four products of a lift, at most three squares, and such a
    // determinant.
    const double bound = 0x1p-88 * size * most * most * most * most;
    return det > bound ? 1 : (det < -bound ? -1 : 0);
}

}  // namespace meshioplusplus::detail

#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC pop_options
#endif
#undef MESHIOPLUSPLUS_PRED_NO_CONTRACT
