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

// The tile rasterizer. See detail/raster.hpp for the determinism contract.

// System includes
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <vector>

// Project includes
#include "meshioplusplus/parallel.hpp"

// Project includes (private, not installed)
#include "always_inline.hpp"
#include "raster.hpp"

namespace meshioplusplus::detail {
namespace {

using RstColor = std::array<std::uint8_t, 4>;

constexpr std::int64_t kRstOne = std::int64_t{1} << kRasterSubBits;
constexpr std::int64_t kRstHalf = kRstOne / 2;

// A screen coordinate in fixed point, clamped so every edge-function product
// fits in 64 bits (|coordinate| <= 2^26, differences <= 2^27, products <= 2^54).
std::int64_t rst_fixed(double v) {
    if (std::isnan(v))
        v = 0.0;
    if (v > kRasterLimitPx)
        v = kRasterLimitPx;
    if (v < -kRasterLimitPx)
        v = -kRasterLimitPx;
    return std::llround(v * static_cast<double>(kRstOne));
}

std::int64_t rst_floor_div(std::int64_t a, std::int64_t b) {
    std::int64_t q = a / b;
    if ((a % b) != 0 && a < 0)
        --q;
    return q;
}

// The first and last pixel whose centre (p * one + half) lies in [lo, hi].
std::int64_t rst_first_px(std::int64_t Lo) {
    return -rst_floor_div(-(Lo - kRstHalf), kRstOne);
}
std::int64_t rst_last_px(std::int64_t Hi) {
    return rst_floor_div(Hi - kRstHalf, kRstOne);
}

std::uint8_t rst_scale(std::uint8_t c, double Intensity) {
    const double v = static_cast<double>(c) * Intensity + 0.5;
    if (!(v > 0.0))
        return 0;
    if (v >= 255.0)
        return 255;
    return static_cast<std::uint8_t>(v);
}

// The top-left rule: an edge a->b of a positively oriented triangle (interior
// where the edge function grows; y points down) is a left edge when it runs
// upward, and a top edge when it is horizontal and runs right.
bool rst_top_left(std::int64_t Dx, std::int64_t Dy) {
    return Dy < 0 || (Dy == 0 && Dx > 0);
}

struct RstTri {
    std::int32_t mX[3]{};
    std::int32_t mY[3]{};
    double mZ[3]{};
    double mI[3]{};
    std::int64_t mArea = 0;
    std::int64_t mId = -1;
    std::int32_t mPx0 = 0, mPx1 = -1, mPy0 = 0, mPy1 = -1;
    RstColor mColor{};
    std::uint8_t mBias[3]{};  // 0 on a top-left edge, 1 (representing -1) otherwise
};

struct RstSeg {
    double mAx{}, mAy{}, mAz{}, mBx{}, mBy{}, mBz{};
    std::int64_t mSteps = 1;
    std::int32_t mPx0 = 0, mPx1 = -1, mPy0 = 0, mPy1 = -1;
};

// Edge k of a triangle runs from corner k+1 to corner k+2; its function is
// the barycentric weight of corner k scaled by the doubled area.
void rst_prepare_tri(const RasterScene& rScene, const RasterTri& rTri, int Width, int Height,
                     RstTri& rOut) {
    std::int64_t v[3] = {rTri.mV[0], rTri.mV[1], rTri.mV[2]};
    double intensity[3] = {rTri.mIntensity[0], rTri.mIntensity[1], rTri.mIntensity[2]};
    for (int k = 0; k < 3; ++k) {
        const RasterVertex& p = rScene.mVertices[static_cast<std::size_t>(v[k])];
        rOut.mX[k] = static_cast<std::int32_t>(rst_fixed(p.mX));
        rOut.mY[k] = static_cast<std::int32_t>(rst_fixed(p.mY));
        rOut.mZ[k] = p.mDepth;
        rOut.mI[k] = intensity[k];
    }
    std::int64_t area =
        static_cast<std::int64_t>(rOut.mX[1] - rOut.mX[0]) * (rOut.mY[2] - rOut.mY[0]) -
        static_cast<std::int64_t>(rOut.mY[1] - rOut.mY[0]) * (rOut.mX[2] - rOut.mX[0]);
    if (area == 0)
        return;  // degenerate: covers nothing
    if (area < 0) {
        std::swap(rOut.mX[1], rOut.mX[2]);
        std::swap(rOut.mY[1], rOut.mY[2]);
        std::swap(rOut.mZ[1], rOut.mZ[2]);
        std::swap(rOut.mI[1], rOut.mI[2]);
        area = -area;
    }
    rOut.mArea = area;
    for (int k = 0; k < 3; ++k) {
        const int a = (k + 1) % 3;
        const int b = (k + 2) % 3;
        rOut.mBias[k] = static_cast<std::uint8_t>(
            rst_top_left(rOut.mX[b] - rOut.mX[a], rOut.mY[b] - rOut.mY[a]) ? 0 : 1);
    }
    const std::int64_t min_x = std::min({rOut.mX[0], rOut.mX[1], rOut.mX[2]});
    const std::int64_t max_x = std::max({rOut.mX[0], rOut.mX[1], rOut.mX[2]});
    const std::int64_t min_y = std::min({rOut.mY[0], rOut.mY[1], rOut.mY[2]});
    const std::int64_t max_y = std::max({rOut.mY[0], rOut.mY[1], rOut.mY[2]});
    rOut.mPx0 = static_cast<std::int32_t>(std::max<std::int64_t>(rst_first_px(min_x), 0));
    rOut.mPx1 = static_cast<std::int32_t>(std::min<std::int64_t>(rst_last_px(max_x), Width - 1));
    rOut.mPy0 = static_cast<std::int32_t>(std::max<std::int64_t>(rst_first_px(min_y), 0));
    rOut.mPy1 = static_cast<std::int32_t>(std::min<std::int64_t>(rst_last_px(max_y), Height - 1));
    rOut.mColor = rTri.mColor;
    rOut.mId = rTri.mId;
}

void rst_prepare_seg(const RasterScene& rScene, const RasterLine& rLine, int Width, int Height,
                     RstSeg& rOut) {
    const RasterVertex& a = rScene.mVertices[static_cast<std::size_t>(rLine.mA)];
    const RasterVertex& b = rScene.mVertices[static_cast<std::size_t>(rLine.mB)];
    // The same clamp as a triangle's corners, in pixels rather than fixed point.
    auto clamp = [](double v) {
        if (std::isnan(v))
            return 0.0;
        return std::min(std::max(v, -kRasterLimitPx), kRasterLimitPx);
    };
    rOut.mAx = clamp(a.mX);
    rOut.mAy = clamp(a.mY);
    rOut.mAz = a.mDepth;
    rOut.mBx = clamp(b.mX);
    rOut.mBy = clamp(b.mY);
    rOut.mBz = b.mDepth;
    const double span = std::max(std::fabs(rOut.mBx - rOut.mAx), std::fabs(rOut.mBy - rOut.mAy));
    rOut.mSteps = std::max<std::int64_t>(1, static_cast<std::int64_t>(std::ceil(span)));
    const std::int64_t w = rScene.mLineWidth;
    rOut.mPx0 = static_cast<std::int32_t>(std::max<std::int64_t>(
        static_cast<std::int64_t>(std::floor(std::min(rOut.mAx, rOut.mBx))) - w, 0));
    rOut.mPx1 = static_cast<std::int32_t>(std::min<std::int64_t>(
        static_cast<std::int64_t>(std::floor(std::max(rOut.mAx, rOut.mBx))) + w, Width - 1));
    rOut.mPy0 = static_cast<std::int32_t>(std::max<std::int64_t>(
        static_cast<std::int64_t>(std::floor(std::min(rOut.mAy, rOut.mBy))) - w, 0));
    rOut.mPy1 = static_cast<std::int32_t>(std::min<std::int64_t>(
        static_cast<std::int64_t>(std::floor(std::max(rOut.mAy, rOut.mBy))) + w, Height - 1));
}

struct RstTile {
    std::int64_t mX0, mX1, mY0, mY1;  // inclusive pixel range
};

// The pixels a draw call writes: a window of the frame with its own origin, so
// a tile can be drawn into a small buffer (pixel (px, py) of the frame is
// element (py - mOy) * mW + (px - mOx)).
struct RstSurface {
    std::int64_t mOx = 0;
    std::int64_t mOy = 0;
    std::size_t mW = 0;
    float* mDepth = nullptr;
    std::uint8_t* mRgba = nullptr;
    std::int64_t* mIds = nullptr;
    std::size_t Index(std::int64_t Px, std::int64_t Py) const {
        return static_cast<std::size_t>(Py - mOy) * mW + static_cast<std::size_t>(Px - mOx);
    }
};

void rst_draw_tri(const RstTri& rT, const RstTile& rTile, RstSurface& rOut) {
    const std::int64_t px0 = std::max<std::int64_t>(rT.mPx0, rTile.mX0);
    const std::int64_t px1 = std::min<std::int64_t>(rT.mPx1, rTile.mX1);
    const std::int64_t py0 = std::max<std::int64_t>(rT.mPy0, rTile.mY0);
    const std::int64_t py1 = std::min<std::int64_t>(rT.mPy1, rTile.mY1);
    if (px0 > px1 || py0 > py1)
        return;
    const std::int64_t dx0 = rT.mX[2] - rT.mX[1];
    const std::int64_t dy0 = rT.mY[2] - rT.mY[1];
    const std::int64_t dx1 = rT.mX[0] - rT.mX[2];
    const std::int64_t dy1 = rT.mY[0] - rT.mY[2];
    const std::int64_t dx2 = rT.mX[1] - rT.mX[0];
    const std::int64_t dy2 = rT.mY[1] - rT.mY[0];
    const std::int64_t step_x0 = dy0 * kRstOne;
    const std::int64_t step_x1 = dy1 * kRstOne;
    const std::int64_t step_x2 = dy2 * kRstOne;
    const std::int64_t step_y0 = dx0 * kRstOne;
    const std::int64_t step_y1 = dx1 * kRstOne;
    const std::int64_t step_y2 = dx2 * kRstOne;
    const std::int64_t b0 = -static_cast<std::int64_t>(rT.mBias[0]);
    const std::int64_t b1 = -static_cast<std::int64_t>(rT.mBias[1]);
    const std::int64_t b2 = -static_cast<std::int64_t>(rT.mBias[2]);
    const double area = static_cast<double>(rT.mArea);
    const std::int64_t start_x = px0 * kRstOne + kRstHalf;
    const std::int64_t start_y = py0 * kRstOne + kRstHalf;
    std::int64_t row_e0 = dx0 * (start_y - rT.mY[1]) - dy0 * (start_x - rT.mX[1]);
    std::int64_t row_e1 = dx1 * (start_y - rT.mY[2]) - dy1 * (start_x - rT.mX[2]);
    std::int64_t row_e2 = dx2 * (start_y - rT.mY[0]) - dy2 * (start_x - rT.mX[0]);
    std::size_t row_base =
        static_cast<std::size_t>(py0 - rOut.mOy) * rOut.mW - static_cast<std::size_t>(rOut.mOx);
    for (std::int64_t py = py0; py <= py1; ++py) {
        std::int64_t e0 = row_e0;
        std::int64_t e1 = row_e1;
        std::int64_t e2 = row_e2;
        bool entered = false;
        for (std::int64_t px = px0; px <= px1; ++px) {
            if (((e0 + b0) | (e1 + b1) | (e2 + b2)) >= 0) {
                entered = true;
                const double w0 = static_cast<double>(e0);
                const double w1 = static_cast<double>(e1);
                const double w2 = static_cast<double>(e2);
                const float zf =
                    static_cast<float>((w0 * rT.mZ[0] + w1 * rT.mZ[1] + w2 * rT.mZ[2]) / area);
                const std::size_t idx = row_base + static_cast<std::size_t>(px);
                if (zf > rOut.mDepth[idx]) {
                    const double i = (w0 * rT.mI[0] + w1 * rT.mI[1] + w2 * rT.mI[2]) / area;
                    rOut.mDepth[idx] = zf;
                    std::uint8_t* pc = rOut.mRgba + idx * 4;
                    pc[0] = rst_scale(rT.mColor[0], i);
                    pc[1] = rst_scale(rT.mColor[1], i);
                    pc[2] = rst_scale(rT.mColor[2], i);
                    pc[3] = rT.mColor[3];
                    rOut.mIds[idx] = rT.mId;
                }
            } else if (entered) {
                break;
            }
            e0 -= step_x0;
            e1 -= step_x1;
            e2 -= step_x2;
        }
        row_e0 += step_y0;
        row_e1 += step_y1;
        row_e2 += step_y2;
        row_base += rOut.mW;
    }
}

void rst_plot(std::int64_t Px, std::int64_t Py, float Z, const RstColor& rColor, std::int64_t Id,
              const RstTile& rTile, RstSurface& rOut) {
    if (Px < rTile.mX0 || Px > rTile.mX1 || Py < rTile.mY0 || Py > rTile.mY1)
        return;
    const std::size_t idx = rOut.Index(Px, Py);
    if (Z > rOut.mDepth[idx]) {
        rOut.mDepth[idx] = Z;
        std::copy(rColor.begin(), rColor.end(), rOut.mRgba + idx * 4);
        rOut.mIds[idx] = Id;
    }
}

void rst_draw_seg(const RstSeg& rS, const RasterLine& rLine, const RasterScene& rScene,
                  const RstTile& rTile, RstSurface& rOut) {
    if (std::max<std::int64_t>(rS.mPx0, rTile.mX0) > std::min<std::int64_t>(rS.mPx1, rTile.mX1) ||
        std::max<std::int64_t>(rS.mPy0, rTile.mY0) > std::min<std::int64_t>(rS.mPy1, rTile.mY1))
        return;
    const std::int64_t w = rScene.mLineWidth;
    // Restrict the steps to the part of the segment near this tile (Liang-Barsky
    // against the tile grown by the width). The sample positions themselves
    // depend only on the step index, so every tile agrees on them.
    double t0 = 0.0;
    double t1 = 1.0;
    const double ddx = rS.mBx - rS.mAx;
    const double ddy = rS.mBy - rS.mAy;
    const double box[4] = {
        static_cast<double>(rTile.mX0 - w - 1), static_cast<double>(rTile.mX1 + w + 2),
        static_cast<double>(rTile.mY0 - w - 1), static_cast<double>(rTile.mY1 + w + 2)};
    const double p[4] = {-ddx, ddx, -ddy, ddy};
    const double q[4] = {rS.mAx - box[0], box[1] - rS.mAx, rS.mAy - box[2], box[3] - rS.mAy};
    for (int k = 0; k < 4; ++k) {
        if (p[k] == 0.0) {
            if (q[k] < 0.0)
                return;
            continue;
        }
        const double r = q[k] / p[k];
        if (p[k] < 0.0)
            t0 = std::max(t0, r);
        else
            t1 = std::min(t1, r);
    }
    if (t0 > t1)
        return;
    const double n = static_cast<double>(rS.mSteps);
    const std::int64_t i0 =
        std::max<std::int64_t>(0, static_cast<std::int64_t>(std::floor(t0 * n)) - 1);
    const std::int64_t i1 =
        std::min<std::int64_t>(rS.mSteps, static_cast<std::int64_t>(std::ceil(t1 * n)) + 1);
    const std::int64_t lo = (w - 1) / 2;
    const std::int64_t hi = w / 2;
    for (std::int64_t i = i0; i <= i1; ++i) {
        const double t = static_cast<double>(i) / n;
        const double x = rS.mAx + t * ddx;
        const double y = rS.mAy + t * ddy;
        const double z = rS.mAz + t * (rS.mBz - rS.mAz) + rScene.mDepthBias;
        const std::int64_t cx = static_cast<std::int64_t>(std::floor(x));
        const std::int64_t cy = static_cast<std::int64_t>(std::floor(y));
        for (std::int64_t py = cy - lo; py <= cy + hi; ++py)
            for (std::int64_t px = cx - lo; px <= cx + hi; ++px)
                rst_plot(px, py, static_cast<float>(z), rLine.mColor, rLine.mId, rTile, rOut);
    }
}

void rst_draw_point(const RasterPoint& rPoint, const RasterScene& rScene, const RstTile& rTile,
                    RstSurface& rOut) {
    const RasterVertex& v = rScene.mVertices[static_cast<std::size_t>(rPoint.mV)];
    if (std::isnan(v.mX) || std::isnan(v.mY))
        return;
    const double r = rScene.mPointRadius;
    const double x = std::min(std::max(v.mX, -kRasterLimitPx), kRasterLimitPx);
    const double y = std::min(std::max(v.mY, -kRasterLimitPx), kRasterLimitPx);
    const std::int64_t px0 = std::max(static_cast<std::int64_t>(std::floor(x - r)), rTile.mX0);
    const std::int64_t px1 = std::min(static_cast<std::int64_t>(std::floor(x + r)), rTile.mX1);
    const std::int64_t py0 = std::max(static_cast<std::int64_t>(std::floor(y - r)), rTile.mY0);
    const std::int64_t py1 = std::min(static_cast<std::int64_t>(std::floor(y + r)), rTile.mY1);
    const float z = static_cast<float>(v.mDepth + rScene.mDepthBias);
    for (std::int64_t py = py0; py <= py1; ++py) {
        for (std::int64_t px = px0; px <= px1; ++px) {
            const double ex = static_cast<double>(px) + 0.5 - x;
            const double ey = static_cast<double>(py) + 0.5 - y;
            if (ex * ex + ey * ey <= r * r)
                rst_plot(px, py, z, rPoint.mColor, rPoint.mId, rTile, rOut);
        }
    }
}

struct RstCsrBins {
    std::vector<std::uint32_t> mOffsets;
    std::vector<std::uint32_t> mItems;
};

template <class TFn>
void rst_build_csr_bins(std::size_t NumTiles, std::size_t NumPrims, std::int64_t TilesX,
                        TFn&& rRange, RstCsrBins& rOut) {
    rOut.mOffsets.assign(NumTiles + 1, 0);
    for (std::size_t i = 0; i < NumPrims; ++i) {
        std::int64_t px0 = 0, px1 = -1, py0 = 0, py1 = -1;
        if (!rRange(i, px0, px1, py0, py1) || px0 > px1 || py0 > py1)
            continue;
        for (std::int64_t ty = py0 / kRasterTile; ty <= py1 / kRasterTile; ++ty)
            for (std::int64_t tx = px0 / kRasterTile; tx <= px1 / kRasterTile; ++tx)
                ++rOut.mOffsets[static_cast<std::size_t>(ty * TilesX + tx) + 1];
    }
    for (std::size_t t = 0; t < NumTiles; ++t)
        rOut.mOffsets[t + 1] += rOut.mOffsets[t];
    rOut.mItems.resize(rOut.mOffsets[NumTiles]);
    std::vector<std::uint32_t> cursor(
        rOut.mOffsets.begin(), rOut.mOffsets.begin() + static_cast<std::ptrdiff_t>(NumTiles));
    for (std::size_t i = 0; i < NumPrims; ++i) {
        std::int64_t px0 = 0, px1 = -1, py0 = 0, py1 = -1;
        if (!rRange(i, px0, px1, py0, py1) || px0 > px1 || py0 > py1)
            continue;
        const auto u = static_cast<std::uint32_t>(i);
        for (std::int64_t ty = py0 / kRasterTile; ty <= py1 / kRasterTile; ++ty)
            for (std::int64_t tx = px0 / kRasterTile; tx <= px1 / kRasterTile; ++tx) {
                const std::size_t tile = static_cast<std::size_t>(ty * TilesX + tx);
                rOut.mItems[cursor[tile]++] = u;
            }
    }
}

// Fill @p N RGBA pixels with @p rColor (one 4-byte store per pixel).
void rst_fill_rgba(std::uint8_t* pDst, std::size_t N, const RstColor& rColor) {
    std::uint32_t word = 0;
    std::memcpy(&word, rColor.data(), 4);
    for (std::size_t i = 0; i < N; ++i)
        std::memcpy(pDst + i * 4, &word, 4);
}

// The primitives of a scene prepared for a frame of the given size and binned
// into tiles (each bin in primitive order).
struct RstPrepared {
    std::vector<RstTri> mTris;
    std::vector<RstSeg> mSegs;
    std::int64_t mTilesX = 0;
    std::int64_t mTilesY = 0;
    RstCsrBins mTriBins, mSegBins, mPtBins;
};

void rst_prepare_scene(const RasterScene& rScene, int Width, int Height, RstPrepared& rOut) {
    rOut.mTris.resize(rScene.mTris.size());
    parallel_for(rScene.mTris.size(), [&](std::size_t i) {
        rst_prepare_tri(rScene, rScene.mTris[i], Width, Height, rOut.mTris[i]);
    });
    rOut.mSegs.resize(rScene.mLines.size());
    parallel_for(rScene.mLines.size(), [&](std::size_t i) {
        rst_prepare_seg(rScene, rScene.mLines[i], Width, Height, rOut.mSegs[i]);
    });

    rOut.mTilesX = (Width + kRasterTile - 1) / kRasterTile;
    rOut.mTilesY = (Height + kRasterTile - 1) / kRasterTile;
    const std::size_t num_tiles = static_cast<std::size_t>(rOut.mTilesX * rOut.mTilesY);
    rst_build_csr_bins(
        num_tiles, rOut.mTris.size(), rOut.mTilesX,
        [&](std::size_t i, std::int64_t& px0, std::int64_t& px1, std::int64_t& py0,
            std::int64_t& py1) {
            const RstTri& t = rOut.mTris[i];
            if (t.mArea <= 0)
                return false;
            px0 = t.mPx0;
            px1 = t.mPx1;
            py0 = t.mPy0;
            py1 = t.mPy1;
            return true;
        },
        rOut.mTriBins);
    rst_build_csr_bins(
        num_tiles, rOut.mSegs.size(), rOut.mTilesX,
        [&](std::size_t i, std::int64_t& px0, std::int64_t& px1, std::int64_t& py0,
            std::int64_t& py1) {
            const RstSeg& g = rOut.mSegs[i];
            px0 = g.mPx0;
            px1 = g.mPx1;
            py0 = g.mPy0;
            py1 = g.mPy1;
            return true;
        },
        rOut.mSegBins);
    const double r = rScene.mPointRadius;
    rst_build_csr_bins(
        num_tiles, rScene.mPoints.size(), rOut.mTilesX,
        [&](std::size_t i, std::int64_t& px0, std::int64_t& px1, std::int64_t& py0,
            std::int64_t& py1) {
            const RasterVertex& v =
                rScene.mVertices[static_cast<std::size_t>(rScene.mPoints[i].mV)];
            if (std::isnan(v.mX) || std::isnan(v.mY))
                return false;
            const double x = std::min(std::max(v.mX, -kRasterLimitPx), kRasterLimitPx);
            const double y = std::min(std::max(v.mY, -kRasterLimitPx), kRasterLimitPx);
            px0 = std::max<std::int64_t>(static_cast<std::int64_t>(std::floor(x - r)), 0);
            px1 = std::min<std::int64_t>(static_cast<std::int64_t>(std::floor(x + r)), Width - 1);
            py0 = std::max<std::int64_t>(static_cast<std::int64_t>(std::floor(y - r)), 0);
            py1 = std::min<std::int64_t>(static_cast<std::int64_t>(std::floor(y + r)), Height - 1);
            return true;
        },
        rOut.mPtBins);
}

RstTile rst_tile_of(std::size_t T, std::int64_t TilesX, int Width, int Height) {
    const std::int64_t tx = static_cast<std::int64_t>(T) % TilesX;
    const std::int64_t ty = static_cast<std::int64_t>(T) / TilesX;
    RstTile tile{};
    tile.mX0 = tx * kRasterTile;
    tile.mX1 = std::min<std::int64_t>(tile.mX0 + kRasterTile - 1, Width - 1);
    tile.mY0 = ty * kRasterTile;
    tile.mY1 = std::min<std::int64_t>(tile.mY0 + kRasterTile - 1, Height - 1);
    return tile;
}

void rst_draw_tile(const RasterScene& rScene, const RstPrepared& rPrep, std::size_t T,
                   const RstTile& rTile, RstSurface& rSurf) {
    for (std::uint32_t k = rPrep.mTriBins.mOffsets[T]; k < rPrep.mTriBins.mOffsets[T + 1]; ++k)
        rst_draw_tri(rPrep.mTris[rPrep.mTriBins.mItems[k]], rTile, rSurf);
    for (std::uint32_t k = rPrep.mSegBins.mOffsets[T]; k < rPrep.mSegBins.mOffsets[T + 1]; ++k) {
        const std::uint32_t i = rPrep.mSegBins.mItems[k];
        rst_draw_seg(rPrep.mSegs[i], rScene.mLines[i], rScene, rTile, rSurf);
    }
    for (std::uint32_t k = rPrep.mPtBins.mOffsets[T]; k < rPrep.mPtBins.mOffsets[T + 1]; ++k)
        rst_draw_point(rScene.mPoints[rPrep.mPtBins.mItems[k]], rScene, rTile, rSurf);
}

// One output pixel of the box filter: the Factor x Factor block whose top-left
// supersampled pixel is at @p pRgba / @p pIds (rows @p InW pixels apart).
MIO_ALWAYS_INLINE void rst_box_pixel(const std::uint8_t* pRgba, const std::int64_t* pIds,
                                     std::size_t InW, std::size_t F, std::uint8_t* pOut,
                                     std::int64_t& rId) {
    const std::uint64_t n = static_cast<std::uint64_t>(F * F);
    std::uint64_t sum_a = 0;
    std::uint64_t sum_c[3] = {0, 0, 0};
    for (std::size_t sy = 0; sy < F; ++sy) {
        const std::uint8_t* row = pRgba + sy * InW * 4;
        for (std::size_t sx = 0; sx < F; ++sx) {
            const std::uint64_t a = row[sx * 4 + 3];
            sum_a += a;
            for (int c = 0; c < 3; ++c)
                sum_c[c] +=
                    static_cast<std::uint64_t>(row[sx * 4 + static_cast<std::size_t>(c)]) * a;
        }
    }
    if (sum_a > 0)
        for (int c = 0; c < 3; ++c)
            pOut[c] = static_cast<std::uint8_t>((sum_c[c] + sum_a / 2) / sum_a);
    pOut[3] = static_cast<std::uint8_t>((sum_a + n / 2) / n);  // NOSONAR(cpp:S3518): F >= 1
    rId = pIds[(F / 2) * InW + F / 2];
}

}  // namespace

RasterTarget rasterize(const RasterScene& rScene, int Width, int Height,
                       const std::array<std::uint8_t, 4>& rBackground) {
    RasterTarget out;
    out.mWidth = Width;
    out.mHeight = Height;
    const std::size_t num_px = static_cast<std::size_t>(Width) * static_cast<std::size_t>(Height);
    out.mRgba.resize(num_px * 4);
    rst_fill_rgba(out.mRgba.data(), num_px, rBackground);
    out.mDepth.assign(num_px, -std::numeric_limits<float>::infinity());
    out.mIds.assign(num_px, -1);
    if (num_px == 0)
        return out;

    RstPrepared prep;
    rst_prepare_scene(rScene, Width, Height, prep);
    const std::size_t num_tiles = static_cast<std::size_t>(prep.mTilesX * prep.mTilesY);
    parallel_for(
        num_tiles,
        [&](std::size_t t) {
            const RstTile tile = rst_tile_of(t, prep.mTilesX, Width, Height);
            RstSurface surf;
            surf.mW = static_cast<std::size_t>(Width);
            surf.mDepth = out.mDepth.data();
            surf.mRgba = out.mRgba.data();
            surf.mIds = out.mIds.data();
            rst_draw_tile(rScene, prep, t, tile, surf);
        },
        1);
    return out;
}

bool rasterize_downsampled(const RasterScene& rScene, int Width, int Height,
                           const std::array<std::uint8_t, 4>& rBackground, int Factor,
                           std::vector<std::uint8_t>& rRgba, std::vector<std::int64_t>& rIds) {
    if (Factor < 2 || kRasterTile % Factor != 0 || Width % Factor != 0 || Height % Factor != 0)
        return false;
    const std::size_t f = static_cast<std::size_t>(Factor);
    const std::size_t out_w = static_cast<std::size_t>(Width) / f;
    const std::size_t out_h = static_cast<std::size_t>(Height) / f;
    const RstColor empty_px = rBackground[3] > 0 ? rBackground : RstColor{0, 0, 0, 0};
    rRgba.resize(out_w * out_h * 4);
    rst_fill_rgba(rRgba.data(), out_w * out_h, empty_px);
    rIds.assign(out_w * out_h, -1);
    if (out_w == 0 || out_h == 0)
        return true;

    RstPrepared prep;
    rst_prepare_scene(rScene, Width, Height, prep);
    const std::size_t num_tiles = static_cast<std::size_t>(prep.mTilesX * prep.mTilesY);
    parallel_for(
        num_tiles,
        [&](std::size_t t) {
            if (prep.mTriBins.mOffsets[t] == prep.mTriBins.mOffsets[t + 1] &&
                prep.mSegBins.mOffsets[t] == prep.mSegBins.mOffsets[t + 1] &&
                prep.mPtBins.mOffsets[t] == prep.mPtBins.mOffsets[t + 1])
                return;
            const RstTile tile = rst_tile_of(t, prep.mTilesX, Width, Height);
            const std::size_t tw = static_cast<std::size_t>(tile.mX1 - tile.mX0 + 1);
            const std::size_t th = static_cast<std::size_t>(tile.mY1 - tile.mY0 + 1);
            // The tile's pixels, one tile wide: filled with the background,
            // drawn exactly as a full frame draws them, then box-filtered.
            thread_local std::vector<std::uint8_t> tile_rgba;
            thread_local std::vector<float> tile_depth;
            thread_local std::vector<std::int64_t> tile_ids;
            tile_rgba.resize(tw * th * 4);
            rst_fill_rgba(tile_rgba.data(), tw * th, rBackground);
            tile_depth.assign(tw * th, -std::numeric_limits<float>::infinity());
            tile_ids.assign(tw * th, -1);
            RstSurface surf;
            surf.mOx = tile.mX0;
            surf.mOy = tile.mY0;
            surf.mW = tw;
            surf.mDepth = tile_depth.data();
            surf.mRgba = tile_rgba.data();
            surf.mIds = tile_ids.data();
            rst_draw_tile(rScene, prep, t, tile, surf);
            const std::size_t ox0 = static_cast<std::size_t>(tile.mX0) / f;
            const std::size_t oy0 = static_cast<std::size_t>(tile.mY0) / f;
            for (std::size_t oy = 0; oy < th / f; ++oy)
                for (std::size_t ox = 0; ox < tw / f; ++ox) {
                    const std::size_t in = (oy * f) * tw + ox * f;
                    const std::size_t o = (oy0 + oy) * out_w + (ox0 + ox);
                    rst_box_pixel(tile_rgba.data() + in * 4, tile_ids.data() + in, tw, f,
                                  rRgba.data() + o * 4, rIds[o]);
                }
        },
        1);
    return true;
}

void raster_downsample(const RasterTarget& rTarget, int Factor, std::vector<std::uint8_t>& rRgba,
                       std::vector<std::int64_t>& rIds) {
    if (Factor <= 1) {
        rRgba = rTarget.mRgba;
        rIds = rTarget.mIds;
        return;
    }
    const std::size_t f = static_cast<std::size_t>(Factor);
    const std::size_t out_w = static_cast<std::size_t>(rTarget.mWidth) / f;
    const std::size_t out_h = static_cast<std::size_t>(rTarget.mHeight) / f;
    const std::size_t in_w = static_cast<std::size_t>(rTarget.mWidth);
    rRgba.assign(out_w * out_h * 4, 0);
    rIds.assign(out_w * out_h, -1);
    parallel_for(
        out_h,
        [&](std::size_t oy) {
            for (std::size_t ox = 0; ox < out_w; ++ox) {
                const std::size_t in = (oy * f) * in_w + ox * f;
                rst_box_pixel(rTarget.mRgba.data() + in * 4, rTarget.mIds.data() + in, in_w, f,
                              rRgba.data() + (oy * out_w + ox) * 4, rIds[oy * out_w + ox]);
            }
        },
        1);
}

}  // namespace meshioplusplus::detail
