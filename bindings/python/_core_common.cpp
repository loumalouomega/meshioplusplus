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

// The conversions the units of `_core` share (_core_internal.hpp).
// System includes
#include <array>
#include <cmath>
#include <cstring>
#include <memory>
#include <string>
#include <vector>

// External includes
#include <pybind11/pybind11.h>

// Project includes
#include "meshioplusplus/arrow_c_data.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/cad_json.hpp"
#include "meshioplusplus/formats/mdpa.hpp"
#include "meshioplusplus/operations/render.hpp"
#include "meshioplusplus/operations/region_ops.hpp"
#include "meshioplusplus/operations/mesh_operator.hpp"
#include "meshioplusplus/operations/modal_decomposition.hpp"
#include "meshioplusplus/operations/cast_rays.hpp"
#include "meshioplusplus/operations/quality.hpp"
#include "meshioplusplus/operations/deviation.hpp"
#include "meshioplusplus/operations/mmg.hpp"
#include "meshioplusplus/operations/adapt_volume.hpp"
#include "meshioplusplus/read_options.hpp"
#include "_core_internal.hpp"

namespace meshioplusplus_py {

meshioplusplus::RegionSelector core_region_selector(py::handle h,
                                                    meshioplusplus::RegionKind DefaultKind) {
    meshioplusplus::RegionSelector selector;
    selector.mKind = static_cast<std::int32_t>(DefaultKind);
    if (py::isinstance<py::str>(h)) {
        selector.mName = py::cast<std::string>(h);
        return selector;
    }
    if (!py::isinstance<py::dict>(h))
        throw py::type_error("meshio++: a region selector must be a name or a selector dictionary");
    const py::dict d = py::reinterpret_borrow<py::dict>(h);
    if (!d.contains("name"))
        throw py::value_error("meshio++: a region selector needs a 'name'");
    selector.mName = d["name"].cast<std::string>();
    if (d.contains("kind") && !d["kind"].is_none())
        selector.mKind = static_cast<std::int32_t>(
            meshioplusplus::region_kind_from_name(d["kind"].cast<std::string>()));
    if (d.contains("dim") && !d["dim"].is_none())
        selector.mDim = d["dim"].cast<std::int64_t>();
    if (d.contains("tag") && !d["tag"].is_none())
        selector.mTag = d["tag"].cast<std::int64_t>();
    return selector;
}

py::dict core_operator_to_py(const meshioplusplus::MeshOperatorResult& rOperator) {
    const auto& r = rOperator;
    py::dict out;
    out["rows"] = r.mRows;
    out["cols"] = r.mCols;
    out["indptr"] = py::array_t<std::int64_t>(r.mIndptr.size(), r.mIndptr.data());
    out["indices"] = py::array_t<std::int64_t>(r.mIndices.size(), r.mIndices.data());
    out["values"] = py::array_t<double>(r.mValues.size(), r.mValues.data());
    out["num_degenerate"] = r.mNumDegenerate;
    return out;
}

meshioplusplus::SnapshotSource core_snapshots(const std::vector<double>& rTimes,
                                              py::function Read) {
    meshioplusplus::SnapshotSource out;
    out.mNumSteps = rTimes.size();
    out.mTimes = rTimes;
    out.mVisit = [Read = std::move(Read)](
                     std::size_t Index,
                     const std::function<void(const meshioplusplus::Mesh&)>& rUse) {
        py::gil_scoped_acquire gil;
        py::object pymesh = Read(Index);
        auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
        py::gil_scoped_release release;
        rUse(cpp_in.mMesh);
    };
    return out;
}

meshioplusplus::RenderColor render_py_color(py::handle h, const char* pKey) {
    const std::vector<int> v = py::cast<std::vector<int>>(h);
    if (v.size() != 3 && v.size() != 4)
        throw std::invalid_argument(std::string("meshio++: render: ") + pKey +
                                    " must be (r, g, b) or (r, g, b, a) with values 0-255");
    meshioplusplus::RenderColor c = {0, 0, 0, 255};
    for (std::size_t k = 0; k < v.size(); ++k) {
        if (v[k] < 0 || v[k] > 255)
            throw std::invalid_argument(std::string("meshio++: render: ") + pKey +
                                        " values must lie in 0-255");
        c[k] = static_cast<std::uint8_t>(v[k]);
    }
    return c;
}

void render_py_unknown(const py::dict& rD, const std::vector<std::string>& rKnown,
                       const char* pWhat) {
    for (auto item : rD) {
        const std::string key = py::cast<std::string>(item.first);
        if (std::find(rKnown.begin(), rKnown.end(), key) == rKnown.end()) {
            std::string names;
            for (const std::string& k : rKnown)
                names += (names.empty() ? "" : ", ") + k;
            throw std::invalid_argument("meshio++: render: unknown " + std::string(pWhat) +
                                        " option '" + key + "' (expected one of: " + names + ")");
        }
    }
}

meshioplusplus::RenderOptions render_py_options(const py::dict& rD) {
    render_py_unknown(rD,
                      {"width",
                       "height",
                       "pixel_aspect",
                       "supersample",
                       "azimuth",
                       "elevation",
                       "roll",
                       "view",
                       "projection",
                       "fov",
                       "zoom",
                       "pan",
                       "shading",
                       "two_sided",
                       "ambient",
                       "light_dir",
                       "split_angle",
                       "edges",
                       "feature_angle",
                       "edge_color",
                       "fill_color",
                       "line_color",
                       "background",
                       "point_radius",
                       "color_by",
                       "component",
                       "cmap",
                       "vmin",
                       "vmax",
                       "nan_color",
                       "colorbar",
                       "axes",
                       "scale_bar",
                       "reduce",
                       "expr",
                       "clip",
                       "symmetric",
                       "scale",
                       "scale_threshold",
                       "categorical",
                       "color_regions",
                       "category_edges",
                       "isolines",
                       "iso_levels",
                       "iso_color",
                       "vectors",
                       "vector_count",
                       "vector_length",
                       "vector_color",
                       "warp",
                       "warp_scale",
                       "warp_outline",
                       "outline_color",
                       "diagnostic",
                       "quality_metric",
                       "cutaway",
                       "cutaway_tint",
                       "streamlines",
                       "stream_seeds",
                       "stream_length",
                       "stream_color",
                       "theme",
                       "scanlines",
                       "bloom",
                       "fringe",
                       "grid_floor",
                       "theme_phase"},
                      "render");
    meshioplusplus::RenderOptions o;
    auto get = [&](const char* pKey) -> py::object {
        return rD.contains(pKey) ? py::reinterpret_borrow<py::object>(rD[pKey]) : py::none();
    };
    py::object v;
    if (!(v = get("width")).is_none())
        o.mWidth = v.cast<int>();
    if (!(v = get("height")).is_none())
        o.mHeight = v.cast<int>();
    if (!(v = get("pixel_aspect")).is_none())
        o.mPixelAspect = v.cast<double>();
    if (!(v = get("supersample")).is_none())
        o.mSupersample = v.cast<int>();
    if (!(v = get("azimuth")).is_none())
        o.mAzimuth = v.cast<double>();
    if (!(v = get("elevation")).is_none())
        o.mElevation = v.cast<double>();
    if (!(v = get("roll")).is_none())
        o.mRoll = v.cast<double>();
    if (!(v = get("view")).is_none())
        o.mView = v.cast<std::string>();
    if (!(v = get("projection")).is_none()) {
        const std::string name = v.cast<std::string>();
        if (name == "orthographic")
            o.mProjection = meshioplusplus::RenderProjection::Orthographic;
        else if (name == "perspective")
            o.mProjection = meshioplusplus::RenderProjection::Perspective;
        else
            throw std::invalid_argument(
                "meshio++: render: projection must be 'orthographic' or 'perspective', not '" +
                name + "'");
    }
    if (!(v = get("fov")).is_none())
        o.mFovDeg = v.cast<double>();
    if (!(v = get("zoom")).is_none())
        o.mZoom = v.cast<double>();
    if (!(v = get("pan")).is_none()) {
        const std::vector<double> pan = v.cast<std::vector<double>>();
        if (pan.size() != 2)
            throw std::invalid_argument("meshio++: render: pan must be (x, y)");
        o.mPanX = pan[0];
        o.mPanY = pan[1];
    }
    if (!(v = get("shading")).is_none()) {
        const std::string name = v.cast<std::string>();
        if (name == "none")
            o.mShading = meshioplusplus::RenderShading::None;
        else if (name == "flat")
            o.mShading = meshioplusplus::RenderShading::Flat;
        else if (name == "smooth")
            o.mShading = meshioplusplus::RenderShading::Smooth;
        else
            throw std::invalid_argument(
                "meshio++: render: shading must be 'none', 'flat' or 'smooth', not '" + name + "'");
    }
    if (!(v = get("two_sided")).is_none())
        o.mTwoSided = v.cast<bool>();
    if (!(v = get("ambient")).is_none())
        o.mAmbient = v.cast<double>();
    if (!(v = get("light_dir")).is_none()) {
        const std::vector<double> d = v.cast<std::vector<double>>();
        if (d.size() != 3)
            throw std::invalid_argument("meshio++: render: light_dir must be (x, y, z)");
        o.mLightDir = {d[0], d[1], d[2]};
    }
    if (!(v = get("split_angle")).is_none())
        o.mSplitAngle = v.cast<double>();
    if (!(v = get("edges")).is_none()) {
        const std::string name = v.cast<std::string>();
        if (name == "none")
            o.mEdges = meshioplusplus::RenderEdges::None;
        else if (name == "all")
            o.mEdges = meshioplusplus::RenderEdges::All;
        else if (name == "feature")
            o.mEdges = meshioplusplus::RenderEdges::Feature;
        else
            throw std::invalid_argument(
                "meshio++: render: edges must be 'none', 'all' or 'feature', not '" + name + "'");
    }
    if (!(v = get("feature_angle")).is_none())
        o.mFeatureAngle = v.cast<double>();
    if (!(v = get("edge_color")).is_none())
        o.mEdgeColor = render_py_color(v, "edge_color");
    if (!(v = get("fill_color")).is_none())
        o.mFillColor = render_py_color(v, "fill_color");
    if (!(v = get("line_color")).is_none())
        o.mLineColor = render_py_color(v, "line_color");
    if (!(v = get("background")).is_none())
        o.mBackground = render_py_color(v, "background");
    if (!(v = get("point_radius")).is_none())
        o.mPointRadius = v.cast<double>();
    if (!(v = get("color_by")).is_none())
        o.mColorBy = v.cast<std::string>();
    if (!(v = get("component")).is_none())
        o.mComponent = v.cast<int>();
    if (!(v = get("cmap")).is_none())
        o.mCmap = v.cast<std::string>();
    if (!(v = get("vmin")).is_none())
        o.mVMin = v.cast<double>();
    if (!(v = get("vmax")).is_none())
        o.mVMax = v.cast<double>();
    if (!(v = get("nan_color")).is_none())
        o.mNanColor = render_py_color(v, "nan_color");
    if (!(v = get("colorbar")).is_none())
        o.mColorbar = v.cast<bool>();
    if (!(v = get("axes")).is_none())
        o.mAxes = v.cast<bool>();
    if (!(v = get("scale_bar")).is_none())
        o.mScaleBar = v.cast<bool>();
    if (!(v = get("reduce")).is_none())
        o.mReduce = v.cast<std::string>();
    if (!(v = get("expr")).is_none())
        o.mExpr = v.cast<std::string>();
    if (!(v = get("clip")).is_none()) {
        const std::vector<py::object> clip = v.cast<std::vector<py::object>>();
        if (clip.size() != 2)
            throw std::invalid_argument(
                "meshio++: render: clip must be (low, high) percentiles; "
                "use None for either end");
        if (!clip[0].is_none())
            o.mClipLow = clip[0].cast<double>();
        if (!clip[1].is_none())
            o.mClipHigh = clip[1].cast<double>();
    }
    if (!(v = get("symmetric")).is_none())
        o.mSymmetric = v.cast<bool>();
    if (!(v = get("scale")).is_none()) {
        const std::string name = v.cast<std::string>();
        if (name == "linear")
            o.mScale = meshioplusplus::RenderScale::Linear;
        else if (name == "log")
            o.mScale = meshioplusplus::RenderScale::Log;
        else if (name == "symlog")
            o.mScale = meshioplusplus::RenderScale::Symlog;
        else
            throw std::invalid_argument(
                "meshio++: render: scale must be 'linear', 'log' or 'symlog', not '" + name + "'");
    }
    if (!(v = get("scale_threshold")).is_none())
        o.mScaleThreshold = v.cast<double>();
    if (!(v = get("categorical")).is_none())
        o.mCategorical = v.cast<bool>();
    if (!(v = get("color_regions")).is_none())
        o.mColorRegions = v.cast<bool>();
    if (!(v = get("category_edges")).is_none())
        o.mCategoryEdges = v.cast<bool>();
    if (!(v = get("isolines")).is_none())
        o.mIsolines = v.cast<std::int32_t>();
    if (!(v = get("iso_levels")).is_none())
        o.mIsoLevels = v.cast<std::vector<double>>();
    if (!(v = get("iso_color")).is_none())
        o.mIsoColor = render_py_color(v, "iso_color");
    if (!(v = get("vectors")).is_none())
        o.mVectors = v.cast<std::string>();
    if (!(v = get("vector_count")).is_none())
        o.mVectorCount = v.cast<std::int32_t>();
    if (!(v = get("vector_length")).is_none())
        o.mVectorLength = v.cast<double>();
    if (!(v = get("vector_color")).is_none())
        o.mVectorColor = render_py_color(v, "vector_color");
    if (!(v = get("warp")).is_none())
        o.mWarp = v.cast<std::string>();
    if (!(v = get("warp_scale")).is_none())
        o.mWarpScale = v.cast<double>();
    if (!(v = get("warp_outline")).is_none())
        o.mWarpOutline = v.cast<bool>();
    if (!(v = get("outline_color")).is_none())
        o.mOutlineColor = render_py_color(v, "outline_color");
    if (!(v = get("diagnostic")).is_none()) {
        const std::string name = v.cast<std::string>();
        static const std::pair<const char*, meshioplusplus::RenderDiagnostic> table[] = {
            {"none", meshioplusplus::RenderDiagnostic::None},
            {"quality", meshioplusplus::RenderDiagnostic::Quality},
            {"inverted", meshioplusplus::RenderDiagnostic::Inverted},
            {"degenerate", meshioplusplus::RenderDiagnostic::Degenerate},
            {"orientation", meshioplusplus::RenderDiagnostic::Orientation},
            {"free_edges", meshioplusplus::RenderDiagnostic::FreeEdges},
            {"edge_length", meshioplusplus::RenderDiagnostic::EdgeLength}};
        bool found = false;
        for (const auto& e : table)
            if (name == e.first) {
                o.mDiagnostic = e.second;
                found = true;
            }
        if (!found)
            throw std::invalid_argument(
                "meshio++: render: diagnostic must be one of none, quality, inverted, degenerate, "
                "orientation, free_edges, edge_length; not '" +
                name + "'");
    }
    if (!(v = get("quality_metric")).is_none())
        o.mQualityMetric = v.cast<std::string>();
    if (!(v = get("cutaway")).is_none()) {
        for (py::handle item : v) {
            const std::vector<double> six = py::cast<std::vector<double>>(item);
            if (six.size() != 6)
                throw std::invalid_argument(
                    "meshio++: render: each cutaway is six numbers: a point, then the normal of "
                    "the side kept");
            meshioplusplus::RenderCutaway plane;
            plane.mPoint = {six[0], six[1], six[2]};
            plane.mNormal = {six[3], six[4], six[5]};
            o.mCutaways.push_back(plane);
        }
    }
    if (!(v = get("cutaway_tint")).is_none())
        o.mCutawayTint = render_py_color(v, "cutaway_tint");
    if (!(v = get("streamlines")).is_none())
        o.mStreamlines = v.cast<std::string>();
    if (!(v = get("stream_seeds")).is_none())
        o.mStreamSeeds = v.cast<std::int32_t>();
    if (!(v = get("stream_length")).is_none())
        o.mStreamLength = v.cast<double>();
    if (!(v = get("stream_color")).is_none())
        o.mStreamColor = render_py_color(v, "stream_color");
    if (!(v = get("theme")).is_none()) {
        const std::string name = v.cast<std::string>();
        if (name == "synthwave")
            o.mTheme = meshioplusplus::RenderTheme::Synthwave;
        else if (name == "none")
            o.mTheme = meshioplusplus::RenderTheme::None;
        else
            throw std::invalid_argument(
                "meshio++: render: theme must be one of none, synthwave; not '" + name + "'");
    }
    if (!(v = get("scanlines")).is_none())
        o.mScanlines = v.cast<bool>();
    if (!(v = get("bloom")).is_none())
        o.mBloom = v.cast<bool>();
    if (!(v = get("fringe")).is_none())
        o.mFringe = v.cast<bool>();
    if (!(v = get("grid_floor")).is_none())
        o.mGridFloor = v.cast<bool>();
    if (!(v = get("theme_phase")).is_none())
        o.mThemePhase = v.cast<std::int32_t>();
    return o;
}

meshioplusplus::TextOptions render_py_text(const py::dict& rD) {
    render_py_unknown(rD,
                      {"encoding", "color_depth", "format", "cols", "rows", "cell_aspect",
                       "cell_pixels", "tmux", "notes"},
                      "text");
    meshioplusplus::TextOptions t;
    if (rD.contains("encoding")) {
        const std::string name = py::cast<std::string>(rD["encoding"]);
        static const std::pair<const char*, meshioplusplus::TextEncoding> table[] = {
            {"halfblock", meshioplusplus::TextEncoding::HalfBlock},
            {"quadrant", meshioplusplus::TextEncoding::Quadrant},
            {"sextant", meshioplusplus::TextEncoding::Sextant},
            {"braille", meshioplusplus::TextEncoding::Braille},
            {"ascii", meshioplusplus::TextEncoding::Ascii},
            {"kitty", meshioplusplus::TextEncoding::Kitty},
            {"iterm2", meshioplusplus::TextEncoding::ITerm2},
            {"sixel", meshioplusplus::TextEncoding::Sixel}};
        bool found = false;
        for (const auto& e : table)
            if (name == e.first) {
                t.mEncoding = e.second;
                found = true;
            }
        if (!found)
            throw std::invalid_argument(
                "meshio++: render: encoding must be one of halfblock, quadrant, sextant, "
                "braille, ascii, kitty, iterm2, sixel; not '" +
                name + "'");
    }
    if (rD.contains("color_depth")) {
        const std::string name = py::cast<std::string>(rD["color_depth"]);
        if (name == "truecolor")
            t.mDepth = meshioplusplus::ColorDepth::TrueColor;
        else if (name == "256")
            t.mDepth = meshioplusplus::ColorDepth::Palette256;
        else if (name == "16")
            t.mDepth = meshioplusplus::ColorDepth::Ansi16;
        else if (name == "mono")
            t.mDepth = meshioplusplus::ColorDepth::Mono;
        else
            throw std::invalid_argument(
                "meshio++: render: color_depth must be 'truecolor', '256', '16' or 'mono', not '" +
                name + "'");
    }
    if (rD.contains("format")) {
        const std::string name = py::cast<std::string>(rD["format"]);
        if (name == "ansi")
            t.mFormat = meshioplusplus::TextFormat::Ansi;
        else if (name == "plain")
            t.mFormat = meshioplusplus::TextFormat::Plain;
        else if (name == "html")
            t.mFormat = meshioplusplus::TextFormat::Html;
        else
            throw std::invalid_argument(
                "meshio++: render: format must be 'ansi', 'plain' or 'html', not '" + name + "'");
    }
    if (rD.contains("cols"))
        t.mCols = py::cast<int>(rD["cols"]);
    if (rD.contains("rows"))
        t.mRows = py::cast<int>(rD["rows"]);
    if (rD.contains("cell_aspect"))
        t.mCellAspect = py::cast<double>(rD["cell_aspect"]);
    if (rD.contains("cell_pixels")) {
        const std::vector<int> px = py::cast<std::vector<int>>(rD["cell_pixels"]);
        if (px.size() != 2)
            throw std::invalid_argument("meshio++: render: cell_pixels must be (width, height)");
        t.mCellPixelWidth = px[0];
        t.mCellPixelHeight = px[1];
    }
    if (rD.contains("tmux"))
        t.mTmuxPassthrough = py::cast<bool>(rD["tmux"]);
    if (rD.contains("notes"))
        t.mNotes = py::cast<bool>(rD["notes"]);
    return t;
}

meshioplusplus::SnapshotOptions render_py_snapshot(const py::dict& rD) {
    render_py_unknown(rD, {"png_compress", "cast_frames", "cast_fps", "cast_degrees"}, "snapshot");
    meshioplusplus::SnapshotOptions s;
    if (rD.contains("png_compress"))
        s.mPngCompress = py::cast<int>(rD["png_compress"]);
    if (rD.contains("cast_frames"))
        s.mCastFrames = py::cast<int>(rD["cast_frames"]);
    if (rD.contains("cast_fps"))
        s.mCastFps = py::cast<double>(rD["cast_fps"]);
    if (rD.contains("cast_degrees"))
        s.mCastDegrees = py::cast<double>(rD["cast_degrees"]);
    return s;
}

meshioplusplus::Frame render_py_frame(
    py::array_t<std::uint8_t, py::array::c_style | py::array::forcecast> rImage,
    const std::vector<std::string>& rNotes) {
    if (rImage.ndim() != 3 || rImage.shape(2) != 4 || rImage.shape(0) <= 0 || rImage.shape(1) <= 0)
        throw std::invalid_argument("meshio++: render: an image must be an (H, W, 4) uint8 array");
    meshioplusplus::Frame f;
    f.mHeight = static_cast<int>(rImage.shape(0));
    f.mWidth = static_cast<int>(rImage.shape(1));
    f.mRgba.assign(rImage.data(), rImage.data() + rImage.size());
    f.mCellIds.assign(static_cast<std::size_t>(f.mWidth) * static_cast<std::size_t>(f.mHeight), -1);
    f.mNotes = rNotes;
    return f;
}

py::dict render_py_result(meshioplusplus::Frame&& rFrame) {
    const py::ssize_t h = rFrame.mHeight;
    const py::ssize_t w = rFrame.mWidth;
    py::array_t<std::uint8_t> image({h, w, static_cast<py::ssize_t>(4)});
    std::copy(rFrame.mRgba.begin(), rFrame.mRgba.end(), image.mutable_data());
    py::array_t<std::int64_t> ids({h, w});
    std::copy(rFrame.mCellIds.begin(), rFrame.mCellIds.end(), ids.mutable_data());
    py::dict out;
    out["image"] = image;
    out["cell_ids"] = ids;
    out["colored"] = rFrame.mColored;
    out["vmin"] = rFrame.mColored ? py::object(py::float_(rFrame.mVMin)) : py::object(py::none());
    out["vmax"] = rFrame.mColored ? py::object(py::float_(rFrame.mVMax)) : py::object(py::none());
    out["notes"] = rFrame.mNotes;
    return out;
}

meshioplusplus::ReadOptions core_read_options(bool points_only, const py::object& rArrays,
                                              int time_step, const py::object& rPiece, bool lenient,
                                              const std::string& rGhosts) {
    meshioplusplus::ReadOptions opts;
    opts.mPointsOnly = points_only;
    opts.mTimeStep = time_step;
    opts.mLenient = lenient;
    opts.mGhosts = core_ghost_policy(rGhosts);
    if (!rPiece.is_none()) {
        opts.mPiece = rPiece.cast<std::int64_t>();
        opts.mPieceSet = true;
    }
    if (!rArrays.is_none())
        opts.mDataArrays = rArrays.cast<std::vector<std::string>>();
    return opts;
}

meshioplusplus::detail::VtkCodec core_codec_from_name(const std::string& rName) {
    using meshioplusplus::detail::VtkCodec;
    if (rName.empty() || rName == "none")
        return VtkCodec::None;
    if (rName == "zlib")
        return VtkCodec::Zlib;
    if (rName == "lz4")
        return VtkCodec::LZ4;
    if (rName == "zstd")
        return VtkCodec::ZSTD;
    if (rName == "lzma")
        return VtkCodec::LZMA;
    throw meshioplusplus::WriteError("meshio++: unknown codec '" + rName +
                                     "' (expected zlib, lz4, zstd, lzma or none)");
}

py::dict core_metadata_to_py(const meshioplusplus::MeshMetadata& rMeta) {
    py::list blocks;
    for (const meshioplusplus::CellBlockInfo& block : rMeta.mCellBlocks) {
        py::dict entry;
        entry["type"] = block.mType;
        entry["num_cells"] = block.mNumCells;
        entry["nodes_per_cell"] = block.mNodesPerCell;
        entry["ragged"] = block.mRagged;
        blocks.append(std::move(entry));
    }

    py::dict out;
    out["num_points"] = rMeta.mNumPoints;
    out["point_dim"] = rMeta.mPointDim;
    out["num_cells"] = rMeta.NumCells();
    out["cell_blocks"] = std::move(blocks);
    out["point_data_names"] = rMeta.mPointDataNames;
    out["cell_data_names"] = rMeta.mCellDataNames;
    out["field_data_names"] = rMeta.mFieldDataNames;
    out["fell_back_to_full_read"] = rMeta.mFellBackToFullRead;
    out["format"] = rMeta.mFormat;
    // Always present (empty for a format with no time concept), so a caller can
    // write `len(meta["time_values"])` without first testing for the key.
    out["time_values"] = rMeta.mTimeValues;
    // Always present too (empty on a native metadata path, or for a format
    // with no regions), so a caller can iterate without testing the key.
    py::list regions;
    for (const meshioplusplus::RegionSummary& r : rMeta.mRegions) {
        py::dict entry;
        entry["name"] = r.mName;
        entry["kind"] = std::string(meshioplusplus::region_kind_name(r.mKind));
        entry["dim"] = r.mDim;
        entry["tag"] = r.mTag;
        entry["num_entries"] = r.mNumEntries;
        regions.append(std::move(entry));
    }
    out["regions"] = std::move(regions);
    // Always present too (empty for a file carrying no block), matching
    // time_values/regions above, so a caller can iterate without a key test.
    out["provenance"] = rMeta.mProvenance;
    out["provenance_recognised"] = rMeta.mProvenanceRecognised;
    // Absent rather than None-valued when not computed, so callers must ask
    // for it explicitly instead of accidentally treating "not computed" as a
    // real box at the origin.
    if (rMeta.mHasBBox) {
        out["bbox_min"] = py::make_tuple(rMeta.mBBoxMin[0], rMeta.mBBoxMin[1], rMeta.mBBoxMin[2]);
        out["bbox_max"] = py::make_tuple(rMeta.mBBoxMax[0], rMeta.mBBoxMax[1], rMeta.mBBoxMax[2]);
    }
    return out;
}

py::dict core_mdpa_value_to_py(const meshioplusplus::PropertyValue& rValue) {
    py::dict out;
    out["key"] = rValue.mKey;
    out["is_table"] = rValue.mIsTable;
    if (rValue.IsText() && !rValue.mIsTable) {
        out["text"] = rValue.mText;
        out["values"] = py::none();
    } else {
        out["text"] = py::none();
        out["values"] =
            meshioplusplus_py::numpy_from_ndarray(meshioplusplus::NDArray(rValue.mValues));
    }
    return out;
}

meshioplusplus::PropertyValue core_mdpa_value_from_py(py::handle rObj) {
    const py::dict d = py::cast<py::dict>(rObj);
    meshioplusplus::PropertyValue out;
    out.mKey = py::cast<std::string>(d["key"]);
    out.mIsTable = d.contains("is_table") && py::cast<bool>(d["is_table"]);
    if (d.contains("text") && !d["text"].is_none()) {
        out.mText = py::cast<std::string>(d["text"]);
        return out;
    }
    const auto arr =
        py::cast<py::array_t<double, py::array::c_style | py::array::forcecast>>(d["values"]);
    std::vector<std::size_t> shape(arr.shape(), arr.shape() + arr.ndim());
    if (shape.empty())
        shape = {1};
    out.mValues = meshioplusplus::NDArray(meshioplusplus::DType::Float64, shape);
    std::copy(arr.data(), arr.data() + arr.size(), out.mValues.As<double>());
    return out;
}

py::dict core_mdpa_info_to_py(const meshioplusplus::MdpaInfo& rInfo) {
    py::dict out;
    py::list props;
    for (const auto& ps : rInfo.mProperties) {
        py::dict p;
        p["id"] = ps.mId;
        p["values"] = core_mdpa_values_to_py(ps.mValues);
        props.append(p);
    }
    out["properties"] = props;
    py::list names;
    for (const auto& en : rInfo.mEntityNames)
        names.append(py::make_tuple(en.mName, en.mIsCondition));
    out["entity_names"] = names;
    out["skipped"] = rInfo.mSkippedConstructs;
    out["model_part_data"] = core_mdpa_values_to_py(rInfo.mModelPartData);
    out["tables"] = core_mdpa_values_to_py(rInfo.mTables);
    py::list geos;
    for (const auto& g : rInfo.mGeometries) {
        py::dict d;
        d["name"] = g.mName;
        d["type"] = g.mType;
        d["conn"] = meshioplusplus_py::numpy_from_ndarray(meshioplusplus::NDArray(g.mConn));
        d["ids"] = core_mdpa_ids_to_py(g.mIds);
        geos.append(d);
    }
    out["geometries"] = geos;
    py::list meshes;
    for (const auto& mb : rInfo.mMeshBlocks) {
        py::dict d;
        d["id"] = mb.mId;
        d["data"] = core_mdpa_values_to_py(mb.mData);
        d["nodes"] = core_mdpa_ids_to_py(mb.mNodes);
        d["element_ids"] = core_mdpa_ids_to_py(mb.mElementIds);
        d["condition_ids"] = core_mdpa_ids_to_py(mb.mConditionIds);
        meshes.append(d);
    }
    out["mesh_blocks"] = meshes;
    py::list smps;
    for (const auto& smp : rInfo.mSubModelParts) {
        py::dict d;
        d["name"] = smp.mName;
        d["data"] = core_mdpa_values_to_py(smp.mData);
        d["tables"] = core_mdpa_ids_to_py(smp.mTables);
        d["geometry_ids"] = core_mdpa_ids_to_py(smp.mGeometryIds);
        d["constraint_ids"] = core_mdpa_ids_to_py(smp.mConstraintIds);
        smps.append(d);
    }
    out["submodelparts"] = smps;
    py::list raws;
    for (const auto& r : rInfo.mRawBlocks) {
        py::dict d;
        d["header"] = r.mHeader;
        d["body"] = r.mBody;
        d["end"] = r.mEnd;
        raws.append(d);
    }
    out["raw_blocks"] = raws;
    return out;
}

meshioplusplus::MdpaInfo core_mdpa_info_from_py(const py::dict& rInfo) {
    meshioplusplus::MdpaInfo info;
    const py::object props = core_dict_get(rInfo, "properties");
    if (!props.is_none())
        for (py::handle h : py::cast<py::sequence>(props)) {
            const py::dict d = py::cast<py::dict>(h);
            meshioplusplus::PropertySet ps;
            ps.mId = py::cast<std::int64_t>(d["id"]);
            ps.mValues = core_mdpa_values_from_py(core_dict_get(d, "values"));
            info.mProperties.push_back(std::move(ps));
        }
    const py::object names = core_dict_get(rInfo, "entity_names");
    if (!names.is_none())
        for (py::handle h : py::cast<py::sequence>(names)) {
            const auto t = py::cast<py::sequence>(h);
            info.mEntityNames.push_back(
                meshioplusplus::MdpaEntityName{py::cast<std::string>(t[0]), py::cast<bool>(t[1])});
        }
    info.mModelPartData = core_mdpa_values_from_py(core_dict_get(rInfo, "model_part_data"));
    info.mTables = core_mdpa_values_from_py(core_dict_get(rInfo, "tables"));
    for (auto& t : info.mTables)
        t.mIsTable = true;
    const py::object geos = core_dict_get(rInfo, "geometries");
    if (!geos.is_none())
        for (py::handle h : py::cast<py::sequence>(geos)) {
            const py::dict d = py::cast<py::dict>(h);
            meshioplusplus::MdpaGeometryBlock g;
            const py::object name = core_dict_get(d, "name");
            g.mName = name.is_none() ? std::string() : py::cast<std::string>(name);
            g.mType = py::cast<std::string>(d["type"]);
            const auto conn =
                py::cast<py::array_t<std::int64_t, py::array::c_style | py::array::forcecast>>(
                    d["conn"]);
            if (conn.ndim() != 2)
                throw py::value_error("meshio++: an MDPA geometry's conn must be 2-D");
            g.mConn = meshioplusplus::NDArray(
                meshioplusplus::DType::Int64,
                {static_cast<std::size_t>(conn.shape(0)), static_cast<std::size_t>(conn.shape(1))});
            std::copy(conn.data(), conn.data() + conn.size(), g.mConn.As<std::int64_t>());
            g.mIds = core_mdpa_ids_from_py(core_dict_get(d, "ids"));
            info.mGeometries.push_back(std::move(g));
        }
    const py::object meshes = core_dict_get(rInfo, "mesh_blocks");
    if (!meshes.is_none())
        for (py::handle h : py::cast<py::sequence>(meshes)) {
            const py::dict d = py::cast<py::dict>(h);
            meshioplusplus::MdpaMeshBlock mb;
            mb.mId = py::cast<std::int64_t>(d["id"]);
            mb.mData = core_mdpa_values_from_py(core_dict_get(d, "data"));
            mb.mNodes = core_mdpa_ids_from_py(core_dict_get(d, "nodes"));
            mb.mElementIds = core_mdpa_ids_from_py(core_dict_get(d, "element_ids"));
            mb.mConditionIds = core_mdpa_ids_from_py(core_dict_get(d, "condition_ids"));
            info.mMeshBlocks.push_back(std::move(mb));
        }
    const py::object smps = core_dict_get(rInfo, "submodelparts");
    if (!smps.is_none())
        for (py::handle h : py::cast<py::sequence>(smps)) {
            const py::dict d = py::cast<py::dict>(h);
            info.mSubModelParts.push_back(meshioplusplus::MdpaSubModelPart{
                py::cast<std::string>(d["name"]),
                core_mdpa_values_from_py(core_dict_get(d, "data")),
                core_mdpa_ids_from_py(core_dict_get(d, "tables")),
                core_mdpa_ids_from_py(core_dict_get(d, "geometry_ids")),
                core_mdpa_ids_from_py(core_dict_get(d, "constraint_ids"))});
        }
    const py::object raws = core_dict_get(rInfo, "raw_blocks");
    if (!raws.is_none())
        for (py::handle h : py::cast<py::sequence>(raws)) {
            const py::dict d = py::cast<py::dict>(h);
            info.mRawBlocks.push_back(meshioplusplus::MdpaRawBlock{
                py::cast<std::string>(d["header"]), py::cast<std::string>(d["body"]),
                py::cast<std::string>(d["end"])});
        }
    return info;
}

py::dict core_brep_curve_to_py(meshioplusplus::BrepCurve&& rC) {
    using meshioplusplus_py::numpy_from_ndarray;
    py::dict c;
    c["degree"] = rC.mDegree;
    c["knots"] = core_brep_array(rC.mKnots);
    c["reduced_knots"] = rC.mReducedKnots;
    c["rational"] = rC.mRational;
    c["control_points"] = numpy_from_ndarray(std::move(rC.mControlPoints));
    c["weights"] = numpy_from_ndarray(std::move(rC.mWeights));
    c["ids"] = numpy_from_ndarray(std::move(rC.mIds));
    c["active_range"] = py::cast(rC.mActiveRange);
    c["extra"] = rC.mExtra;
    return c;
}

meshioplusplus::BrepCurve core_brep_curve_from_py(py::handle d) {
    meshioplusplus::BrepCurve c;
    c.mDegree = py::cast<std::int32_t>(core_brep_key(d, "degree"));
    c.mKnots = core_brep_vector(core_brep_key(d, "knots"), "knots");
    c.mReducedKnots = py::cast<bool>(core_brep_key(d, "reduced_knots"));
    c.mRational = py::cast<bool>(core_brep_key(d, "rational"));
    c.mControlPoints = core_brep_doubles(core_brep_key(d, "control_points"), "control_points");
    c.mWeights = core_brep_doubles(core_brep_key(d, "weights"), "weights");
    c.mIds = core_brep_ints(core_brep_key(d, "ids"), "ids");
    c.mActiveRange = py::cast<std::vector<double>>(core_brep_key(d, "active_range"));
    c.mExtra = py::cast<std::string>(core_brep_key(d, "extra"));
    return c;
}

py::list core_brep_trims_to_py(std::vector<meshioplusplus::BrepTrim>&& rTrims) {
    py::list out;
    for (auto& t : rTrims) {
        py::dict d;
        d["trim_index"] = t.mTrimIndex;
        d["direction"] = t.mDirection;
        d["curve"] = core_brep_curve_to_py(std::move(t.mCurve));
        d["extra"] = t.mExtra;
        out.append(std::move(d));
    }
    return out;
}

std::vector<meshioplusplus::BrepTrim> core_brep_trims_from_py(py::handle l) {
    std::vector<meshioplusplus::BrepTrim> out;
    for (py::handle d : py::cast<py::sequence>(l)) {
        meshioplusplus::BrepTrim t;
        t.mTrimIndex = py::cast<std::int64_t>(core_brep_key(d, "trim_index"));
        t.mDirection = py::cast<bool>(core_brep_key(d, "direction"));
        t.mCurve = core_brep_curve_from_py(core_brep_key(d, "curve"));
        t.mExtra = py::cast<std::string>(core_brep_key(d, "extra"));
        out.push_back(std::move(t));
    }
    return out;
}

py::list core_brep_refs_to_py(std::vector<meshioplusplus::BrepRef>&& rRefs) {
    py::list out;
    for (auto& r : rRefs) {
        py::dict d;
        d["id"] = r.mId;
        d["name"] = r.mName;
        d["trim_index"] = r.mTrimIndex;
        d["relative_direction"] = r.mRelativeDirection;
        d["local_coordinates"] = py::cast(r.mLocalCoordinates);
        d["extra"] = r.mExtra;
        out.append(std::move(d));
    }
    return out;
}

std::vector<meshioplusplus::BrepRef> core_brep_refs_from_py(py::handle l) {
    std::vector<meshioplusplus::BrepRef> out;
    for (py::handle d : py::cast<py::sequence>(l)) {
        meshioplusplus::BrepRef r;
        r.mId = py::cast<std::int64_t>(core_brep_key(d, "id"));
        r.mName = py::cast<std::string>(core_brep_key(d, "name"));
        r.mTrimIndex = py::cast<std::int64_t>(core_brep_key(d, "trim_index"));
        r.mRelativeDirection = py::cast<std::int32_t>(core_brep_key(d, "relative_direction"));
        r.mLocalCoordinates = py::cast<std::vector<double>>(core_brep_key(d, "local_coordinates"));
        r.mExtra = py::cast<std::string>(core_brep_key(d, "extra"));
        out.push_back(std::move(r));
    }
    return out;
}

py::dict core_brep_to_py(meshioplusplus::BrepInfo&& rInfo) {
    using meshioplusplus_py::numpy_from_ndarray;
    py::list patches;
    for (auto& patch : rInfo.mPatches) {
        py::dict p;
        p["degrees"] = py::array_t<std::int32_t>(static_cast<py::ssize_t>(patch.mDegrees.size()),
                                                 patch.mDegrees.data());
        py::list knots;
        for (const auto& k : patch.mKnots)
            knots.append(core_brep_array(k));
        p["knots"] = std::move(knots);
        p["control_points"] = numpy_from_ndarray(std::move(patch.mControlPoints));
        p["weights"] = numpy_from_ndarray(std::move(patch.mWeights));
        py::list fields;
        for (auto& f : patch.mFields)
            fields.append(numpy_from_ndarray(std::move(f)));
        p["fields"] = std::move(fields);
        patches.append(std::move(p));
    }
    py::list breps;
    for (auto& b : rInfo.mBreps) {
        py::dict d;
        d["id"] = b.mId;
        d["name"] = b.mName;
        d["faces"] = py::cast(b.mFaces);
        d["edges"] = py::cast(b.mEdges);
        d["vertices"] = py::cast(b.mVertices);
        d["extra"] = b.mExtra;
        breps.append(std::move(d));
    }
    py::list faces;
    for (auto& f : rInfo.mFaces) {
        py::dict d;
        d["id"] = f.mId;
        d["name"] = f.mName;
        d["patch"] = f.mPatch;
        d["swapped_normal"] = f.mSwappedNormal;
        d["trimmed"] = f.mTrimmed;
        d["rational"] = f.mRational;
        d["reduced_knots"] = f.mReducedKnots;
        d["control_point_ids"] = numpy_from_ndarray(std::move(f.mControlPointIds));
        py::list loops;
        for (auto& l : f.mLoops) {
            py::dict ld;
            ld["type"] = l.mType;
            ld["trims"] = core_brep_trims_to_py(std::move(l.mTrims));
            ld["extra"] = l.mExtra;
            loops.append(std::move(ld));
        }
        d["loops"] = std::move(loops);
        d["embedded_edges"] = core_brep_trims_to_py(std::move(f.mEmbeddedEdges));
        d["surface_extra"] = f.mSurfaceExtra;
        d["extra"] = f.mExtra;
        faces.append(std::move(d));
    }
    py::list edges;
    for (auto& e : rInfo.mEdges) {
        py::dict d;
        d["id"] = e.mId;
        d["name"] = e.mName;
        d["curve"] = e.mHasCurve ? py::object(core_brep_curve_to_py(std::move(e.mCurve)))
                                 : py::object(py::none());
        d["topology"] = core_brep_refs_to_py(std::move(e.mTopology));
        d["extra"] = e.mExtra;
        edges.append(std::move(d));
    }
    py::list vertices;
    for (auto& v : rInfo.mVertices) {
        py::dict d;
        d["id"] = v.mId;
        d["name"] = v.mName;
        d["topology"] = core_brep_refs_to_py(std::move(v.mTopology));
        d["extra"] = v.mExtra;
        vertices.append(std::move(d));
    }
    py::dict out;
    out["patches"] = std::move(patches);
    out["breps"] = std::move(breps);
    out["faces"] = std::move(faces);
    out["edges"] = std::move(edges);
    out["vertices"] = std::move(vertices);
    out["extra"] = rInfo.mExtra;
    return out;
}

meshioplusplus::BrepInfo core_brep_from_py(py::handle obj) {
    meshioplusplus::BrepInfo info;
    for (py::handle p : py::cast<py::sequence>(core_brep_key(obj, "patches"))) {
        meshioplusplus::NurbsPatch patch;
        for (py::handle d : py::cast<py::sequence>(core_brep_key(p, "degrees")))
            patch.mDegrees.push_back(py::cast<std::int32_t>(d));
        for (py::handle k : py::cast<py::sequence>(core_brep_key(p, "knots")))
            patch.mKnots.push_back(core_brep_vector(k, "knots"));
        patch.mControlPoints =
            core_brep_doubles(core_brep_key(p, "control_points"), "control_points");
        patch.mWeights = core_brep_doubles(core_brep_key(p, "weights"), "weights");
        const py::dict pd = py::cast<py::dict>(p);
        if (pd.contains("fields"))
            for (py::handle f : py::cast<py::sequence>(pd["fields"]))
                patch.mFields.push_back(core_brep_doubles(f, "fields"));
        info.mPatches.push_back(std::move(patch));
    }
    for (py::handle d : py::cast<py::sequence>(core_brep_key(obj, "breps"))) {
        meshioplusplus::Brep b;
        b.mId = py::cast<std::int64_t>(core_brep_key(d, "id"));
        b.mName = py::cast<std::string>(core_brep_key(d, "name"));
        b.mFaces = py::cast<std::vector<std::int64_t>>(core_brep_key(d, "faces"));
        b.mEdges = py::cast<std::vector<std::int64_t>>(core_brep_key(d, "edges"));
        b.mVertices = py::cast<std::vector<std::int64_t>>(core_brep_key(d, "vertices"));
        b.mExtra = py::cast<std::string>(core_brep_key(d, "extra"));
        info.mBreps.push_back(std::move(b));
    }
    for (py::handle d : py::cast<py::sequence>(core_brep_key(obj, "faces"))) {
        meshioplusplus::BrepFace f;
        f.mId = py::cast<std::int64_t>(core_brep_key(d, "id"));
        f.mName = py::cast<std::string>(core_brep_key(d, "name"));
        f.mPatch = py::cast<std::int64_t>(core_brep_key(d, "patch"));
        f.mSwappedNormal = py::cast<bool>(core_brep_key(d, "swapped_normal"));
        f.mTrimmed = py::cast<bool>(core_brep_key(d, "trimmed"));
        f.mRational = py::cast<bool>(core_brep_key(d, "rational"));
        f.mReducedKnots = py::cast<bool>(core_brep_key(d, "reduced_knots"));
        f.mControlPointIds =
            core_brep_ints(core_brep_key(d, "control_point_ids"), "control_point_ids");
        for (py::handle l : py::cast<py::sequence>(core_brep_key(d, "loops"))) {
            meshioplusplus::BrepLoop loop;
            loop.mType = py::cast<std::string>(core_brep_key(l, "type"));
            loop.mTrims = core_brep_trims_from_py(core_brep_key(l, "trims"));
            loop.mExtra = py::cast<std::string>(core_brep_key(l, "extra"));
            f.mLoops.push_back(std::move(loop));
        }
        f.mEmbeddedEdges = core_brep_trims_from_py(core_brep_key(d, "embedded_edges"));
        f.mSurfaceExtra = py::cast<std::string>(core_brep_key(d, "surface_extra"));
        f.mExtra = py::cast<std::string>(core_brep_key(d, "extra"));
        info.mFaces.push_back(std::move(f));
    }
    for (py::handle d : py::cast<py::sequence>(core_brep_key(obj, "edges"))) {
        meshioplusplus::BrepEdge e;
        e.mId = py::cast<std::int64_t>(core_brep_key(d, "id"));
        e.mName = py::cast<std::string>(core_brep_key(d, "name"));
        const py::object curve = core_brep_key(d, "curve");
        e.mHasCurve = !curve.is_none();
        if (e.mHasCurve)
            e.mCurve = core_brep_curve_from_py(curve);
        e.mTopology = core_brep_refs_from_py(core_brep_key(d, "topology"));
        e.mExtra = py::cast<std::string>(core_brep_key(d, "extra"));
        info.mEdges.push_back(std::move(e));
    }
    for (py::handle d : py::cast<py::sequence>(core_brep_key(obj, "vertices"))) {
        meshioplusplus::BrepVertex v;
        v.mId = py::cast<std::int64_t>(core_brep_key(d, "id"));
        v.mName = py::cast<std::string>(core_brep_key(d, "name"));
        v.mTopology = core_brep_refs_from_py(core_brep_key(d, "topology"));
        v.mExtra = py::cast<std::string>(core_brep_key(d, "extra"));
        info.mVertices.push_back(std::move(v));
    }
    info.mExtra = py::cast<std::string>(core_brep_key(obj, "extra"));
    return info;
}

meshioplusplus::CadJsonReadOptions core_brep_options(int Subdivisions, int TrimSamples, bool Edges,
                                                     bool Trim) {
    if (Subdivisions < 0 || Subdivisions > 64)
        throw py::value_error("meshio++: sample_brep: subdivisions must be 0 (automatic) to 64");
    if (TrimSamples < 2 || TrimSamples > 4096)
        throw py::value_error("meshio++: sample_brep: trim_samples must be 2 to 4096");
    meshioplusplus::CadJsonReadOptions o;
    o.mSubdivisions = Subdivisions;
    o.mTrimSamples = TrimSamples;
    o.mEdges = Edges;
    o.mTrim = Trim;
    return o;
}

meshioplusplus::MmgParameters py_mmg_parameters(const py::dict& rP, std::size_t NumPoints,
                                                const char* pOp) {
    meshioplusplus::MmgParameters p;
    const auto num = [&](const char* pKey, double& rOut) {
        if (rP.contains(pKey) && !rP[pKey].is_none())
            rOut = py::cast<double>(rP[pKey]);
    };
    const auto flag = [&](const char* pKey, bool& rOut) {
        if (rP.contains(pKey))
            rOut = py::cast<bool>(rP[pKey]);
    };
    num("hmin", p.mHmin);
    num("hmax", p.mHmax);
    num("hausd", p.mHausd);
    num("hgrad", p.mHgrad);
    num("hgradreq", p.mHgradreq);
    if (rP.contains("angle_detection")) {
        // None or False: detection off.
        const py::object a = rP["angle_detection"];
        p.mAngleDetection = a.is_none() || (py::isinstance<py::bool_>(a) && !py::cast<bool>(a))
                                ? -1.0
                                : py::cast<double>(a);
    }
    flag("optim", p.mOptim);
    flag("noinsert", p.mNoInsert);
    flag("noswap", p.mNoSwap);
    flag("nomove", p.mNoMove);
    flag("nosurf", p.mNoSurf);
    flag("nreg", p.mNreg);
    flag("opnbdy", p.mOpnbdy);
    if (rP.contains("mem") && !rP["mem"].is_none())
        p.mMem = py::cast<std::int64_t>(rP["mem"]);
    if (rP.contains("verbose"))
        p.mVerbose = py::cast<int>(rP["verbose"]);
    if (rP.contains("frozen") && !rP["frozen"].is_none()) {
        py::array_t<std::int64_t> ids =
            py::cast<py::array_t<std::int64_t>>(py::array::ensure(rP["frozen"]));
        p.mFrozen.assign(NumPoints, 0);
        const auto v = ids.unchecked<1>();
        for (py::ssize_t k = 0; k < v.shape(0); ++k) {
            const std::int64_t id = v(k);
            if (id < 0 || static_cast<std::size_t>(id) >= NumPoints)
                throw std::invalid_argument(std::string("meshio++: ") + pOp + ": frozen point id " +
                                            std::to_string(id) + " is out of range");
            p.mFrozen[static_cast<std::size_t>(id)] = 1;
        }
    }
    if (rP.contains("required") && !rP["required"].is_none())
        p.mRequired = py::cast<std::vector<std::string>>(rP["required"]);
    if (rP.contains("local") && !rP["local"].is_none()) {
        for (const auto& [key, value] : py::cast<py::dict>(rP["local"])) {
            meshioplusplus::MmgLocalParameter lp;
            lp.mRegion = py::cast<std::string>(key);
            const py::dict d = py::cast<py::dict>(value);
            for (const auto& [k, v] : d) {
                const std::string name = py::cast<std::string>(k);
                const double x = py::cast<double>(v);
                if (name == "hmin")
                    lp.mHmin = x;
                else if (name == "hmax")
                    lp.mHmax = x;
                else if (name == "hausd")
                    lp.mHausd = x;
                else
                    throw std::invalid_argument(
                        std::string("meshio++: ") + pOp +
                        ": a local parameter is hmin, hmax or hausd, not '" + name + "'");
            }
            p.mLocal.push_back(std::move(lp));
        }
    }
    return p;
}

py::dict core_metric_summary_dict(const meshioplusplus::QualityMetricSummary& rS) {
    py::dict d;
    d["min"] = rS.mMin;
    d["max"] = rS.mMax;
    d["mean"] = rS.mMean;
    d["count"] = rS.mCount;
    py::list hist;
    for (std::int64_t h : rS.mHistogram)
        hist.append(h);
    d["histogram"] = hist;
    return d;
}

meshioplusplus::AdaptVolumeOptions core_adapt_volume_options(const py::dict& rOpts) {
    meshioplusplus::AdaptVolumeOptions o;
    auto num = [&](const char* pKey, double& rField) {
        if (rOpts.contains(pKey))
            rField = rOpts[pKey].cast<double>();
    };
    auto flag = [&](const char* pKey, bool& rField) {
        if (rOpts.contains(pKey))
            rField = rOpts[pKey].cast<bool>();
    };
    num("hmin", o.mHmin);
    num("hmax", o.mHmax);
    num("hgrad", o.mHgrad);
    num("hausd", o.mHausd);
    flag("hausd_relative", o.mHausdRelative);
    if (rOpts.contains("size_array") && !rOpts["size_array"].is_none())
        o.mSizeArray = rOpts["size_array"].cast<std::string>();
    flag("curvature_sizing", o.mCurvatureSizing);
    num("feature_angle", o.mFeatureAngle);
    num("corner_angle", o.mCornerAngle);
    num("max_normal_deviation", o.mMaxNormalDeviation);
    flag("preserve_boundary", o.mPreserveBoundary);
    flag("preserve_features", o.mPreserveFeatures);
    if (rOpts.contains("quality_metric"))
        o.mQualityMetric = meshioplusplus::adapt_volume_quality_from_name(
            rOpts["quality_metric"].cast<std::string>());
    num("quality_min", o.mQualityMin);
    if (rOpts.contains("max_iterations"))
        o.mMaxIterations = rOpts["max_iterations"].cast<int>();
    num("target_min_dihedral", o.mTargetMinDihedral);
    if (rOpts.contains("frozen") && !rOpts["frozen"].is_none())
        o.mFrozen = rOpts["frozen"].cast<std::vector<std::uint8_t>>();
    if (rOpts.contains("material_arrays") && !rOpts["material_arrays"].is_none())
        o.mMaterialArrays = rOpts["material_arrays"].cast<std::vector<std::string>>();
    flag("collapse", o.mEnableCollapse);
    flag("split", o.mEnableSplit);
    flag("swap", o.mEnableSwap);
    flag("smooth", o.mEnableSmooth);
    if (rOpts.contains("boundary_sizing"))
        o.mBoundarySizing = meshioplusplus::adapt_volume_boundary_sizing_from_name(
            rOpts["boundary_sizing"].cast<std::string>());
    flag("insert_vertices", o.mInsertVertices);
    flag("reconnect", o.mReconnect);
    num("improve_below", o.mImproveBelow);
    return o;
}

py::dict core_adapt_volume_report(const meshioplusplus::AdaptVolumeResult& rR) {
    py::dict out;
    out["num_tets_before"] = rR.mNumTetsBefore;
    out["num_tets_after"] = rR.mNumTetsAfter;
    out["num_points_before"] = rR.mNumPointsBefore;
    out["num_points_after"] = rR.mNumPointsAfter;
    out["num_collapsed"] = rR.mNumCollapsed;
    out["num_split"] = rR.mNumSplit;
    out["num_swapped"] = rR.mNumSwapped;
    out["num_smoothed"] = rR.mNumSmoothed;
    out["num_rejected_by_link"] = rR.mNumRejectedByLink;
    out["num_rejected_by_inversion"] = rR.mNumRejectedByInversion;
    out["num_rejected_by_quality"] = rR.mNumRejectedByQuality;
    out["num_rejected_by_length"] = rR.mNumRejectedByLength;
    out["num_rejected_by_class"] = rR.mNumRejectedByClass;
    out["num_rejected_by_hausdorff"] = rR.mNumRejectedByHausdorff;
    out["num_rejected_by_normal"] = rR.mNumRejectedByNormal;
    out["min_dihedral_before"] = rR.mMinDihedralBefore;
    out["min_dihedral_after"] = rR.mMinDihedralAfter;
    out["max_dihedral_before"] = rR.mMaxDihedralBefore;
    out["max_dihedral_after"] = rR.mMaxDihedralAfter;
    out["mean_quality_before"] = rR.mMeanQualityBefore;
    out["mean_quality_after"] = rR.mMeanQualityAfter;
    out["max_boundary_deviation"] = rR.mMaxBoundaryDeviation;
    out["hmin"] = rR.mHmin;
    out["hmax"] = rR.mHmax;
    out["hausd"] = rR.mHausd;
    out["volume_before"] = rR.mVolumeBefore;
    out["volume_after"] = rR.mVolumeAfter;
    py::list regions;
    for (const auto& [label, dv] : rR.mRegionVolumeChange)
        regions.append(py::make_tuple(label, dv));
    out["region_volume_change"] = regions;
    out["num_corners"] = rR.mNumCorners;
    out["num_ridge_vertices"] = rR.mNumRidgeVertices;
    out["num_chains"] = rR.mNumChains;
    out["num_patches"] = rR.mNumPatches;
    out["num_inserted"] = rR.mNumInserted;
    out["num_reconnected"] = rR.mNumReconnected;
    out["iterations"] = rR.mIterations;
    py::list timings;
    for (const auto& t : rR.mTimings)
        timings.append(py::make_tuple(t.first, t.second));
    out["timings"] = timings;
    out["warnings"] = rR.mWarnings;
    return out;
}

py::dict py_mmg_report(const meshioplusplus::MmgReport& rR) {
    py::dict out;
    out["status"] = rR.mStatus == meshioplusplus::MmgStatus::Success ? "success" : "low_failure";
    out["library"] = rR.mLibrary;
    out["num_points_in"] = rR.mNumPointsIn;
    out["num_points_out"] = rR.mNumPointsOut;
    out["num_elements_in"] = rR.mNumElementsIn;
    out["num_elements_out"] = rR.mNumElementsOut;
    out["quality"] = core_metric_summary_dict(rR.mQuality);
    out["warnings"] = rR.mWarnings;
    return out;
}

void core_distance_options(meshioplusplus::SurfaceDistanceOptions& rOptions,
                           const std::string& rSign, const std::string& rWeight,
                           const std::string* pLocation, const std::string& rWatertightCheck,
                           const std::string& rSurfaceRegion, double GridCellSize,
                           double MaxWindingWork) {
    rOptions.mSign = meshioplusplus::sdf_sign_from_name(rSign);
    rOptions.mWeight = meshioplusplus::sdf_weight_from_name(rWeight);
    if (pLocation != nullptr)
        rOptions.mLocation = meshioplusplus::sdf_location_from_name(*pLocation);
    rOptions.mWatertightCheck = meshioplusplus::sdf_watertight_check_from_name(rWatertightCheck);
    rOptions.mSurfaceRegion = rSurfaceRegion;
    rOptions.mGridCellSize = GridCellSize;
    rOptions.mMaxWindingWork = MaxWindingWork;
}

py::dict core_deviation_dict(meshioplusplus::DeviationResult&& rR) {
    py::dict out;
    out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(rR.mMesh));
    out["num_points"] = rR.mNumPoints;
    out["num_measured"] = rR.mNumMeasured;
    out["min"] = rR.mMin;
    out["max"] = rR.mMax;
    out["mean"] = rR.mMean;
    out["rms"] = rR.mRms;
    out["sigma"] = rR.mSigma;
    py::dict pct;
    const int levels[5] = {1, 5, 50, 95, 99};
    for (std::size_t k = 0; k < 5; ++k)
        pct[py::str("p" + std::to_string(levels[k]))] = rR.mPercentiles[k];
    out["percentiles"] = pct;
    out["histogram_edges"] = rR.mHistogramEdges;
    out["histogram_counts"] = rR.mHistogramCounts;
    out["num_outside_range"] = rR.mNumOutsideRange;
    out["share_within"] = rR.mShareWithin;
    out["suggested_range"] = rR.mSuggestedRange;
    out["num_without_normal"] = rR.mNumWithoutNormal;
    out["warnings"] = rR.mWarnings;
    out["registered"] = rR.mRegistered;
    out["matrix"] = std::vector<double>(rR.mMatrix.begin(), rR.mMatrix.end());
    out["registration_rms"] = rR.mRegistrationRms;
    return out;
}

py::dict core_cast_rays_dict(const meshioplusplus::CastRaysResult& r, bool all_hits) {
    const auto n = static_cast<py::ssize_t>(r.mHit.size());
    const auto m = static_cast<py::ssize_t>(r.mDistance.size());
    py::array_t<bool> hit(n);
    for (py::ssize_t i = 0; i < n; ++i)
        hit.mutable_data()[i] = r.mHit[static_cast<std::size_t>(i)] != 0;
    py::array_t<double> point({m, py::ssize_t{3}}, r.mPoint.data());
    py::array_t<double> normal({m, py::ssize_t{3}}, r.mNormal.data());
    py::dict out;
    out["hit"] = hit;
    out["distance"] = py::array_t<double>(m, r.mDistance.data());
    out["point"] = point;
    out["normal"] = normal;
    out["cell"] = py::array_t<std::int64_t>(m, r.mCell.data());
    out["num_hits"] = r.mNumHits;
    if (all_hits) {
        const auto ro_n = static_cast<py::ssize_t>(r.mRayOffset.size());
        out["ray_offset"] = py::array_t<std::int64_t>(ro_n, r.mRayOffset.data());
    }
    return out;
}

std::pair<std::vector<double>, std::vector<double>> core_ray_arrays(
    const py::array_t<double, py::array::c_style | py::array::forcecast>& origins,
    const py::array_t<double, py::array::c_style | py::array::forcecast>& directions) {
    if (origins.ndim() != 2 || origins.shape(1) != 3)
        throw std::invalid_argument("meshio++: cast_rays: origins must be (N, 3)");
    if (!(directions.ndim() == 1 && directions.shape(0) == 3) &&
        (directions.ndim() != 2 || directions.shape(1) != 3))
        throw std::invalid_argument("meshio++: cast_rays: directions must be (3,) or (N, 3)");
    return {std::vector<double>(origins.data(), origins.data() + origins.size()),
            std::vector<double>(directions.data(), directions.data() + directions.size())};
}

namespace {

// ------------------------------------------------------- Arrow C Data Interface

// Python references an export holds: dropped by whichever thread releases it,
// under the GIL, and leaked when the interpreter has gone first.
meshioplusplus::ArrowOwner core_arrow_owner(PyMeshRefs Refs) {
    return {new PyMeshRefs(std::move(Refs)), [](PyMeshRefs* pRefs) {
                if (Py_IsInitialized() == 0)
                    return;
                const py::gil_scoped_acquire gil;
                delete pRefs;
            }};
}

// The capsules of the Arrow PyCapsule interface: a consumer moves the structure
// out, which leaves nothing for the destructor to release.
template <class TStruct>
py::capsule core_arrow_capsule(std::unique_ptr<TStruct> pStruct, const char* pName) {
    py::capsule out(pStruct.get(), pName, [](PyObject* pCapsule) {
        auto* p_struct =
            static_cast<TStruct*>(PyCapsule_GetPointer(pCapsule, PyCapsule_GetName(pCapsule)));
        if (p_struct != nullptr && p_struct->release != nullptr)
            p_struct->release(p_struct);
        delete p_struct;
    });
    pStruct.release();
    return out;
}

struct CoreArrowExport {
    std::unique_ptr<ArrowSchema> mpSchema = std::make_unique<ArrowSchema>();
    std::unique_ptr<ArrowArray> mpArray = std::make_unique<ArrowArray>();

    py::tuple Capsules() {
        // Capsules first: they release what they hold if the second one fails.
        py::capsule schema = core_arrow_capsule(std::move(mpSchema), "arrow_schema");
        return py::make_tuple(schema, core_arrow_capsule(std::move(mpArray), "arrow_array"));
    }
    py::capsule Stream() {
        auto p_stream = std::make_unique<ArrowArrayStream>();
        meshioplusplus::export_arrow_stream(mpSchema.get(), mpArray.get(), p_stream.get());
        return core_arrow_capsule(std::move(p_stream), "arrow_array_stream");
    }
};

// `[(name, values, offsets or None), ...]` as one struct array.
CoreArrowExport core_arrow_columns(const py::list& rColumns,
                                   const meshioplusplus::ArrowMetadata& rMetadata) {
    PyMeshRefs refs;
    std::vector<meshioplusplus::ArrowColumn> columns;
    for (const py::handle column : rColumns) {
        const auto item = column.cast<py::tuple>();
        meshioplusplus::ArrowColumn& r_out = columns.emplace_back();
        r_out.mName = item[0].cast<std::string>();
        r_out.mValues = view_from_numpy(ensure_contiguous(item[1], refs));
        if (!item[2].is_none())
            r_out.mOffsets = view_from_numpy(ensure_contiguous(item[2], refs));
    }
    CoreArrowExport out;
    meshioplusplus::export_columns_to_arrow(std::move(columns), rMetadata,
                                            core_arrow_owner(std::move(refs)), out.mpSchema.get(),
                                            out.mpArray.get());
    return out;
}

// A numeric array: points, or the connectivity of a rectangular block.
CoreArrowExport core_arrow_array(const py::array& rValues) {
    PyMeshRefs refs;
    const meshioplusplus::NDArray view = view_from_numpy(ensure_contiguous(rValues, refs));
    CoreArrowExport out;
    meshioplusplus::export_ndarray_to_arrow(view, core_arrow_owner(std::move(refs)),
                                            out.mpSchema.get(), out.mpArray.get());
    return out;
}

// A ragged cell block, whose Python form is a list of rows: the export holds
// the flat arrays made from it.
CoreArrowExport core_arrow_ragged(const std::string& rType, const py::object& rRows) {
    auto p_mesh = std::make_shared<meshioplusplus::Mesh>();
    p_mesh->mCells.push_back(ragged_cellblock_from_py(rType, rRows));
    CoreArrowExport out;
    meshioplusplus::export_cells_to_arrow(*p_mesh, 0, p_mesh, out.mpSchema.get(),
                                          out.mpArray.get());
    return out;
}

}  // namespace

void core_def_arrow(py::module_& m) {
    m.def(
        "arrow_columns",
        [](const py::list& columns, const meshioplusplus::ArrowMetadata& metadata, bool stream) {
            CoreArrowExport out = core_arrow_columns(columns, metadata);
            return stream ? py::object(out.Stream()) : py::object(out.Capsules());
        },
        py::arg("columns"), py::arg("metadata"), py::arg("stream") = false);
    m.def(
        "arrow_array",
        [](const py::array& values, bool stream) {
            CoreArrowExport out = core_arrow_array(values);
            return stream ? py::object(out.Stream()) : py::object(out.Capsules());
        },
        py::arg("values"), py::arg("stream") = false);
    m.def(
        "arrow_ragged",
        [](const std::string& cell_type, const py::object& rows, bool stream) {
            CoreArrowExport out = core_arrow_ragged(cell_type, rows);
            return stream ? py::object(out.Stream()) : py::object(out.Capsules());
        },
        py::arg("cell_type"), py::arg("rows"), py::arg("stream") = false);
}

}  // namespace meshioplusplus_py
