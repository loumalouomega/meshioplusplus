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
#include "c_api_internal.hpp"

using namespace meshioplusplus::capi;

extern "C" {
// --- adjacency graphs (roadmap 7.2.2) ----------------------------------------

mio_adjacency* mio_adjacency_create(const mio_mesh* mesh, const char* kind) {
    return capi_guarded_null<mio_adjacency>([&]() -> mio_adjacency* {
        capi_require(mesh, "meshio++: mesh is NULL");
        const meshioplusplus::AdjacencyKind k =
            meshioplusplus::adjacency_kind_from_name(kind && *kind ? kind : "node");
        return new mio_adjacency{meshioplusplus::adjacency(mesh->mMesh, k)};
    });
}

const int64_t* mio_adjacency_indptr(const mio_adjacency* graph, int64_t* count) {
    if (count)
        *count = 0;
    return graph ? capi_periodic_ids(graph->mGraph.mIndptr, count) : nullptr;
}

const int64_t* mio_adjacency_indices(const mio_adjacency* graph, int64_t* count) {
    if (count)
        *count = 0;
    return graph ? capi_periodic_ids(graph->mGraph.mIndices, count) : nullptr;
}

void mio_adjacency_free(mio_adjacency* graph) {
    delete graph;
}

mio_status mio_write_graph(const mio_mesh* mesh, const char* kind, const char* path,
                           const char* format, int64_t* num_vertices, int64_t* num_edges,
                           int64_t* max_degree) {
    return guarded([&]() -> mio_status {
        capi_require_arg(mesh, "mesh");
        if (!path || !*path)
            return fail(MIO_ERR_INVALID_ARG, "meshio++: path is NULL or empty");
        meshioplusplus::GraphSummary s;
        try {
            const meshioplusplus::AdjacencyKind k =
                meshioplusplus::adjacency_kind_from_name(kind && *kind ? kind : "node");
            const meshioplusplus::GraphFormat f =
                format && *format ? meshioplusplus::graph_format_from_name(format)
                                  : meshioplusplus::graph_format_for_path(path);
            s = meshioplusplus::write_graph(path, meshioplusplus::adjacency(mesh->mMesh, k), f);
        } catch (const std::invalid_argument& e) {
            // An unknown kind or format, or an extension naming neither.
            return fail(MIO_ERR_INVALID_ARG, e.what());
        } catch (const std::runtime_error& e) {
            // The file could not be opened or written.
            return fail(MIO_ERR_WRITE, e.what());
        }
        if (num_vertices)
            *num_vertices = s.mNumVertices;
        if (num_edges)
            *num_edges = s.mNumEdges;
        if (max_degree)
            *max_degree = s.mMaxDegree;
        return MIO_OK;
    });
}

// --- quality gate (v16.24.0) -------------------------------------------------

static_assert(sizeof(mio_quality_gate_report) == 88,
              "mio_quality_gate_report grew outside its reserved tail");

mio_status mio_check_quality(const mio_mesh* mesh, const char* spec, int64_t max_inverted,
                             int64_t max_degenerate, mio_quality_gate_report* report, char* summary,
                             int64_t summary_len) {
    return guarded([&]() -> mio_status {
        capi_require_arg(mesh && report, "check_quality: mesh/report");
        meshioplusplus::QualityGateOptions options;
        if (spec)
            options.mThresholds = meshioplusplus::parse_quality_thresholds(spec);
        options.mMaxInverted = max_inverted;
        options.mMaxDegenerate = max_degenerate;
        const meshioplusplus::QualityGateResult r =
            meshioplusplus::check_quality(mesh->mMesh, options);
        const std::string text = meshioplusplus::quality_gate_summary(r);
        *report = mio_quality_gate_report{};
        report->passed = r.mPassed ? 1 : 0;
        report->num_checks = static_cast<int64_t>(r.mChecks.size());
        for (const meshioplusplus::QualityCheck& c : r.mChecks)
            report->num_failed += c.mPassed ? 0 : 1;
        report->num_cells = r.mReport.mNumCells;
        report->num_inverted = r.mReport.mNumInverted;
        report->num_degenerate = r.mReport.mNumDegenerate;
        report->summary_length = static_cast<int64_t>(text.size());
        if (summary && summary_len > 0) {
            const std::size_t n = std::min(text.size(), static_cast<std::size_t>(summary_len - 1));
            std::memcpy(summary, text.data(), n);
            summary[n] = '\0';
        }
        return MIO_OK;
    });
}

// --- software rendering (v16.33.0, field rendering v16.34.0) ------------------

static_assert(sizeof(mio_render_opts) == 432, "mio_render_opts grew outside its reserved tail");
static_assert(sizeof(mio_text_opts) == 96, "mio_text_opts grew outside its reserved tail");
static_assert(sizeof(mio_snapshot_opts) == 72, "mio_snapshot_opts grew outside its reserved tail");

}  // extern "C"

namespace {

meshioplusplus::RenderColor render_color(std::uint32_t Rgba) {
    return {static_cast<std::uint8_t>(Rgba >> 24), static_cast<std::uint8_t>(Rgba >> 16),
            static_cast<std::uint8_t>(Rgba >> 8), static_cast<std::uint8_t>(Rgba)};
}

static std::string render_string(const char* pText) {
    return pText ? std::string(pText) : std::string();
}

static meshioplusplus::RenderOptions render_options_from_c(const mio_render_opts* pOpts) {
    mio_render_opts defaults;
    if (!pOpts) {
        mio_render_opts_init(&defaults);
        pOpts = &defaults;
    }
    for (std::int64_t r : pOpts->reserved)
        if (r != 0)
            throw std::invalid_argument("meshio++: render: reserved option fields must be zero");
    meshioplusplus::RenderOptions o;
    o.mWidth = pOpts->width;
    o.mHeight = pOpts->height;
    o.mPixelAspect = pOpts->pixel_aspect;
    o.mSupersample = pOpts->supersample;
    o.mAzimuth = pOpts->azimuth;
    o.mElevation = pOpts->elevation;
    o.mRoll = pOpts->roll;
    o.mView = render_string(pOpts->view);
    o.mProjection = pOpts->perspective != 0 ? meshioplusplus::RenderProjection::Perspective
                                            : meshioplusplus::RenderProjection::Orthographic;
    o.mFovDeg = pOpts->fov_deg;
    o.mZoom = pOpts->zoom;
    o.mPanX = pOpts->pan_x;
    o.mPanY = pOpts->pan_y;
    switch (pOpts->shading) {
        case MIO_SHADING_NONE:
            o.mShading = meshioplusplus::RenderShading::None;
            break;
        case MIO_SHADING_FLAT:
            o.mShading = meshioplusplus::RenderShading::Flat;
            break;
        case MIO_SHADING_SMOOTH:
            o.mShading = meshioplusplus::RenderShading::Smooth;
            break;
        default:
            throw std::invalid_argument("meshio++: render: unknown shading value");
    }
    o.mTwoSided = pOpts->two_sided != 0;
    o.mAmbient = pOpts->ambient;
    o.mLightDir = {pOpts->light_x, pOpts->light_y, pOpts->light_z};
    o.mSplitAngle = pOpts->split_angle;
    switch (pOpts->edges) {
        case MIO_EDGES_NONE:
            o.mEdges = meshioplusplus::RenderEdges::None;
            break;
        case MIO_EDGES_ALL:
            o.mEdges = meshioplusplus::RenderEdges::All;
            break;
        case MIO_EDGES_FEATURE:
            o.mEdges = meshioplusplus::RenderEdges::Feature;
            break;
        default:
            throw std::invalid_argument("meshio++: render: unknown edges value");
    }
    o.mFeatureAngle = pOpts->feature_angle;
    o.mEdgeColor = render_color(pOpts->edge_color);
    o.mFillColor = render_color(pOpts->fill_color);
    o.mLineColor = render_color(pOpts->line_color);
    o.mBackground = render_color(pOpts->background);
    o.mNanColor = render_color(pOpts->nan_color);
    o.mPointRadius = pOpts->point_radius;
    o.mColorBy = render_string(pOpts->color_by);
    if (pOpts->component >= 0)
        o.mComponent = pOpts->component;
    if (pOpts->cmap && pOpts->cmap[0] != '\0')
        o.mCmap = pOpts->cmap;
    if (pOpts->has_vmin)
        o.mVMin = pOpts->vmin;
    if (pOpts->has_vmax)
        o.mVMax = pOpts->vmax;
    o.mColorbar = pOpts->colorbar != 0;
    o.mAxes = pOpts->axes != 0;
    o.mScaleBar = pOpts->scale_bar != 0;
    o.mReduce = render_string(pOpts->reduce);
    o.mExpr = render_string(pOpts->expr);
    if (pOpts->has_clip_low)
        o.mClipLow = pOpts->clip_low;
    if (pOpts->has_clip_high)
        o.mClipHigh = pOpts->clip_high;
    o.mSymmetric = pOpts->symmetric != 0;
    switch (pOpts->scale) {
        case MIO_SCALE_LINEAR:
            o.mScale = meshioplusplus::RenderScale::Linear;
            break;
        case MIO_SCALE_LOG:
            o.mScale = meshioplusplus::RenderScale::Log;
            break;
        case MIO_SCALE_SYMLOG:
            o.mScale = meshioplusplus::RenderScale::Symlog;
            break;
        default:
            throw std::invalid_argument("meshio++: render: unknown scale value");
    }
    o.mScaleThreshold = pOpts->scale_threshold;
    o.mCategorical = pOpts->categorical != 0;
    o.mColorRegions = pOpts->color_regions != 0;
    o.mCategoryEdges = pOpts->category_edges != 0;
    o.mIsolines = pOpts->isolines;
    if (pOpts->num_iso_levels < 0 || (pOpts->num_iso_levels > 0 && !pOpts->iso_levels))
        throw std::invalid_argument("meshio++: render: iso_levels is NULL or its count negative");
    if (pOpts->num_iso_levels > 0)
        o.mIsoLevels.assign(pOpts->iso_levels, pOpts->iso_levels + pOpts->num_iso_levels);
    o.mIsoColor = render_color(pOpts->iso_color);
    o.mVectors = render_string(pOpts->vectors);
    o.mVectorCount = pOpts->vector_count;
    o.mVectorLength = pOpts->vector_length;
    o.mVectorColor = render_color(pOpts->vector_color);
    o.mWarp = render_string(pOpts->warp);
    o.mWarpScale = pOpts->warp_scale;
    o.mWarpOutline = pOpts->warp_outline != 0;
    o.mOutlineColor = render_color(pOpts->outline_color);
    if (pOpts->diagnostic < MIO_DIAGNOSTIC_NONE || pOpts->diagnostic > MIO_DIAGNOSTIC_EDGE_LENGTH)
        throw std::invalid_argument("meshio++: render: unknown diagnostic value");
    o.mDiagnostic = static_cast<meshioplusplus::RenderDiagnostic>(pOpts->diagnostic);
    o.mQualityMetric = render_string(pOpts->quality_metric);
    if (pOpts->num_cutaways < 0 || pOpts->num_cutaways > 2 ||
        (pOpts->num_cutaways > 0 && !pOpts->cutaways))
        throw std::invalid_argument(
            "meshio++: render: cutaways is NULL, or its count is not 0, 1 or 2");
    for (std::int32_t i = 0; i < pOpts->num_cutaways; ++i) {
        const double* six = pOpts->cutaways + static_cast<std::ptrdiff_t>(i) * 6;
        meshioplusplus::RenderCutaway plane;
        plane.mPoint = {six[0], six[1], six[2]};
        plane.mNormal = {six[3], six[4], six[5]};
        o.mCutaways.push_back(plane);
    }
    o.mCutawayTint = render_color(pOpts->cutaway_tint);
    o.mStreamlines = render_string(pOpts->streamlines);
    o.mStreamSeeds = pOpts->stream_seeds;
    o.mStreamLength = pOpts->stream_length;
    o.mStreamColor = render_color(pOpts->stream_color);
    return o;
}

static meshioplusplus::TextOptions text_options_from_c(const mio_text_opts* pOpts) {
    mio_text_opts defaults;
    if (!pOpts) {
        mio_text_opts_init(&defaults);
        pOpts = &defaults;
    }
    for (std::int64_t r : pOpts->reserved)
        if (r != 0)
            throw std::invalid_argument("meshio++: render: reserved option fields must be zero");
    if (pOpts->flags != 0)
        throw std::invalid_argument("meshio++: render: text option flags must be zero");
    if (pOpts->encoding < MIO_ENCODING_HALFBLOCK || pOpts->encoding > MIO_ENCODING_SIXEL)
        throw std::invalid_argument("meshio++: render: unknown encoding value");
    if (pOpts->color_depth < MIO_COLOR_TRUECOLOR || pOpts->color_depth > MIO_COLOR_MONO)
        throw std::invalid_argument("meshio++: render: unknown color_depth value");
    if (pOpts->format < MIO_TEXT_ANSI || pOpts->format > MIO_TEXT_HTML)
        throw std::invalid_argument("meshio++: render: unknown format value");
    meshioplusplus::TextOptions t;
    t.mEncoding = static_cast<meshioplusplus::TextEncoding>(pOpts->encoding);
    t.mDepth = static_cast<meshioplusplus::ColorDepth>(pOpts->color_depth);
    t.mFormat = static_cast<meshioplusplus::TextFormat>(pOpts->format);
    t.mCols = pOpts->cols;
    t.mRows = pOpts->rows;
    t.mCellAspect = pOpts->cell_aspect;
    t.mCellPixelWidth = pOpts->cell_pixel_width;
    t.mCellPixelHeight = pOpts->cell_pixel_height;
    t.mTmuxPassthrough = pOpts->tmux != 0;
    t.mNotes = pOpts->notes != 0;
    return t;
}

static const meshioplusplus::Frame& frame_of(const mio_frame* pFrame) {
    if (!pFrame)
        throw std::invalid_argument("meshio++: frame is NULL");
    return pFrame->mFrame;
}

}  // namespace

extern "C" {

void mio_render_opts_init(mio_render_opts* opts) {
    if (!opts)
        return;
    *opts = mio_render_opts{};
    opts->pixel_aspect = 1.0;
    opts->azimuth = 45.0;
    opts->elevation = 35.264389682754654;
    opts->fov_deg = 30.0;
    opts->zoom = 1.0;
    opts->ambient = 0.25;
    opts->light_z = 1.0;
    opts->split_angle = 30.0;
    opts->feature_angle = 30.0;
    opts->point_radius = 1.5;
    opts->scale_threshold = 1.0;
    opts->warp_scale = 1.0;
    opts->width = 320;
    opts->height = 240;
    opts->supersample = 1;
    opts->shading = MIO_SHADING_FLAT;
    opts->two_sided = 1;
    opts->component = -1;
    opts->vector_count = 200;
    opts->edge_color = 0x000000FFu;
    opts->fill_color = 0xC8C5BDFFu;
    opts->line_color = 0x000080FFu;
    opts->background = 0x00000000u;
    opts->nan_color = 0x808080FFu;
    opts->iso_color = 0x1E1E1EFFu;
    opts->vector_color = 0xDC3232FFu;
    opts->outline_color = 0x969696FFu;
    opts->cutaway_tint = 0xE88034FFu;
    opts->stream_seeds = 40;
    opts->stream_length = 0.5;
    opts->stream_color = 0xF050A0FFu;
}

void mio_text_opts_init(mio_text_opts* opts) {
    if (!opts)
        return;
    *opts = mio_text_opts{};
    opts->cell_aspect = 2.0;
    opts->cols = 80;
    opts->rows = 24;
    opts->cell_pixel_width = 8;
    opts->cell_pixel_height = 16;
    opts->notes = 1;
}

void mio_snapshot_opts_init(mio_snapshot_opts* opts) {
    if (!opts)
        return;
    *opts = mio_snapshot_opts{};
    opts->cast_fps = 12.0;
    opts->cast_degrees = 360.0;
    opts->cast_frames = 36;
}

mio_frame* mio_render(const mio_mesh* mesh, const mio_render_opts* opts) {
    return capi_guarded_null<mio_frame>([&]() -> mio_frame* {
        capi_require(mesh, "meshio++: mesh is NULL");
        const meshioplusplus::RenderOptions options = render_options_from_c(opts);
        return new mio_frame{meshioplusplus::render(mesh->mMesh, options)};
    });
}

void mio_frame_free(mio_frame* frame) {
    delete frame;
}

int32_t mio_frame_width(const mio_frame* frame) {
    return frame ? frame->mFrame.mWidth : 0;
}

int32_t mio_frame_height(const mio_frame* frame) {
    return frame ? frame->mFrame.mHeight : 0;
}

const uint8_t* mio_frame_rgba(const mio_frame* frame) {
    return frame ? frame->mFrame.mRgba.data() : nullptr;
}

const int64_t* mio_frame_cell_ids(const mio_frame* frame) {
    return frame ? frame->mFrame.mCellIds.data() : nullptr;
}

int32_t mio_frame_range(const mio_frame* frame, double* vmin, double* vmax) {
    return guarded_ptr(int32_t{-1}, [&]() -> int32_t {
        const meshioplusplus::Frame& f = frame_of(frame);
        if (vmin)
            *vmin = f.mVMin;
        if (vmax)
            *vmax = f.mVMax;
        return f.mColored ? 1 : 0;
    });
}

int64_t mio_frame_num_notes(const mio_frame* frame) {
    return capi_guarded_count(
        [&]() -> int64_t { return static_cast<int64_t>(frame_of(frame).mNotes.size()); });
}

int64_t mio_frame_note(const mio_frame* frame, int64_t index, char* buf, int64_t buflen) {
    return capi_guarded_count([&]() -> int64_t {
        const meshioplusplus::Frame& f = frame_of(frame);
        if (index < 0 || static_cast<std::size_t>(index) >= f.mNotes.size())
            throw std::out_of_range("meshio++: frame note index out of range");
        if (buflen < 0)
            throw std::invalid_argument("meshio++: negative note buffer length");
        return copy_string(f.mNotes[static_cast<std::size_t>(index)], buf, buflen);
    });
}

int64_t mio_frame_text(const mio_frame* frame, const mio_text_opts* opts, char* buf,
                       int64_t buflen) {
    return capi_guarded_count([&]() -> int64_t {
        if (buflen < 0)
            throw std::invalid_argument("meshio++: negative text buffer length");
        const std::string text =
            meshioplusplus::encode_text(frame_of(frame), text_options_from_c(opts));
        return copy_string(text, buf, buflen);
    });
}

int64_t mio_frame_png(const mio_frame* frame, int32_t compress, uint8_t* buf, int64_t buflen) {
    return capi_guarded_count([&]() -> int64_t {
        if (buflen < 0)
            throw std::invalid_argument("meshio++: negative PNG buffer length");
        const std::string png = meshioplusplus::encode_png(frame_of(frame), compress);
        if (buf && buflen > 0)
            std::copy_n(reinterpret_cast<const std::uint8_t*>(png.data()),
                        std::min(png.size(), static_cast<std::size_t>(buflen)), buf);
        return static_cast<int64_t>(png.size());
    });
}

int64_t mio_render_text(const mio_mesh* mesh, const mio_render_opts* render,
                        const mio_text_opts* text, char* buf, int64_t buflen) {
    return capi_guarded_count([&]() -> int64_t {
        capi_require(mesh, "meshio++: mesh is NULL");
        if (buflen < 0)
            throw std::invalid_argument("meshio++: negative text buffer length");
        const std::string out = meshioplusplus::render_text(
            mesh->mMesh, render_options_from_c(render), text_options_from_c(text));
        return copy_string(out, buf, buflen);
    });
}

mio_status mio_write_snapshot(const char* path, const mio_mesh* mesh, const mio_render_opts* render,
                              const mio_text_opts* text, const mio_snapshot_opts* snapshot) {
    return guarded([&]() -> mio_status {
        capi_require_arg(path && mesh, "write_snapshot: path/mesh");
        meshioplusplus::SnapshotOptions options;
        if (snapshot) {
            for (std::int64_t r : snapshot->reserved)
                if (r != 0)
                    return fail(MIO_ERR_INVALID_ARG,
                                "meshio++: write_snapshot: reserved fields must be zero");
            options.mPngCompress = snapshot->png_compress;
            options.mCastFrames = snapshot->cast_frames;
            options.mCastFps = snapshot->cast_fps;
            options.mCastDegrees = snapshot->cast_degrees;
        }
        meshioplusplus::write_snapshot(path, mesh->mMesh, render_options_from_c(render),
                                       text_options_from_c(text), options);
        return MIO_OK;
    });
}

int32_t mio_detect_color_depth(const char* no_color, const char* color_term, const char* term) {
    switch (meshioplusplus::detect_color_depth(no_color, color_term, term)) {
        case meshioplusplus::ColorDepth::TrueColor:
            return MIO_COLOR_TRUECOLOR;
        case meshioplusplus::ColorDepth::Palette256:
            return MIO_COLOR_256;
        case meshioplusplus::ColorDepth::Ansi16:
            return MIO_COLOR_16;
        default:
            return MIO_COLOR_MONO;
    }
}

int mio_has_mmg(void) {
    return meshioplusplus::mmg_available() ? 1 : 0;
}

int mio_has_mmg_elas(void) {
    return meshioplusplus::mmg_has_elas() ? 1 : 0;
}

int mio_mmg_index_bits(void) {
    return meshioplusplus::mmg_index_bits();
}

void mio_mmg_params_init(mio_mmg_params* params) {
    if (!params)
        return;
    *params = mio_mmg_params{};
    params->hmin = params->hmax = params->hausd = params->hgrad = params->hgradreq = -1.0;
    params->angle_detection = 45.0;
    params->verbose = -1;
    params->mem = -1;
}

void mio_adapt_opts_init(mio_adapt_opts* opts) {
    if (!opts)
        return;
    *opts = mio_adapt_opts{};
    mio_mmg_params_init(&opts->params);
    opts->hsiz = -1.0;
}

mio_mesh* mio_adapt(const mio_mesh* mesh, const mio_adapt_opts* opts, mio_mmg_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (!mesh)
            throw std::invalid_argument("meshio++: adapt: mesh is NULL");
        mio_adapt_opts defaults;
        mio_adapt_opts_init(&defaults);
        const mio_adapt_opts& r_in = opts ? *opts : defaults;
        meshioplusplus::AdaptOptions o;
        o.mParameters = capi_mmg_params(mesh, r_in.params, "adapt");
        o.mHsiz = r_in.hsiz;
        if (r_in.size)
            o.mSize = r_in.size;
        if (r_in.metric)
            o.mMetric = r_in.metric;
        meshioplusplus::AdaptResult r = meshioplusplus::adapt(mesh->mMesh, o);
        capi_mmg_report(r.mReport, report);
        return new mio_mesh{std::move(r.mMesh)};
    });
}

void mio_discretize_levelset_opts_init(mio_discretize_levelset_opts* opts) {
    if (!opts)
        return;
    *opts = mio_discretize_levelset_opts{};
    mio_mmg_params_init(&opts->params);
    opts->remove_small_components = -1.0;
}

mio_mesh* mio_discretize_levelset(const mio_mesh* mesh, const mio_discretize_levelset_opts* opts,
                                  mio_mmg_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (!mesh || !opts || !opts->level_set)
            throw std::invalid_argument(
                "meshio++: discretize_levelset: mesh, opts or level_set is NULL");
        meshioplusplus::DiscretizeLevelsetOptions o;
        o.mParameters = capi_mmg_params(mesh, opts->params, "discretize_levelset");
        o.mLevelSet = opts->level_set;
        o.mIsovalue = opts->isovalue;
        o.mRemoveSmallComponents = opts->remove_small_components;
        for (int64_t i = 0; opts->materials && i < opts->num_materials; ++i)
            o.mMaterials.push_back({opts->materials[i].ref, opts->materials[i].split != 0,
                                    opts->materials[i].ref_inside, opts->materials[i].ref_outside});
        meshioplusplus::DiscretizeLevelsetResult r =
            meshioplusplus::discretize_levelset(mesh->mMesh, o);
        capi_mmg_report(r.mReport, report);
        return new mio_mesh{std::move(r.mMesh)};
    });
}

void mio_mesh_domain_opts_init(mio_mesh_domain_opts* opts) {
    if (!opts)
        return;
    *opts = mio_mesh_domain_opts{};
    mio_mmg_params_init(&opts->params);
    opts->hsiz = -1.0;
}

mio_mesh* mio_mesh_domain(const mio_mesh* boundary, const mio_mesh_domain_opts* opts,
                          mio_mmg_report* report, int64_t* num_subdomains, int64_t* num_holes) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (!boundary)
            throw std::invalid_argument("meshio++: mesh_domain: boundary is NULL");
        mio_mesh_domain_opts defaults;
        mio_mesh_domain_opts_init(&defaults);
        const mio_mesh_domain_opts& r_in = opts ? *opts : defaults;
        meshioplusplus::MeshDomainOptions o;
        o.mParameters = capi_mmg_params(boundary, r_in.params, "mesh_domain");
        o.mHsiz = r_in.hsiz;
        if (r_in.size)
            o.mSize = r_in.size;
        if (r_in.holes && r_in.num_holes > 0)
            o.mHoles.assign(r_in.holes, r_in.holes + 2 * r_in.num_holes);
        meshioplusplus::MeshDomainResult r = meshioplusplus::mesh_domain(boundary->mMesh, o);
        capi_mmg_report(r.mReport, report);
        if (num_subdomains)
            *num_subdomains = r.mNumSubdomains;
        if (num_holes)
            *num_holes = r.mNumHoles;
        return new mio_mesh{std::move(r.mMesh)};
    });
}

void mio_move_opts_init(mio_move_opts* opts) {
    if (!opts)
        return;
    *opts = mio_move_opts{};
    mio_mmg_params_init(&opts->params);
    opts->lagrangian = 1;
}

mio_mesh* mio_move(const mio_mesh* mesh, const mio_move_opts* opts, mio_mmg_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (!mesh || !opts || !opts->displacement)
            throw std::invalid_argument("meshio++: move: mesh, opts or displacement is NULL");
        meshioplusplus::MoveOptions o;
        o.mParameters = capi_mmg_params(mesh, opts->params, "move");
        o.mDisplacement = opts->displacement;
        for (int64_t i = 0; opts->moving && i < opts->num_moving; ++i)
            if (opts->moving[i])
                o.mMoving.emplace_back(opts->moving[i]);
        o.mLagrangian = opts->lagrangian;
        meshioplusplus::AdaptResult r = meshioplusplus::move(mesh->mMesh, o);
        capi_mmg_report(r.mReport, report);
        return new mio_mesh{std::move(r.mMesh)};
    });
}

mio_mesh* mio_metric_from_hessian(const mio_mesh* mesh, const char* hessian, double error,
                                  double hmin, double hmax, const char* output) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (!mesh || !hessian)
            throw std::invalid_argument("meshio++: metric_from_hessian: mesh or hessian is NULL");
        meshioplusplus::MetricFromHessianOptions o;
        o.mHessian = hessian;
        o.mError = error;
        o.mHmin = hmin;
        o.mHmax = hmax;
        if (output)
            o.mOutput = output;
        return new mio_mesh{meshioplusplus::metric_from_hessian(mesh->mMesh, o)};
    });
}

// ---------------------------------------------------------------------------
// Mass properties (roadmap 9.4)
// ---------------------------------------------------------------------------

static_assert(sizeof(mio_mass_properties_opts) == 56,
              "mio_mass_properties_opts layout changed: update the size in meshioplusplus.h");
static_assert(offsetof(mio_mass_properties_opts, reserved) == 40,
              "mio_mass_properties_opts: the reserved tail moved");
static_assert(sizeof(mio_mass_entry) == 232,
              "mio_mass_entry layout changed: update the size in meshioplusplus.h");

void mio_mass_properties_opts_init(mio_mass_properties_opts* opts) {
    if (!opts)
        return;
    *opts = mio_mass_properties_opts{};
    opts->density = 1.0;
}

mio_mass_report* mio_mass_properties(const mio_mesh* mesh, const mio_mass_properties_opts* opts) {
    return capi_guarded_null<mio_mass_report>([&]() -> mio_mass_report* {
        capi_require(mesh, "meshio++: mass_properties: mesh is NULL");
        meshioplusplus::MassPropertiesOptions options;
        if (opts) {
            options.mDensity = opts->density;
            options.mThickness = opts->thickness;
            if (opts->density_array)
                options.mDensityArray = opts->density_array;
            if (opts->region)
                options.mRegion = opts->region;
            options.mAbout = opts->about == 1 ? meshioplusplus::MassAbout::Origin
                                              : meshioplusplus::MassAbout::Centroid;
            if (opts->about != 0 && opts->about != 1)
                throw std::invalid_argument("meshio++: mass_properties: about must be 0 or 1");
        }
        return new mio_mass_report{meshioplusplus::mass_properties(mesh->mMesh, options)};
    });
}

int64_t mio_mass_report_kind(const mio_mass_report* report, char* buf, int64_t buflen) {
    return capi_guarded_count([&]() -> int64_t {
        capi_require(report, "meshio++: report is NULL");
        return copy_string(report->mReport.mKind, buf, buflen);
    });
}

int64_t mio_mass_report_count(const mio_mass_report* report) {
    return capi_guarded_count([&]() -> int64_t {
        capi_require(report, "meshio++: report is NULL");
        return static_cast<int64_t>(1 + report->mReport.mRegions.size());
    });
}

}  // extern "C"

namespace {
static const meshioplusplus::MassProperties& capi_mass_entry(const mio_mass_report* pReport,
                                                             int64_t Index) {
    capi_require(pReport, "meshio++: report is NULL");
    if (Index < 0 || static_cast<std::size_t>(Index) > pReport->mReport.mRegions.size())
        throw meshioplusplus::ReadError("meshio++: mass entry index out of range");
    return Index == 0 ? pReport->mReport.mTotal
                      : pReport->mReport.mRegions[static_cast<std::size_t>(Index - 1)];
}
}  // namespace

extern "C" {

mio_status mio_mass_report_entry(const mio_mass_report* report, int64_t index,
                                 mio_mass_entry* out) {
    return guarded([&]() -> mio_status {
        capi_require_arg(out, "mass entry: out");
        const meshioplusplus::MassProperties& e = capi_mass_entry(report, index);
        *out = mio_mass_entry{};
        out->num_cells = e.mNumCells;
        out->measure = e.mMeasure;
        out->mass = e.mMass;
        std::copy(e.mCentre.begin(), e.mCentre.end(), out->centre);
        std::copy(e.mInertia.begin(), e.mInertia.end(), out->inertia);
        std::copy(e.mPrincipalMoments.begin(), e.mPrincipalMoments.end(), out->principal_moments);
        std::copy(e.mPrincipalAxes.begin(), e.mPrincipalAxes.end(), out->principal_axes);
        std::copy(e.mGyrationRadii.begin(), e.mGyrationRadii.end(), out->gyration_radii);
        return MIO_OK;
    });
}

int64_t mio_mass_report_entry_name(const mio_mass_report* report, int64_t index, char* buf,
                                   int64_t buflen) {
    return capi_guarded_count([&]() -> int64_t {
        return copy_string(capi_mass_entry(report, index).mName, buf, buflen);
    });
}

int64_t mio_mass_report_warnings(const mio_mass_report* report, char* buf, int64_t buflen) {
    return capi_guarded_count([&]() -> int64_t {
        capi_require(report, "meshio++: report is NULL");
        std::string joined;
        for (const std::string& w : report->mReport.mWarnings)
            joined += (joined.empty() ? "" : "\n") + w;
        return copy_string(joined, buf, buflen);
    });
}

void mio_mass_report_free(mio_mass_report* report) {
    delete report;
}

// ---------------------------------------------------------------------------
// Ray casting and point location (roadmap 9.3)
// ---------------------------------------------------------------------------

static_assert(sizeof(mio_cast_rays_opts) == 64,
              "mio_cast_rays_opts layout changed: update the size in meshioplusplus.h");
static_assert(offsetof(mio_cast_rays_opts, reserved) == 24,
              "mio_cast_rays_opts: the reserved tail moved");
static_assert(sizeof(mio_locate_points_opts) == 64,
              "mio_locate_points_opts layout changed: update the size in meshioplusplus.h");
static_assert(offsetof(mio_locate_points_opts, reserved) == 8,
              "mio_locate_points_opts: the reserved tail moved");

void mio_cast_rays_opts_init(mio_cast_rays_opts* opts) {
    if (opts)
        *opts = mio_cast_rays_opts{};
}

void mio_locate_points_opts_init(mio_locate_points_opts* opts) {
    if (!opts)
        return;
    *opts = mio_locate_points_opts{};
    opts->tolerance = 1e-12;
}

}  // extern "C"

namespace {

// A nearest-hit CastRaysResult into the optional flat outputs of mio_cast_rays.
void capi_cast_rays_out(const meshioplusplus::CastRaysResult& rR, int32_t* hit, double* distance,
                        double* point, double* normal, int64_t* cell, int64_t* num_hits) {
    const std::size_t n = rR.mHit.size();
    for (std::size_t i = 0; i < n; ++i) {
        if (hit)
            hit[i] = rR.mHit[i];
        if (distance)
            distance[i] = rR.mDistance[i];
        if (cell)
            cell[i] = rR.mCell[i];
    }
    if (point)
        std::copy(rR.mPoint.begin(), rR.mPoint.end(), point);
    if (normal)
        std::copy(rR.mNormal.begin(), rR.mNormal.end(), normal);
    if (num_hits)
        *num_hits = rR.mNumHits;
}

}  // namespace

extern "C" {

mio_status mio_cast_rays(const mio_mesh* mesh, const double* origins, int64_t num_rays,
                         const double* directions, int64_t num_directions,
                         const mio_cast_rays_opts* opts, int32_t* hit, double* distance,
                         double* point, double* normal, int64_t* cell, int64_t* num_hits) {
    return guarded([&]() -> mio_status {
        if (!mesh || num_rays < 0 || (num_rays > 0 && !origins) || !directions)
            return fail(MIO_ERR_INVALID_ARG,
                        "meshio++: cast_rays: mesh/origins/directions is NULL "
                        "or num_rays is negative");
        if (num_directions != 1 && num_directions != num_rays)
            return fail(MIO_ERR_INVALID_ARG,
                        "meshio++: cast_rays: num_directions must be 1 or num_rays");
        meshioplusplus::CastRaysOptions options;
        if (opts) {
            options.mMaxDistance = opts->max_distance;
            if (opts->region)
                options.mRegion = opts->region;
        }
        const std::vector<double> o(origins, origins + 3 * static_cast<std::size_t>(num_rays));
        const std::vector<double> d(directions,
                                    directions + 3 * static_cast<std::size_t>(num_directions));
        const meshioplusplus::CastRaysResult r =
            meshioplusplus::cast_rays(mesh->mMesh, o, d, options);
        capi_cast_rays_out(r, hit, distance, point, normal, cell, num_hits);
        return MIO_OK;
    });
}

struct mio_surface_query {
    meshioplusplus::SurfaceQuery mQuery;
};

mio_surface_query* mio_surface_query_create(const mio_mesh* mesh, const char* region) {
    return capi_guarded_null<mio_surface_query>([&]() -> mio_surface_query* {
        capi_require(mesh, "meshio++: mesh is NULL");
        return new mio_surface_query{
            meshioplusplus::SurfaceQuery(mesh->mMesh, region ? region : "")};
    });
}

void mio_surface_query_free(mio_surface_query* query) {
    delete query;
}

int64_t mio_surface_query_num_triangles(const mio_surface_query* query) {
    return capi_guarded_count([&]() -> int64_t {
        capi_require(query, "meshio++: query is NULL");
        return static_cast<int64_t>(query->mQuery.NumTriangles());
    });
}

mio_status mio_surface_query_cast_rays(const mio_surface_query* query, const double* origins,
                                       int64_t num_rays, const double* directions,
                                       int64_t num_directions, double max_distance, int32_t* hit,
                                       double* distance, double* point, double* normal,
                                       int64_t* cell, int64_t* num_hits) {
    return guarded([&]() -> mio_status {
        if (!query || num_rays < 0 || (num_rays > 0 && !origins) || !directions)
            return fail(MIO_ERR_INVALID_ARG,
                        "meshio++: surface_query_cast_rays: query/origins/directions is NULL "
                        "or num_rays is negative");
        if (num_directions != 1 && num_directions != num_rays)
            return fail(MIO_ERR_INVALID_ARG,
                        "meshio++: surface_query_cast_rays: num_directions must be 1 or num_rays");
        meshioplusplus::CastRaysOptions options;
        options.mMaxDistance = max_distance;
        const std::vector<double> o(origins, origins + 3 * static_cast<std::size_t>(num_rays));
        const std::vector<double> d(directions,
                                    directions + 3 * static_cast<std::size_t>(num_directions));
        capi_cast_rays_out(query->mQuery.CastRays(o, d, options), hit, distance, point, normal,
                           cell, num_hits);
        return MIO_OK;
    });
}

mio_status mio_surface_query_closest_points(const mio_surface_query* query, const double* points,
                                            int64_t num_points, double* point, double* distance,
                                            int64_t* cell) {
    return guarded([&]() -> mio_status {
        if (!query || num_points < 0 || (num_points > 0 && !points))
            return fail(MIO_ERR_INVALID_ARG,
                        "meshio++: surface_query_closest_points: query/points is NULL or "
                        "num_points is negative");
        const std::vector<double> p(points, points + 3 * static_cast<std::size_t>(num_points));
        const meshioplusplus::SurfaceClosestResult r = query->mQuery.ClosestPoints(p);
        if (point)
            std::copy(r.mPoint.begin(), r.mPoint.end(), point);
        if (distance)
            std::copy(r.mDistance.begin(), r.mDistance.end(), distance);
        if (cell)
            std::copy(r.mCell.begin(), r.mCell.end(), cell);
        return MIO_OK;
    });
}

struct mio_cast_rays_result {
    meshioplusplus::CastRaysResult mResult;
};

mio_cast_rays_result* mio_cast_rays_all(const mio_mesh* mesh, const double* origins,
                                        int64_t num_rays, const double* directions,
                                        int64_t num_directions, const mio_cast_rays_opts* opts) {
    return guarded_ptr<mio_cast_rays_result*>(nullptr, [&]() -> mio_cast_rays_result* {
        if (!mesh || num_rays < 0 || (num_rays > 0 && !origins) || !directions)
            throw std::invalid_argument(
                "meshio++: cast_rays: mesh/origins/directions is NULL or num_rays is negative");
        if (num_directions != 1 && num_directions != num_rays)
            throw std::invalid_argument(
                "meshio++: cast_rays: num_directions must be 1 or num_rays");
        meshioplusplus::CastRaysOptions options;
        if (opts) {
            options.mMaxDistance = opts->max_distance;
            if (opts->region)
                options.mRegion = opts->region;
        }
        options.mAllHits = true;
        const std::vector<double> o(origins, origins + 3 * static_cast<std::size_t>(num_rays));
        const std::vector<double> d(directions,
                                    directions + 3 * static_cast<std::size_t>(num_directions));
        return new mio_cast_rays_result{meshioplusplus::cast_rays(mesh->mMesh, o, d, options)};
    });
}

int64_t mio_cast_rays_result_num_rays(const mio_cast_rays_result* res) {
    return res ? static_cast<int64_t>(res->mResult.mHit.size()) : 0;
}

int64_t mio_cast_rays_result_num_hits(const mio_cast_rays_result* res) {
    return res ? res->mResult.mNumHits : 0;
}

const int64_t* mio_cast_rays_result_ray_offset(const mio_cast_rays_result* res) {
    return res ? res->mResult.mRayOffset.data() : nullptr;
}

const double* mio_cast_rays_result_distance(const mio_cast_rays_result* res) {
    return res ? res->mResult.mDistance.data() : nullptr;
}

const double* mio_cast_rays_result_point(const mio_cast_rays_result* res) {
    return res ? res->mResult.mPoint.data() : nullptr;
}

const double* mio_cast_rays_result_normal(const mio_cast_rays_result* res) {
    return res ? res->mResult.mNormal.data() : nullptr;
}

const int64_t* mio_cast_rays_result_cell(const mio_cast_rays_result* res) {
    return res ? res->mResult.mCell.data() : nullptr;
}

void mio_cast_rays_result_free(mio_cast_rays_result* res) {
    delete res;
}

mio_status mio_locate_points(const mio_mesh* mesh, const double* points, int64_t num_points,
                             const mio_locate_points_opts* opts, int64_t* cell, int64_t* nodes,
                             double* barycentric, int64_t* num_located) {
    return guarded([&]() -> mio_status {
        if (!mesh || num_points < 0 || (num_points > 0 && !points))
            return fail(MIO_ERR_INVALID_ARG,
                        "meshio++: locate_points: mesh/points is NULL or num_points is negative");
        meshioplusplus::LocatePointsOptions options;
        if (opts)
            options.mTolerance = opts->tolerance;
        const std::vector<double> p(points, points + 3 * static_cast<std::size_t>(num_points));
        const meshioplusplus::LocatePointsResult r =
            meshioplusplus::locate_points(mesh->mMesh, p, options);
        if (cell)
            std::copy(r.mCell.begin(), r.mCell.end(), cell);
        if (nodes)
            std::copy(r.mNodes.begin(), r.mNodes.end(), nodes);
        if (barycentric)
            std::copy(r.mBarycentric.begin(), r.mBarycentric.end(), barycentric);
        if (num_located)
            *num_located = r.mNumLocated;
        return MIO_OK;
    });
}

// ---------------------------------------------------------------------------
// Point-cloud conditioning (roadmap 9.9)
// ---------------------------------------------------------------------------

static_assert(sizeof(mio_filter_points_opts) == 80,
              "mio_filter_points_opts layout changed: update the size in meshioplusplus.h");
static_assert(offsetof(mio_filter_points_opts, reserved) == 56,
              "mio_filter_points_opts: the reserved tail moved");

}  // extern "C"

namespace {
static std::string& capi_filter_points_warnings() {
    thread_local std::string warnings;
    return warnings;
}
}  // namespace

extern "C" {

void mio_filter_points_opts_init(mio_filter_points_opts* opts) {
    if (!opts)
        return;
    *opts = mio_filter_points_opts{};
    opts->std_ratio = 1.0;
    opts->min_neighbors = 4;
}

mio_mesh* mio_filter_points(const mio_mesh* mesh, const mio_filter_points_opts* opts,
                            int64_t* point_map, int64_t* num_removed) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        mio_filter_points_opts o;
        mio_filter_points_opts_init(&o);
        if (opts)
            o = *opts;
        meshioplusplus::PointFilterOptions options;
        options.mStatisticalK = o.statistical_k;
        options.mStdRatio = o.std_ratio;
        options.mRadius = o.radius;
        options.mMinNeighbors = o.min_neighbors;
        options.mVoxelSize = o.voxel_size;
        options.mMinDistance = o.min_distance;
        options.mVoxelMode = static_cast<meshioplusplus::VoxelMode>(o.voxel_mode);
        meshioplusplus::PointFilterResult r = meshioplusplus::filter_points(mesh->mMesh, options);
        if (point_map)
            std::copy(r.mPointMap.begin(), r.mPointMap.end(), point_map);
        if (num_removed) {
            num_removed[0] = r.mNumRemovedStatistical;
            num_removed[1] = r.mNumRemovedRadius;
            num_removed[2] = r.mNumRemovedVoxel;
            num_removed[3] = r.mNumRemovedPoisson;
        }
        std::string& w = capi_filter_points_warnings();
        w.clear();
        for (const std::string& s : r.mWarnings)
            w += (w.empty() ? "" : "\n") + s;
        return new mio_mesh{std::move(r.mMesh)};
    });
}

int64_t mio_filter_points_warnings(char* buf, int64_t buflen) {
    return capi_guarded_count([&]() {
        if (buflen < 0)
            throw std::invalid_argument("meshio++: negative warnings buffer length");
        return copy_string(capi_filter_points_warnings(), buf, buflen);
    });
}

static_assert(sizeof(mio_subsample_points_opts) == 120,
              "mio_subsample_points_opts layout changed: update the size in meshioplusplus.h");
static_assert(offsetof(mio_subsample_points_opts, reserved) == 96,
              "mio_subsample_points_opts: the reserved tail moved");

}  // extern "C"

namespace {
static std::string& capi_subsample_points_warnings() {
    thread_local std::string warnings;
    return warnings;
}
}  // namespace

extern "C" {

void mio_subsample_points_opts_init(mio_subsample_points_opts* opts) {
    if (!opts)
        return;
    *opts = mio_subsample_points_opts{};
    opts->max_cells = 16000000;
}

mio_mesh* mio_subsample_points(const mio_mesh* mesh, const mio_subsample_points_opts* opts,
                               int64_t* point_map) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        capi_require(opts, "meshio++: opts is NULL");
        meshioplusplus::SubsamplePointsOptions options;
        options.mCount = opts->count;
        options.mMethod = static_cast<meshioplusplus::SubsampleMethod>(opts->method);
        options.mSeed = opts->seed;
        options.mStart = opts->start;
        options.mHasBounds = opts->has_bounds != 0;
        for (std::size_t k = 0; k < 6; ++k)
            options.mBounds[k] = opts->bounds[k];
        options.mMaxCells = opts->max_cells > 0 ? opts->max_cells : 16000000;
        options.mRecordIds = opts->record_ids != 0;
        meshioplusplus::SubsamplePointsResult r =
            meshioplusplus::subsample_points(mesh->mMesh, options);
        if (point_map)
            std::copy(r.mPointMap.begin(), r.mPointMap.end(), point_map);
        std::string& w = capi_subsample_points_warnings();
        w.clear();
        for (const std::string& s : r.mWarnings)
            w += (w.empty() ? "" : "\n") + s;
        return new mio_mesh{std::move(r.mMesh)};
    });
}

int64_t mio_subsample_points_warnings(char* buf, int64_t buflen) {
    return capi_guarded_count([&]() {
        if (buflen < 0)
            throw std::invalid_argument("meshio++: negative warnings buffer length");
        return copy_string(capi_subsample_points_warnings(), buf, buflen);
    });
}

// ---------------------------------------------------------------------------
// Roadmap 9.1, 9.2 and 9.10: subdivision, units, CRS and surface booleans
// ---------------------------------------------------------------------------

static_assert(sizeof(mio_subdivide_surface_opts) == 64,
              "mio_subdivide_surface_opts layout changed: update the size in meshioplusplus.h");
static_assert(offsetof(mio_subdivide_surface_opts, reserved) == 32,
              "mio_subdivide_surface_opts: the reserved tail moved");

}  // extern "C"

namespace {
static std::string& capi_subdivide_surface_warnings() {
    thread_local std::string warnings;
    return warnings;
}
static std::string& capi_convert_units_warnings() {
    thread_local std::string warnings;
    return warnings;
}
}  // namespace

extern "C" {

void mio_subdivide_surface_opts_init(mio_subdivide_surface_opts* opts) {
    if (!opts)
        return;
    *opts = mio_subdivide_surface_opts{};
    const meshioplusplus::SubdivideSurfaceOptions d;
    opts->scheme = static_cast<int32_t>(d.mScheme);
    opts->levels = d.mLevels;
    opts->crease_angle = d.mCreaseAngle;
    opts->preserve_boundary = d.mPreserveBoundary ? 1 : 0;
    opts->interpolate_point_data = d.mInterpolatePointData ? 1 : 0;
    opts->record_parent_ids = d.mRecordParentIds ? 1 : 0;
}

mio_mesh* mio_subdivide_surface(const mio_mesh* mesh, const mio_subdivide_surface_opts* opts,
                                int64_t* num_crease_edges, int64_t* num_boundary_edges) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        meshioplusplus::SubdivideSurfaceOptions options;
        if (opts) {
            options.mScheme = capi_checked_enum<meshioplusplus::SubdivisionScheme>(
                opts->scheme, MIO_SUBDIVIDE_CATMULL_CLARK, "subdivide_surface", "scheme");
            options.mLevels = opts->levels;
            options.mCreaseAngle = opts->crease_angle;
            options.mPreserveBoundary = opts->preserve_boundary != 0;
            options.mInterpolatePointData = opts->interpolate_point_data != 0;
            options.mRecordParentIds = opts->record_parent_ids != 0;
        }
        meshioplusplus::SubdivideSurfaceResult r =
            meshioplusplus::subdivide_surface(mesh->mMesh, options);
        if (num_crease_edges)
            *num_crease_edges = r.mNumCreaseEdges;
        if (num_boundary_edges)
            *num_boundary_edges = r.mNumBoundaryEdges;
        capi_subdivide_surface_warnings() = capi_join_lines(r.mWarnings);
        return new mio_mesh{std::move(r.mMesh)};
    });
}

int64_t mio_subdivide_surface_warnings(char* buf, int64_t buflen) {
    return capi_guarded_count([&]() {
        if (buflen < 0)
            throw std::invalid_argument("meshio++: negative warnings buffer length");
        return copy_string(capi_subdivide_surface_warnings(), buf, buflen);
    });
}

mio_status mio_set_field_unit(mio_mesh* mesh, const char* array, const char* unit) {
    return guarded([&]() -> mio_status {
        capi_require_arg(mesh, "mesh");
        capi_require_arg(array, "array");
        capi_require_arg(unit, "unit");
        meshioplusplus::set_field_unit(mesh->mMesh, array,
                                       meshioplusplus::field_unit_from_name(unit));
        return MIO_OK;
    });
}

int mio_field_unit(const mio_mesh* mesh, const char* array, double* out8) {
    return guarded_ptr(-1, [&]() -> int {
        capi_require(mesh, "meshio++: mesh is NULL");
        capi_require(array, "meshio++: array is NULL");
        capi_require(out8, "meshio++: out8 is NULL");
        meshioplusplus::FieldUnit unit;
        if (!meshioplusplus::get_field_unit(mesh->mMesh, array, unit))
            return 0;
        out8[0] = unit.mScale;
        for (std::size_t k = 0; k < 7; ++k)
            out8[k + 1] = unit.mExponents[k];
        return 1;
    });
}

mio_mesh* mio_convert_units(const mio_mesh* mesh, const char* system, int strict,
                            int64_t* num_arrays_converted) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        meshioplusplus::ConvertUnitsOptions options;
        if (system && *system)
            options.mSystem = system;
        options.mStrict = strict != 0;
        meshioplusplus::ConvertUnitsResult r = meshioplusplus::convert_units(mesh->mMesh, options);
        if (num_arrays_converted)
            *num_arrays_converted = r.mNumArraysConverted;
        capi_convert_units_warnings() = capi_join_lines(r.mWarnings);
        return new mio_mesh{std::move(r.mMesh)};
    });
}

int64_t mio_convert_units_warnings(char* buf, int64_t buflen) {
    return capi_guarded_count([&]() {
        if (buflen < 0)
            throw std::invalid_argument("meshio++: negative warnings buffer length");
        return copy_string(capi_convert_units_warnings(), buf, buflen);
    });
}

int64_t mio_mesh_crs(const mio_mesh* mesh, char* buf, int64_t buflen) {
    return capi_guarded_count([&]() -> int64_t {
        capi_require(mesh, "meshio++: mesh is NULL");
        if (buflen < 0)
            throw std::invalid_argument("meshio++: negative buffer length");
        return copy_string(meshioplusplus::detail::mesh_crs(mesh->mMesh), buf, buflen);
    });
}

mio_status mio_set_mesh_crs(mio_mesh* mesh, const char* crs) {
    return guarded([&]() -> mio_status {
        capi_require_arg(mesh, "mesh");
        if (!crs || !*crs) {
            if (mesh->mMesh.HasFieldData(meshioplusplus::detail::kCrsName)) {
                mesh->BeforeReplace();
                mesh->mMesh =
                    meshioplusplus::data_drop(mesh->mMesh, meshioplusplus::DataLocation::Field,
                                              {meshioplusplus::detail::kCrsName});
            }
            return MIO_OK;
        }
        meshioplusplus::detail::set_mesh_crs(mesh->mMesh, crs);
        return MIO_OK;
    });
}

mio_mesh* mio_convert_coordinates_crs(const mio_mesh* mesh, const char* target_crs) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        capi_require(target_crs, "meshio++: target_crs is NULL");
        meshioplusplus::CoordinateOptions options;
        options.mSystem = meshioplusplus::CoordinateSystem::Crs;
        options.mTargetCrs = target_crs;
        meshioplusplus::CoordinateResult r =
            meshioplusplus::convert_coordinates(mesh->mMesh, options);
        return new mio_mesh{std::move(r.mMesh)};
    });
}

int mio_has_crs_provider(void) {
    return meshioplusplus::crs_provider() ? 1 : 0;
}

mio_mesh* mio_mesh_boolean(const mio_mesh* a, const mio_mesh* b, int op, const char* backend,
                           int64_t* num_triangles) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(a, "meshio++: mesh a is NULL");
        capi_require(b, "meshio++: mesh b is NULL");
        meshioplusplus::MeshBooleanOptions options;
        options.mOp = capi_checked_enum<meshioplusplus::BooleanOp>(op, MIO_BOOLEAN_INTERSECTION,
                                                                   "mesh_boolean", "op");
        if (backend)
            options.mBackend = backend;
        meshioplusplus::MeshBooleanResult r =
            meshioplusplus::mesh_boolean(a->mMesh, b->mMesh, options);
        if (num_triangles)
            *num_triangles = r.mNumTriangles;
        return new mio_mesh{std::move(r.mMesh)};
    });
}

int mio_has_boolean_provider(void) {
    return meshioplusplus::has_boolean_provider() ? 1 : 0;
}

// ---------------------------------------------------------------------------
// Roadmap 9.11-9.15 & 15.2.2-15.6 C API implementations
// ---------------------------------------------------------------------------

struct mio_streamlines_report {
    int64_t mNumLines = 0;
    int64_t mNumSeedsOutside = 0;
    int32_t mDim = 0;
    std::vector<int64_t> mSeedIds;
    std::vector<int32_t> mEndBackward;
    std::vector<int32_t> mEndForward;
};

static_assert(sizeof(mio_mesh_operator_opts) == 32, "mio_mesh_operator_opts size changed");
static_assert(sizeof(mio_intrinsic_delaunay_opts) == 32,
              "mio_intrinsic_delaunay_opts size changed");
static_assert(sizeof(mio_intrinsic_delaunay_report) == 112,
              "mio_intrinsic_delaunay_report size changed");
static_assert(sizeof(mio_smooth_field_opts) == 64, "mio_smooth_field_opts size changed");
static_assert(sizeof(mio_smooth_field_report) == 48, "mio_smooth_field_report size changed");
static_assert(sizeof(mio_streamlines_opts) == 112, "mio_streamlines_opts size changed");
static_assert(sizeof(mio_transfer_operator_opts) == 48, "mio_transfer_operator_opts size changed");
static_assert(sizeof(mio_spectral_descriptors_opts) == 96,
              "mio_spectral_descriptors_opts size changed");
static_assert(sizeof(mio_denoise_surface_opts) == 88, "mio_denoise_surface_opts size changed");
static_assert(sizeof(mio_skeleton_opts) == 80, "mio_skeleton_opts size changed");
static_assert(sizeof(mio_shortest_path_opts) == 112, "mio_shortest_path_opts size changed");
static_assert(sizeof(mio_deform_ffd_opts) == 144, "mio_deform_ffd_opts size changed");
static_assert(sizeof(mio_deform_rbf_opts) == 88, "mio_deform_rbf_opts size changed");
static_assert(sizeof(mio_deform_arap_opts) == 112, "mio_deform_arap_opts size changed");
static_assert(sizeof(mio_deform_arap_report) == 104, "mio_deform_arap_report size changed");
static_assert(sizeof(mio_deform_cage_opts) == 32, "mio_deform_cage_opts size changed");
static_assert(sizeof(mio_deform_cage_report) == 64, "mio_deform_cage_report size changed");
static_assert(sizeof(mio_critical_points_opts) == 72, "mio_critical_points_opts size changed");

void mio_sparse_operator_free(mio_sparse_operator* op) {
    delete op;
}
int64_t mio_sparse_operator_rows(const mio_sparse_operator* op) {
    return op ? op->mRes.mRows : 0;
}
int64_t mio_sparse_operator_cols(const mio_sparse_operator* op) {
    return op ? op->mRes.mCols : 0;
}
int64_t mio_sparse_operator_nnz(const mio_sparse_operator* op) {
    return op ? static_cast<int64_t>(op->mRes.mValues.size()) : 0;
}
int64_t mio_sparse_operator_num_degenerate(const mio_sparse_operator* op) {
    return op ? op->mRes.mNumDegenerate : 0;
}
const int64_t* mio_sparse_operator_indptr(const mio_sparse_operator* op, int64_t* count) {
    if (!op) {
        if (count)
            *count = 0;
        return nullptr;
    }
    if (count)
        *count = static_cast<int64_t>(op->mRes.mIndptr.size());
    return op->mRes.mIndptr.data();
}
const int64_t* mio_sparse_operator_indices(const mio_sparse_operator* op, int64_t* count) {
    if (!op) {
        if (count)
            *count = 0;
        return nullptr;
    }
    if (count)
        *count = static_cast<int64_t>(op->mRes.mIndices.size());
    return op->mRes.mIndices.data();
}
const double* mio_sparse_operator_values(const mio_sparse_operator* op, int64_t* count) {
    if (!op) {
        if (count)
            *count = 0;
        return nullptr;
    }
    if (count)
        *count = static_cast<int64_t>(op->mRes.mValues.size());
    return op->mRes.mValues.data();
}

mio_sparse_operator* mio_mesh_operator(const mio_mesh* mesh, int32_t kind) {
    return guarded_ptr(static_cast<mio_sparse_operator*>(nullptr), [&]() -> mio_sparse_operator* {
        capi_require(mesh, "meshio++: mesh is NULL");
        meshioplusplus::MeshOperatorOptions o;
        o.mKind = static_cast<meshioplusplus::MeshOperatorKind>(kind);
        return new mio_sparse_operator{meshioplusplus::mesh_operator(mesh->mMesh, o)};
    });
}

void mio_mesh_operator_opts_init(mio_mesh_operator_opts* opts) {
    if (opts)
        *opts = mio_mesh_operator_opts{};
}

mio_sparse_operator* mio_mesh_operator_ex(const mio_mesh* mesh,
                                          const mio_mesh_operator_opts* opts) {
    return capi_guarded_null<mio_sparse_operator>([&]() -> mio_sparse_operator* {
        capi_require(mesh, "meshio++: mesh is NULL");
        meshioplusplus::MeshOperatorOptions o;
        if (opts) {
            o.mKind = static_cast<meshioplusplus::MeshOperatorKind>(opts->kind);
            o.mIntrinsicDelaunay = opts->intrinsic_delaunay != 0;
        }
        return new mio_sparse_operator{meshioplusplus::mesh_operator(mesh->mMesh, o)};
    });
}

void mio_intrinsic_delaunay_opts_init(mio_intrinsic_delaunay_opts* opts) {
    if (opts)
        *opts = mio_intrinsic_delaunay_opts{};
}

mio_status mio_intrinsic_delaunay(const mio_mesh* mesh, const mio_intrinsic_delaunay_opts* opts,
                                  mio_sparse_operator** laplacian, mio_sparse_operator** mass,
                                  mio_intrinsic_delaunay_report* report) {
    if (laplacian)
        *laplacian = nullptr;
    if (mass)
        *mass = nullptr;
    return guarded([&]() -> mio_status {
        capi_require_arg(mesh, "mesh");
        meshioplusplus::IntrinsicDelaunayOptions o;
        if (opts)
            o.mMaxFlips = opts->max_flips;
        meshioplusplus::IntrinsicDelaunayResult r =
            meshioplusplus::intrinsic_delaunay(mesh->mMesh, o);
        if (report) {
            *report = mio_intrinsic_delaunay_report{};
            report->num_flips = r.mNumFlips;
            report->num_interior_edges = r.mNumInteriorEdges;
            report->num_boundary_edges = r.mNumBoundaryEdges;
            report->num_fixed_edges = r.mNumFixedEdges;
            report->num_negative_before = r.mNumNegativeBefore;
            report->num_negative_after = r.mNumNegativeAfter;
            report->num_degenerate = r.mNumDegenerate;
            report->min_cotan_weight_before = r.mMinCotanWeightBefore;
            report->min_cotan_weight_after = r.mMinCotanWeightAfter;
            report->converged = r.mConverged ? 1 : 0;
        }
        // Both handles exist before either is handed out.
        std::unique_ptr<mio_sparse_operator> k, m;
        if (laplacian)
            k = std::make_unique<mio_sparse_operator>(mio_sparse_operator{std::move(r.mLaplacian)});
        if (mass)
            m = std::make_unique<mio_sparse_operator>(mio_sparse_operator{std::move(r.mMass)});
        if (laplacian)
            *laplacian = k.release();
        if (mass)
            *mass = m.release();
        return MIO_OK;
    });
}

void mio_smooth_field_opts_init(mio_smooth_field_opts* opts) {
    if (!opts)
        return;
    *opts = mio_smooth_field_opts{};
    opts->tolerance = 1e-12;
}

mio_mesh* mio_smooth_field(const mio_mesh* mesh, const mio_smooth_field_opts* opts,
                           mio_smooth_field_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        capi_require(opts, "meshio++: smooth_field: opts is NULL");
        capi_require(opts->array, "meshio++: smooth_field: array is required");
        meshioplusplus::SmoothFieldOptions o;
        o.mArray = opts->array;
        if (opts->output)
            o.mOutput = opts->output;
        o.mLength = opts->length;
        o.mTolerance = opts->tolerance > 0.0 ? opts->tolerance : 1e-12;
        o.mMaxIterations = opts->max_iterations;
        auto r = meshioplusplus::smooth_field(mesh->mMesh, o);
        if (report) {
            *report = mio_smooth_field_report{};
            report->num_degenerate = r.mNumDegenerate;
            report->iterations = r.mIterations;
            report->converged = r.mConverged ? 1 : 0;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

void mio_streamlines_opts_init(mio_streamlines_opts* opts) {
    if (!opts)
        return;
    *opts = mio_streamlines_opts{};
    opts->seeds = 40;
    opts->max_length = 0.5;
    opts->tolerance = 1e-6;
}

mio_mesh* mio_streamlines(const mio_mesh* mesh, const mio_streamlines_opts* opts,
                          mio_streamlines_report** report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        capi_require(opts, "meshio++: streamlines: opts is NULL");
        capi_require(opts->array, "meshio++: streamlines: array is required");
        meshioplusplus::StreamlinesOptions o;
        o.mArray = opts->array;
        o.mSeeds = opts->seeds;
        if (opts->seed_points && opts->num_seed_points > 0) {
            o.mSeedPoints.assign(opts->seed_points, opts->seed_points + opts->num_seed_points * 3);
        }
        o.mDirection = static_cast<meshioplusplus::StreamlineDirection>(opts->direction);
        o.mIntegrator = static_cast<meshioplusplus::StreamlineIntegrator>(opts->integrator);
        o.mStep = opts->step;
        o.mMaxLength = opts->max_length;
        o.mMaxSteps = opts->max_steps;
        o.mTerminalSpeed = opts->terminal_speed;
        o.mTolerance = opts->tolerance > 0.0 ? opts->tolerance : 1e-6;
        auto r = meshioplusplus::streamlines(mesh->mMesh, o);
        if (report) {
            auto* rep = new mio_streamlines_report{};
            rep->mNumLines = r.mNumLines;
            rep->mNumSeedsOutside = r.mNumSeedsOutside;
            rep->mDim = r.mDim;
            rep->mSeedIds = std::move(r.mSeedIds);
            rep->mEndBackward = std::move(r.mEndBackward);
            rep->mEndForward = std::move(r.mEndForward);
            *report = rep;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

void mio_streamlines_report_free(mio_streamlines_report* report) {
    delete report;
}
int64_t mio_streamlines_report_num_lines(const mio_streamlines_report* report) {
    return report ? report->mNumLines : 0;
}
int64_t mio_streamlines_report_num_seeds_outside(const mio_streamlines_report* report) {
    return report ? report->mNumSeedsOutside : 0;
}
int32_t mio_streamlines_report_dim(const mio_streamlines_report* report) {
    return report ? report->mDim : 0;
}
const int64_t* mio_streamlines_report_seed_ids(const mio_streamlines_report* report,
                                               int64_t* count) {
    if (!report) {
        if (count)
            *count = 0;
        return nullptr;
    }
    if (count)
        *count = static_cast<int64_t>(report->mSeedIds.size());
    return report->mSeedIds.data();
}
const int32_t* mio_streamlines_report_end_backward(const mio_streamlines_report* report,
                                                   int64_t* count) {
    if (!report) {
        if (count)
            *count = 0;
        return nullptr;
    }
    if (count)
        *count = static_cast<int64_t>(report->mEndBackward.size());
    return report->mEndBackward.data();
}
const int32_t* mio_streamlines_report_end_forward(const mio_streamlines_report* report,
                                                  int64_t* count) {
    if (!report) {
        if (count)
            *count = 0;
        return nullptr;
    }
    if (count)
        *count = static_cast<int64_t>(report->mEndForward.size());
    return report->mEndForward.data();
}

void mio_transfer_operator_opts_init(mio_transfer_operator_opts* opts) {
    if (!opts)
        return;
    *opts = mio_transfer_operator_opts{};
    opts->tolerance = 1e-12;
}

mio_sparse_operator* mio_transfer_operator(const mio_mesh* coarse, const mio_mesh* fine,
                                           const mio_transfer_operator_opts* opts) {
    return guarded_ptr(static_cast<mio_sparse_operator*>(nullptr), [&]() -> mio_sparse_operator* {
        capi_require(coarse, "meshio++: transfer_operator: coarse is NULL");
        capi_require(fine, "meshio++: transfer_operator: fine is NULL");
        mio_transfer_operator_opts o;
        mio_transfer_operator_opts_init(&o);
        if (opts)
            o = *opts;
        meshioplusplus::TransferOperatorOptions cpp;
        cpp.mMode = static_cast<meshioplusplus::TransferOperatorMode>(o.mode);
        cpp.mTranspose = o.transpose != 0;
        cpp.mTolerance = o.tolerance;
        cpp.mFallbackNearest = o.fallback_nearest != 0;
        return new mio_sparse_operator{
            meshioplusplus::transfer_operator(coarse->mMesh, fine->mMesh, cpp)};
    });
}

void mio_spectral_descriptors_opts_init(mio_spectral_descriptors_opts* opts) {
    if (!opts)
        return;
    *opts = mio_spectral_descriptors_opts{};
    opts->num_modes = 32;
    opts->num_scales = 16;
    opts->reuse_eigenmodes = 1;
    opts->tolerance = 1e-8;
}

mio_mesh* mio_spectral_descriptors(const mio_mesh* mesh, const mio_spectral_descriptors_opts* opts,
                                   int64_t* num_modes_used, int32_t* reused_eigenmodes) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        mio_spectral_descriptors_opts o;
        mio_spectral_descriptors_opts_init(&o);
        if (opts)
            o = *opts;
        meshioplusplus::SpectralDescriptorsOptions cpp;
        cpp.mKind = static_cast<meshioplusplus::SpectralDescriptorKind>(o.kind);
        cpp.mScaleInvariant = o.scale_invariant != 0;
        cpp.mNumModes = o.num_modes;
        cpp.mNumScales = o.num_scales;
        cpp.mReuseEigenmodes = o.reuse_eigenmodes != 0;
        cpp.mWksVariance = o.wks_variance;
        cpp.mTolerance = o.tolerance;
        cpp.mMaxIterations = o.max_iterations;
        cpp.mIntrinsicDelaunay = o.intrinsic_delaunay != 0;
        if (o.output)
            cpp.mOutput = o.output;
        auto r = meshioplusplus::spectral_descriptors(mesh->mMesh, cpp);
        if (num_modes_used)
            *num_modes_used = r.mNumModesUsed;
        if (reused_eigenmodes)
            *reused_eigenmodes = r.mReusedEigenmodes ? 1 : 0;
        return new mio_mesh{std::move(r.mMesh)};
    });
}

mio_mesh* mio_attach_fvm_quality(const mio_mesh* mesh) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        return new mio_mesh{meshioplusplus::attach_fvm_quality(mesh->mMesh)};
    });
}

void mio_denoise_surface_opts_init(mio_denoise_surface_opts* opts) {
    if (!opts)
        return;
    *opts = mio_denoise_surface_opts{};
    opts->fix_boundary = 1;
    opts->normal_iterations = 10;
    opts->vertex_iterations = 10;
    opts->sigma_normal = 0.35;
    opts->guard_foldover = 1;
}

mio_mesh* mio_denoise_surface(const mio_mesh* mesh, const mio_denoise_surface_opts* opts,
                              int64_t* num_nodes_moved, double* max_displacement) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        mio_denoise_surface_opts o;
        mio_denoise_surface_opts_init(&o);
        if (opts)
            o = *opts;
        meshioplusplus::DenoiseSurfaceOptions cpp;
        cpp.mMethod = static_cast<meshioplusplus::DenoiseMethod>(o.method);
        cpp.mFixBoundary = o.fix_boundary != 0;
        cpp.mNormalIterations = o.normal_iterations;
        cpp.mVertexIterations = o.vertex_iterations;
        cpp.mSigmaSpatial = o.sigma_spatial;
        cpp.mSigmaNormal = o.sigma_normal;
        cpp.mGuardFoldover = o.guard_foldover != 0;
        if (o.region)
            cpp.mRegion = o.region;
        auto r = meshioplusplus::denoise_surface(mesh->mMesh, cpp);
        if (num_nodes_moved)
            *num_nodes_moved = r.mNumNodesMoved;
        if (max_displacement)
            *max_displacement = r.mMaxDisplacement;
        return new mio_mesh{std::move(r.mMesh)};
    });
}

void mio_skeleton_opts_init(mio_skeleton_opts* opts) {
    if (!opts)
        return;
    *opts = mio_skeleton_opts{};
    opts->max_iterations = 10;
    opts->contraction_weight = 1.0;
    opts->attraction_weight = 1.0;
    opts->volume_tolerance = 1e-4;
    opts->recenter = 1;
}

mio_mesh* mio_extract_skeleton(const mio_mesh* mesh, const mio_skeleton_opts* opts,
                               int64_t* num_nodes, int64_t* num_segments) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        mio_skeleton_opts o;
        mio_skeleton_opts_init(&o);
        if (opts)
            o = *opts;
        meshioplusplus::SkeletonOptions cpp;
        cpp.mMaxIterations = o.max_iterations;
        cpp.mContractionWeight = o.contraction_weight;
        cpp.mAttractionWeight = o.attraction_weight;
        cpp.mVolumeTolerance = o.volume_tolerance;
        cpp.mMergeTolerance = o.merge_tolerance;
        cpp.mRecenter = o.recenter != 0;
        auto r = meshioplusplus::extract_skeleton(mesh->mMesh, cpp);
        if (num_nodes)
            *num_nodes = r.mNumNodes;
        if (num_segments)
            *num_segments = r.mNumSegments;
        return new mio_mesh{std::move(r.mMesh)};
    });
}

void mio_shortest_path_opts_init(mio_shortest_path_opts* opts) {
    if (!opts)
        return;
    *opts = mio_shortest_path_opts{};
    opts->source = -1;
    opts->target = -1;
    opts->time_factor = 1.0;
}

mio_mesh* mio_shortest_path(const mio_mesh* mesh, const mio_shortest_path_opts* opts,
                            double* total_length, int32_t* reached) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        capi_require(opts, "meshio++: shortest_path: opts is NULL");
        meshioplusplus::ShortestPathOptions cpp;
        cpp.mSource = opts->source;
        cpp.mTarget = opts->target;
        cpp.mHasSourcePoint = opts->has_source_point != 0;
        cpp.mHasTargetPoint = opts->has_target_point != 0;
        for (int k = 0; k < 3; ++k) {
            cpp.mSourcePoint[static_cast<std::size_t>(k)] = opts->source_point[k];
            cpp.mTargetPoint[static_cast<std::size_t>(k)] = opts->target_point[k];
        }
        cpp.mMethod = static_cast<meshioplusplus::ShortestPathMethod>(opts->method);
        cpp.mTimeFactor = opts->time_factor;
        auto r = meshioplusplus::shortest_path(mesh->mMesh, cpp);
        if (total_length)
            *total_length = r.mTotalLength;
        if (reached)
            *reached = r.mReached ? 1 : 0;
        return new mio_mesh{std::move(r.mMesh)};
    });
}

mio_mesh* mio_geodesic_voronoi(const mio_mesh* mesh, const int64_t* sources, int64_t num_sources,
                               const double* seed_points, int64_t num_seed_points,
                               int32_t attach_cell_labels, int64_t* num_unreached,
                               double* max_distance) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        meshioplusplus::GeodesicVoronoiOptions cpp;
        if (sources && num_sources > 0)
            cpp.mSources.assign(sources, sources + num_sources);
        if (seed_points && num_seed_points > 0)
            cpp.mSeedPoints.assign(seed_points, seed_points + num_seed_points * 3);
        cpp.mAttachCellLabels = attach_cell_labels != 0;
        auto r = meshioplusplus::geodesic_voronoi(mesh->mMesh, cpp);
        if (num_unreached)
            *num_unreached = r.mNumUnreached;
        if (max_distance)
            *max_distance = r.mMaxDistance;
        return new mio_mesh{std::move(r.mMesh)};
    });
}

void mio_deform_ffd_opts_init(mio_deform_ffd_opts* opts) {
    if (!opts)
        return;
    *opts = mio_deform_ffd_opts{};
    opts->grid_dims[0] = opts->grid_dims[1] = opts->grid_dims[2] = 2;
    opts->degrees[0] = opts->degrees[1] = opts->degrees[2] = -1;
}

mio_mesh* mio_deform_ffd(const mio_mesh* mesh, const mio_deform_ffd_opts* opts,
                         int64_t* num_inverted, double* max_displacement) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: deform_ffd: mesh is NULL");
        capi_require(opts, "meshio++: deform_ffd: opts is NULL");
        meshioplusplus::FfdOptions cpp;
        for (int k = 0; k < 3; ++k) {
            cpp.mGridDims[static_cast<std::size_t>(k)] = opts->grid_dims[k];
            cpp.mDegrees[static_cast<std::size_t>(k)] = opts->degrees[k];
            cpp.mBoxMin[static_cast<std::size_t>(k)] = opts->box_min[k];
            cpp.mBoxMax[static_cast<std::size_t>(k)] = opts->box_max[k];
        }
        cpp.mHasBounds = opts->has_bounds != 0;
        if (opts->displacements && opts->num_displacements > 0)
            cpp.mDisplacements.assign(opts->displacements,
                                      opts->displacements + opts->num_displacements);
        if (opts->region)
            cpp.mRegion = opts->region;
        auto r = meshioplusplus::deform_ffd(mesh->mMesh, cpp);
        if (num_inverted)
            *num_inverted = r.mNumInverted;
        if (max_displacement)
            *max_displacement = r.mMaxDisplacement;
        return new mio_mesh{std::move(r.mMesh)};
    });
}

void mio_deform_rbf_opts_init(mio_deform_rbf_opts* opts) {
    if (!opts)
        return;
    *opts = mio_deform_rbf_opts{};
    opts->polynomial = 1;
}

mio_mesh* mio_deform_rbf(const mio_mesh* mesh, const mio_deform_rbf_opts* opts,
                         int64_t* num_inverted, double* max_displacement) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: deform_rbf: mesh is NULL");
        capi_require(opts, "meshio++: deform_rbf: opts is NULL");
        meshioplusplus::RbfOptions cpp;
        if (opts->control_points && opts->num_control_points > 0)
            cpp.mControlPoints.assign(opts->control_points,
                                      opts->control_points + opts->num_control_points * 3);
        if (opts->displacements && opts->num_control_points > 0)
            cpp.mDisplacements.assign(opts->displacements,
                                      opts->displacements + opts->num_control_points * 3);
        cpp.mKernel = static_cast<meshioplusplus::RbfKernel>(opts->kernel);
        cpp.mPolynomial = opts->polynomial != 0;
        cpp.mRadius = opts->radius;
        cpp.mRegularization = opts->regularization;
        if (opts->region)
            cpp.mRegion = opts->region;
        auto r = meshioplusplus::deform_rbf(mesh->mMesh, cpp);
        if (num_inverted)
            *num_inverted = r.mNumInverted;
        if (max_displacement)
            *max_displacement = r.mMaxDisplacement;
        return new mio_mesh{std::move(r.mMesh)};
    });
}

void mio_deform_arap_opts_init(mio_deform_arap_opts* opts) {
    if (!opts)
        return;
    *opts = mio_deform_arap_opts{};
    const meshioplusplus::ArapOptions d;
    opts->max_iterations = d.mMaxIterations;
    opts->tolerance = d.mTolerance;
    opts->spokes_and_rims = d.mSpokesAndRims ? 1 : 0;
}

mio_mesh* mio_deform_arap(const mio_mesh* mesh, const mio_deform_arap_opts* opts,
                          mio_deform_arap_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: deform_arap: mesh is NULL");
        capi_require(opts, "meshio++: deform_arap: opts is NULL");
        for (const int64_t word : opts->reserved)
            if (word != 0 || opts->reserved_pad != 0)
                throw std::invalid_argument("meshio++: deform_arap: reserved must be zero");
        meshioplusplus::ArapOptions cpp;
        if (opts->fixed_region)
            cpp.mFixedRegion = opts->fixed_region;
        if (opts->fixed_points && opts->num_fixed > 0)
            cpp.mFixedPoints.assign(opts->fixed_points, opts->fixed_points + opts->num_fixed);
        if (opts->num_handles > 0) {
            capi_require(opts->handle_points, "meshio++: deform_arap: handle_points is NULL");
            capi_require(opts->handle_positions, "meshio++: deform_arap: handle_positions is NULL");
            cpp.mHandlePoints.assign(opts->handle_points, opts->handle_points + opts->num_handles);
            cpp.mHandlePositions.assign(opts->handle_positions,
                                        opts->handle_positions + 3 * opts->num_handles);
        }
        if (opts->handle_array)
            cpp.mHandleArray = opts->handle_array;
        cpp.mMaxIterations = opts->max_iterations;
        cpp.mTolerance = opts->tolerance;
        cpp.mSpokesAndRims = opts->spokes_and_rims != 0;
        meshioplusplus::ArapResult r = meshioplusplus::deform_arap(mesh->mMesh, cpp);
        if (report) {
            *report = mio_deform_arap_report{};
            report->num_nodes_moved = r.mNumNodesMoved;
            report->max_displacement = r.mMaxDisplacement;
            report->num_inverted = r.mNumInverted;
            report->num_handles = r.mNumHandles;
            report->num_fixed = r.mNumFixed;
            report->num_free = r.mNumFree;
            report->iterations = r.mIterations;
            report->converged = r.mConverged ? 1 : 0;
            report->energy = r.mEnergy;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

void mio_deform_cage_opts_init(mio_deform_cage_opts* opts) {
    if (opts)
        *opts = mio_deform_cage_opts{};
}

mio_mesh* mio_deform_cage(const mio_mesh* mesh, const mio_mesh* cage, const mio_mesh* cage_deformed,
                          const mio_deform_cage_opts* opts, mio_deform_cage_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: deform_cage: mesh is NULL");
        capi_require(cage, "meshio++: deform_cage: cage is NULL");
        capi_require(cage_deformed, "meshio++: deform_cage: cage_deformed is NULL");
        meshioplusplus::CageOptions cpp;
        if (opts) {
            for (const int64_t word : opts->reserved)
                if (word != 0 || opts->reserved_pad != 0)
                    throw std::invalid_argument("meshio++: deform_cage: reserved must be zero");
            if (opts->coordinates < 0 || opts->coordinates > 1)
                throw std::invalid_argument("meshio++: deform_cage: coordinates must be 0 or 1");
            cpp.mCoordinates = static_cast<meshioplusplus::CageCoordinates>(opts->coordinates);
        }
        meshioplusplus::CageResult r =
            meshioplusplus::deform_cage(mesh->mMesh, cage->mMesh, cage_deformed->mMesh, cpp);
        if (report) {
            *report = mio_deform_cage_report{};
            report->num_nodes_moved = r.mNumNodesMoved;
            report->max_displacement = r.mMaxDisplacement;
            report->num_inverted = r.mNumInverted;
            report->num_outside = r.mNumOutside;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

mio_mesh* mio_change_basis(const mio_mesh* mesh, int32_t target, int32_t transform_fields,
                           int64_t* num_converted) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        meshioplusplus::ChangeBasisOptions cpp;
        cpp.mTarget = static_cast<meshioplusplus::BasisTarget>(target);
        cpp.mTransformFields = transform_fields != 0;
        auto r = meshioplusplus::change_basis(mesh->mMesh, cpp);
        if (num_converted)
            *num_converted = r.mNumConverted;
        return new mio_mesh{std::move(r.mMesh)};
    });
}

void mio_critical_points_opts_init(mio_critical_points_opts* opts) {
    if (!opts)
        return;
    *opts = mio_critical_points_opts{};
    opts->tolerance = 1e-10;
    opts->max_iterations = 30;
    opts->merge_tolerance = 1e-6;
}

mio_mesh* mio_critical_points(const mio_mesh* mesh, const mio_critical_points_opts* opts,
                              int64_t* num_minima, int64_t* num_maxima, int64_t* num_saddles) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: critical_points: mesh is NULL");
        capi_require(opts, "meshio++: critical_points: opts is NULL");
        capi_require(opts->array, "meshio++: critical_points: array is required");
        meshioplusplus::CriticalPointsOptions cpp;
        cpp.mArray = opts->array;
        cpp.mTolerance = opts->tolerance;
        cpp.mMaxIterations = opts->max_iterations;
        cpp.mMergeTolerance = opts->merge_tolerance;
        cpp.mSeedSubdivisions = opts->seed_subdivisions;
        auto r = meshioplusplus::critical_points(mesh->mMesh, cpp);
        if (num_minima)
            *num_minima = r.mNumMinima;
        if (num_maxima)
            *num_maxima = r.mNumMaxima;
        if (num_saddles)
            *num_saddles = r.mNumSaddles;
        return new mio_mesh{std::move(r.mMesh)};
    });
}

}  // extern "C"

struct mio_cancel_token {
    std::atomic<bool> mCancelled{false};
};

namespace {

struct CapiProgressSlot {
    mio_progress_cb mCb = nullptr;
    void* mUserData = nullptr;
    meshioplusplus::ProgressContext mCtx{};
};

thread_local CapiProgressSlot gCapiProgressSlot;

bool capi_progress_trampoline(double Fraction, const char* pStage, void* pUserData) {
    auto* pSlot = static_cast<CapiProgressSlot*>(pUserData);
    return pSlot->mCb == nullptr || pSlot->mCb(Fraction, pStage, pSlot->mUserData) != 0;
}

}  // namespace

extern "C" {

mio_cancel_token* mio_cancel_token_create(void) {
    return guarded_ptr<mio_cancel_token*>(nullptr, []() { return new mio_cancel_token(); });
}

void mio_cancel_token_cancel(mio_cancel_token* token) {
    if (token)
        token->mCancelled.store(true, std::memory_order_relaxed);
}

void mio_cancel_token_reset(mio_cancel_token* token) {
    if (token)
        token->mCancelled.store(false, std::memory_order_relaxed);
}

int mio_cancel_token_is_cancelled(const mio_cancel_token* token) {
    return token && token->mCancelled.load(std::memory_order_relaxed) ? 1 : 0;
}

void mio_cancel_token_free(mio_cancel_token* token) {
    delete token;
}

void mio_set_progress_callback(mio_progress_cb cb, void* user_data, mio_cancel_token* token) {
    if (!cb && !token) {
        mio_clear_progress_callback();
        return;
    }
    gCapiProgressSlot.mCb = cb;
    gCapiProgressSlot.mUserData = user_data;
    gCapiProgressSlot.mCtx.mCancel = token ? &token->mCancelled : nullptr;
    gCapiProgressSlot.mCtx.mCallback = cb ? &capi_progress_trampoline : nullptr;
    gCapiProgressSlot.mCtx.mUserData = cb ? &gCapiProgressSlot : nullptr;
    meshioplusplus::set_progress_context(&gCapiProgressSlot.mCtx);
}

void mio_clear_progress_callback(void) {
    gCapiProgressSlot.mCb = nullptr;
    gCapiProgressSlot.mUserData = nullptr;
    gCapiProgressSlot.mCtx = meshioplusplus::ProgressContext{};
    meshioplusplus::set_progress_context(nullptr);
}

static_assert(sizeof(mio_bake_texture_opts) == 96,
              "mio_bake_texture_opts layout changed: update the size in meshioplusplus.h");
static_assert(offsetof(mio_bake_texture_opts, reserved) == 64,
              "mio_bake_texture_opts: the reserved tail moved");
static_assert(sizeof(mio_bake_texture_report) == 56,
              "mio_bake_texture_report layout changed: update the size in meshioplusplus.h");
static_assert(offsetof(mio_bake_texture_report, reserved) == 24,
              "mio_bake_texture_report: the reserved tail moved");

}  // extern "C"

namespace {
std::string& capi_bake_texture_warnings() {
    thread_local std::string warnings;
    return warnings;
}
}  // namespace

extern "C" {

// NOLINTNEXTLINE(readability-identifier-naming)
void mio_bake_texture_opts_init(mio_bake_texture_opts* opts) {
    if (!opts)
        return;
    std::memset(opts, 0, sizeof(*opts));
    opts->width = 512;
    opts->height = 512;
    opts->component = -1;
}

// NOLINTNEXTLINE(readability-identifier-naming)
mio_mesh* mio_bake_texture(const mio_mesh* mesh, const mio_bake_texture_opts* opts, uint8_t* image,
                           // NOLINTNEXTLINE(readability-identifier-naming)
                           mio_bake_texture_report* report) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (!mesh || !opts || !opts->array || !opts->array[0])
            throw std::invalid_argument(
                "meshio++: bake_texture: mesh, opts and opts->array are required");
        meshioplusplus::BakeTextureOptions bopts;
        bopts.mArray = opts->array;
        bopts.mWidth = opts->width;
        bopts.mHeight = opts->height;
        if (opts->cmap && opts->cmap[0])
            bopts.mCmap = opts->cmap;
        if (opts->has_vmin)
            bopts.mVMin = opts->vmin;
        if (opts->has_vmax)
            bopts.mVMax = opts->vmax;
        bopts.mComponent = opts->component;
        meshioplusplus::BakeTextureResult r = meshioplusplus::bake_texture(mesh->mMesh, bopts);
        std::string joined;
        for (std::size_t i = 0; i < r.mWarnings.size(); ++i)
            joined += (i ? "\n" : "") + r.mWarnings[i];
        capi_bake_texture_warnings() = std::move(joined);
        if (image && r.mImage.Size() > 0)
            std::memcpy(image, r.mImage.Data(), r.mImage.Size());
        if (report) {
            std::memset(report, 0, sizeof(*report));
            report->vmin = r.mVMin;
            report->vmax = r.mVMax;
            report->covered_pixels = r.mCoveredPixels;
        }
        return new mio_mesh{std::move(r.mMesh)};
    });
}

// NOLINTNEXTLINE(readability-identifier-naming)
int64_t mio_bake_texture_warnings(char* buf, int64_t buflen) {
    return capi_guarded_count([&]() {
        if (buflen < 0)
            throw std::invalid_argument("meshio++: negative warnings buffer length");
        return copy_string(capi_bake_texture_warnings(), buf, buflen);
    });
}

}  // extern "C"

namespace {
std::string& capi_tile_warnings() {
    thread_local std::string warnings;
    return warnings;
}
}  // namespace

extern "C" {

static_assert(sizeof(mio_tile_opts) == 96,
              "mio_tile_opts layout changed: update the size in meshioplusplus.h");
static_assert(offsetof(mio_tile_opts, reserved) == 72, "mio_tile_opts: the reserved tail moved");
static_assert(sizeof(mio_tile_report) == 112,
              "mio_tile_report layout changed: update the size in meshioplusplus.h");
static_assert(offsetof(mio_tile_report, reserved) == 80,
              "mio_tile_report: the reserved tail moved");

// NOLINTNEXTLINE(readability-identifier-naming)
void mio_tile_opts_init(mio_tile_opts* opts) {
    if (!opts)
        return;
    const meshioplusplus::TileOptions d;
    *opts = mio_tile_opts{};
    opts->max_triangles = d.mMaxTriangles;
    opts->max_depth = d.mMaxDepth;
    opts->feature_angle = d.mFeatureAngle;
    opts->scale = d.mScale;
    opts->up_axis = static_cast<int32_t>(d.mUpAxis);
    opts->fields = d.mFields ? 1 : 0;
    opts->normals = d.mNormals ? 1 : 0;
    opts->overwrite = d.mOverwrite ? 1 : 0;
}

// NOLINTNEXTLINE(readability-identifier-naming)
mio_status mio_tile(const mio_mesh* mesh, const char* directory, const mio_tile_opts* opts,
                    // NOLINTNEXTLINE(readability-identifier-naming)
                    mio_tile_report* report) {
    return guarded([&]() -> mio_status {
        capi_tile_warnings().clear();
        if (!mesh || !directory)
            return fail(MIO_ERR_INVALID_ARG, "meshio++: tile: mesh or directory is NULL");
        meshioplusplus::TileOptions options;
        if (opts) {
            if (opts->up_axis < 0 || opts->up_axis > 2)
                return fail(MIO_ERR_INVALID_ARG,
                            "meshio++: tile: up_axis must be 0 (z), 1 (y) or 2 (x)");
            if (opts->num_arrays < 0 || (opts->num_arrays > 0 && !opts->arrays))
                return fail(MIO_ERR_INVALID_ARG, "meshio++: tile: arrays is NULL");
            if (opts->compression < 0 || opts->compression > 1)
                return fail(MIO_ERR_INVALID_ARG,
                            "meshio++: tile: compression must be 0 (none) or 1 (meshopt)");
            for (const int64_t r : opts->reserved)
                if (r != 0)
                    return fail(MIO_ERR_INVALID_ARG,
                                "meshio++: tile: reserved option fields must be zero");
            options.mMaxTriangles = opts->max_triangles;
            options.mMaxDepth = opts->max_depth;
            options.mFeatureAngle = opts->feature_angle;
            options.mScale = opts->scale;
            options.mUpAxis = static_cast<meshioplusplus::TileUpAxis>(opts->up_axis);
            options.mFields = opts->fields != 0;
            options.mNormals = opts->normals != 0;
            options.mOverwrite = opts->overwrite != 0;
            options.mCompression = static_cast<meshioplusplus::GltfCompression>(opts->compression);
            for (int64_t i = 0; i < opts->num_arrays; ++i) {
                if (!opts->arrays[i])
                    return fail(MIO_ERR_INVALID_ARG, "meshio++: tile: an array name is NULL");
                options.mArrays.emplace_back(opts->arrays[i]);
            }
        }
        const meshioplusplus::TileReport r = meshioplusplus::tile(mesh->mMesh, directory, options);
        for (const std::string& w : r.mWarnings)
            capi_tile_warnings() += (capi_tile_warnings().empty() ? "" : "\n") + w;
        if (report) {
            *report = mio_tile_report{};
            report->num_tiles = r.mNumTiles;
            report->num_leaves = r.mNumLeaves;
            report->num_levels = r.mNumLevels;
            report->num_triangles = r.mNumTriangles;
            report->num_tile_triangles = r.mNumTileTriangles;
            report->num_root_triangles = r.mNumRootTriangles;
            report->num_oversized = r.mNumOversized;
            report->num_bytes = r.mNumBytes;
            report->root_error = r.mRootError;
            report->num_warnings = static_cast<int64_t>(r.mWarnings.size());
        }
        return MIO_OK;
    });
}

// NOLINTNEXTLINE(readability-identifier-naming)
int64_t mio_tile_warnings(char* buf, int64_t buflen) {
    return capi_guarded_count([&]() {
        if (buflen < 0)
            throw std::invalid_argument("meshio++: negative warnings buffer length");
        return copy_string(capi_tile_warnings(), buf, buflen);
    });
}

}  // extern "C"
