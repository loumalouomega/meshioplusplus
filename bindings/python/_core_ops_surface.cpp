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

// The `_core` bindings of derivatives, rendering and the terminal viewer, repair, segmentation and
// CAD fitting.
// System includes
#include <array>
#include <cmath>
#include <cstring>
#include <limits>
#include <memory>
#include <string>
#include <vector>

// External includes
#include <pybind11/pybind11.h>

// Project includes
#include "../../src/cpp/cli/tui/loop.hpp"
#include "../../src/cpp/cli/tui/series.hpp"
#include "meshioplusplus/operations/check_conformity.hpp"
#include "meshioplusplus/operations/curvature.hpp"
#include "meshioplusplus/operations/diagnose.hpp"
#include "meshioplusplus/operations/split_non_manifold.hpp"
#include "meshioplusplus/operations/fill_holes.hpp"
#include "meshioplusplus/operations/fix_cell_orientation.hpp"
#include "meshioplusplus/operations/stitch.hpp"
#include "meshioplusplus/operations/remove_degenerate_faces.hpp"
#include "meshioplusplus/operations/resolve_self_intersections.hpp"
#include "meshioplusplus/operations/wrap.hpp"
#include "meshioplusplus/operations/repair_ladder.hpp"
#include "meshioplusplus/operations/feature_edges.hpp"
#include "meshioplusplus/operations/fit_cad.hpp"
#include "meshioplusplus/operations/fit_primitives.hpp"
#include "meshioplusplus/operations/refine_patches.hpp"
#include "meshioplusplus/operations/segment.hpp"
#include "meshioplusplus/operations/select.hpp"
#include "meshioplusplus/operations/tessellate.hpp"
#include "meshioplusplus/operations/render.hpp"
#include "meshioplusplus/operations/interfaces.hpp"
#include "meshioplusplus/operations/hausdorff.hpp"
#include "meshioplusplus/operations/periodic.hpp"
#include "meshioplusplus/operations/quality_gate.hpp"
#include "meshioplusplus/operations/region_ops.hpp"
#include "meshioplusplus/operations/normals.hpp"
#include "meshioplusplus/operations/repair.hpp"
#include "meshioplusplus/operations/remove_islands.hpp"
#include "meshioplusplus/operations/data_common.hpp"
#include "meshioplusplus/operations/quality.hpp"
#include "meshioplusplus/operations/refine.hpp"
#include "meshioplusplus/operations/gradient.hpp"
#include "meshioplusplus/operations/transform.hpp"
#include "_core_internal.hpp"

namespace meshioplusplus_py {

void bind_core_ops_surface(py::module_& m) {
    // Field differential operators: the gradient / divergence / curl of a
    // point_data field, by Green-Gauss or least squares. `component` is negative
    // for "every component" -- note this is the OPPOSITE of isosurface's
    // sentinel, where negative means the row magnitude. An empty `output` name
    // selects the operator's default suffix. See operations/gradient.hpp.
    m.def(
        "gradient",
        [](py::object pymesh, const std::string& array, const std::string& op,
           const std::string& method, const std::string& location, const std::string& output,
           int component, bool overwrite) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::GradientOptions options;
            options.mArrayName = array;
            options.mOperator = meshioplusplus::gradient_operator_from_name(op);
            options.mMethod = meshioplusplus::gradient_method_from_name(method);
            options.mLocation = meshioplusplus::data_location_from_name(location);
            options.mOutputName = output;
            if (component >= 0)
                options.mComponent = component;
            options.mOverwrite = overwrite;
            meshioplusplus::GradientResult r =
                core_nogil([&] { return meshioplusplus::gradient(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_skipped"] = r.mNumSkipped;
            out["num_fallback"] = r.mNumFallback;
            return out;
        },
        py::arg("mesh"), py::arg("array"), py::arg("operator_") = "gradient",
        py::arg("method") = "green-gauss", py::arg("location") = "cell", py::arg("output") = "",
        py::arg("component") = -1, py::arg("overwrite") = false);

    // The Hessian (second derivative) of a scalar point_data field, built
    // entirely as a composition of two `gradient` calls. See
    // operations/hessian.hpp for the exactness argument and the scalar-only
    // scope.
    // Per-vertex mean and Gaussian curvature of a surface. The result carries
    // `total_angle_defect` on purpose: for a closed surface it is `2*pi*chi`
    // whatever the tessellation and whichever dual area, so the Gauss-Bonnet
    // invariant is checkable from Python and not only from a gtest. See
    // operations/curvature.hpp.
    m.def(
        "compute_curvature",
        [](py::object pymesh, bool mean, bool gaussian, const std::string& dual_area,
           bool include_boundary, bool record_area, bool record_principal,
           const std::string& region) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::CurvatureOptions options;
            options.mMean = mean;
            options.mGaussian = gaussian;
            options.mDualArea = meshioplusplus::curvature_dual_area_from_name(dual_area);
            options.mIncludeBoundary = include_boundary;
            options.mRecordArea = record_area;
            options.mRecordPrincipal = record_principal;
            options.mRegion = region;
            meshioplusplus::CurvatureResult r =
                core_nogil([&] { return meshioplusplus::compute_curvature(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_boundary"] = r.mNumBoundary;
            out["num_isolated"] = r.mNumIsolated;
            out["num_degenerate"] = r.mNumDegenerate;
            out["total_angle_defect"] = r.mTotalAngleDefect;
            out["quality"] = core_surface_quality_dict(r.mQuality);
            return out;
        },
        py::arg("mesh"), py::arg("mean") = true, py::arg("gaussian") = true,
        py::arg("dual_area") = "mixed-voronoi", py::arg("include_boundary") = false,
        py::arg("record_area") = false, py::arg("record_principal") = false,
        py::arg("region") = "");

    // Point and cell normals of a surface, optionally splitting vertices at
    // creases. See operations/normals.hpp.
    m.def(
        "compute_normals",
        [](py::object pymesh, bool point_normals, bool cell_normals, const std::string& weight,
           bool split, double split_angle, bool record_parent_ids, const std::string& region) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::NormalsOptions options;
            options.mPointNormals = point_normals;
            options.mCellNormals = cell_normals;
            options.mWeight = meshioplusplus::sdf_weight_from_name(weight);
            options.mSplit = split;
            options.mSplitAngle = split_angle;
            options.mRecordParentIds = record_parent_ids;
            options.mRegion = region;
            meshioplusplus::NormalsResult r =
                core_nogil([&] { return meshioplusplus::compute_normals(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_isolated"] = r.mNumIsolated;
            out["num_undefined"] = r.mNumUndefined;
            out["num_degenerate"] = r.mNumDegenerate;
            out["num_split_points"] = r.mNumSplitPoints;
            out["num_added_points"] = r.mNumAddedPoints;
            out["quality"] = core_surface_quality_dict(r.mQuality);
            return out;
        },
        py::arg("mesh"), py::arg("point_normals") = true, py::arg("cell_normals") = false,
        py::arg("weight") = "angle", py::arg("split") = false, py::arg("split_angle") = 30.0,
        py::arg("record_parent_ids") = false, py::arg("region") = "");

    // The software rasterizer and its encodings. See operations/render.hpp;
    // the Python API is meshioplusplus/_render.py.
    m.def(
        "render",
        [](py::object pymesh, py::dict options) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true, /*lenient_field_data=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            const meshioplusplus::RenderOptions o = render_py_options(options);
            meshioplusplus::Frame f = core_nogil([&] { return meshioplusplus::render(cpp, o); });
            return render_py_result(std::move(f));
        },
        py::arg("mesh"), py::arg("options") = py::dict());
    m.def(
        "render_text",
        [](py::object pymesh, py::dict options, py::dict text) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true, /*lenient_field_data=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            const meshioplusplus::RenderOptions o = render_py_options(options);
            const meshioplusplus::TextOptions t = render_py_text(text);
            return core_nogil([&] { return meshioplusplus::render_text(cpp, o, t); });
        },
        py::arg("mesh"), py::arg("options") = py::dict(), py::arg("text") = py::dict());
    m.def(
        "encode_text",
        [](py::array_t<std::uint8_t, py::array::c_style | py::array::forcecast> image,
           py::dict text, const std::vector<std::string>& notes) {
            const meshioplusplus::Frame f = render_py_frame(image, notes);
            const meshioplusplus::TextOptions t = render_py_text(text);
            return meshioplusplus::encode_text(f, t);
        },
        py::arg("image"), py::arg("text") = py::dict(),
        py::arg("notes") = std::vector<std::string>());
    m.def(
        "encode_png",
        [](py::array_t<std::uint8_t, py::array::c_style | py::array::forcecast> image,
           int compress) {
            const meshioplusplus::Frame f = render_py_frame(image, {});
            const std::string png = meshioplusplus::encode_png(f, compress);
            return py::bytes(png);
        },
        py::arg("image"), py::arg("compress") = 0);
    m.def(
        "text_frame_size",
        [](py::dict text) {
            double aspect = 1.0;
            const std::array<int, 2> size =
                meshioplusplus::text_frame_size(render_py_text(text), aspect);
            return py::make_tuple(size[0], size[1], aspect);
        },
        py::arg("text") = py::dict());
    m.def(
        "detect_color_depth",
        [](py::object no_color, py::object color_term, py::object term) {
            auto opt = [](py::object o) -> std::optional<std::string> {
                if (o.is_none())
                    return std::nullopt;
                return o.cast<std::string>();
            };
            const auto a = opt(no_color);
            const auto b = opt(color_term);
            const auto c = opt(term);
            switch (meshioplusplus::detect_color_depth(
                a ? a->c_str() : nullptr, b ? b->c_str() : nullptr, c ? c->c_str() : nullptr)) {
                case meshioplusplus::ColorDepth::TrueColor:
                    return std::string("truecolor");
                case meshioplusplus::ColorDepth::Palette256:
                    return std::string("256");
                case meshioplusplus::ColorDepth::Ansi16:
                    return std::string("16");
                default:
                    return std::string("mono");
            }
        },
        py::arg("no_color") = py::none(), py::arg("color_term") = py::none(),
        py::arg("term") = py::none());
    m.def(
        "encode_cast",
        [](py::object pymesh, py::dict options, py::dict text, py::dict snapshot) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true, /*lenient_field_data=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            const meshioplusplus::RenderOptions o = render_py_options(options);
            const meshioplusplus::TextOptions t = render_py_text(text);
            const meshioplusplus::SnapshotOptions s = render_py_snapshot(snapshot);
            return core_nogil([&] { return meshioplusplus::encode_cast(cpp, o, t, s); });
        },
        py::arg("mesh"), py::arg("options") = py::dict(), py::arg("text") = py::dict(),
        py::arg("snapshot") = py::dict());
    m.def(
        "write_snapshot",
        [](const std::string& path, py::object pymesh, py::dict options, py::dict text,
           py::dict snapshot) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true, /*lenient_field_data=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            const meshioplusplus::RenderOptions o = render_py_options(options);
            const meshioplusplus::TextOptions t = render_py_text(text);
            const meshioplusplus::SnapshotOptions s = render_py_snapshot(snapshot);
            core_nogil([&] { meshioplusplus::write_snapshot(path, cpp, o, t, s); });
        },
        py::arg("path"), py::arg("mesh"), py::arg("options") = py::dict(),
        py::arg("text") = py::dict(), py::arg("snapshot") = py::dict());

    // The interactive terminal viewer (roadmap 7.2): the same loop as the native
    // `tui` verb, compiled from src/cpp/cli/tui. With `replay` (bytes) it plays a
    // recorded input stream on a screen of cols x rows and returns what it wrote,
    // which is how the tests and the documentation figures drive it; without, it
    // takes over the terminal until the user quits.
    m.def(
        "tui",
        [](py::object pymesh, py::dict options, py::dict text, const std::string& title,
           py::object replay, int cols, int rows, py::object pycompare,
           const std::string& compare_title, bool diff, bool shared_range,
           const std::vector<std::string>& paths, const std::string& pattern,
           const std::string& input_format, int follow_ms, int settle_ms, double fps,
           const std::string& session, py::dict music) {
            meshioplusplus_py::PyMeshRefs refs;
            meshioplusplus_py::PyMeshRefs compare_refs;
            meshioplusplus::Mesh cpp;
            if (!pymesh.is_none())
                cpp = meshioplusplus_py::py_to_mesh(pymesh, refs, /*lenient_field_data=*/true,
                                                    /*allow_ragged=*/true);
            meshioplusplus::Mesh other;
            meshioplusplus::cli::tui::TuiOptions t;
            if (!pycompare.is_none()) {
                other = meshioplusplus_py::py_to_mesh(pycompare, compare_refs,
                                                      /*lenient_field_data=*/true,
                                                      /*allow_ragged=*/true);
                t.mpCompare = &other;
                t.mCompareTitle = compare_title;
            }
            t.mRender = render_py_options(options);
            t.mText = render_py_text(text);
            t.mText.mNotes = false;  // the loop draws the notes itself
            if (text.contains("cell_aspect"))
                t.mCellAspectFromTerminal = false;
            t.mTitle = title;
            t.mDiff = diff;
            t.mSharedRange = shared_range;
            t.mFollowMs = follow_ms;
            t.mFollowSettleMs = settle_ms;
            t.mPlayFps = fps;
            t.mSessionPath = session;
            if (!paths.empty() || !pattern.empty())
                t.mpSeries = std::make_shared<meshioplusplus::cli::tui::PathSeries>(paths, pattern,
                                                                                    input_format);
            else if (pymesh.is_none())
                throw std::invalid_argument("meshio++: tui: give a mesh or a series");
            // The optional soundtrack and the theme's beat (see doc/tui.md).
            meshioplusplus::detail::SynthOptions synth;
            double volume = 0.3;
            if (music.contains("tempo"))
                synth.mTempo = music["tempo"].cast<double>();
            if (music.contains("seed"))
                synth.mSeed = music["seed"].cast<std::uint32_t>();
            if (music.contains("key"))
                synth.mKey = music["key"].cast<int>();
            if (music.contains("volume"))
                volume = music["volume"].cast<double>();
            if (!(volume >= 0.05 && volume <= 0.9))
                throw std::invalid_argument(
                    "meshio++: tui: the volume must lie in [0.05, 0.9] (the default is 0.3)");
            synth.mGain = volume;
            const bool play = music.contains("enabled") && music["enabled"].cast<bool>();
            const std::string music_out =
                music.contains("out") ? music["out"].cast<std::string>() : std::string();
            meshioplusplus::detail::synth_synthwave(synth);  // refuses a tempo or key out of range
            if (!music_out.empty())
                meshioplusplus::cli::tui::music_write_wav(music_out, synth);
            const bool reduced =
                (music.contains("reduced_motion") && music["reduced_motion"].cast<bool>()) ||
                meshioplusplus::cli::tui::reduced_motion_requested();
            const bool pulse = music.contains("pulse") && music["pulse"].cast<bool>();
            if (t.mRender.mTheme != meshioplusplus::RenderTheme::None && !reduced &&
                (pulse || play))
                t.mPulseTempo = synth.mTempo;
            meshioplusplus::cli::tui::MusicPlayer player(synth, volume);
            std::string music_message;
            if (play && replay.is_none()) {
                std::string why;
                if (!meshioplusplus::cli::tui::music_allowed(
                        music.contains("over_ssh") && music["over_ssh"].cast<bool>(), why))
                    music_message = "music: " + why + "; the viewer goes on silently";
                else if (player.Start(music_message)) {
                    t.mpMusic = &player;
                    music_message.clear();  // only a refusal is worth saying
                }
            }
            meshioplusplus::cli::tui::TuiReport report;
            py::dict out;
            if (!replay.is_none()) {
                const std::string script = py::cast<std::string>(replay);
                meshioplusplus::cli::tui::ScriptedIo io(script, cols, rows);
                report = core_nogil([&] {
                    meshioplusplus::cli::tui::TuiSession session_run(cpp, t);
                    return session_run.Run(io);
                });
                out["output"] = py::bytes(io.Output());
            } else {
                report =
                    core_nogil([&] { return meshioplusplus::cli::tui::run_on_terminal(cpp, t); });
                if (!report.mError.empty())
                    throw std::runtime_error(report.mError);
            }
            out["exit"] = report.mExit;
            out["frames"] = report.mFrames;
            out["status"] = report.mStatus;
            out["azimuth"] = report.mFinal.mAzimuth;
            out["elevation"] = report.mFinal.mElevation;
            out["zoom"] = report.mFinal.mZoom;
            out["pan_x"] = report.mFinal.mPanX;
            out["pan_y"] = report.mFinal.mPanY;
            out["step"] = report.mStep;
            out["probe"] = report.mProbe;
            out["error"] = report.mError;
            out["music"] = music_message;
            return out;
        },
        py::arg("mesh") = py::none(), py::arg("options") = py::dict(), py::arg("text") = py::dict(),
        py::arg("title") = "", py::arg("replay") = py::none(), py::arg("cols") = 100,
        py::arg("rows") = 40, py::arg("compare") = py::none(), py::arg("compare_title") = "",
        py::arg("diff") = false, py::arg("shared_range") = true,
        py::arg("paths") = std::vector<std::string>{}, py::arg("pattern") = "",
        py::arg("input_format") = "", py::arg("follow_ms") = 0, py::arg("settle_ms") = 300,
        py::arg("fps") = 4.0, py::arg("session") = "", py::arg("music") = py::dict());

    // Sharp, open, non-manifold and inconsistently wound edges as a line mesh.
    // See operations/feature_edges.hpp.
    m.def(
        "feature_edges",
        [](py::object pymesh, double feature_angle, bool feature, bool boundary, bool non_manifold,
           bool inconsistent, const std::string& region) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::FeatureEdgeOptions options;
            options.mFeatureAngleDeg = feature_angle;
            options.mFeature = feature;
            options.mBoundary = boundary;
            options.mNonManifold = non_manifold;
            options.mInconsistent = inconsistent;
            options.mRegion = region;
            meshioplusplus::FeatureEdgeResult r =
                core_nogil([&] { return meshioplusplus::feature_edges(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_feature"] = r.mNumFeature;
            out["num_boundary"] = r.mNumBoundary;
            out["num_non_manifold"] = r.mNumNonManifold;
            out["num_inconsistent"] = r.mNumInconsistent;
            return out;
        },
        py::arg("mesh"), py::arg("feature_angle") = 30.0, py::arg("feature") = true,
        py::arg("boundary") = true, py::arg("non_manifold") = true, py::arg("inconsistent") = true,
        py::arg("region") = "");

    // Hanging nodes, T-junctions and partial overlaps. See
    // operations/check_conformity.hpp.
    m.def(
        "check_conformity",
        [](py::object pymesh, double tolerance, bool attach_flags) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::ConformityOptions options;
            options.mTolerance = tolerance;
            options.mAttachFlags = attach_flags;
            meshioplusplus::ConformityResult r =
                core_nogil([&] { return meshioplusplus::check_conformity(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["dimension"] = r.mDimension;
            out["num_hanging_nodes"] = r.mNumHangingNodes;
            out["num_t_junctions"] = r.mNumTJunctions;
            out["num_partial_overlaps"] = r.mNumPartialOverlaps;
            out["num_unwelded_facets"] = r.mNumUnweldedFacets;
            out["num_boundary_facets"] = r.mNumBoundaryFacets;
            out["num_non_manifold_facets"] = r.mNumNonManifoldFacets;
            out["conforming"] = r.mConforming;
            out["interface_mode"] = r.mInterfaceMode;
            out["warnings"] = r.mWarnings;
            return out;
        },
        py::arg("mesh"), py::arg("tolerance") = 1e-9, py::arg("attach_flags") = true);

    // Every defect in one report, as the core's own JSON text, with the terminal
    // summary and the gate the CLI and the pipeline share. See operations/diagnose.hpp.
    m.def(
        "diagnose",
        [](py::object pymesh, double tolerance, bool relative, bool check_intersections,
           bool quality, double needle_ratio, double cap_angle, std::int64_t max_listed,
           const std::vector<std::string>& fail_on) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::DiagnoseOptions options;
            options.mTolerance = tolerance;
            options.mRelative = relative;
            options.mCheckIntersections = check_intersections;
            options.mQuality = quality;
            options.mNeedleRatio = needle_ratio;
            options.mCapAngle = cap_angle;
            options.mMaxListed = max_listed;
            const meshioplusplus::DiagnoseReport r =
                core_nogil([&] { return meshioplusplus::diagnose(cpp, options); });
            py::dict out;
            out["json"] = meshioplusplus::diagnose_report_json(r);
            out["summary"] = meshioplusplus::diagnose_summary(r);
            out["verdict"] = static_cast<int>(r.mVerdict);
            out["failed"] = meshioplusplus::diagnose_failures(r, fail_on);
            return out;
        },
        py::arg("mesh"), py::arg("tolerance") = 1e-9, py::arg("relative") = true,
        py::arg("check_intersections") = true, py::arg("quality") = true,
        py::arg("needle_ratio") = 0.01, py::arg("cap_angle") = 177.0, py::arg("max_listed") = 100,
        py::arg("fail_on") = std::vector<std::string>{});

    // Cut a surface apart where it is not manifold. See operations/split_non_manifold.hpp.
    m.def(
        "split_non_manifold",
        [](py::object pymesh, bool vertices, bool edges, bool record_parent_ids) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::SplitNonManifoldOptions options;
            options.mVertices = vertices;
            options.mEdges = edges;
            options.mRecordParentIds = record_parent_ids;
            meshioplusplus::RepairStepResult r =
                core_nogil([&] { return meshioplusplus::split_non_manifold(cpp, options); });
            return core_repair_step_dict(r);
        },
        py::arg("mesh"), py::arg("vertices"), py::arg("edges"), py::arg("record_parent_ids"));

    // Close the holes of a surface with patches. See operations/fill_holes.hpp.
    m.def(
        "fill_holes",
        [](py::object pymesh, std::int64_t max_hole_edges, double max_hole_size, bool relative,
           const std::string& fill_style, bool refine, double density,
           const std::vector<std::string>& keep_boundaries, double fill_value,
           const std::string& region_for_new_cells, bool record_parent_ids) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::FillHolesOptions options;
            options.mMaxHoleEdges = max_hole_edges;
            options.mMaxHoleSize = max_hole_size;
            options.mRelative = relative;
            options.mFillStyle = meshioplusplus::repair_fill_style_from_name(fill_style);
            options.mRefine = refine;
            options.mDensity = density;
            options.mKeepBoundaries = keep_boundaries;
            options.mFillValue = fill_value;
            options.mRegionForNewCells = region_for_new_cells;
            options.mRecordParentIds = record_parent_ids;
            meshioplusplus::RepairStepResult r =
                core_nogil([&] { return meshioplusplus::fill_holes(cpp, options); });
            return core_repair_step_dict(r);
        },
        py::arg("mesh"), py::arg("max_hole_edges"), py::arg("max_hole_size"), py::arg("relative"),
        py::arg("fill_style"), py::arg("refine"), py::arg("density"), py::arg("keep_boundaries"),
        py::arg("fill_value"), py::arg("region_for_new_cells"), py::arg("record_parent_ids"));

    // Turn the mirrored volume cells of a mesh right side out. See
    // operations/fix_cell_orientation.hpp.
    m.def(
        "fix_cell_orientation",
        [](py::object pymesh, const std::vector<std::string>& types) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::FixCellOrientationOptions options;
            options.mTypes = types;
            meshioplusplus::RepairStepResult r =
                core_nogil([&] { return meshioplusplus::fix_cell_orientation(cpp, options); });
            return core_repair_step_dict(r);
        },
        py::arg("mesh"), py::arg("types"));

    // Join the boundary edges of a surface that lie on each other. See operations/stitch.hpp.
    m.def(
        "stitch",
        [](py::object pymesh, double tolerance, bool relative, bool t_junctions,
           bool only_within_component, bool record_parent_ids) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::StitchOptions options;
            options.mTolerance = tolerance;
            options.mRelative = relative;
            options.mTJunctions = t_junctions;
            options.mOnlyWithinComponent = only_within_component;
            options.mRecordParentIds = record_parent_ids;
            meshioplusplus::RepairStepResult r =
                core_nogil([&] { return meshioplusplus::stitch(cpp, options); });
            return core_repair_step_dict(r);
        },
        py::arg("mesh"), py::arg("tolerance"), py::arg("relative"), py::arg("t_junctions"),
        py::arg("only_within_component"), py::arg("record_parent_ids"));

    // Remove the needles and caps of a triangle surface. See
    // operations/remove_degenerate_faces.hpp.
    m.def(
        "remove_degenerate_faces",
        [](py::object pymesh, double needle_ratio, double cap_angle, int max_iterations,
           bool preserve_boundary, bool preserve_features, double feature_angle,
           bool record_parent_ids) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::RemoveDegenerateFacesOptions options;
            options.mNeedleRatio = needle_ratio;
            options.mCapAngle = cap_angle;
            options.mMaxIterations = max_iterations;
            options.mPreserveBoundary = preserve_boundary;
            options.mPreserveFeatures = preserve_features;
            options.mFeatureAngle = feature_angle;
            options.mRecordParentIds = record_parent_ids;
            meshioplusplus::RepairStepResult r =
                core_nogil([&] { return meshioplusplus::remove_degenerate_faces(cpp, options); });
            return core_repair_step_dict(r);
        },
        py::arg("mesh"), py::arg("needle_ratio"), py::arg("cap_angle"), py::arg("max_iterations"),
        py::arg("preserve_boundary"), py::arg("preserve_features"), py::arg("feature_angle"),
        py::arg("record_parent_ids"));

    // Cut the self-intersections out of a surface and close the gaps. See
    // operations/resolve_self_intersections.hpp.
    m.def(
        "resolve_self_intersections",
        [](py::object pymesh, int ring, int max_iterations, std::int64_t max_hole_edges,
           double fill_value, const std::string& region_for_new_cells, bool record_parent_ids) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::ResolveSelfIntersectionsOptions options;
            options.mRing = ring;
            options.mMaxIterations = max_iterations;
            options.mMaxHoleEdges = max_hole_edges;
            options.mFillValue = fill_value;
            options.mRegionForNewCells = region_for_new_cells;
            options.mRecordParentIds = record_parent_ids;
            meshioplusplus::RepairStepResult r = core_nogil(
                [&] { return meshioplusplus::resolve_self_intersections(cpp, options); });
            return core_repair_step_dict(r);
        },
        py::arg("mesh"), py::arg("ring"), py::arg("max_iterations"), py::arg("max_hole_edges"),
        py::arg("fill_value"), py::arg("region_for_new_cells"), py::arg("record_parent_ids"));

    // A new closed manifold surface round what a surface encloses. See operations/wrap.hpp.
    m.def(
        "wrap",
        [](py::object pymesh, double cell_size, double offset, bool relative, double isovalue,
           bool project, std::int64_t max_cells, bool sharp_edges, double feature_angle,
           double close_gaps, bool transfer_data, bool local, int rings, double max_hole_size,
           const std::vector<std::string>& keep_boundaries) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::WrapOptions options;
            options.mCellSize = cell_size;
            options.mOffset = offset;
            options.mRelative = relative;
            options.mIsovalue = isovalue;
            options.mProject = project;
            options.mMaxCells = max_cells;
            options.mSharpEdges = sharp_edges;
            options.mFeatureAngle = feature_angle;
            options.mCloseGaps = close_gaps;
            options.mTransferData = transfer_data;
            options.mLocal = local;
            options.mRings = rings;
            options.mMaxHoleSize = max_hole_size;
            options.mKeepBoundaries = keep_boundaries;
            meshioplusplus::WrapResult r =
                core_nogil([&] { return meshioplusplus::wrap(cpp, options); });
            return core_repair_step_dict(r);
        },
        py::arg("mesh"), py::arg("cell_size"), py::arg("offset"), py::arg("relative"),
        py::arg("isovalue"), py::arg("project"), py::arg("max_cells"), py::arg("sharp_edges"),
        py::arg("feature_angle"), py::arg("close_gaps"), py::arg("transfer_data"), py::arg("local"),
        py::arg("rings"), py::arg("max_hole_size"), py::arg("keep_boundaries"));

    // Repair a surface in rounds of steps, with a diagnosis before and after. See
    // operations/repair_ladder.hpp.
    m.def(
        "repair_ladder",
        [](py::object pymesh, const std::vector<std::string>& steps, int max_rounds,
           double weld_tolerance, bool relative, bool check_intersections,
           bool resolve_self_intersections, bool remove_islands, double stitch_tolerance,
           std::int64_t max_hole_edges, double max_hole_size, const std::string& fill_style,
           const std::vector<std::string>& keep_boundaries, double needle_ratio, double cap_angle,
           double feature_angle, int ring, double min_island_diagonal, double fill_value,
           const std::string& region_for_new_cells, bool record_parent_ids,
           const std::string& fallback, double fallback_cell_size, bool fallback_sharp_edges) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::RepairLadderOptions options;
            options.mSteps = steps;
            options.mMaxRounds = max_rounds;
            options.mWeldTolerance = weld_tolerance;
            options.mRelative = relative;
            options.mCheckIntersections = check_intersections;
            options.mResolveSelfIntersections = resolve_self_intersections;
            options.mRemoveIslands = remove_islands;
            options.mStitch.mTolerance = stitch_tolerance;
            options.mFillHoles.mMaxHoleEdges = max_hole_edges;
            options.mFillHoles.mMaxHoleSize = max_hole_size;
            options.mFillHoles.mFillStyle = meshioplusplus::repair_fill_style_from_name(fill_style);
            options.mFillHoles.mKeepBoundaries = keep_boundaries;
            options.mDegenerate.mNeedleRatio = needle_ratio;
            options.mDegenerate.mCapAngle = cap_angle;
            options.mDegenerate.mFeatureAngle = feature_angle;
            options.mIntersections.mRing = ring;
            options.mIslands.mMinDiagonal = min_island_diagonal;
            options.mFillHoles.mFillValue = fill_value;
            options.mFillHoles.mRegionForNewCells = region_for_new_cells;
            options.mRecordParentIds = record_parent_ids;
            options.mFallback = meshioplusplus::repair_fallback_from_name(fallback);
            options.mWrap.mCellSize = fallback_cell_size;
            options.mWrap.mSharpEdges = fallback_sharp_edges;
            meshioplusplus::RepairLadderResult r =
                core_nogil([&] { return meshioplusplus::repair_ladder(cpp, options); });
            py::dict out;
            out["json"] = meshioplusplus::repair_ladder_report_json(r);
            out["summary"] = meshioplusplus::repair_ladder_summary(r);
            out["defects_remain"] = !r.mFullyRepaired;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            return out;
        },
        py::arg("mesh"), py::arg("steps"), py::arg("max_rounds"), py::arg("weld_tolerance"),
        py::arg("relative"), py::arg("check_intersections"), py::arg("resolve_self_intersections"),
        py::arg("remove_islands"), py::arg("stitch_tolerance"), py::arg("max_hole_edges"),
        py::arg("max_hole_size"), py::arg("fill_style"), py::arg("keep_boundaries"),
        py::arg("needle_ratio"), py::arg("cap_angle"), py::arg("feature_angle"), py::arg("ring"),
        py::arg("min_island_diagonal"), py::arg("fill_value"), py::arg("region_for_new_cells"),
        py::arg("record_parent_ids"), py::arg("fallback"), py::arg("fallback_cell_size"),
        py::arg("fallback_sharp_edges"));

    // Isoparametric tessellation of curved cells. See operations/tessellate.hpp.
    m.def(
        "tessellate",
        [](py::object pymesh, std::int64_t levels, bool curved, bool fields, bool record_stencil) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::TessellateOptions options;
            options.mLevels = levels;
            options.mCurved = curved;
            options.mFields = fields;
            options.mRecordStencil = record_stencil;
            meshioplusplus::TessellateResult r =
                core_nogil([&] { return meshioplusplus::tessellate(cpp, options); });
            const std::size_t np = static_cast<std::size_t>(r.mNumPoints);
            const std::size_t width = meshioplusplus::kTessellateStencilWidth;
            py::array_t<std::int64_t> stencil({np, width});
            py::array_t<double> weights({np, width});
            if (np) {
                std::memcpy(stencil.mutable_data(), r.mStencil.data(),
                            r.mStencil.size() * sizeof(std::int64_t));
                std::memcpy(weights.mutable_data(), r.mWeights.data(),
                            r.mWeights.size() * sizeof(double));
            }
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["stencil"] = stencil;
            out["weights"] = weights;
            out["num_source_points"] = r.mNumSourcePoints;
            out["num_source_cells"] = r.mNumSourceCells;
            out["num_curved_source_cells"] = r.mNumCurvedSourceCells;
            out["num_pass_through_source_cells"] = r.mNumPassThroughSourceCells;
            out["num_points"] = r.mNumPoints;
            out["num_cells"] = r.mNumCells;
            out["num_boundary_facets"] = r.mNumBoundaryFacets;
            out["num_interior_facets"] = r.mNumInteriorFacets;
            out["num_facets_with_bad_count"] = r.mNumFacetsWithBadCount;
            return out;
        },
        py::arg("mesh"), py::arg("levels") = 2, py::arg("curved") = true, py::arg("fields") = true,
        py::arg("record_stencil") = false);

    // Smooth patches by region growing. See operations/segment.hpp.
    m.def(
        "segment",
        [](py::object pymesh, double feature_angle, double normal_tolerance,
           double curvature_tolerance, std::int64_t min_patch_cells, const std::string& region,
           const std::string& prefix, const std::string& method, double tolerance) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::SegmentOptions options;
            options.mFeatureAngleDeg = feature_angle;
            options.mNormalToleranceDeg = normal_tolerance;
            options.mCurvatureTolerance = curvature_tolerance;
            options.mMinPatchCells = min_patch_cells;
            options.mRegion = region;
            options.mPrefix = prefix;
            if (method == "angle")
                options.mMethod = meshioplusplus::SegmentMethod::Angle;
            else if (method == "primitive")
                options.mMethod = meshioplusplus::SegmentMethod::Primitive;
            else
                throw py::value_error(
                    "meshio++: segment: the method must be 'angle' or 'primitive'");
            options.mTolerance = tolerance;
            meshioplusplus::SegmentResult r =
                core_nogil([&] { return meshioplusplus::segment(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_patches"] = r.mNumPatches;
            out["num_merged"] = r.mNumMerged;
            out["num_feature_edges"] = r.mNumFeatureEdges;
            out["num_boundary_edges"] = r.mNumBoundaryEdges;
            out["num_non_manifold_edges"] = r.mNumNonManifoldEdges;
            return out;
        },
        py::arg("mesh"), py::arg("feature_angle") = 30.0, py::arg("normal_tolerance") = 0.0,
        py::arg("curvature_tolerance") = 0.0, py::arg("min_patch_cells") = 1,
        py::arg("region") = "", py::arg("prefix") = "patch", py::arg("method") = "angle",
        py::arg("tolerance") = 1e-3);

    // A named region chosen by geometry, data, quality, component or growth.
    // See operations/select.hpp. Each optional criterion arrives as None or a
    // tuple: box (lo, hi), plane (point, normal), sphere (center, radius),
    // where/quality (name, op, value), seed (x, y, z).
    m.def(
        "select_region",
        [](py::object pymesh, const std::string& name, const std::string& kind, std::int64_t tag,
           const std::string& mode, bool boundary_only, py::object box, py::object plane,
           py::object sphere, py::object where, py::object quality, std::int64_t component,
           py::object seed, double feature_angle, double normal_tolerance) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            const auto vec3 = [](py::handle h, const char* what) {
                const auto v = h.cast<std::vector<double>>();
                if (v.size() != 3)
                    throw py::value_error(std::string("meshio++: select: ") + what +
                                          " must have three components");
                return std::array<double, 3>{v[0], v[1], v[2]};
            };
            meshioplusplus::SelectOptions o;
            o.mName = name;
            o.mKind = meshioplusplus::region_kind_from_name(kind);
            o.mTag = tag;
            o.mMode = meshioplusplus::select_mode_from_name(mode);
            o.mBoundaryOnly = boundary_only;
            if (!box.is_none()) {
                const auto t = box.cast<py::sequence>();
                o.mBox = true;
                o.mBoxLo = vec3(t[0], "the box's lower corner");
                o.mBoxHi = vec3(t[1], "the box's upper corner");
            }
            if (!plane.is_none()) {
                const auto t = plane.cast<py::sequence>();
                o.mPlane = true;
                o.mPlanePoint = vec3(t[0], "the plane's point");
                o.mPlaneNormal = vec3(t[1], "the plane's normal");
            }
            if (!sphere.is_none()) {
                const auto t = sphere.cast<py::sequence>();
                o.mSphere = true;
                o.mSphereCenter = vec3(t[0], "the sphere's centre");
                o.mSphereRadius = t[1].cast<double>();
            }
            if (!where.is_none()) {
                const auto t = where.cast<py::sequence>();
                o.mWhereArray = t[0].cast<std::string>();
                o.mWhereOp = meshioplusplus::refine_compare_from_name(t[1].cast<std::string>());
                o.mWhereValue = t[2].cast<double>();
            }
            if (!quality.is_none()) {
                const auto t = quality.cast<py::sequence>();
                o.mQualityMetric = t[0].cast<std::string>();
                o.mQualityOp = meshioplusplus::refine_compare_from_name(t[1].cast<std::string>());
                o.mQualityValue = t[2].cast<double>();
            }
            o.mComponent = component;
            if (!seed.is_none()) {
                o.mSeed = true;
                o.mSeedPoint = vec3(seed, "the seed");
            }
            o.mFeatureAngleDeg = feature_angle;
            o.mNormalToleranceDeg = normal_tolerance;
            meshioplusplus::SelectResult r =
                core_nogil([&] { return meshioplusplus::select_region(cpp, o); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_candidates"] = r.mNumCandidates;
            out["num_selected"] = r.mNumSelected;
            out["num_grown"] = r.mNumGrown;
            out["num_components"] = r.mNumComponents;
            return out;
        },
        py::arg("mesh"), py::arg("name"), py::arg("kind") = "cell", py::arg("tag") = -1,
        py::arg("mode") = "all", py::arg("boundary_only") = true, py::arg("box") = py::none(),
        py::arg("plane") = py::none(), py::arg("sphere") = py::none(),
        py::arg("where") = py::none(), py::arg("quality") = py::none(), py::arg("component") = -1,
        py::arg("seed") = py::none(), py::arg("feature_angle") = 30.0,
        py::arg("normal_tolerance") = 0.0);

    // Plane/sphere/cylinder/cone/torus fits per patch. See operations/fit_primitives.hpp.
    m.def(
        "fit_primitives",
        [](py::object pymesh, const std::string& patch_data, double tolerance, bool relative,
           double min_inlier_fraction, std::uint32_t types, std::int64_t max_iterations,
           const std::string& region, const std::vector<std::array<double, 3>>& seeds,
           double feature_angle, double rim_angle, const std::string& output_region,
           const std::string& used_points, const std::string& criterion) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::FitPrimitivesOptions options;
            options.mCriterion = meshioplusplus::fit_criterion_from_name(criterion);
            options.mPatchData = patch_data;
            options.mTolerance = tolerance;
            options.mRelative = relative;
            options.mMinInlierFraction = min_inlier_fraction;
            options.mTypes = types;
            options.mMaxIterations = max_iterations;
            options.mRegion = region;
            options.mSeeds = seeds;
            options.mFeatureAngleDeg = feature_angle;
            options.mRimAngleDeg = rim_angle;
            options.mOutputRegion = output_region;
            using meshioplusplus::FitUsedPoints;
            if (used_points == "auto")
                options.mUsedPoints = FitUsedPoints::Auto;
            else if (used_points == "all")
                options.mUsedPoints = FitUsedPoints::All;
            else if (used_points == "3sigma")
                options.mUsedPoints = FitUsedPoints::Sigma3;
            else if (used_points == "2sigma")
                options.mUsedPoints = FitUsedPoints::Sigma2;
            else if (used_points == "1sigma")
                options.mUsedPoints = FitUsedPoints::Sigma1;
            else
                throw std::invalid_argument(
                    "meshio++: fit_primitives: used_points must be auto, all, 3sigma, 2sigma or "
                    "1sigma, got '" +
                    used_points + "'");
            meshioplusplus::FitPrimitivesResult r =
                core_nogil([&] { return meshioplusplus::fit_primitives(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_patches"] = r.mNumPatches;
            out["num_plane"] = r.mNumPlane;
            out["num_sphere"] = r.mNumSphere;
            out["num_cylinder"] = r.mNumCylinder;
            out["num_cone"] = r.mNumCone;
            out["num_torus"] = r.mNumTorus;
            out["num_unfitted"] = r.mNumUnfitted;
            out["num_feature_cells"] = r.mNumFeatureCells;
            out["warnings"] = r.mWarnings;
            return out;
        },
        py::arg("mesh"), py::arg("patch_data") = "segment:patch", py::arg("tolerance") = 1e-3,
        py::arg("relative") = true, py::arg("min_inlier_fraction") = 0.9,
        py::arg("types") = meshioplusplus::kFitAllTypes, py::arg("max_iterations") = 50,
        py::arg("region") = std::string(), py::arg("seeds") = std::vector<std::array<double, 3>>(),
        py::arg("feature_angle") = 30.0, py::arg("rim_angle") = 15.0,
        py::arg("output_region") = "fit:feature", py::arg("used_points") = "auto",
        py::arg("criterion") = "least_squares");

    // Variational shape approximation of a segmentation. See
    // operations/refine_patches.hpp.
    m.def(
        "refine_patches",
        [](py::object pymesh, double tolerance, bool relative, double normal_weight, double epsilon,
           double feature_angle, std::int64_t max_iterations, std::int64_t min_patch_cells,
           std::uint64_t ransac_seed, std::uint32_t types, bool allow_split, bool allow_merge,
           const std::string& prefix) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::RefinePatchesOptions options;
            options.mTolerance = tolerance;
            options.mRelative = relative;
            options.mNormalWeight = normal_weight;
            options.mEpsilon = epsilon;
            options.mFeatureAngleDeg = feature_angle;
            options.mMaxIterations = max_iterations;
            options.mMinPatchCells = min_patch_cells;
            options.mRansacSeed = ransac_seed;
            options.mTypes = types;
            options.mAllowSplit = allow_split;
            options.mAllowMerge = allow_merge;
            options.mPrefix = prefix;
            meshioplusplus::RefinePatchesResult r =
                core_nogil([&] { return meshioplusplus::refine_patches(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_patches"] = r.mNumPatches;
            out["num_iterations"] = r.mNumIterations;
            out["num_splits"] = r.mNumSplits;
            out["num_merges"] = r.mNumMerges;
            out["num_absorbed"] = r.mNumAbsorbed;
            out["num_primitive"] = r.mNumPrimitive;
            out["num_freeform"] = r.mNumFreeform;
            out["num_facets"] = r.mNumFacets;
            out["tolerance"] = r.mTolerance;
            out["explained_area_fraction"] = r.mExplainedAreaFraction;
            out["initial_explained_area_fraction"] = r.mInitialExplainedAreaFraction;
            out["hausdorff_max"] = r.mHausdorffMax;
            out["hausdorff_rms"] = r.mHausdorffRms;
            out["initial_energy"] = r.mInitialEnergy;
            out["energy"] = r.mEnergy;
            switch (r.mStop) {
                case meshioplusplus::RefineStop::Unchanged:
                    out["stop"] = "unchanged";
                    break;
                case meshioplusplus::RefineStop::SmallGain:
                    out["stop"] = "small_gain";
                    break;
                case meshioplusplus::RefineStop::IterationCap:
                    out["stop"] = "iteration_cap";
                    break;
                case meshioplusplus::RefineStop::EnergyRose:
                    out["stop"] = "energy_rose";
                    break;
            }
            return out;
        },
        py::arg("mesh"), py::arg("tolerance") = 1e-3, py::arg("relative") = true,
        py::arg("normal_weight") = 1.0, py::arg("epsilon") = 1e-3, py::arg("feature_angle") = 30.0,
        py::arg("max_iterations") = 10, py::arg("min_patch_cells") = 3,
        py::arg("ransac_seed") = meshioplusplus::kRefineDefaultSeed,
        py::arg("types") = meshioplusplus::kFitAllTypes, py::arg("allow_split") = true,
        py::arg("allow_merge") = true, py::arg("prefix") = "patch");

    // Analytic CAD faces sewn into a solid (OpenCASCADE). See operations/fit_cad.hpp.
    m.def(
        "fit_cad",
        [](py::object pymesh, const std::string& path, double tolerance, bool exact_edges,
           std::uint32_t types, double mesh_deflection, std::int64_t max_demotion_rounds,
           bool freeform, std::int32_t freeform_degree, std::int64_t freeform_max_control,
           bool freeform_split, bool fillets, bool threads, bool merge_faces,
           const std::string& backend, bool refine_segmentation, double refine_tolerance,
           bool relative_tolerance, double normal_weight, double refine_epsilon,
           std::int64_t max_refine_iterations, bool allow_split, bool allow_merge,
           std::uint64_t ransac_seed, bool freeform_general, double freeform_tolerance,
           double freeform_smoothing, std::int64_t max_freeform_poles,
           std::int64_t max_freeform_iterations, std::int64_t max_freeform_splits,
           double sew_tolerance, bool extend_surfaces, bool snap_junctions, bool face_deviation,
           const std::string& freeform_mode, const std::string& freeform_parameterization,
           const std::string& extraordinary_vertex, const std::string& local_refine,
           double freeform_g1_tolerance_deg, std::int64_t freeform_max_control_points,
           double layout_target_patch_size, std::int64_t layout_max_valence_deviation,
           std::int64_t resegment_rounds, bool layout_snap_to_features,
           bool validate_by_surface_sampling, bool constrain_primitives, bool validation_report,
           bool validation_acceptance, const std::string& freeform_fit_schedule,
           const std::string& freeform_objective, bool kinematic_surfaces,
           const std::string& freeform_g1_solve) {
            // A keyword option's position in its list, or a ValueError naming it.
            const auto keyword = [](const std::string& rValue, const char* pName,
                                    std::initializer_list<const char*> Words) {
                std::int32_t i = 0;
                for (const char* w : Words) {
                    if (rValue == w)
                        return i;
                    ++i;
                }
                throw py::value_error(std::string("meshio++: fit_cad: unknown ") + pName + " '" +
                                      rValue + "'");
            };
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::FitCadOptions options;
            options.mTolerance = tolerance;
            options.mExactEdges = exact_edges;
            options.mTypes = types;
            options.mMeshDeflection = mesh_deflection;
            options.mMaxDemotionRounds = max_demotion_rounds;
            options.mFreeform = freeform;
            options.mFreeformDegree = freeform_degree;
            options.mFreeformMaxControl = freeform_max_control;
            options.mFreeformSplit = freeform_split;
            options.mFillets = fillets;
            options.mThreads = threads;
            options.mMergeFaces = merge_faces;
            if (backend == "auto")
                options.mBackend = meshioplusplus::FitCadBackend::Auto;
            else if (backend == "occt")
                options.mBackend = meshioplusplus::FitCadBackend::Occt;
            else if (backend == "native")
                options.mBackend = meshioplusplus::FitCadBackend::Native;
            else
                throw py::value_error(
                    "meshio++: fit_cad: backend must be 'auto', 'occt' or 'native'");
            options.mRefineSegmentation = refine_segmentation;
            options.mRefine.mTolerance = refine_tolerance;
            options.mRefine.mRelative = relative_tolerance;
            options.mRefine.mNormalWeight = normal_weight;
            options.mRefine.mEpsilon = refine_epsilon;
            options.mRefine.mMaxIterations = max_refine_iterations;
            options.mRefine.mAllowSplit = allow_split;
            options.mRefine.mAllowMerge = allow_merge;
            options.mRefine.mRansacSeed = ransac_seed;
            options.mFreeformGeneral = freeform_general;
            options.mFreeformTolerance = freeform_tolerance;
            options.mFreeformSmoothing = freeform_smoothing;
            options.mMaxFreeformPoles = max_freeform_poles;
            options.mMaxFreeformIterations = max_freeform_iterations;
            options.mMaxFreeformSplits = max_freeform_splits;
            options.mSewTolerance = sew_tolerance;
            options.mExtendSurfaces = extend_surfaces;
            options.mSnapJunctions = snap_junctions;
            options.mFaceDeviation = face_deviation;
            options.mFreeformMode = static_cast<meshioplusplus::FitCadFreeformMode>(
                keyword(freeform_mode, "freeform_mode", {"legacy", "adaptive", "network", "auto"}));
            options.mFreeformParameterization = static_cast<meshioplusplus::FitCadParameterization>(
                keyword(freeform_parameterization, "freeform_parameterization",
                        {"auto", "projection", "lscm", "harmonic"}));
            options.mExtraordinaryVertex = static_cast<meshioplusplus::FitCadExtraordinaryVertex>(
                keyword(extraordinary_vertex, "extraordinary_vertex", {"g0", "g1", "g1x", "g1xx"}));
            options.mLocalRefine = static_cast<meshioplusplus::FitCadLocalRefine>(
                keyword(local_refine, "local_refine", {"knots", "thb"}));
            options.mFreeformG1ToleranceDeg = freeform_g1_tolerance_deg;
            options.mFreeformMaxControlPoints = freeform_max_control_points;
            options.mLayoutTargetPatchSize = layout_target_patch_size;
            options.mLayoutMaxValenceDeviation = layout_max_valence_deviation;
            options.mResegmentRounds = resegment_rounds;
            options.mLayoutSnapToFeatures = layout_snap_to_features;
            options.mValidateBySurfaceSampling = validate_by_surface_sampling;
            options.mConstrainPrimitives = constrain_primitives;
            options.mValidationReport = validation_report;
            options.mKinematicSurfaces = kinematic_surfaces;
            options.mValidationAcceptance = validation_acceptance;
            options.mFreeformFitSchedule =
                static_cast<meshioplusplus::FitCadFreeformFitSchedule>(keyword(
                    freeform_fit_schedule, "freeform_fit_schedule", {"legacy", "continuation"}));
            options.mFreeformObjective =
                static_cast<meshioplusplus::FitCadFreeformObjective>(keyword(
                    freeform_objective, "freeform_objective", {"default", "pdm", "tdm", "sdm"}));
            options.mFreeformG1Solve = static_cast<meshioplusplus::FitCadNetworkG1Solve>(
                keyword(freeform_g1_solve, "freeform_g1_solve", {"sweeps", "coupled"}));
            meshioplusplus::FitCadResult r =
                core_nogil([&] { return meshioplusplus::fit_cad(cpp, path, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["valid"] = r.mValid;
            out["tolerance"] = r.mTolerance;
            out["volume"] = r.mVolume;
            out["skin_volume"] = r.mSkinVolume;
            out["volume_ratio"] = r.mVolumeRatio;
            out["max_deviation"] = r.mMaxDeviation;
            out["num_faces"] = r.mCounts.mNumFaces;
            out["num_plane"] = r.mCounts.mNumPlane;
            out["num_sphere"] = r.mCounts.mNumSphere;
            out["num_cylinder"] = r.mCounts.mNumCylinder;
            out["num_cone"] = r.mCounts.mNumCone;
            out["num_torus"] = r.mCounts.mNumTorus;
            out["num_faceted_faces"] = r.mCounts.mNumFacetedFaces;
            out["num_patches"] = r.mCounts.mNumPatches;
            out["num_demoted"] = r.mCounts.mNumDemoted;
            out["num_exact_edges"] = r.mNumExactEdges;
            out["num_approx_edges"] = r.mNumApproxEdges;
            out["num_solids"] = r.mNumSolids;
            out["num_bspline"] = r.mNumBspline;
            out["num_split_patches"] = r.mNumSplitPatches;
            out["num_fillet"] = r.mNumFillet;
            out["num_helical"] = r.mNumHelical;
            out["num_variable_fillet"] = r.mNumVariableFillet;
            out["num_blend"] = r.mNumBlend;
            out["num_rounded_thread"] = r.mNumRoundedThread;
            out["num_vertex_blend"] = r.mNumVertexBlend;
            out["num_chamfer"] = r.mNumChamfer;
            out["num_conic_blend"] = r.mNumConicBlend;
            out["num_tapered_thread"] = r.mNumTaperedThread;
            out["num_variable_pitch_thread"] = r.mNumVariablePitchThread;
            out["brep"] = core_brep_to_py(std::move(r.mBrep));
            out["backend"] =
                r.mBackend == meshioplusplus::FitCadBackend::Native ? "native" : "occt";
            out["refined"] = r.mRefined;
            out["refinement_kept"] = r.mRefinementKept;
            out["refine_iterations"] = r.mRefineIterations;
            out["num_refine_splits"] = r.mNumRefineSplits;
            out["num_refine_merges"] = r.mNumRefineMerges;
            out["initial_explained_area_fraction"] = r.mInitialExplainedAreaFraction;
            out["explained_area_fraction"] = r.mExplainedAreaFraction;
            out["num_freeform_general"] = r.mNumFreeformGeneral;
            out["num_freeform_refinements"] = r.mNumFreeformRefinements;
            out["avg_freeform_poles"] = r.mAvgFreeformPoles;
            out["num_extended_edges"] = r.mNumExtendedEdges;
            out["num_snapped_junctions"] = r.mNumSnappedJunctions;
            out["hausdorff_max"] = r.mHausdorffMax;
            out["hausdorff_rms"] = r.mHausdorffRms;
            out["closed"] = r.mClosed;
            // The freeform-mode report (v17.12.0).
            static const char* const kModes[] = {"legacy", "adaptive", "network", "auto"};
            static const char* const kParams[] = {"none", "plane",      "cylinder",
                                                  "lscm", "mean_value", "square"};
            static const char* const kReasons[] = {"none",
                                                   "param_not_injective",
                                                   "hausdorff_exceeded",
                                                   "trim_failed",
                                                   "sew_failed",
                                                   "brep_check_failed",
                                                   "too_small",
                                                   "non_disc",
                                                   "kernel_mesh_coarse",
                                                   "budget_exceeded",
                                                   "other"};
            out["brep_checked"] = r.mBrepChecked;
            out["freeform_mode"] = kModes[static_cast<int>(r.mFreeformMode) & 3];
            out["facet_area_fraction"] = r.mFacetAreaFraction;
            out["num_freeform_adaptive"] = r.mNumFreeformAdaptive;
            out["num_network_patches"] = r.mNumNetworkPatches;
            out["num_network_edges"] = r.mNumNetworkEdges;
            out["num_extraordinary_vertices"] = r.mNumExtraordinaryVertices;
            out["num_resegmented"] = r.mNumResegmented;
            out["num_escalations"] = r.mNumEscalations;
            out["max_g1_angle_deg"] = r.mMaxG1AngleDeg;
            out["max_g1_angle_away_deg"] = r.mMaxG1AngleAwayDeg;
            out["max_g1_angle_at_ev_deg"] = r.mMaxG1AngleAtEvDeg;
            out["num_coupled_regions"] = r.mNumCoupledRegions;
            out["max_freeform_distance"] = r.mMaxFreeformDistance;
            out["rms_freeform_distance"] = r.mRmsFreeformDistance;
            out["num_constrained_primitives"] = r.mNumConstrainedPrimitives;
            out["num_constraint_groups"] = r.mNumConstraintGroups;
            // The validation report (unreleased).
            out["validation_reported"] = r.mValidationReported;
            out["cad_to_mesh_max"] = r.mCadToMeshMax;
            out["cad_to_mesh_p95"] = r.mCadToMeshP95;
            out["cad_to_mesh_p99"] = r.mCadToMeshP99;
            out["mesh_to_cad_max"] = r.mMeshToCadMax;
            out["mesh_to_cad_p95"] = r.mMeshToCadP95;
            out["mesh_to_cad_p99"] = r.mMeshToCadP99;
            out["normal_deviation_max_deg"] = r.mNormalDeviationMaxDeg;
            out["normal_deviation_p95_deg"] = r.mNormalDeviationP95Deg;
            out["step_round_trip_checked"] = r.mStepRoundTripChecked;
            out["step_round_trip_valid"] = r.mStepRoundTripValid;
            out["step_round_trip_volume_ratio"] = r.mStepRoundTripVolumeRatio;
            out["total_freeform_control_points"] = r.mTotalFreeformControlPoints;
            // The kinematic surfaces (unreleased).
            out["num_extrusion"] = r.mNumExtrusion;
            out["num_revolution"] = r.mNumRevolution;
            out["num_kinematic_helical"] = r.mNumKinematicHelical;
            py::list faces;
            for (const meshioplusplus::FitCadFaceRecord& f : r.mFaces) {
                py::dict row;
                row["patch"] = f.mPatch;
                row["face"] = f.mFace;
                row["kind"] = f.mKind;
                row["param_method"] = kParams[static_cast<int>(f.mParamMethod)];
                row["num_ctrl"] = f.mNumControl;
                row["iterations"] = f.mIterations;
                row["refinements"] = f.mRefinements;
                row["max_dist"] = f.mMaxDist;
                row["rms_dist"] = f.mRmsDist;
                row["reverse_max_dist"] = f.mReverseMaxDist;
                row["max_g1_angle_deg"] = f.mMaxG1AngleDeg;
                row["escalation_steps"] = f.mEscalationSteps;
                row["demotion_reason"] = kReasons[static_cast<int>(f.mDemotionReason)];
                faces.append(std::move(row));
            }
            out["faces"] = std::move(faces);
            return out;
        },
        py::arg("mesh"), py::arg("path") = "", py::arg("tolerance") = 0.0,
        py::arg("exact_edges") = true, py::arg("types") = meshioplusplus::kFitAllTypes,
        py::arg("mesh_deflection") = 0.0, py::arg("max_demotion_rounds") = 8,
        py::arg("freeform") = true, py::arg("freeform_degree") = 3,
        py::arg("freeform_max_control") = 64, py::arg("freeform_split") = true,
        py::arg("fillets") = true, py::arg("threads") = true, py::arg("merge_faces") = true,
        py::arg("backend") = "auto", py::arg("refine_segmentation") = false,
        py::arg("refine_tolerance") = 1e-3, py::arg("relative_tolerance") = true,
        py::arg("normal_weight") = 1.0, py::arg("refine_epsilon") = 1e-3,
        py::arg("max_refine_iterations") = 10, py::arg("allow_split") = true,
        py::arg("allow_merge") = true, py::arg("ransac_seed") = meshioplusplus::kRefineDefaultSeed,
        py::arg("freeform_general") = false, py::arg("freeform_tolerance") = 0.0,
        py::arg("freeform_smoothing") = 1e-12, py::arg("max_freeform_poles") = 40,
        py::arg("max_freeform_iterations") = 30, py::arg("max_freeform_splits") = 2,
        py::arg("sew_tolerance") = 0.0, py::arg("extend_surfaces") = false,
        py::arg("snap_junctions") = false, py::arg("face_deviation") = false,
        py::arg("freeform_mode") = "legacy", py::arg("freeform_parameterization") = "auto",
        py::arg("extraordinary_vertex") = "g1x", py::arg("local_refine") = "knots",
        py::arg("freeform_g1_tolerance_deg") = 1.0, py::arg("freeform_max_control_points") = 400,
        py::arg("layout_target_patch_size") = 0.1, py::arg("layout_max_valence_deviation") = 2,
        py::arg("resegment_rounds") = 2, py::arg("layout_snap_to_features") = true,
        py::arg("validate_by_surface_sampling") = true, py::arg("constrain_primitives") = false,
        py::arg("validation_report") = false, py::arg("validation_acceptance") = false,
        py::arg("freeform_fit_schedule") = "legacy", py::arg("freeform_objective") = "default",
        py::arg("kinematic_surfaces") = false, py::arg("freeform_g1_solve") = "sweeps");

    // Conforming shared facets between named Cell regions. `regions` is an
    // optional list of strings or selector dictionaries. See
    // operations/interfaces.hpp.
    m.def(
        "region_adjacency",
        [](py::object pymesh, py::object pyregions) {
            std::vector<meshioplusplus::RegionSelector> selectors;
            if (!pyregions.is_none()) {
                for (py::handle h : pyregions.cast<py::iterable>()) {
                    meshioplusplus::RegionSelector selector;
                    if (py::isinstance<py::str>(h)) {
                        selector.mName = py::cast<std::string>(h);
                        selector.mKind =
                            static_cast<std::int32_t>(meshioplusplus::RegionKind::Cell);
                    } else {
                        py::dict d = py::reinterpret_borrow<py::dict>(h);
                        selector.mName = d["name"].cast<std::string>();
                        selector.mKind =
                            static_cast<std::int32_t>(meshioplusplus::RegionKind::Cell);
                        if (d.contains("kind") && !d["kind"].is_none())
                            selector.mKind =
                                static_cast<std::int32_t>(meshioplusplus::region_kind_from_name(
                                    d["kind"].cast<std::string>()));
                        if (d.contains("dim") && !d["dim"].is_none())
                            selector.mDim = d["dim"].cast<std::int64_t>();
                        if (d.contains("tag") && !d["tag"].is_none())
                            selector.mTag = d["tag"].cast<std::int64_t>();
                    }
                    selectors.push_back(std::move(selector));
                }
            }
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            return meshioplusplus_py::mesh_to_py(
                core_nogil([&] { return meshioplusplus::region_adjacency(cpp, selectors); }));
        },
        py::arg("mesh"), py::arg("regions") = py::none());

    m.def(
        "find_interface",
        [](py::object py_a, py::object py_region_a, py::object py_region_b, py::object py_b,
           const std::string& mode, const std::string& master, double gap_tolerance,
           double angle_tolerance, double overlap_tolerance) {
            meshioplusplus_py::PyMeshRefs refs_a, refs_b;
            meshioplusplus::Mesh a = meshioplusplus_py::py_to_mesh(
                py_a, refs_a, /*lenient_field_data=*/false, /*allow_ragged=*/true);
            const bool same = py_b.is_none();
            meshioplusplus::Mesh b =
                same ? meshioplusplus::Mesh{}
                     : meshioplusplus_py::py_to_mesh(py_b, refs_b, /*lenient_field_data=*/false,
                                                     /*allow_ragged=*/true);
            if (same)
                b = a;
            meshioplusplus::FindInterfaceOptions options;
            if (mode == "conforming")
                options.mMode = meshioplusplus::InterfaceMode::Conforming;
            else if (mode == "proximity")
                options.mMode = meshioplusplus::InterfaceMode::Proximity;
            else
                throw py::value_error(
                    "meshio++: find_interface mode must be 'conforming' or 'proximity'");
            if (master == "a")
                options.mMaster = meshioplusplus::InterfaceMaster::A;
            else if (master == "b")
                options.mMaster = meshioplusplus::InterfaceMaster::B;
            else
                throw py::value_error("meshio++: find_interface master must be 'a' or 'b'");
            options.mGapTolerance = gap_tolerance;
            options.mAngleTolerance = angle_tolerance;
            options.mOverlapTolerance = overlap_tolerance;
            const auto selector_a =
                core_region_selector(py_region_a, meshioplusplus::RegionKind::Cell);
            const auto selector_b =
                core_region_selector(py_region_b, meshioplusplus::RegionKind::Cell);
            auto result = core_nogil([&] {
                return same ? meshioplusplus::find_interface(a, selector_a, selector_b, options)
                            : meshioplusplus::find_interface(a, selector_a, b, selector_b, options);
            });
            py::dict report;
            report["num_pairs"] = result.mReport.mNumPairs;
            report["area"] = result.mReport.mArea;
            report["max_gap"] = result.mReport.mMaxGap;
            report["unmatched_a"] = result.mReport.mUnmatchedA;
            report["unmatched_b"] = result.mReport.mUnmatchedB;
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(result.mMesh));
            out["side_a"] =
                meshioplusplus_py::numpy_from_ndarray(std::move(result.mSideA.mEntries));
            out["side_b"] =
                meshioplusplus_py::numpy_from_ndarray(std::move(result.mSideB.mEntries));
            out["report"] = std::move(report);
            return out;
        },
        py::arg("mesh"), py::arg("region_a"), py::arg("region_b"), py::arg("mesh_b") = py::none(),
        py::arg("mode") = "conforming", py::arg("master") = "a", py::arg("gap_tolerance") = 0.0,
        py::arg("angle_tolerance") = 30.0, py::arg("overlap_tolerance") = 0.0);

    m.def(
        "contact_pairs",
        [](py::object py_slave, py::object py_slave_region, py::object py_master,
           py::object py_master_region, double tolerance, bool require_complete) {
            meshioplusplus_py::PyMeshRefs slave_refs, master_refs;
            meshioplusplus::Mesh slave = meshioplusplus_py::py_to_mesh(
                py_slave, slave_refs, /*lenient_field_data=*/false, /*allow_ragged=*/true);
            const bool same = py_slave.is(py_master);
            meshioplusplus::Mesh master =
                same ? slave
                     : meshioplusplus_py::py_to_mesh(py_master, master_refs,
                                                     /*lenient_field_data=*/false,
                                                     /*allow_ragged=*/true);
            meshioplusplus::ContactPairsOptions options;
            options.mTolerance = tolerance;
            options.mRequireComplete = require_complete;
            auto result = core_nogil([&,
                                      slave_selector = core_region_selector(
                                          py_slave_region, meshioplusplus::RegionKind::Point),
                                      master_selector = core_region_selector(
                                          py_master_region, meshioplusplus::RegionKind::Cell)] {
                return meshioplusplus::contact_pairs(slave, slave_selector, master, master_selector,
                                                     options);
            });
            py::dict out;
            out["slave_point"] =
                meshioplusplus_py::numpy_from_ndarray(std::move(result.mSlavePoint));
            out["master_cell"] =
                meshioplusplus_py::numpy_from_ndarray(std::move(result.mMasterCell));
            out["master_facet"] =
                meshioplusplus_py::numpy_from_ndarray(std::move(result.mMasterFacet));
            out["master_subfacet"] =
                meshioplusplus_py::numpy_from_ndarray(std::move(result.mMasterSubfacet));
            out["local_coordinates"] =
                meshioplusplus_py::numpy_from_ndarray(std::move(result.mLocalCoordinates));
            out["closest_point"] =
                meshioplusplus_py::numpy_from_ndarray(std::move(result.mClosestPoint));
            out["gap"] = meshioplusplus_py::numpy_from_ndarray(std::move(result.mGap));
            out["normal"] = meshioplusplus_py::numpy_from_ndarray(std::move(result.mNormal));
            out["unmatched"] = meshioplusplus_py::numpy_from_ndarray(std::move(result.mUnmatched));
            return out;
        },
        py::arg("slave_mesh"), py::arg("slave_points"), py::arg("master_mesh"),
        py::arg("master_cells"), py::arg("tolerance") = 0.0, py::arg("require_complete") = false);

    m.def(
        "split_interface",
        [](py::object pymesh, py::object py_side, bool add_cohesive) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::SplitInterfaceOptions options;
            options.mAddCohesive = add_cohesive;
            auto result = core_nogil([&, side_selector = core_region_selector(
                                             py_side, meshioplusplus::RegionKind::Side)] {
                return meshioplusplus::split_interface(cpp, side_selector, options);
            });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(result.mMesh));
            out["num_duplicated_points"] = result.mNumDuplicatedPoints;
            out["num_cohesive_cells"] = result.mNumCohesiveCells;
            return out;
        },
        py::arg("mesh"), py::arg("side"), py::arg("add_cohesive") = false);

    // Pass/fail thresholds over compute_quality's per-cell metrics. `thresholds`
    // is a list of {metric, min?, max?, max_fraction?}. See
    // operations/quality_gate.hpp.
    m.def(
        "check_quality",
        [](py::object pymesh, py::list thresholds, std::int64_t max_inverted,
           std::int64_t max_degenerate) {
            meshioplusplus::QualityGateOptions options;
            const double nan = std::numeric_limits<double>::quiet_NaN();
            for (py::handle h : thresholds) {
                py::dict d = py::reinterpret_borrow<py::dict>(h);
                meshioplusplus::QualityThreshold t;
                t.mMetric = d["metric"].cast<std::string>();
                t.mMin = d.contains("min") && !d["min"].is_none() ? d["min"].cast<double>() : nan;
                t.mMax = d.contains("max") && !d["max"].is_none() ? d["max"].cast<double>() : nan;
                if (d.contains("max_fraction") && !d["max_fraction"].is_none())
                    t.mMaxFraction = d["max_fraction"].cast<double>();
                options.mThresholds.push_back(t);
            }
            options.mMaxInverted = max_inverted;
            options.mMaxDegenerate = max_degenerate;
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true, /*lenient_field_data=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            const meshioplusplus::QualityGateResult r =
                core_nogil([&] { return meshioplusplus::check_quality(cpp, options); });
            py::list checks;
            for (const meshioplusplus::QualityCheck& c : r.mChecks) {
                py::dict d;
                d["name"] = c.mName;
                d["metric"] = c.mMetric;
                d["min"] = c.mMin;
                d["max"] = c.mMax;
                d["max_fraction"] = c.mMaxFraction;
                d["evaluated"] = c.mEvaluated;
                d["violations"] = c.mViolations;
                d["fraction"] = c.mFraction;
                d["worst"] = c.mWorst;
                d["worst_cell"] = c.mWorstCell;
                d["passed"] = c.mPassed;
                checks.append(d);
            }
            py::dict out;
            out["passed"] = r.mPassed;
            out["num_cells"] = r.mReport.mNumCells;
            out["num_inverted"] = r.mReport.mNumInverted;
            out["num_degenerate"] = r.mReport.mNumDegenerate;
            out["checks"] = checks;
            return out;
        },
        py::arg("mesh"), py::arg("thresholds"), py::arg("max_inverted") = 0,
        py::arg("max_degenerate") = 0);

    m.def(
        "parse_quality_thresholds",
        [](const std::string& spec) {
            py::list out;
            for (const meshioplusplus::QualityThreshold& t :
                 meshioplusplus::parse_quality_thresholds(spec)) {
                py::dict d;
                d["metric"] = t.mMetric;
                d["min"] = std::isnan(t.mMin) ? py::object(py::none()) : py::float_(t.mMin);
                d["max"] = std::isnan(t.mMax) ? py::object(py::none()) : py::float_(t.mMax);
                d["max_fraction"] = t.mMaxFraction;
                out.append(d);
            }
            return out;
        },
        py::arg("spec"));

    // The (sampled) Hausdorff distance between two surfaces. See
    // operations/hausdorff.hpp.
    m.def(
        "hausdorff_distance",
        [](py::object pya, py::object pyb, std::int64_t face_samples, const std::string& region_a,
           const std::string& region_b, double grid_cell_size) {
            auto a_in = core_mesh_in(pya, /*allow_ragged=*/true, /*lenient_field_data=*/true);
            [[maybe_unused]] auto& refs_a = a_in.mRefs;
            auto& a = a_in.mMesh;
            auto b_in = core_mesh_in(pyb, /*allow_ragged=*/true, /*lenient_field_data=*/true);
            [[maybe_unused]] auto& refs_b = b_in.mRefs;
            auto& b = b_in.mMesh;
            meshioplusplus::HausdorffOptions options;
            options.mFaceSamples = face_samples;
            options.mRegionA = region_a;
            options.mRegionB = region_b;
            options.mGridCellSize = grid_cell_size;
            meshioplusplus::HausdorffResult r;
            {
                py::gil_scoped_release release;
                r = meshioplusplus::hausdorff_distance(a, b, options);
            }
            py::dict out;
            out["distance"] = r.mDistance;
            out["a_to_b"] = r.mAtoB;
            out["b_to_a"] = r.mBtoA;
            out["mean_a_to_b"] = r.mMeanAtoB;
            out["rms_a_to_b"] = r.mRmsAtoB;
            out["mean_b_to_a"] = r.mMeanBtoA;
            out["rms_b_to_a"] = r.mRmsBtoA;
            out["num_samples_a"] = r.mNumSamplesA;
            out["num_samples_b"] = r.mNumSamplesB;
            out["worst_point_a"] =
                py::make_tuple(r.mWorstPointA[0], r.mWorstPointA[1], r.mWorstPointA[2]);
            out["worst_point_b"] =
                py::make_tuple(r.mWorstPointB[0], r.mWorstPointB[1], r.mWorstPointB[2]);
            return out;
        },
        py::arg("a"), py::arg("b"), py::arg("face_samples") = 0, py::arg("region_a") = "",
        py::arg("region_b") = "", py::arg("grid_cell_size") = 0.0);

    // Region set algebra and bookkeeping. `edits` is a list of dicts
    // {op, inputs: [{name, kind?, dim?, tag?}], output?, dim?, tag?,
    // keep_inputs?}. See operations/region_ops.hpp.
    m.def(
        "edit_regions",
        [](py::object pymesh, py::list edits) {
            auto selector = [](py::handle h) {
                meshioplusplus::RegionSelector s;
                if (py::isinstance<py::str>(h)) {
                    s.mName = h.cast<std::string>();
                    return s;
                }
                py::dict d = py::reinterpret_borrow<py::dict>(h);
                s.mName = d["name"].cast<std::string>();
                if (d.contains("kind") && !d["kind"].is_none())
                    s.mKind = static_cast<std::int32_t>(
                        meshioplusplus::region_kind_from_name(d["kind"].cast<std::string>()));
                if (d.contains("dim") && !d["dim"].is_none())
                    s.mDim = d["dim"].cast<std::int64_t>();
                if (d.contains("tag") && !d["tag"].is_none())
                    s.mTag = d["tag"].cast<std::int64_t>();
                return s;
            };
            std::vector<meshioplusplus::RegionEdit> list;
            for (py::handle h : edits) {
                py::dict d = py::reinterpret_borrow<py::dict>(h);
                meshioplusplus::RegionEdit e;
                e.mOp = meshioplusplus::region_op_from_name(d["op"].cast<std::string>());
                for (py::handle in : d["inputs"])
                    e.mInputs.push_back(selector(in));
                if (d.contains("output") && !d["output"].is_none())
                    e.mOutputName = d["output"].cast<std::string>();
                if (d.contains("dim") && !d["dim"].is_none())
                    e.mOutputDim = d["dim"].cast<std::int64_t>();
                if (d.contains("tag") && !d["tag"].is_none())
                    e.mOutputTag = d["tag"].cast<std::int64_t>();
                if (d.contains("keep_inputs"))
                    e.mKeepInputs = d["keep_inputs"].cast<bool>();
                list.push_back(std::move(e));
            }
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            return meshioplusplus_py::mesh_to_py(
                core_nogil([&] { return meshioplusplus::edit_regions(cpp, list); }));
        },
        py::arg("mesh"), py::arg("edits"));

    // Periodic node pairs between two regions under an affine transform. See
    // operations/periodic.hpp.
    m.def(
        "match_periodic_nodes",
        [](py::object pymesh, py::dict slave, py::dict master, std::vector<double> matrix,
           double atol, bool require_complete) {
            auto selector = [](const py::dict& d) {
                meshioplusplus::RegionSelector s;
                s.mName = d["name"].cast<std::string>();
                if (d.contains("kind") && !d["kind"].is_none())
                    s.mKind = static_cast<std::int32_t>(
                        meshioplusplus::region_kind_from_name(d["kind"].cast<std::string>()));
                if (d.contains("dim") && !d["dim"].is_none())
                    s.mDim = d["dim"].cast<std::int64_t>();
                if (d.contains("tag") && !d["tag"].is_none())
                    s.mTag = d["tag"].cast<std::int64_t>();
                return s;
            };
            if (matrix.size() != 16)
                throw std::invalid_argument(
                    "meshio++: match_periodic_nodes: the transform must be 16 numbers (a "
                    "row-major 4x4 matrix)");
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true, /*lenient_field_data=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::PeriodicOptions options;
            options.mTransform = meshioplusplus::transform_from_matrix(matrix.data());
            options.mAtol = atol;
            options.mRequireComplete = require_complete;
            const meshioplusplus::RegionSelector slave_selector = selector(slave);
            const meshioplusplus::RegionSelector master_selector = selector(master);
            meshioplusplus::PeriodicPairs r = core_nogil([&] {
                return meshioplusplus::match_periodic_nodes(cpp, slave_selector, master_selector,
                                                            options);
            });
            py::dict out;
            out["slave"] = meshioplusplus_py::numpy_from_ndarray(std::move(r.mSlave));
            out["master"] = meshioplusplus_py::numpy_from_ndarray(std::move(r.mMaster));
            out["unmatched"] = meshioplusplus_py::numpy_from_ndarray(std::move(r.mUnmatched));
            out["num_fixed"] = r.mNumFixed;
            out["max_residual"] = r.mMaxResidual;
            return out;
        },
        py::arg("mesh"), py::arg("slave"), py::arg("master"), py::arg("matrix"),
        py::arg("atol") = 1e-8, py::arg("require_complete") = true);
}

}  // namespace meshioplusplus_py
