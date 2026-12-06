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
/**
 * @file main.cpp
 * @brief Standalone native command-line interface for meshio++.
 *
 * A Python-free CLI over `meshioplusplus_core_obj`: it mirrors the verb set of
 * the Python console script (`src/python/meshioplusplus/_cli/`) but links only the C++
 * core, so it builds and runs without Python or pybind11. Format dispatch reuses
 * the shared registry (`registry.hpp`); the per-format binary/ASCII/compression
 * variants call the format writer free functions directly (the registry bakes a
 * single default per format and cannot express those flags); operation verbs use
 * the backend-agnostic operations layer (`operations/*.hpp`).
 *
 * Point/cell sets use region-backed membership; `convert -s/-d` converts
 * between those memberships and scalar integer data through the uniform API.
 */

// System includes
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <iterator>
#include <map>
#include <set>
#include <cstring>
#include <utility>
#include <exception>
#include <filesystem>
#include <iostream>
#include <optional>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <unordered_map>
#include <unordered_set>
#include <vector>

// Project includes
#include "meshioplusplus/detail/fast_number.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/ndarray.hpp"
#include "meshioplusplus/formats/pvtp.hpp"
#include "meshioplusplus/formats/pvtu.hpp"
#include "meshioplusplus/registry.hpp"
#include "meshioplusplus/write_options.hpp"

#include "polyscope_view.hpp"
#include "terminal.hpp"
#include "view_payload.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/operations/partition.hpp"
#include "meshioplusplus/operations/pipeline.hpp"
#include "meshioplusplus/operations/quality.hpp"
#include "meshioplusplus/operations/refine.hpp"
#include "meshioplusplus/operations/reorder.hpp"
#include "meshioplusplus/operations/sequence.hpp"
#include "meshioplusplus/operations/data_average.hpp"
#include "meshioplusplus/operations/data_calc.hpp"
#include "meshioplusplus/operations/data_common.hpp"
#include "meshioplusplus/operations/data_condition.hpp"
#include "meshioplusplus/operations/tensor_invariants.hpp"
#include "meshioplusplus/operations/data_info.hpp"
#include "meshioplusplus/operations/data_integrate.hpp"
#include "meshioplusplus/region.hpp"
#include "meshioplusplus/operations/data_manage.hpp"
#include "meshioplusplus/formats/med.hpp"
#include "meshioplusplus/formats/openfoam.hpp"
#include "meshioplusplus/operations/decimate.hpp"
#include "meshioplusplus/operations/decimate_volume.hpp"
#include "meshioplusplus/operations/mmg.hpp"
#include "meshioplusplus/operations/remesh.hpp"
#include "meshioplusplus/operations/remesh_volume.hpp"
#include "meshioplusplus/operations/optimize_volume.hpp"
#include "meshioplusplus/operations/adapt_volume.hpp"
#include "meshioplusplus/operations/conservative_interpolate.hpp"
#include "meshioplusplus/operations/diff.hpp"
#include "meshioplusplus/operations/interpolate.hpp"
#include "meshioplusplus/operations/merge.hpp"
#include "meshioplusplus/operations/merge_partitions.hpp"
#include "meshioplusplus/operations/isosurface.hpp"
#include "meshioplusplus/operations/voxelize.hpp"
#include "meshioplusplus/operations/primitives.hpp"
#include "meshioplusplus/operations/octree.hpp"
#include "meshioplusplus/operations/mesh_cad.hpp"
#include "meshioplusplus/operations/boundary_layer.hpp"
#include "meshioplusplus/operations/extrude.hpp"
#include "meshioplusplus/operations/mirror.hpp"
#include "meshioplusplus/operations/tetrahedralize.hpp"
#include "meshioplusplus/operations/project_to_cad.hpp"
#include "meshioplusplus/operations/octree_mesh.hpp"
#include "meshioplusplus/operations/error.hpp"
#include "meshioplusplus/operations/error_size.hpp"
#include "meshioplusplus/operations/gradient.hpp"
#include "meshioplusplus/operations/hessian.hpp"
#include "meshioplusplus/operations/slice.hpp"
#include "meshioplusplus/operations/surface.hpp"
#include "meshioplusplus/operations/smooth.hpp"
#include "meshioplusplus/operations/bake_texture.hpp"
#include "meshioplusplus/operations/detect.hpp"
#include "meshioplusplus/operations/sniff.hpp"
#include "meshioplusplus/operations/transform.hpp"
#include "meshioplusplus/operations/clean.hpp"
#include "meshioplusplus/operations/convert_cells.hpp"
#include "meshioplusplus/operations/curvature.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "meshioplusplus/operations/check_conformity.hpp"
#include "meshioplusplus/operations/check_tetrahedra.hpp"
#include "meshioplusplus/operations/find_intersections.hpp"
#include "meshioplusplus/operations/thickness.hpp"
#include "meshioplusplus/operations/deviation.hpp"
#include "meshioplusplus/operations/colorize.hpp"
#include "meshioplusplus/operations/feature_edges.hpp"
#include "meshioplusplus/operations/fit_cad.hpp"
#include "meshioplusplus/providers.hpp"
#include "meshioplusplus/formats/cad_json.hpp"
#include "meshioplusplus/formats/iges.hpp"
#include "meshioplusplus/formats/step.hpp"
#include "meshioplusplus/operations/fit_primitives.hpp"
#include "meshioplusplus/operations/refine_patches.hpp"
#include "meshioplusplus/formats/mfem.hpp"
#include "meshioplusplus/operations/iga.hpp"
#include "meshioplusplus/operations/segment.hpp"
#include "meshioplusplus/operations/select.hpp"
#include "meshioplusplus/operations/interfaces.hpp"
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/operations/hausdorff.hpp"
#include "meshioplusplus/operations/normals.hpp"
#include "meshioplusplus/detail/length_unit.hpp"
#include "meshioplusplus/operations/adjacency.hpp"
#include "meshioplusplus/operations/coordinates.hpp"
#include "meshioplusplus/operations/hull.hpp"
#include "meshioplusplus/operations/cast_rays.hpp"
#include "meshioplusplus/operations/filter_points.hpp"
#include "meshioplusplus/operations/locate_points.hpp"
#include "meshioplusplus/operations/mass_properties.hpp"
#include "meshioplusplus/operations/point_normals.hpp"
#include "meshioplusplus/operations/reconstruct_surface.hpp"
#include "meshioplusplus/operations/remesh_quads.hpp"
#include "meshioplusplus/operations/cut.hpp"
#include "meshioplusplus/operations/registration.hpp"
#include "meshioplusplus/operations/auto_align.hpp"
#include "meshioplusplus/operations/fit_curves.hpp"
#include "meshioplusplus/operations/silhouette.hpp"
#include "meshioplusplus/operations/measure.hpp"
#include "meshioplusplus/operations/remove_islands.hpp"
#include "meshioplusplus/operations/flip_normals.hpp"
#include "meshioplusplus/operations/clip.hpp"
#include "meshioplusplus/operations/offset_surface.hpp"
#include "meshioplusplus/operations/constrain_primitives.hpp"
#include "meshioplusplus/operations/fit_cad_loop.hpp"
#include "meshioplusplus/operations/profile_solid.hpp"
#include "meshioplusplus/operations/eigenmodes.hpp"
#include "meshioplusplus/operations/morph.hpp"
#include "meshioplusplus/operations/untangle.hpp"
#include "meshioplusplus/operations/metric.hpp"
#include "meshioplusplus/operations/geodesic.hpp"
#include "meshioplusplus/operations/streamlines.hpp"
#include "meshioplusplus/operations/parameterize.hpp"
#include "meshioplusplus/operations/periodic.hpp"
#include "meshioplusplus/operations/quality_gate.hpp"
#include "meshioplusplus/operations/region_ops.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/operations/render.hpp"
#include "meshioplusplus/operations/repair.hpp"
#include "meshioplusplus/operations/shrinkwrap.hpp"
#include "meshioplusplus/operations/sobolev_deform.hpp"
#include "meshioplusplus/operations/crop.hpp"
#include "meshioplusplus/operations/split.hpp"
#include "meshioplusplus/operations/stats.hpp"
#include "meshioplusplus/operations/agglomerate.hpp"
#include "meshioplusplus/operations/subdivide.hpp"
#include "meshioplusplus/operations/tessellate.hpp"
#include "meshioplusplus/operations/tet_poly.hpp"
#include "meshioplusplus/operations/undo_green.hpp"
#include "meshioplusplus/operations/subdivide_surface.hpp"
#include "meshioplusplus/operations/units.hpp"
#include "meshioplusplus/operations/mesh_boolean.hpp"
// Per-format writers for the ASCII/binary/compress variants (the registry bakes
// one default each, so these are called directly).
#include "meshioplusplus/formats/ansys.hpp"
#include "meshioplusplus/formats/flac3d.hpp"
#include "meshioplusplus/formats/gmsh.hpp"
#include "meshioplusplus/formats/pcd.hpp"
#include "meshioplusplus/formats/ply.hpp"
#include "meshioplusplus/formats/stl.hpp"
#include "meshioplusplus/formats/gltf.hpp"
#include "meshioplusplus/formats/svg.hpp"
#include "meshioplusplus/formats/tikz.hpp"
#include "meshioplusplus/formats/vtk.hpp"
#include "meshioplusplus/formats/vtp.hpp"
#include "meshioplusplus/formats/vtu.hpp"
#include "meshioplusplus/formats/xdmf.hpp"
#ifdef MESHIOPLUSPLUS_HAS_HDF5
#include "meshioplusplus/formats/cgns.hpp"
#include "meshioplusplus/formats/h5m.hpp"
#endif

#ifndef MESHIOPLUSPLUS_CLI_VERSION
#define MESHIOPLUSPLUS_CLI_VERSION "unknown"
#endif

// CLI-private
#include "json_out.hpp"
#include "render_args.hpp"
#include "tui/loop.hpp"
#include "tui/series.hpp"
namespace {

using meshioplusplus::DType;
using meshioplusplus::Mesh;
using meshioplusplus::NDArray;
using meshioplusplus::ReadError;
using meshioplusplus::WriteError;

// --------------------------------------------------------------------------
// Small argument parser
// --------------------------------------------------------------------------

using meshioplusplus::cli::cli_color_depth;
using meshioplusplus::cli::cli_color_values;
using meshioplusplus::cli::cli_opt_spec;
using meshioplusplus::cli::cli_parse;
using meshioplusplus::cli::cli_parsed;
using meshioplusplus::cli::cli_render_options;
using meshioplusplus::cli::cli_specs;
using meshioplusplus::cli::cli_text_encoding;
using meshioplusplus::cli::color_flag_specs;
using meshioplusplus::cli::has_flag;
using meshioplusplus::cli::has_opt;
using meshioplusplus::cli::input_flag_specs;
using meshioplusplus::cli::io_flag_specs;
using meshioplusplus::cli::opt_value;
using meshioplusplus::cli::opt_values;
using meshioplusplus::cli::render_flag_specs;
using meshioplusplus::cli::report_flag_specs;

// --------------------------------------------------------------------------
// Format dispatch (mirrors bindings/c / bindings/wasm)
// --------------------------------------------------------------------------

std::string compiled_out_hint(const std::string& rFormat) {
    const char* dep = meshioplusplus::registry_compiled_out(rFormat);
    if (dep)
        return " (format '" + rFormat + "' is not available in this build; requires " + dep + ")";
    return "";
}

Mesh read_mesh_cli(const std::string& rPath, const std::string& rFormat,
                   const meshioplusplus::ReadOptions& rOpts = {}) {
    std::string fmt;
    try {
        fmt = meshioplusplus::resolve_format(rPath, rFormat);
    } catch (const ReadError&) {
        fmt = meshioplusplus::sniff_format(rPath);
        if (fmt.empty())
            throw;
    }
    if (!meshioplusplus::registry_readers().count(fmt) &&
        !meshioplusplus::registry_reader_supports_options(fmt))
        throw ReadError("no reader for format '" + fmt + "'" + compiled_out_hint(fmt));
    // registry_read honours the options where the format supports them and
    // falls back to a full read where it does not.
    return meshioplusplus::registry_read(rPath, fmt, rOpts);
}

void write_mesh_cli(const std::string& rPath, const Mesh& rMesh, const std::string& rFormat) {
    std::string fmt = meshioplusplus::resolve_write_format(rPath, rFormat);
    const auto& writers = meshioplusplus::registry_writers();
    auto it = writers.find(fmt);
    if (it == writers.end())
        throw WriteError("no writer for format '" + fmt + "'" + compiled_out_hint(fmt));
    it->second(rPath, rMesh);
}

/// Write `rMesh` in the ASCII (`binary=false`) or binary (`binary=true`) variant
/// of `rFormat`, bypassing the registry's baked-in default. Returns false when
/// the format has no such variant (the caller reports the error).
bool write_binary_variant(const std::string& rPath, const Mesh& rMesh, const std::string& rFormat,
                          bool binary, const std::string& rFloatFmt) {
    meshioplusplus::WriteOptions opts;
    opts.mEncoding =
        binary ? meshioplusplus::WriteEncoding::Binary : meshioplusplus::WriteEncoding::Ascii;
    // Only pass the float format to a writer that takes one: `--float-format`
    // on a format without one has always been ignored rather than rejected,
    // and registry_write_supports() would now turn that into an error.
    std::string why;
    meshioplusplus::WriteOptions probe;
    probe.mFloatFormat = ".16e";
    if (!rFloatFmt.empty() && meshioplusplus::registry_write_supports(rFormat, probe, why))
        opts.mFloatFormat = rFloatFmt;

    if (!meshioplusplus::registry_write_supports(rFormat, opts, why))
        return false;
    meshioplusplus::registry_write_ex(rPath, rMesh, rFormat, opts);
    return true;
}

/// Rewrite a PCD file in place with the `data` encoding, at the mesh's own coordinate precision:
/// the in-place verbs (`ascii`, `binary`, `compress`, `decompress`) must not narrow a float64
/// cloud, unlike `convert`, whose default is PCL's float32.
void write_pcd_in_place(const std::string& rPath, const Mesh& rMesh, meshioplusplus::PcdData data) {
    meshioplusplus::write_pcd(rPath, rMesh, data,
                              rMesh.Points().Dtype() == meshioplusplus::DType::Float64);
}

/// The formats `--color-by` applies to. Everything else errors rather than
/// silently ignoring the flags.
bool cli_is_colorable_format(const std::string& rFormat) {
    return rFormat == "svg" || rFormat == "tikz" || rFormat == "gltf";
}

/// Write `rMesh` as a data-coloured SVG/TikZ figure, bypassing the registry
/// (whose `(path, mesh)` writer lambdas cannot carry parameters) exactly as
/// `write_binary_variant` above does for the ASCII/binary variants. Every
/// pre-camera and camera argument keeps the writer's own default.
/// Returns false when the format has no coloured variant.
bool write_colored_variant(const std::string& rPath, const Mesh& rMesh, const std::string& rFormat,
                           const std::string& rColorBy, const std::optional<int>& rComponent,
                           const std::string& rCmap, const std::optional<double>& rVMin,
                           const std::optional<double>& rVMax, const std::string& rNanColor,
                           bool colorbar) {
    if (rFormat == "svg") {
        meshioplusplus::SvgWriteOptions opts;
        opts.mColoring = {rColorBy, rComponent, rCmap,
                          rVMin,    rVMax,      rNanColor.empty() ? "#808080" : rNanColor,
                          colorbar};
        meshioplusplus::write_svg(rPath, rMesh, opts);
    } else if (rFormat == "tikz") {
        meshioplusplus::TikzWriteOptions opts;
        opts.mColoring = {rColorBy, rComponent, rCmap,
                          rVMin,    rVMax,      rNanColor.empty() ? "gray" : rNanColor,
                          colorbar};
        meshioplusplus::write_tikz(rPath, rMesh, opts);
    } else {
        return false;
    }
    return true;
}

// --------------------------------------------------------------------------
// Helpers
// --------------------------------------------------------------------------

std::string file_size_mb(const std::string& rPath) {
    std::error_code ec;
    auto n = std::filesystem::file_size(rPath, ec);
    double mb = ec ? 0.0 : static_cast<double>(n) / (1024.0 * 1024.0);
    char buf[64];
    meshioplusplus::detail::snprintf_c(buf, sizeof(buf), "%.2f MB", mb);
    return buf;
}

/// Invoke `f(v)` for every element of an integer connectivity array as int64.
template <class F>
void each_conn_value(const NDArray& rArr, F&& f) {
    std::size_t n = rArr.Size();
    switch (rArr.Dtype()) {
        case DType::Int64:
            for (std::size_t i = 0; i < n; ++i)
                f(static_cast<std::int64_t>(rArr.As<std::int64_t>()[i]));
            break;
        case DType::Int32:
            for (std::size_t i = 0; i < n; ++i)
                f(static_cast<std::int64_t>(rArr.As<std::int32_t>()[i]));
            break;
        case DType::UInt64:
            for (std::size_t i = 0; i < n; ++i)
                f(static_cast<std::int64_t>(rArr.As<std::uint64_t>()[i]));
            break;
        case DType::UInt32:
            for (std::size_t i = 0; i < n; ++i)
                f(static_cast<std::int64_t>(rArr.As<std::uint32_t>()[i]));
            break;
        default:
            break;  // non-integer connectivity: skip the diagnostic
    }
}

/// Iterate every node index referenced by a cell block (rectangular or ragged).
template <class CellView, class F>
void each_block_index(const CellView& rCv, F&& f) {
    if (!rCv.IsRagged()) {
        each_conn_value(rCv.Conn(), f);
        return;
    }
    for (std::size_t c = 0; c < rCv.NumCells(); ++c) {
        if (rCv.IsPolyhedron()) {
            for (std::size_t face = 0; face < rCv.NumFaces(c); ++face) {
                auto [ptr, len] = rCv.Face(c, face);
                for (std::size_t k = 0; k < len; ++k)
                    f(ptr[k]);
            }
        } else {
            const std::int64_t* ptr = rCv.Row(c);
            std::size_t len = rCv.RowSize(c);
            for (std::size_t k = 0; k < len; ++k)
                f(ptr[k]);
        }
    }
}

std::string join(const std::vector<std::string>& rNames) {
    std::string out;
    for (std::size_t i = 0; i < rNames.size(); ++i) {
        if (i)
            out += ", ";
        out += rNames[i];
    }
    return out;
}

// --------------------------------------------------------------------------
// Verbs
// --------------------------------------------------------------------------

const char* kVersionText = "meshio++ " MESHIOPLUSPLUS_CLI_VERSION
                           " [C++ native]\n"
                           "Copyright (c) 2015-2021 Nico Schlomer et al. (as meshio)\n"
                           "Copyright (c) 2025 Vicente Mataix Ferrandiz\n"
                           "Copyright (c) 2026 the meshio++ contributors";

/// "a,b" -> {"a", "b"}, skipping empty entries.
std::vector<std::string> data_split_names(const std::string& rValue) {
    std::vector<std::string> out;
    std::size_t start = 0;
    while (start <= rValue.size()) {
        const std::size_t comma = rValue.find(',', start);
        const std::size_t end = comma == std::string::npos ? rValue.size() : comma;
        std::string part = rValue.substr(start, end - start);
        // trim
        const std::size_t b = part.find_first_not_of(" \t");
        const std::size_t e = part.find_last_not_of(" \t");
        if (b != std::string::npos)
            out.push_back(part.substr(b, e - b + 1));
        if (comma == std::string::npos)
            break;
        start = comma + 1;
    }
    return out;
}

// ---- JSON shapes shared with the Python CLI (tests/python/test_cli_json.py) --

void cli_regions_json(meshioplusplus::cli::JsonOut& rJson, const std::string& rName,
                      meshioplusplus::RegionKind Kind, int Dim, std::int64_t Tag,
                      std::size_t NumEntries) {
    rJson.BeginObject();
    rJson.Field("name", rName);
    rJson.Field("kind", meshioplusplus::region_kind_name(Kind));
    rJson.Field("dim", Dim);
    rJson.Field("tag", Tag);
    rJson.Field("num_entries", NumEntries);
    rJson.EndObject();
}

// Sets @p rOut from value-option @p pName when it was given, parsed the way
// the verb always parsed it (`stod_c`, `std::stoll`, `std::stoi`, or the text
// itself); an absent option leaves @p rOut as it was.
template <class T>
void cli_opt_double(const cli_parsed& rP, const char* pName, T& rOut) {
    if (has_opt(rP, pName))
        rOut = meshioplusplus::detail::stod_c(opt_value(rP, pName));
}
template <class T>
void cli_opt_int64(const cli_parsed& rP, const char* pName, T& rOut) {
    if (has_opt(rP, pName))
        rOut = std::stoll(opt_value(rP, pName));
}
template <class T>
void cli_opt_int(const cli_parsed& rP, const char* pName, T& rOut) {
    if (has_opt(rP, pName))
        rOut = std::stoi(opt_value(rP, pName));
}
template <class T>
void cli_opt_string(const cli_parsed& rP, const char* pName, T& rOut) {
    if (has_opt(rP, pName))
        rOut = opt_value(rP, pName);
}

// One "<prefix><warning>" line per warning on @p rOs.
void cli_print_warnings(std::ostream& rOs, const char* pPrefix,
                        const std::vector<std::string>& rWarnings) {
    for (const std::string& w : rWarnings)
        rOs << pPrefix << w << "\n";
}

void cli_names_json(meshioplusplus::cli::JsonOut& rJson, const char* pKey,
                    const std::vector<std::string>& rNames) {
    rJson.Key(pKey);
    rJson.BeginArray();
    for (const std::string& n : rNames)
        rJson.String(n);
    rJson.EndArray();
}

// adapt_volume's report as JSON fields (every one but the timings, which
// differ from run to run), shared by adapt-volume and octree-mesh --post-adapt.
void cli_adapt_volume_json(meshioplusplus::cli::JsonOut& rJson,
                           const meshioplusplus::AdaptVolumeResult& rR) {
    rJson.Field("num_tets_before", rR.mNumTetsBefore);
    rJson.Field("num_tets_after", rR.mNumTetsAfter);
    rJson.Field("num_points_before", rR.mNumPointsBefore);
    rJson.Field("num_points_after", rR.mNumPointsAfter);
    rJson.Field("num_collapsed", rR.mNumCollapsed);
    rJson.Field("num_split", rR.mNumSplit);
    rJson.Field("num_swapped", rR.mNumSwapped);
    rJson.Field("num_smoothed", rR.mNumSmoothed);
    rJson.Field("num_rejected_by_link", rR.mNumRejectedByLink);
    rJson.Field("num_rejected_by_inversion", rR.mNumRejectedByInversion);
    rJson.Field("num_rejected_by_quality", rR.mNumRejectedByQuality);
    rJson.Field("num_rejected_by_length", rR.mNumRejectedByLength);
    rJson.Field("num_rejected_by_class", rR.mNumRejectedByClass);
    rJson.Field("num_rejected_by_hausdorff", rR.mNumRejectedByHausdorff);
    rJson.Field("num_rejected_by_normal", rR.mNumRejectedByNormal);
    rJson.Field("num_corners", rR.mNumCorners);
    rJson.Field("num_ridge_vertices", rR.mNumRidgeVertices);
    rJson.Field("num_chains", rR.mNumChains);
    rJson.Field("num_patches", rR.mNumPatches);
    rJson.Field("iterations", rR.mIterations);
    rJson.Field("min_dihedral_before", rR.mMinDihedralBefore);
    rJson.Field("min_dihedral_after", rR.mMinDihedralAfter);
    rJson.Field("max_dihedral_before", rR.mMaxDihedralBefore);
    rJson.Field("max_dihedral_after", rR.mMaxDihedralAfter);
    rJson.Field("mean_quality_before", rR.mMeanQualityBefore);
    rJson.Field("mean_quality_after", rR.mMeanQualityAfter);
    rJson.Field("max_boundary_deviation", rR.mMaxBoundaryDeviation);
    rJson.Field("hmin", rR.mHmin);
    rJson.Field("hmax", rR.mHmax);
    rJson.Field("hausd", rR.mHausd);
    rJson.Field("volume_before", rR.mVolumeBefore);
    rJson.Field("volume_after", rR.mVolumeAfter);
    rJson.Key("region_volume_change");
    rJson.BeginObject();
    for (const auto& [label, dv] : rR.mRegionVolumeChange)
        rJson.Field(label, dv);
    rJson.EndObject();
    cli_names_json(rJson, "warnings", rR.mWarnings);
}

/// A row-major 4x4 matrix as four rows of four numbers.
void cli_matrix_json(meshioplusplus::cli::JsonOut& rJson, const char* pKey,
                     const std::array<double, 16>& rM) {
    rJson.Key(pKey);
    rJson.BeginArray();
    for (int row = 0; row < 4; ++row) {
        rJson.BeginArray();
        for (int col = 0; col < 4; ++col)
            rJson.Number(rM[static_cast<std::size_t>(4 * row + col)]);
        rJson.EndArray();
    }
    rJson.EndArray();
}

/// A number list as a JSON array.
void cli_numbers_json(meshioplusplus::cli::JsonOut& rJson, const char* pKey,
                      const std::vector<double>& rV) {
    rJson.Key(pKey);
    rJson.BeginArray();
    for (const double v : rV)
        rJson.Number(v);
    rJson.EndArray();
}

/// `find_symmetry_plane`'s report, the keys of the Python CLI's.
void cli_symmetry_json(meshioplusplus::cli::JsonOut& rJson,
                       const meshioplusplus::SymmetryPlaneResult& rR) {
    rJson.BeginObject();
    rJson.Field("rms", rR.mRms);
    rJson.Field("share", rR.mShare);
    rJson.Field("tolerance", rR.mTolerance);
    cli_numbers_json(rJson, "origin", {rR.mOrigin.begin(), rR.mOrigin.end()});
    cli_numbers_json(rJson, "normal", {rR.mNormal.begin(), rR.mNormal.end()});
    cli_numbers_json(rJson, "candidate_rms", rR.mCandidateRms);
    rJson.Field("chosen_candidate", rR.mChosenCandidate);
    cli_names_json(rJson, "warnings", rR.mWarnings);
    rJson.EndObject();
}

// `info --fast --json`: the keys of the Python `read_metadata` dict.
void cli_metadata_json(meshioplusplus::cli::JsonOut& rJson,
                       const meshioplusplus::MeshMetadata& rMeta) {
    std::size_t ncells = 0;
    for (const auto& b : rMeta.mCellBlocks)
        ncells += b.mNumCells;
    rJson.BeginObject();
    rJson.Field("num_points", rMeta.mNumPoints);
    rJson.Field("point_dim", rMeta.mPointDim);
    rJson.Field("num_cells", ncells);
    rJson.Key("cell_blocks");
    rJson.BeginArray();
    for (const auto& b : rMeta.mCellBlocks) {
        rJson.BeginObject();
        rJson.Field("type", b.mType);
        rJson.Field("num_cells", b.mNumCells);
        rJson.Field("nodes_per_cell", b.mNodesPerCell);
        rJson.Field("ragged", b.mRagged);
        rJson.EndObject();
    }
    rJson.EndArray();
    cli_names_json(rJson, "point_data_names", rMeta.mPointDataNames);
    cli_names_json(rJson, "cell_data_names", rMeta.mCellDataNames);
    cli_names_json(rJson, "field_data_names", rMeta.mFieldDataNames);
    rJson.Field("fell_back_to_full_read", rMeta.mFellBackToFullRead);
    rJson.Field("format", rMeta.mFormat);
    rJson.Key("time_values");
    rJson.BeginArray();
    for (double t : rMeta.mTimeValues)
        rJson.Number(t);
    rJson.EndArray();
    cli_names_json(rJson, "provenance", rMeta.mProvenance);
    rJson.Field("provenance_recognised", rMeta.mProvenanceRecognised);
    if (rMeta.mHasBBox) {
        for (const auto& [key, v] :
             {std::pair<const char*, const double*>{"bbox_min", rMeta.mBBoxMin},
              {"bbox_max", rMeta.mBBoxMax}}) {
            rJson.Key(key);
            rJson.BeginArray();
            for (int k = 0; k < 3; ++k)
                rJson.Number(v[k]);
            rJson.EndArray();
        }
    }
    rJson.Key("regions");
    rJson.BeginArray();
    for (const auto& r : rMeta.mRegions)
        cli_regions_json(rJson, r.mName, r.mKind, r.mDim, r.mTag, r.mNumEntries);
    rJson.EndArray();
    rJson.EndObject();
}

// `info --json` after a full read: the Python CLI's `_mesh_summary`.
void cli_mesh_summary_json(meshioplusplus::cli::JsonOut& rJson, const Mesh& rMesh) {
    const std::int64_t n = static_cast<std::int64_t>(rMesh.NumPoints());
    std::size_t ncells = 0;
    bool consistent = true;
    std::vector<char> used(static_cast<std::size_t>(n), 0);
    for (const auto cb : rMesh.CellRange()) {
        ncells += cb.NumCells();
        each_block_index(cb, [&](std::int64_t v) {
            if (v > n)
                consistent = false;
            else if (v >= 0 && v < n)
                used[static_cast<std::size_t>(v)] = 1;
        });
    }
    rJson.BeginObject();
    rJson.Field("num_points", n);
    rJson.Field("point_dim", n ? rMesh.PointDim() : std::size_t{0});
    rJson.Field("num_cells", ncells);
    rJson.Key("cell_blocks");
    rJson.BeginArray();
    for (const auto cb : rMesh.CellRange()) {
        rJson.BeginObject();
        rJson.Field("type", std::string(cb.Type()));
        rJson.Field("num_cells", cb.NumCells());
        rJson.Field("nodes_per_cell", cb.IsRagged() ? std::size_t{0} : cb.NodesPerCell());
        rJson.Field("ragged", cb.IsRagged());
        rJson.EndObject();
    }
    rJson.EndArray();
    cli_names_json(rJson, "point_data_names", rMesh.PointDataNames());
    cli_names_json(rJson, "cell_data_names", rMesh.CellDataNames());
    cli_names_json(rJson, "field_data_names", rMesh.FieldDataNames());
    rJson.Key("regions");
    rJson.BeginArray();
    for (std::size_t i = 0; i < rMesh.NumRegions(); ++i) {
        const meshioplusplus::Region& r = rMesh.Region(i);
        cli_regions_json(rJson, r.mName, r.mKind, r.mDim, r.mTag, r.NumEntries());
    }
    rJson.EndArray();
    rJson.Field("consistent", consistent);
    rJson.Key("num_unused_points");
    if (consistent)
        rJson.Int(static_cast<std::int64_t>(std::count(used.begin(), used.end(), char{0})));
    else
        rJson.Null();
    rJson.EndObject();
}

/// The transient half of `convert`: fan-in, fan-out or N->N. Kept separate so
/// the single-file path above is physically untouched.
int convert_sequence(const cli_parsed& rParsed, const std::string& rInfile,
                     const std::string& rOutfile, const std::string& rInFmt,
                     const std::string& rOutFmt, const meshioplusplus::ReadOptions& rOpts,
                     bool Ascii, bool Appended, const std::string& rFloatFmt,
                     const std::vector<std::string>& rExtraInputs) {
    meshioplusplus::SequenceInput in;
    // A pre-expanded argv (`--input a --input b`) and a quoted pattern
    // ('out_*.vtu') must reach exactly the same code.
    if (!rExtraInputs.empty()) {
        in.mPaths.push_back(rInfile);
        for (const std::string& extra : rExtraInputs)
            in.mPaths.push_back(extra);
    } else if (rInfile.find('*') != std::string::npos || rInfile.find('?') != std::string::npos) {
        in.mPattern = rInfile;
    } else {
        in.mPaths.push_back(rInfile);
    }
    in.mFormat = rInFmt;
    in.mOptions = rOpts;
    if (has_opt(rParsed, "times"))
        for (const std::string& t : data_split_names(opt_value(rParsed, "times")))
            in.mTimes.push_back(meshioplusplus::detail::stod_c(t));
    in.mTimeFrom = meshioplusplus::sequence_time_from_name(opt_value(rParsed, "time-from"));

    meshioplusplus::SequenceOutput out;
    out.mPath = rOutfile;
    out.mFormat = rOutFmt;
    if (Ascii)
        out.mOptions.mEncoding = meshioplusplus::WriteEncoding::Ascii;
    if (Appended)
        out.mOptions.mEncoding = meshioplusplus::WriteEncoding::RawAppended;
    out.mOptions.mFloatFormat = rFloatFmt;

    const std::vector<meshioplusplus::SequenceEntry> entries = meshioplusplus::sequence_expand(in);
    const meshioplusplus::SequenceMode mode =
        meshioplusplus::sequence_resolve_mode(entries, out, meshioplusplus::SequenceMode::Auto);
    if (mode == meshioplusplus::SequenceMode::FanIn) {
        meshioplusplus::sequence_to_timeseries(in, out);
        if (has_flag(rParsed, "json")) {
            meshioplusplus::cli::JsonOut json(std::cout);
            json.BeginObject();
            json.Field("mode", "fan-in");
            json.Field("num_steps", entries.size());
            json.Field("num_files", std::int64_t{1});
            json.EndObject();
        } else {
            std::cout << "fan-in: " << entries.size() << " step(s) -> 1 file\n";
        }
        return 0;
    }
    // Sequence / fan-out: one output file per entry, through the shared driver.
    meshioplusplus::SequencePipeline pipeline;
    pipeline.mInput = in;
    pipeline.mOutput = out;
    meshioplusplus::run_sequence_pipeline(pipeline);
    const char* what = mode == meshioplusplus::SequenceMode::FanOut ? "fan-out" : "sequence";
    if (has_flag(rParsed, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("mode", what);
        json.Field("num_steps", entries.size());
        json.Field("num_files", entries.size());
        json.EndObject();
    } else {
        std::cout << what << ": " << entries.size() << " step(s) -> " << entries.size()
                  << " file(s)\n";
    }
    return 0;
}

// --heal and --sew-tolerance: how a STEP or IGES input is healed at read time.
meshioplusplus::CadReadOptions cli_cad_read_options(const cli_parsed& rP) {
    meshioplusplus::CadReadOptions cad;
    cad.mHeal = has_flag(rP, "heal");
    if (has_opt(rP, "sew-tolerance"))
        cad.mSewTolerance = meshioplusplus::detail::stod_c(opt_value(rP, "sew-tolerance"));
    return cad;
}

int cmd_convert(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"float-format", {"-f"}, true},
                                          {"ascii", {"-a"}, false},
                                          {"appended", {}, false},
                                          {"compression", {}, true},
                                          {"sets-to-int-data", {"-s"}, false},
                                          {"int-data-to-sets", {"-d"}, false},
                                          {"points-only", {}, false},
                                          {"arrays", {}, true},
                                          {"time-step", {}, true},
                                          {"mesh-name", {}, true},
                                          {"cloud", {}, true},
                                          {"piece", {}, true},
                                          {"lenient", {}, false},
                                          {"drop-ghosts", {}, false}},
                                         color_flag_specs(),
                                         {{"split-angle", {}, true},
                                          {"up-axis", {}, true},
                                          {"input", {}, true},
                                          {"times", {}, true},
                                          {"time-from", {}, true},
                                          {"sequence", {}, false},
                                          {"no-sequence", {}, false},
                                          {"heal", {}, false},
                                          {"sew-tolerance", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("convert requires exactly INFILE and OUTFILE");

    const std::string& infile = p.positionals[0];
    const std::string& outfile = p.positionals[1];
    std::string in_fmt = opt_value(p, "input-format");
    std::string out_fmt = opt_value(p, "output-format");
    std::string float_fmt = opt_value(p, "float-format");
    bool ascii = has_flag(p, "ascii");
    const bool appended = has_flag(p, "appended");
    if (ascii && appended)
        throw std::runtime_error("--ascii and --appended are mutually exclusive");

    // Selective read: --points-only drops every data array, --arrays keeps only
    // the named ones. Connectivity is kept either way, so the output is still a
    // usable mesh -- only the data is narrowed.
    meshioplusplus::ReadOptions opts;
    opts.mPointsOnly = has_flag(p, "points-only");
    if ((opts.mPointsOnly || has_opt(p, "arrays")) &&
        (has_flag(p, "sets-to-int-data") || has_flag(p, "int-data-to-sets")))
        throw std::invalid_argument("--points-only/--arrays cannot be combined with -s/-d");
    if (has_opt(p, "arrays")) {
        if (opts.mPointsOnly)
            throw std::runtime_error("--points-only and --arrays are mutually exclusive");
        opts.mDataArrays = data_split_names(opt_value(p, "arrays"));
    }
    // --time-step is not a narrowing option: no post-filter can recover a step
    // that was never read, so it goes to the reader or nowhere.
    cli_opt_int(p, "time-step", opts.mTimeStep);
    // --piece keeps one partition / composite block of a partitioned file (VTKHDF)
    // instead of the merged mesh. Like --time-step it cannot be emulated after the
    // fact, so it goes to the reader or fails there.
    if (has_opt(p, "piece")) {
        opts.mPiece = std::stoll(opt_value(p, "piece"));
        opts.mPieceSet = true;
    }
    // --lenient downgrades "this reader cannot represent construct X" to a
    // warning plus a skip. Not "ignore all errors": a malformed file still
    // fails. There is no Python fallback here, so this is what makes a
    // production .mdpa readable at all from the native CLI.
    opts.mLenient = has_flag(p, "lenient");
    // --drop-ghosts removes the ghost cells (halo) of a partitioned .pvtu/.pvtp/.pvd
    // and the points only they used; every other reader ignores it, like --lenient.
    if (has_flag(p, "drop-ghosts"))
        opts.mGhosts = meshioplusplus::GhostPolicy::Drop;

    // Transient sequences: a quoted glob, repeated --input, or a {step}/{index}
    // output. `--input` is read through the parser's `multi` map (added for the
    // `data` verbs) so a shell that already expanded a glob is served without
    // changing convert's two-positional shape.
    const std::vector<std::string>& extra_inputs = opt_values(p, "input");
    if (has_flag(p, "sequence") && has_flag(p, "no-sequence"))
        throw std::runtime_error("--sequence and --no-sequence are mutually exclusive");
    bool sequence = has_flag(p, "sequence");
    if (!has_flag(p, "no-sequence") && !sequence) {
        sequence = !extra_inputs.empty() || infile.find('*') != std::string::npos ||
                   infile.find('?') != std::string::npos ||
                   meshioplusplus::sequence_pattern_has_token(outfile);
        // A multi-step input aimed at a single-step output must not quietly
        // become step 0: route it here so the driver refuses by name. An
        // explicit --time-step IS a deliberate single-step selection.
        if (!sequence && !has_opt(p, "time-step") && !has_opt(p, "mesh-name") &&
            !has_opt(p, "cloud"))
            sequence = meshioplusplus::sequence_num_steps(infile, in_fmt) > 1;
    }
    if (sequence && (has_flag(p, "sets-to-int-data") || has_flag(p, "int-data-to-sets")))
        throw std::invalid_argument(
            "-s/-d are not available for a sequence; use the pipeline's Operations chain");
    if (has_opt(p, "mesh-name") && (sequence || opts.mPointsOnly || has_opt(p, "arrays")))
        throw std::invalid_argument(
            "--mesh-name cannot be combined with sequences or selective arrays");
    if (has_opt(p, "cloud") && (sequence || has_opt(p, "mesh-name")))
        throw std::invalid_argument("--cloud cannot be combined with sequences or --mesh-name");
    if (sequence && has_opt(p, "compression"))
        throw std::invalid_argument("--compression is not available for a sequence");
    if (sequence)
        return convert_sequence(p, infile, outfile, in_fmt, out_fmt, opts, ascii, appended,
                                float_fmt, extra_inputs);

    // Data-driven colouring (svg/tikz/gltf) and the glTF-only options. Validated
    // before the read so a bad flag combination fails immediately rather than
    // after loading a big mesh.
    const bool color = has_opt(p, "color-by");
    const bool gltf_flags = has_opt(p, "split-angle") || has_opt(p, "up-axis");
    std::string target_fmt;
    if (color || gltf_flags)
        target_fmt = meshioplusplus::resolve_write_format(outfile, out_fmt);
    if (gltf_flags && target_fmt != "gltf")
        throw std::runtime_error("--split-angle/--up-axis only apply to glTF output, not '" +
                                 target_fmt + "'");
    if (!color) {
        for (const char* flag : {"component", "cmap", "vmin", "vmax", "nan-color"})
            if (has_opt(p, flag))
                throw std::runtime_error(std::string("--") + flag + " requires --color-by");
        if (has_flag(p, "colorbar"))
            throw std::runtime_error("--colorbar requires --color-by");
    } else {
        if (!cli_is_colorable_format(target_fmt))
            throw std::runtime_error(
                "--color-by is only supported for svg/tikz/gltf output, not '" + target_fmt + "'");
        if (ascii || appended)
            throw std::runtime_error(std::string(ascii ? "--ascii" : "--appended") +
                                     " has no meaning for " + target_fmt + " output");
        if (target_fmt == "gltf" && has_flag(p, "colorbar"))
            throw std::runtime_error("--colorbar has no meaning for gltf output (svg/tikz only)");
    }

    // A B-rep (CAD JSON, or STEP/IGES through OpenCASCADE) converted to CAD
    // JSON keeps its NURBS faces, loops and edges rather than its sampling.
    std::optional<meshioplusplus::BrepInfo> brep;
    Mesh mesh = [&]() -> Mesh {
        if (has_opt(p, "cloud")) {
            if (!in_fmt.empty() && in_fmt != "openfoam")
                throw std::invalid_argument("--cloud is only supported for OpenFOAM inputs");
            return meshioplusplus::read_openfoam_cloud(infile, opt_value(p, "cloud"), opts);
        }
        if (!has_opt(p, "mesh-name")) {
            std::string from, to;
            try {
                from = meshioplusplus::resolve_format(infile, in_fmt);
                to = meshioplusplus::resolve_write_format(outfile, out_fmt);
            } catch (const std::exception&) {
            }
            const meshioplusplus::CadReadOptions cad = cli_cad_read_options(p);
            const bool healing = cad.mHeal || cad.mSewTolerance > 0.0;
            if (healing && from != "step" && from != "iges")
                throw std::invalid_argument("--heal/--sew-tolerance apply to STEP and IGES inputs");
            if (to == "cad_json" && (from == "cad_json" || from == "step" || from == "iges")) {
                brep.emplace();
                return from == "cad_json" ? meshioplusplus::read_cad_json(infile, *brep)
                       : from == "step"   ? meshioplusplus::read_step(infile, *brep, cad)
                                          : meshioplusplus::read_iges(infile, *brep, cad);
            }
            if (healing) {
                meshioplusplus::BrepInfo info;
                return from == "step" ? meshioplusplus::read_step(infile, info, cad)
                                      : meshioplusplus::read_iges(infile, info, cad);
            }
            return read_mesh_cli(infile, in_fmt, opts);
        }
        if (meshioplusplus::resolve_format(infile, in_fmt) != "med")
            throw std::invalid_argument("--mesh-name is only supported for MED inputs");
#ifdef MESHIOPLUSPLUS_HAS_HDF5
        meshioplusplus::MedInfo info;
        return meshioplusplus::read_med_named(infile, opt_value(p, "mesh-name"), info, opts);
#else
        throw std::runtime_error("MED named reads require HDF5");
#endif
    }();
    if (has_flag(p, "sets-to-int-data")) {
        mesh = meshioplusplus::sets_to_data(mesh, meshioplusplus::DataLocation::Point);
        mesh = meshioplusplus::sets_to_data(mesh, meshioplusplus::DataLocation::Cell);
    }
    if (has_flag(p, "int-data-to-sets")) {
        const auto points = mesh.PointDataNames();
        const auto cells = mesh.CellDataNames();
        for (const auto& key : points)
            mesh = meshioplusplus::data_to_sets(mesh, meshioplusplus::DataLocation::Point, key);
        for (const auto& key : cells)
            mesh = meshioplusplus::data_to_sets(mesh, meshioplusplus::DataLocation::Cell, key);
    }

    std::optional<int> component;
    std::optional<double> vmin;
    std::optional<double> vmax;
    if (color)
        cli_color_values(p, component, vmin, vmax);
    const std::string cmap = has_opt(p, "cmap") ? opt_value(p, "cmap") : "viridis";

    if (target_fmt == "gltf" && (color || gltf_flags)) {
        meshioplusplus::GltfWriteOptions gltf;
        cli_opt_double(p, "split-angle", gltf.mSplitAngle);
        if (has_opt(p, "up-axis"))
            gltf.mUpAxis = meshioplusplus::gltf_up_axis_from_name(opt_value(p, "up-axis"));
        if (color) {
            gltf.mColorBy = opt_value(p, "color-by");
            gltf.mComponent = component;
            gltf.mCmap = cmap;
            gltf.mVMin = vmin;
            gltf.mVMax = vmax;
            cli_opt_string(p, "nan-color", gltf.mNanColor);
        }
        meshioplusplus::write_gltf(outfile, mesh, gltf);
    } else if (color) {
        write_colored_variant(outfile, mesh, target_fmt, opt_value(p, "color-by"), component, cmap,
                              vmin, vmax, opt_value(p, "nan-color"), has_flag(p, "colorbar"));
    } else if (has_opt(p, "compression")) {
        // OpenFOAM's writeCompression: the registry's zlib codec gzips every
        // file of the case.
        const std::string fmt = meshioplusplus::resolve_format(outfile, out_fmt);
        if (opt_value(p, "compression") != "gzip")
            throw std::runtime_error("--compression: expected gzip, got '" +
                                     opt_value(p, "compression") + "'");
        if (fmt != "openfoam")
            throw std::runtime_error("--compression: format '" + fmt +
                                     "' has no gzipped variant here (only openfoam does)");
        if (appended)
            throw std::runtime_error("--compression and --appended are mutually exclusive");
        meshioplusplus::WriteOptions wopts;
        wopts.mCodec = meshioplusplus::detail::VtkCodec::Zlib;
        wopts.mCodecSet = true;
        if (ascii)
            wopts.mEncoding = meshioplusplus::WriteEncoding::Ascii;
        meshioplusplus::registry_write_ex(outfile, mesh, fmt, wopts);
    } else if (ascii) {
        std::string fmt = meshioplusplus::resolve_write_format(outfile, out_fmt);
        if (!write_binary_variant(outfile, mesh, fmt, /*binary=*/false, float_fmt))
            throw std::runtime_error("format '" + fmt + "' has no ASCII variant");
    } else if (appended) {
        std::string fmt = meshioplusplus::resolve_format(outfile, out_fmt);
        meshioplusplus::WriteOptions wopts;
        wopts.mEncoding = meshioplusplus::WriteEncoding::RawAppended;
        std::string why;
        if (!meshioplusplus::registry_write_supports(fmt, wopts, why))
            throw std::runtime_error("--appended: " + why);
        if (!float_fmt.empty())
            std::cerr << "note: --float-format only affects ASCII output (--ascii)\n";
        meshioplusplus::registry_write_ex(outfile, mesh, fmt, wopts);
    } else if (brep) {
        meshioplusplus::write_cad_json(outfile, mesh, *brep);
    } else {
        if (!float_fmt.empty())
            std::cerr << "note: --float-format only affects ASCII output (--ascii)\n";
        write_mesh_cli(outfile, mesh, out_fmt);
    }
    if (has_flag(p, "json")) {
        // The Python CLI's convert summary.
        std::size_t ncells = 0;
        for (const auto cb : mesh.CellRange())
            ncells += cb.NumCells();
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("input", infile);
        json.Field("output", outfile);
        json.Field("num_points", mesh.NumPoints());
        json.Field("num_cells", ncells);
        json.Key("cell_blocks");
        json.BeginArray();
        for (const auto cb : mesh.CellRange()) {
            json.BeginObject();
            json.Field("type", std::string(cb.Type()));
            json.Field("num_cells", cb.NumCells());
            json.EndObject();
        }
        json.EndArray();
        cli_names_json(json, "point_data_names", mesh.PointDataNames());
        cli_names_json(json, "cell_data_names", mesh.CellDataNames());
        cli_names_json(json, "field_data_names", mesh.FieldDataNames());
        json.Field("num_regions", mesh.NumRegions());
        json.EndObject();
    }
    return 0;
}

/// Print the header-only summary behind `info --fast`.
void print_metadata_summary(const meshioplusplus::MeshMetadata& rMeta) {
    std::cout << "<meshio++ mesh summary>\n";
    std::cout << "  Format: " << (rMeta.mFormat.empty() ? "unknown" : rMeta.mFormat) << "\n";
    std::cout << "  Number of points: " << rMeta.mNumPoints << "\n";
    if (rMeta.mCellBlocks.empty()) {
        std::cout << "  No cells.\n";
    } else {
        std::cout << "  Number of cells:\n";
        for (const auto& block : rMeta.mCellBlocks)
            std::cout << "    " << block.mType << ": " << block.mNumCells << "\n";
    }
    const std::pair<const char*, const std::vector<std::string>*> sections[] = {
        {"Point data", &rMeta.mPointDataNames},
        {"Cell data", &rMeta.mCellDataNames},
        {"Field data", &rMeta.mFieldDataNames},
    };
    for (const auto& section : sections) {
        if (section.second->empty())
            continue;
        std::cout << "  " << section.first << ": ";
        for (std::size_t i = 0; i < section.second->size(); ++i)
            std::cout << (i ? ", " : "") << (*section.second)[i];
        std::cout << "\n";
    }
    // Only worth printing when there is a choice to make: a single-step file
    // gives a caller nothing to pass to --time-step.
    if (rMeta.mTimeValues.size() > 1) {
        std::cout << "  Time steps: " << rMeta.mTimeValues.size() << " [";
        const std::size_t shown = std::min<std::size_t>(rMeta.mTimeValues.size(), 8);
        for (std::size_t i = 0; i < shown; ++i)
            std::cout << (i ? ", " : "") << rMeta.mTimeValues[i];
        if (rMeta.mTimeValues.size() > shown)
            std::cout << ", ...";
        std::cout << "]\n";
    }
    if (!rMeta.mRegions.empty()) {
        std::cout << "  Regions (" << rMeta.mRegions.size() << "):\n";
        for (const auto& r : rMeta.mRegions) {
            std::cout << "    " << r.mName << " (" << meshioplusplus::region_kind_name(r.mKind)
                      << ", " << r.mNumEntries << " entries";
            if (r.mTag >= 0)
                std::cout << ", tag=" << r.mTag;
            std::cout << ")\n";
        }
    }
    if (!rMeta.mProvenance.empty()) {
        // Say whose block it is: a file can carry a comment that merely looks
        // like a header, and reporting that as meshio++'s would be a lie.
        std::cout << "  Provenance"
                  << (rMeta.mProvenanceRecognised ? "" : " (not written by meshio++)") << ":\n";
        for (const std::string& line : rMeta.mProvenance)
            std::cout << "    " << line << "\n";
    }
    if (rMeta.mHasBBox) {
        std::cout << "  Bounding box: [" << rMeta.mBBoxMin[0] << ", " << rMeta.mBBoxMin[1] << ", "
                  << rMeta.mBBoxMin[2] << "] - [" << rMeta.mBBoxMax[0] << ", " << rMeta.mBBoxMax[1]
                  << ", " << rMeta.mBBoxMax[2] << "]\n";
    }
    // Say plainly when "fast" was not, rather than implying a saving that did
    // not happen.
    if (rMeta.mFellBackToFullRead)
        std::cout << "  (no header-only path for this format; the file was read in full)\n";
}

/// `detect INFILE [--json]`: the ranked format report (roadmap 2.4.9); exit 1 when
/// nothing matches. The twin of the Python CLI's `detect`.
int cmd_detect(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({{{"json", {}, false}}}));
    if (p.positionals.size() != 1)
        throw std::runtime_error("detect requires exactly INFILE");
    const auto found = meshioplusplus::detect_format(p.positionals[0]);
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("path", p.positionals[0]);
        json.Key("candidates");
        json.BeginArray();
        for (const auto& c : found) {
            json.BeginObject();
            json.Field("format", c.mFormat);
            json.Field("confidence", c.mConfidence);
            json.Field("reason", c.mReason);
            json.EndObject();
        }
        json.EndArray();
        json.EndObject();
    } else if (found.empty()) {
        std::cout << "no format matches " << p.positionals[0] << "\n";
    } else {
        for (const auto& c : found)
            std::cout << c.mFormat << "  " << c.mConfidence << "  (" << c.mReason << ")\n";
    }
    return found.empty() ? 1 : 0;
}

int cmd_info(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs,
                       cli_specs({input_flag_specs(), {{"fast", {}, false}, {"json", {}, false}}}));
    if (has_flag(p, "fast")) {
        if (p.positionals.size() != 1)
            throw std::runtime_error("info requires exactly one INFILE");
        std::string fmt;
        try {
            fmt = meshioplusplus::resolve_format(p.positionals[0], opt_value(p, "input-format"));
        } catch (const ReadError&) {
            fmt = meshioplusplus::sniff_format(p.positionals[0]);
            if (fmt.empty())
                throw;
        }
        const auto meta = meshioplusplus::registry_read_metadata(p.positionals[0], fmt, {});
        if (has_flag(p, "json")) {
            meshioplusplus::cli::JsonOut json(std::cout);
            cli_metadata_json(json, meta);
        } else {
            print_metadata_summary(meta);
        }
        return 0;
    }
    if (p.positionals.size() != 1)
        throw std::runtime_error("info requires exactly INFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        cli_mesh_summary_json(json, mesh);
        return 0;
    }

    // Mirror Mesh.__repr__, named regions included (doc/regions.md).
    std::cout << "<meshio++ mesh object>\n";
    std::cout << "  Number of points: " << mesh.NumPoints() << "\n";
    if (mesh.NumCellBlocks() > 0) {
        std::cout << "  Number of cells:\n";
        for (const auto cb : mesh.CellRange()) {
            std::string type = cb.Type();
            if ((type == "polygon" || type == "polyhedron") && !cb.IsRagged())
                type += "(" + std::to_string(cb.NodesPerCell()) + ")";
            std::cout << "    " << type << ": " << cb.NumCells() << "\n";
        }
    } else {
        std::cout << "  No cells.\n";
    }
    // Named groups, one line per kind, matching Mesh.__repr__'s order.
    {
        std::vector<std::string> point_sets, cell_sets, side_sets;
        for (std::size_t i = 0; i < mesh.NumRegions(); ++i) {
            const meshioplusplus::Region& r = mesh.Region(i);
            switch (r.mKind) {
                case meshioplusplus::RegionKind::Point:
                    point_sets.push_back(r.mName);
                    break;
                case meshioplusplus::RegionKind::Cell:
                    cell_sets.push_back(r.mName);
                    break;
                case meshioplusplus::RegionKind::Side:
                    side_sets.push_back(r.mName);
                    break;
            }
        }
        if (!point_sets.empty())
            std::cout << "  Point sets: " << join(point_sets) << "\n";
        if (!cell_sets.empty())
            std::cout << "  Cell sets: " << join(cell_sets) << "\n";
        if (!side_sets.empty())
            std::cout << "  Side sets: " << join(side_sets) << "\n";
    }
    if (mesh.NumPointData() > 0)
        std::cout << "  Point data: " << join(mesh.PointDataNames()) << "\n";
    if (mesh.NumCellData() > 0)
        std::cout << "  Cell data: " << join(mesh.CellDataNames()) << "\n";
    if (mesh.NumFieldData() > 0)
        std::cout << "  Field data: " << join(mesh.FieldDataNames()) << "\n";

    // Consistency checks (Python _info.py).
    const std::int64_t num_points = static_cast<std::int64_t>(mesh.NumPoints());
    bool is_consistent = true;
    for (const auto cb : mesh.CellRange()) {
        bool bad = false;
        each_block_index(cb, [&](std::int64_t v) {
            if (v > num_points)
                bad = true;
        });
        if (bad) {
            std::cerr << "Warning: Inconsistent mesh. Cells refer to nonexistent points.\n";
            is_consistent = false;
            break;
        }
    }
    if (is_consistent && num_points > 0) {
        std::vector<char> used(static_cast<std::size_t>(num_points), 0);
        for (const auto cb : mesh.CellRange())
            each_block_index(cb, [&](std::int64_t v) {
                if (v >= 0 && v < num_points)
                    used[static_cast<std::size_t>(v)] = 1;
            });
        bool any_unused = false;
        for (char u : used)
            if (!u) {
                any_unused = true;
                break;
            }
        if (any_unused)
            std::cerr << "Warning: Some points are not part of any cell.\n";
    }
    return 0;
}

// One region edit from the CLI spelling (the Python CLI's `parse_edit`):
// union/intersection/difference OUT=A,B[,...]; rename OLD=NEW; retag
// NAME=TAG[:DIM]; delete NAME. A name may be prefixed point:/cell:/side:.
meshioplusplus::RegionEdit cli_region_edit(const std::string& rOp, const std::string& rText,
                                           bool KeepInputs) {
    auto selector = [](const std::string& rSpec) {
        meshioplusplus::RegionSelector sel;
        const auto colon = rSpec.find(':');
        const std::string kind = colon == std::string::npos ? "" : rSpec.substr(0, colon);
        if (kind == "point" || kind == "cell" || kind == "side") {
            sel.mKind = static_cast<std::int32_t>(meshioplusplus::region_kind_from_name(kind));
            sel.mName = rSpec.substr(colon + 1);
        } else {
            sel.mName = rSpec;
        }
        return sel;
    };
    meshioplusplus::RegionEdit e;
    e.mOp = meshioplusplus::region_op_from_name(rOp);
    if (e.mOp == meshioplusplus::RegionOp::Delete) {
        e.mInputs.push_back(selector(rText));
        return e;
    }
    const auto eq = rText.find('=');
    if (eq == std::string::npos || eq == 0 || eq + 1 == rText.size())
        throw std::runtime_error("regions: --" + rOp + " expects NAME=VALUE, got '" + rText + "'");
    const std::string left = rText.substr(0, eq);
    const std::string right = rText.substr(eq + 1);
    switch (e.mOp) {
        case meshioplusplus::RegionOp::Union:
        case meshioplusplus::RegionOp::Intersection:
        case meshioplusplus::RegionOp::Difference: {
            std::size_t start = 0;
            while (start <= right.size()) {
                const auto comma = right.find(',', start);
                const std::string name = right.substr(start, comma - start);
                if (!name.empty())
                    e.mInputs.push_back(selector(name));
                if (comma == std::string::npos)
                    break;
                start = comma + 1;
            }
            e.mOutputName = left;
            e.mKeepInputs = KeepInputs;
            break;
        }
        case meshioplusplus::RegionOp::Rename:
            e.mInputs.push_back(selector(left));
            e.mOutputName = right;
            break;
        default: {
            e.mInputs.push_back(selector(left));
            const auto colon = right.find(':');
            const std::string tag = right.substr(0, colon);
            try {
                if (!tag.empty())
                    e.mOutputTag = std::stoll(tag);
                if (colon != std::string::npos)
                    e.mOutputDim = std::stoll(right.substr(colon + 1));
            } catch (const std::exception&) {
                throw std::runtime_error("regions: --retag expects NAME=TAG[:DIM], got '" + rText +
                                         "'");
            }
        }
    }
    return e;
}

void cli_print_regions_json(meshioplusplus::cli::JsonOut& rJson, const Mesh& rMesh) {
    rJson.BeginArray();
    for (std::size_t i = 0; i < rMesh.NumRegions(); ++i) {
        const meshioplusplus::Region& r = rMesh.Region(i);
        rJson.BeginObject();
        rJson.Field("name", r.mName);
        rJson.Field("kind", meshioplusplus::region_kind_name(r.mKind));
        rJson.Field("dim", r.mDim);
        rJson.Field("tag", r.mTag);
        rJson.Field("num_entries", r.NumEntries());
        rJson.EndObject();
    }
    rJson.EndArray();
}

int cmd_regions(const std::vector<std::string>& rArgs) {
    static const char* const kEdits[] = {"union",  "intersection", "difference",
                                         "rename", "retag",        "delete"};
    std::vector<cli_opt_spec> specs =
        cli_specs({io_flag_specs(), {{"json", {}, false}, {"drop-inputs", {}, false}}});
    for (const char* e : kEdits)
        specs.push_back({e, {}, true});
    auto p = cli_parse(rArgs, specs);
    if (!p.ordered.empty() && std::any_of(p.ordered.begin(), p.ordered.end(), [](const auto& rKv) {
            return rKv.first != "input-format" && rKv.first != "output-format";
        })) {
        if (p.positionals.size() != 2)
            throw std::runtime_error("regions: edits need exactly INFILE and OUTFILE");
        std::vector<meshioplusplus::RegionEdit> edits;
        for (const auto& [name, value] : p.ordered)
            if (name != "input-format" && name != "output-format")
                edits.push_back(cli_region_edit(name, value, !has_flag(p, "drop-inputs")));
        Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
        Mesh out = meshioplusplus::edit_regions(mesh, edits);
        write_mesh_cli(p.positionals[1], out, opt_value(p, "output-format"));
        if (has_flag(p, "json")) {
            meshioplusplus::cli::JsonOut json(std::cout);
            cli_print_regions_json(json, out);
            return 0;
        }
        std::cout << "<meshio++ mesh regions> (" << out.NumRegions() << ") after " << edits.size()
                  << " edit(s)\n";
        for (std::size_t i = 0; i < out.NumRegions(); ++i) {
            const meshioplusplus::Region& r = out.Region(i);
            std::cout << "  " << r.mName << " (" << meshioplusplus::region_kind_name(r.mKind)
                      << ", " << r.NumEntries() << " entries";
            if (r.mDim >= 0)
                std::cout << ", dim=" << r.mDim;
            if (r.mTag >= 0)
                std::cout << ", tag=" << r.mTag;
            std::cout << ")\n";
        }
        return 0;
    }
    if (p.positionals.size() != 1)
        throw std::runtime_error("regions requires exactly INFILE (and OUTFILE with edits)");

    // Goes through registry_read_metadata rather than a full read: a native
    // metadata path costs nothing extra to report regions from an
    // already-read mesh (Exodus, and every fallback path), and this stays
    // cheap on any format -- nothing here needs the connectivity.
    std::string fmt;
    try {
        fmt = meshioplusplus::resolve_format(p.positionals[0], opt_value(p, "input-format"));
    } catch (const ReadError&) {
        fmt = meshioplusplus::sniff_format(p.positionals[0]);
        if (fmt.empty())
            throw;
    }
    const meshioplusplus::MeshMetadata meta =
        meshioplusplus::registry_read_metadata(p.positionals[0], fmt, {});

    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginArray();
        for (const auto& r : meta.mRegions) {
            json.BeginObject();
            json.Field("name", r.mName);
            json.Field("kind", meshioplusplus::region_kind_name(r.mKind));
            json.Field("dim", r.mDim);
            json.Field("tag", r.mTag);
            json.Field("num_entries", r.mNumEntries);
            json.EndObject();
        }
        json.EndArray();
        return 0;
    }

    if (meta.mRegions.empty()) {
        std::cout << "<meshio++ mesh regions>\n  No regions.\n";
        if (meta.mFellBackToFullRead)
            std::cout << "  (the full mesh was read; this format may simply carry none)\n";
        return 0;
    }
    std::cout << "<meshio++ mesh regions> (" << meta.mRegions.size() << ")\n";
    for (const auto& r : meta.mRegions) {
        std::cout << "  " << r.mName << " (" << meshioplusplus::region_kind_name(r.mKind) << ", "
                  << r.mNumEntries << " entries";
        if (r.mDim >= 0)
            std::cout << ", dim=" << r.mDim;
        if (r.mTag >= 0)
            std::cout << ", tag=" << r.mTag;
        std::cout << ")\n";
    }
    return 0;
}

int cmd_ascii_binary(const std::vector<std::string>& rArgs, bool binary) {
    auto p = cli_parse(rArgs, input_flag_specs());
    if (p.positionals.size() != 1)
        throw std::runtime_error(std::string(binary ? "binary" : "ascii") +
                                 " requires exactly INFILE");
    const std::string& infile = p.positionals[0];
    std::cout << "File size before: " << file_size_mb(infile) << "\n";
    Mesh mesh = read_mesh_cli(infile, opt_value(p, "input-format"));
    std::string fmt = meshioplusplus::resolve_format(infile, opt_value(p, "input-format"));
    if (fmt == "pcd")
        write_pcd_in_place(
            infile, mesh,
            binary ? meshioplusplus::PcdData::Binary : meshioplusplus::PcdData::Ascii);
    else if (!write_binary_variant(infile, mesh, fmt, binary, ""))
        throw std::runtime_error("don't know how to write '" + fmt + "' as " +
                                 (binary ? "binary" : "ASCII"));
    std::cout << "File size after: " << file_size_mb(infile) << "\n";
    return 0;
}

/// `--codec` value -> VtkCodec, rejecting anything that is not a block codec.
meshioplusplus::detail::VtkCodec codec_from_name(const std::string& rName) {
    using meshioplusplus::detail::VtkCodec;
    if (rName == "zlib")
        return VtkCodec::Zlib;
    if (rName == "lz4")
        return VtkCodec::LZ4;
    if (rName == "zstd")
        return VtkCodec::ZSTD;
    throw std::runtime_error("unknown --codec '" + rName + "' (expected zlib, lz4 or zstd)");
}

int cmd_compress(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(
        rArgs, cli_specs({input_flag_specs(), {{"max", {"-max"}, false}, {"codec", {}, true}}}));
    if (p.positionals.size() != 1)
        throw std::runtime_error("compress requires exactly INFILE");
    const std::string& infile = p.positionals[0];
    bool max = has_flag(p, "max");
    int gzip = max ? 9 : 4;
    std::cout << "File size before: " << file_size_mb(infile) << "\n";
    Mesh mesh = read_mesh_cli(infile, opt_value(p, "input-format"));
    std::string fmt = meshioplusplus::resolve_format(infile, opt_value(p, "input-format"));

    // --codec only means something where a block codec is actually chosen.
    // Accepting and ignoring it elsewhere would be the worst outcome: the user
    // would believe they got zstd and silently get gzip (or plain binary).
    const bool has_codec = has_opt(p, "codec");
    if (has_codec && fmt != "vti" && fmt != "vtu" && fmt != "vtp")
        throw std::runtime_error("--codec is not applicable to '" + fmt +
                                 "'; it selects the VTK XML block codec and only "
                                 "vti/vtu/vtp have one");

    if (fmt == "ansys" || fmt == "gmsh" || fmt == "ply" || fmt == "stl" || fmt == "vtk") {
        write_binary_variant(infile, mesh, fmt, /*binary=*/true, "");
    } else if (fmt == "pcd") {
        // LZF over the struct-of-arrays layout: the one compression PCD defines.
        write_pcd_in_place(infile, mesh, meshioplusplus::PcdData::BinaryCompressed);
    } else if (fmt == "vtu" || fmt == "vtp") {
        meshioplusplus::detail::VtkCodec codec = meshioplusplus::detail::VtkCodec::Zlib;
        if (has_codec)
            codec = codec_from_name(opt_value(p, "codec"));
        else if (max)
            std::cerr << "note: the native CLI has no lzma variant; using zlib\n";
        if (fmt == "vtu")
            meshioplusplus::write_vtu_codec(infile, mesh, /*binary=*/true, codec);
        else
            meshioplusplus::write_vtp_codec(infile, mesh, /*binary=*/true, codec);
    } else if (fmt == "xdmf") {
        meshioplusplus::write_xdmf(infile, mesh, "HDF", gzip);
#ifdef MESHIOPLUSPLUS_HAS_HDF5
    } else if (fmt == "cgns") {
        meshioplusplus::write_cgns(infile, mesh, gzip);
    } else if (fmt == "h5m") {
        meshioplusplus::write_h5m(infile, mesh, /*add_global_ids=*/true, gzip);
#endif
    } else {
        throw std::runtime_error("don't know how to compress '" + fmt + "'" +
                                 compiled_out_hint(fmt));
    }
    std::cout << "File size after: " << file_size_mb(infile) << "\n";
    return 0;
}

int cmd_decompress(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, input_flag_specs());
    if (p.positionals.size() != 1)
        throw std::runtime_error("decompress requires exactly INFILE");
    const std::string& infile = p.positionals[0];
    std::cout << "File size before: " << file_size_mb(infile) << "\n";
    Mesh mesh = read_mesh_cli(infile, opt_value(p, "input-format"));
    std::string fmt = meshioplusplus::resolve_format(infile, opt_value(p, "input-format"));

    if (fmt == "pcd") {
        write_pcd_in_place(infile, mesh, meshioplusplus::PcdData::Binary);
    } else if (fmt == "vtu") {
        meshioplusplus::write_vtu(infile, mesh, /*binary=*/true, /*zlib=*/false);
    } else if (fmt == "xdmf") {
        meshioplusplus::write_xdmf(infile, mesh, "HDF", /*gzip_level=*/-1);
#ifdef MESHIOPLUSPLUS_HAS_HDF5
    } else if (fmt == "cgns") {
        meshioplusplus::write_cgns(infile, mesh, /*gzip_level=*/-1);
    } else if (fmt == "h5m") {
        meshioplusplus::write_h5m(infile, mesh, /*add_global_ids=*/true, /*gzip_level=*/-1);
#endif
    } else {
        throw std::runtime_error("don't know how to decompress '" + fmt + "'" +
                                 compiled_out_hint(fmt));
    }
    std::cout << "File size after: " << file_size_mb(infile) << "\n";
    return 0;
}

std::string quality_value(double v) {
    if (v != v)  // NaN
        return "  n/a ";
    char buf[32];
    meshioplusplus::detail::snprintf_c(buf, sizeof(buf), "%8.4f", v);
    return buf;
}
std::string right(const std::string& rS, int w) {
    if (static_cast<int>(rS.size()) >= w)
        return rS;
    return std::string(w - rS.size(), ' ') + rS;
}
std::string left(const std::string& rS, int w) {
    if (static_cast<int>(rS.size()) >= w)
        return rS;
    return rS + std::string(w - rS.size(), ' ');
}

int cmd_quality(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(
        rArgs, cli_specs({input_flag_specs(), {{"output", {"-o"}, true}, {"json", {}, false}}}));
    if (p.positionals.size() != 1)
        throw std::runtime_error("quality requires exactly INFILE");
    const std::string& infile = p.positionals[0];
    Mesh mesh = read_mesh_cli(infile, opt_value(p, "input-format"));
    auto report = meshioplusplus::compute_quality(mesh);
    if (has_flag(p, "json")) {
        const std::string output = opt_value(p, "output");
        if (!output.empty())
            write_mesh_cli(output, meshioplusplus::attach_quality(mesh), "");
        // compute_quality's Python dict, without the per-cell arrays.
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_cells", report.mNumCells);
        json.Field("num_inverted", report.mNumInverted);
        json.Field("num_degenerate", report.mNumDegenerate);
        json.Key("metrics");
        json.BeginObject();
        for (const auto& [name, m] : report.mMetrics) {
            json.Key(name);
            json.BeginObject();
            json.Field("min", m.mMin);
            json.Field("max", m.mMax);
            json.Field("mean", m.mMean);
            json.Field("count", m.mCount);
            json.Key("histogram");
            json.BeginArray();
            for (auto h : m.mHistogram)
                json.Int(h);
            json.EndArray();
            json.EndObject();
        }
        json.EndObject();
        json.EndObject();
        return 0;
    }

    std::cout << "Mesh quality report for " << infile << "\n";
    std::cout << "  cells: " << report.mNumCells << "   inverted: " << report.mNumInverted
              << "   degenerate: " << report.mNumDegenerate << "\n";
    std::cout << "  " << left("metric", 24) << right("min", 10) << right("mean", 10)
              << right("max", 10) << right("count", 10) << "\n";
    for (const auto& [name, s] : report.mMetrics) {
        if (s.mCount == 0)
            continue;
        std::cout << "  " << left(name, 24) << right(quality_value(s.mMin), 10)
                  << right(quality_value(s.mMean), 10) << right(quality_value(s.mMax), 10)
                  << right(std::to_string(s.mCount), 10) << "\n";
    }

    std::string output = opt_value(p, "output");
    if (!output.empty())
        write_mesh_cli(output, meshioplusplus::attach_quality(mesh), "");
    return 0;
}

int cmd_curvature(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"no-mean", {}, false},
                                          {"no-gaussian", {}, false},
                                          {"dual-area", {}, true},
                                          {"include-boundary", {}, false},
                                          {"record-area", {}, false},
                                          {"record-principal", {}, false},
                                          {"region", {}, true},
                                          {"quiet", {"-q"}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("curvature requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::CurvatureOptions options;
    options.mMean = !has_flag(p, "no-mean");
    options.mGaussian = !has_flag(p, "no-gaussian");
    const std::string dual = opt_value(p, "dual-area");
    options.mDualArea =
        meshioplusplus::curvature_dual_area_from_name(dual.empty() ? "mixed-voronoi" : dual);
    options.mIncludeBoundary = has_flag(p, "include-boundary");
    options.mRecordArea = has_flag(p, "record-area");
    options.mRecordPrincipal = has_flag(p, "record-principal");
    options.mRegion = opt_value(p, "region");

    meshioplusplus::CurvatureResult r = meshioplusplus::compute_curvature(mesh, options);

    if (!has_flag(p, "quiet")) {
        std::cout << "curvature (" << meshioplusplus::curvature_dual_area_name(options.mDualArea)
                  << ")\n";
        // The Gauss-Bonnet oracle, printed beside its expected value: on a
        // closed surface the defects sum to 2*pi*chi whatever the
        // tessellation, so a reader can check the result without knowing the
        // estimator.
        std::cout << "  total angle defect:       " << std::fixed << std::setprecision(6)
                  << r.mTotalAngleDefect << "   (4*pi = " << (4.0 * 3.14159265358979323846)
                  << " for a closed genus-0 surface)\n";
        std::cout << "  boundary vertices (NaN):  " << r.mNumBoundary << "\n";
        std::cout << "  isolated vertices (NaN):  " << r.mNumIsolated << "\n";
        std::cout << "  degenerate triangles:     " << r.mNumDegenerate << "\n";
        std::cout << "  surface: ";
        if (r.mQuality.mWatertight)
            std::cout << "watertight\n";
        else
            std::cout << r.mQuality.mBoundaryEdges << " boundary / " << r.mQuality.mNonManifoldEdges
                      << " non-manifold / " << r.mQuality.mInconsistentPairs
                      << " inconsistent edge(s)\n";
        std::cout.unsetf(std::ios::floatfield);
    }

    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_normals(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"cell", {}, false},
                                          {"no-point", {}, false},
                                          {"weight", {}, true},
                                          {"split-angle", {}, true},
                                          {"record-parent-ids", {}, false},
                                          {"region", {}, true},
                                          {"quiet", {"-q"}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("normals requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::NormalsOptions options;
    options.mPointNormals = !has_flag(p, "no-point");
    options.mCellNormals = has_flag(p, "cell");
    const std::string weight = opt_value(p, "weight");
    options.mWeight = meshioplusplus::sdf_weight_from_name(weight.empty() ? "angle" : weight);
    if (has_opt(p, "split-angle")) {
        options.mSplit = true;
        options.mSplitAngle = meshioplusplus::detail::stod_c(opt_value(p, "split-angle"));
    }
    options.mRecordParentIds = has_flag(p, "record-parent-ids");
    options.mRegion = opt_value(p, "region");

    meshioplusplus::NormalsResult r = meshioplusplus::compute_normals(mesh, options);

    if (!has_flag(p, "quiet")) {
        std::cout << "normals (" << (weight.empty() ? "angle" : weight) << ")\n";
        std::cout << "  points added by the split: " << r.mNumAddedPoints << "\n";
        std::cout << "  points split:              " << r.mNumSplitPoints << "\n";
        std::cout << "  isolated points (NaN):     " << r.mNumIsolated << "\n";
        std::cout << "  undefined points (NaN):    " << r.mNumUndefined << "\n";
        std::cout << "  degenerate triangles:      " << r.mNumDegenerate << "\n";
        std::cout << "  surface: ";
        if (r.mQuality.mWatertight)
            std::cout << "watertight\n";
        else
            std::cout << r.mQuality.mBoundaryEdges << " boundary / " << r.mQuality.mNonManifoldEdges
                      << " non-manifold / " << r.mQuality.mInconsistentPairs
                      << " inconsistent edge(s)\n";
    }

    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

void cli_quality_gate_json(meshioplusplus::cli::JsonOut& rJson,
                           const meshioplusplus::QualityGateResult& rR) {
    rJson.BeginObject();
    rJson.Field("passed", rR.mPassed);
    rJson.Field("num_cells", rR.mReport.mNumCells);
    rJson.Field("num_inverted", rR.mReport.mNumInverted);
    rJson.Field("num_degenerate", rR.mReport.mNumDegenerate);
    rJson.Key("checks");
    rJson.BeginArray();
    for (const meshioplusplus::QualityCheck& c : rR.mChecks) {
        rJson.BeginObject();
        rJson.Field("name", c.mName);
        rJson.Field("metric", c.mMetric);
        rJson.Field("min", c.mMin);
        rJson.Field("max", c.mMax);
        rJson.Field("max_fraction", c.mMaxFraction);
        rJson.Field("evaluated", c.mEvaluated);
        rJson.Field("violations", c.mViolations);
        rJson.Field("fraction", c.mFraction);
        rJson.Field("worst", c.mWorst);
        rJson.Field("worst_cell", c.mWorstCell);
        rJson.Field("passed", c.mPassed);
        rJson.EndObject();
    }
    rJson.EndArray();
    rJson.EndObject();
}

int cmd_check(const std::vector<std::string>& rArgs) {
    // 0 pass, 1 fail, 2 could not check (unreadable file, bad specification):
    // a CI job must tell "the mesh is bad" from "the check did not run".
    meshioplusplus::QualityGateResult r;
    bool json = false;
    try {
        auto p = cli_parse(rArgs, cli_specs({input_flag_specs(),
                                             {{"require", {"-r"}, true},
                                              {"gate", {}, true},
                                              {"max-inverted", {}, true},
                                              {"max-degenerate", {}, true},
                                              {"json", {}, false}}}));
        if (p.positionals.size() != 1)
            throw std::runtime_error("check requires exactly INFILE");
        json = has_flag(p, "json");
        meshioplusplus::QualityGateOptions options;
        std::vector<std::string> specs = opt_values(p, "require");
        if (has_opt(p, "gate")) {
            auto in = meshioplusplus::detail::make_classic_ifstream(opt_value(p, "gate"));
            if (!in)
                throw std::runtime_error("check: cannot open '" + opt_value(p, "gate") + "'");
            specs.emplace_back(std::istreambuf_iterator<char>(in),
                               std::istreambuf_iterator<char>());
        }
        for (const std::string& spec : specs) {
            const auto t = meshioplusplus::parse_quality_thresholds(spec);
            options.mThresholds.insert(options.mThresholds.end(), t.begin(), t.end());
        }
        cli_opt_int64(p, "max-inverted", options.mMaxInverted);
        cli_opt_int64(p, "max-degenerate", options.mMaxDegenerate);
        Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
        r = meshioplusplus::check_quality(mesh, options);
    } catch (const std::exception& e) {
        std::cerr << "error: " << e.what() << "\n";
        return 2;
    }
    if (json) {
        meshioplusplus::cli::JsonOut out(std::cout);
        cli_quality_gate_json(out, r);
    } else {
        std::cout << meshioplusplus::quality_gate_summary(r);
    }
    return r.mPassed ? 0 : 1;
}

int cmd_check_conformity(const std::vector<std::string>& rArgs) {
    // 0 conforming, 1 not, 2 could not check -- the `check` verb's convention.
    meshioplusplus::ConformityResult r;
    bool json = false;
    try {
        auto p = cli_parse(
            rArgs, cli_specs({io_flag_specs(), {{"tolerance", {}, true}, {"json", {}, false}}}));
        if (p.positionals.empty() || p.positionals.size() > 2)
            throw std::runtime_error("check-conformity requires INFILE and an optional OUTFILE");
        json = has_flag(p, "json");
        meshioplusplus::ConformityOptions options;
        cli_opt_double(p, "tolerance", options.mTolerance);
        options.mAttachFlags = p.positionals.size() == 2;
        Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
        r = meshioplusplus::check_conformity(mesh, options);
        if (p.positionals.size() == 2)
            write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    } catch (const std::exception& e) {
        std::cerr << "error: " << e.what() << "\n";
        return 2;
    }
    if (json) {
        meshioplusplus::cli::JsonOut out(std::cout);
        out.BeginObject();
        out.Field("dimension", r.mDimension);
        out.Field("num_hanging_nodes", r.mNumHangingNodes);
        out.Field("num_t_junctions", r.mNumTJunctions);
        out.Field("num_partial_overlaps", r.mNumPartialOverlaps);
        out.Field("num_unwelded_facets", r.mNumUnweldedFacets);
        out.Field("num_boundary_facets", r.mNumBoundaryFacets);
        out.Field("num_non_manifold_facets", r.mNumNonManifoldFacets);
        out.Field("conforming", r.mConforming);
        out.Field("interface_mode", r.mInterfaceMode);
        cli_names_json(out, "warnings", r.mWarnings);
        out.EndObject();
    } else {
        std::cout << (r.mConforming ? "conforming" : "NOT conforming") << " (" << r.mDimension
                  << "-D cells examined)\n";
        std::cout << "  hanging nodes:       " << r.mNumHangingNodes << "\n";
        std::cout << "  T-junctions:         " << r.mNumTJunctions << "\n";
        std::cout << "  partial overlaps:    " << r.mNumPartialOverlaps << "\n";
        std::cout << "  unwelded facets:     " << r.mNumUnweldedFacets << "\n";
        std::cout << "  boundary facets:     " << r.mNumBoundaryFacets << "\n";
        std::cout << "  non-manifold facets: " << r.mNumNonManifoldFacets << "\n";
        std::cout << "  interface mode:      " << r.mInterfaceMode << "\n";
        cli_print_warnings(std::cout, "  warning: ", r.mWarnings);
    }
    return r.mConforming ? 0 : 1;
}

int cmd_check_tetrahedra(const std::vector<std::string>& rArgs) {
    // 0 valid, 1 not, 2 could not check -- the `check` verb's convention.
    meshioplusplus::TetrahedraCheckResult r;
    bool json = false;
    try {
        auto p =
            cli_parse(rArgs, cli_specs({input_flag_specs(),
                                        {{"zero-volume-factor", {}, true}, {"json", {}, false}}}));
        if (p.positionals.size() != 1)
            throw std::runtime_error("check-tetrahedra requires INFILE");
        json = has_flag(p, "json");
        meshioplusplus::TetrahedraCheckOptions options;
        cli_opt_double(p, "zero-volume-factor", options.mZeroVolumeFactor);
        Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
        r = meshioplusplus::check_tetrahedra(mesh, options);
    } catch (const std::exception& e) {
        std::cerr << "error: " << e.what() << "\n";
        return 2;
    }
    if (json) {
        meshioplusplus::cli::JsonOut out(std::cout);
        out.BeginObject();
        out.Field("num_tetrahedra", r.mNumTetrahedra);
        out.Field("num_inverted", r.mNumInverted);
        out.Field("num_degenerate", r.mNumDegenerate);
        out.Field("num_overlaps", r.mNumOverlaps);
        out.Field("min_volume", r.mMinVolume);
        out.Field("max_volume", r.mMaxVolume);
        out.Field("valid", r.mValid);
        cli_names_json(out, "warnings", r.mWarnings);
        out.EndObject();
    } else {
        std::cout << (r.mValid ? "valid" : "NOT valid") << " (" << r.mNumTetrahedra
                  << " tetrahedra examined)\n";
        std::cout << "  inverted:    " << r.mNumInverted << "\n";
        std::cout << "  degenerate:  " << r.mNumDegenerate << "\n";
        std::cout << "  overlaps:    " << r.mNumOverlaps << "\n";
        char volume[64];
        meshioplusplus::detail::snprintf_c(volume, sizeof(volume), "%.6g", r.mMinVolume);
        std::cout << "  min volume:  " << volume << "\n";
        meshioplusplus::detail::snprintf_c(volume, sizeof(volume), "%.6g", r.mMaxVolume);
        std::cout << "  max volume:  " << volume << "\n";
        cli_print_warnings(std::cout, "  warning: ", r.mWarnings);
    }
    return r.mValid ? 0 : 1;
}

int cmd_find_intersections(const std::vector<std::string>& rArgs) {
    // 0 clean, 1 intersections found, 2 could not check -- the `check` verb's convention.
    meshioplusplus::FindIntersectionsResult r;
    bool json = false, two = false;
    try {
        auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                             {{"other", {}, true},
                                              {"other-format", {}, true},
                                              {"segments", {}, true},
                                              {"region", {}, true},
                                              {"region-other", {}, true},
                                              {"max-pairs", {}, true},
                                              {"json", {}, false}}}));
        if (p.positionals.empty() || p.positionals.size() > 2)
            throw std::runtime_error("find-intersections requires INFILE and an optional OUTFILE");
        json = has_flag(p, "json");
        meshioplusplus::FindIntersectionsOptions options;
        options.mRegion = opt_value(p, "region");
        options.mRegionB = opt_value(p, "region-other");
        cli_opt_int64(p, "max-pairs", options.mMaxPairs);
        options.mAttachFlags = p.positionals.size() == 2;
        options.mSegments = has_opt(p, "segments");
        Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
        two = has_opt(p, "other");
        if (two) {
            Mesh other = read_mesh_cli(opt_value(p, "other"), opt_value(p, "other-format"));
            r = meshioplusplus::find_intersections(mesh, other, options);
        } else {
            r = meshioplusplus::find_intersections(mesh, options);
        }
        if (p.positionals.size() == 2)
            write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
        if (options.mSegments)
            write_mesh_cli(opt_value(p, "segments"), r.mSegments, "");
    } catch (const std::exception& e) {
        std::cerr << "error: " << e.what() << "\n";
        return 2;
    }
    if (json) {
        meshioplusplus::cli::JsonOut out(std::cout);
        out.BeginObject();
        out.Field("num_pairs", r.mNumPairs);
        out.Field("num_triangle_pairs", r.mNumTrianglePairs);
        out.Field("num_coplanar", r.mNumCoplanar);
        out.Field("num_segments", r.mNumSegments);
        out.Field("num_cells_a", r.mNumCellsA);
        out.Field("num_cells_b", r.mNumCellsB);
        out.Field("truncated", r.mTruncated);
        out.Field("clean", r.mClean);
        out.Key("pairs");
        out.BeginArray();
        for (const auto& r_pair : r.mPairs) {
            out.BeginArray();
            out.Int(r_pair[0]);
            out.Int(r_pair[1]);
            out.EndArray();
        }
        out.EndArray();
        cli_names_json(out, "warnings", r.mWarnings);
        out.EndObject();
    } else {
        if (r.mClean)
            std::cout << (two ? "no contacts between the two surfaces\n" : "no intersections\n");
        else
            std::cout << r.mNumPairs << " intersecting cell pairs (" << r.mNumTrianglePairs
                      << " triangle pairs, " << r.mNumCoplanar << " coplanar), " << r.mNumSegments
                      << " segments\n";
        cli_print_warnings(std::cout, "  warning: ", r.mWarnings);
    }
    return r.mClean ? 0 : 1;
}

int cmd_thickness(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"other", {}, true},
                                          {"other-format", {}, true},
                                          {"direction", {}, true},
                                          {"max-distance", {}, true},
                                          {"min", {}, true},
                                          {"region", {}, true},
                                          {"region-other", {}, true},
                                          {"method", {}, true},
                                          {"cone-angle", {}, true},
                                          {"cone-rays", {}, true},
                                          {"two-sided", {}, false},
                                          {"max-normal-deviation", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.empty() || p.positionals.size() > 2)
        throw std::runtime_error("thickness requires INFILE and an optional OUTFILE");
    meshioplusplus::ThicknessOptions o;
    const std::string direction = has_opt(p, "direction") ? opt_value(p, "direction") : "auto";
    if (direction == "inward")
        o.mDirection = meshioplusplus::ThicknessDirection::Inward;
    else if (direction == "outward")
        o.mDirection = meshioplusplus::ThicknessDirection::Outward;
    else if (direction != "auto")
        throw std::runtime_error("thickness: --direction must be auto, inward or outward");
    cli_opt_double(p, "max-distance", o.mMaxDistance);
    const bool has_min = has_opt(p, "min");
    if (has_min)
        o.mThreshold = meshioplusplus::detail::stod_c(opt_value(p, "min"));
    o.mRegion = opt_value(p, "region");
    o.mRegionTarget = opt_value(p, "region-other");
    if (has_opt(p, "method"))
        o.mMethod = meshioplusplus::thickness_method_from_name(opt_value(p, "method"));
    cli_opt_double(p, "cone-angle", o.mConeAngleDeg);
    cli_opt_int64(p, "cone-rays", o.mConeRays);
    o.mTwoSided = has_flag(p, "two-sided");
    cli_opt_double(p, "max-normal-deviation", o.mMaxNormalDeviationDeg);
    o.mAttach = p.positionals.size() == 2;
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::ThicknessResult r;
    if (has_opt(p, "other")) {
        Mesh other = read_mesh_cli(opt_value(p, "other"), opt_value(p, "other-format"));
        r = meshioplusplus::thickness(mesh, other, o);
    } else {
        r = meshioplusplus::thickness(mesh, o);
    }
    if (p.positionals.size() == 2)
        write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    const bool failed = has_min && r.mNumBelow > 0;
    const char* dir =
        r.mDirection == meshioplusplus::ThicknessDirection::Outward ? "outward" : "inward";
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("direction", std::string(dir));
        json.Field("num_cells", r.mNumCells);
        json.Field("num_hit", r.mNumHit);
        json.Field("num_missed", r.mNumMissed);
        json.Field("num_below", r.mNumBelow);
        json.Field("min_cell", r.mMinCell);
        json.Field("min", r.mMin);
        json.Field("max", r.mMax);
        json.Field("mean", r.mMean);
        json.Field("max_distance", r.mMaxDistance);
        json.Field("method",
                   std::string(r.mMethod == meshioplusplus::ThicknessMethod::Sphere ? "sphere"
                               : r.mMethod == meshioplusplus::ThicknessMethod::Cone ? "cone"
                                                                                    : "ray"));
        json.Field("p2", r.mP2);
        json.Field("p95", r.mP95);
        json.Key("min_point");
        json.BeginArray();
        for (double v : r.mMinPoint)
            json.Number(v);
        json.EndArray();
        cli_names_json(json, "warnings", r.mWarnings);
        if (has_min) {
            json.Field("threshold", o.mThreshold);
            json.Field("passed", !failed);
        }
        json.EndObject();
    } else {
        auto g = [](double v) {
            char buf[32];
            meshioplusplus::detail::snprintf_c(buf, sizeof(buf), "%.9g", v);
            return std::string(buf);
        };
        const char* meth = r.mMethod == meshioplusplus::ThicknessMethod::Sphere ? "sphere"
                           : r.mMethod == meshioplusplus::ThicknessMethod::Cone ? "cone"
                                                                                : "ray";
        std::cout << dir << " " << meth << " from " << r.mNumCells << " cells: " << r.mNumHit
                  << " hit, " << r.mNumMissed << " missed\n";
        if (r.mNumHit > 0) {
            char pct[64];
            meshioplusplus::detail::snprintf_c(pct, sizeof(pct), ", p2 %.6g, p95 %.6g", r.mP2,
                                               r.mP95);
            std::cout << "  min " << g(r.mMin) << " (cell " << r.mMinCell << "), max " << g(r.mMax)
                      << ", mean " << g(r.mMean) << pct << "\n";
        }
        if (has_min) {
            char lim[32];
            meshioplusplus::detail::snprintf_c(lim, sizeof(lim), "%g", o.mThreshold);
            std::cout << "  " << (failed ? "FAIL" : "pass") << ": " << r.mNumBelow
                      << " cells below " << lim << "\n";
        }
        cli_print_warnings(std::cout, "  warning: ", r.mWarnings);
    }
    return failed ? 1 : 0;
}

// The fitted primitive of patch label @p Patch in a mesh fit-primitives wrote.
void cli_fitted_primitive(const Mesh& rMesh, std::int64_t Patch, std::int64_t& rType,
                          std::array<double, 10>& rParams) {
    if (!rMesh.HasFieldData("fit:patch_params") || !rMesh.HasFieldData("fit:patch_id") ||
        !rMesh.HasFieldData("fit:patch_type"))
        throw std::runtime_error(
            "deviation: the reference carries no fit:patch_params (run fit-primitives first)");
    const NDArray& ids = rMesh.FieldData("fit:patch_id");
    for (std::size_t r = 0; r < ids.Size(); ++r) {
        if (meshioplusplus::detail::read_int(ids, r) != Patch)
            continue;
        rType = meshioplusplus::detail::read_int(rMesh.FieldData("fit:patch_type"), r);
        const NDArray& prm = rMesh.FieldData("fit:patch_params");
        for (std::size_t k = 0; k < 10; ++k)
            rParams[k] = meshioplusplus::detail::read_double(prm, r * 10 + k);
        return;
    }
    throw std::runtime_error("deviation: no fitted patch " + std::to_string(Patch));
}

int cmd_deviation(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"reference-format", {}, true},
                                          {"patch", {}, true},
                                          {"element", {}, true},
                                          {"tolerance", {}, true},
                                          {"min-share", {}, true},
                                          {"bins", {}, true},
                                          {"range", {}, true},
                                          {"max-normal-angle", {}, true},
                                          {"reference-region", {}, true},
                                          {"register", {}, false},
                                          {"json", {}, false}}}));
    if (p.positionals.size() < 2 || p.positionals.size() > 3)
        throw std::runtime_error("deviation requires SCAN REFERENCE and an optional OUTFILE");
    meshioplusplus::DeviationOptions o;
    cli_opt_double(p, "tolerance", o.mTolerance);
    cli_opt_int64(p, "bins", o.mBins);
    cli_opt_double(p, "max-normal-angle", o.mMaxNormalAngleDeg);
    o.mReferenceRegion = opt_value(p, "reference-region");
    o.mRegister = has_flag(p, "register");
    if (has_opt(p, "range")) {
        const std::string text = opt_value(p, "range");
        const std::size_t comma = text.find(',');
        if (comma == std::string::npos)
            throw std::runtime_error("deviation: --range takes LO,HI");
        o.mRangeMin = meshioplusplus::detail::stod_c(text.substr(0, comma));
        o.mRangeMax = meshioplusplus::detail::stod_c(text.substr(comma + 1));
        if (!(o.mRangeMin < o.mRangeMax))
            throw std::runtime_error("deviation: range must be (lo, hi) with lo < hi");
    }
    const bool has_share = has_opt(p, "min-share");
    const double min_share =
        has_share ? meshioplusplus::detail::stod_c(opt_value(p, "min-share")) : 0.0;
    o.mAttach = p.positionals.size() == 3;
    Mesh scan = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    Mesh ref = read_mesh_cli(p.positionals[1], opt_value(p, "reference-format"));
    meshioplusplus::DeviationResult r;
    if (has_opt(p, "element")) {
        const auto [type, params] = meshioplusplus::measure_element_primitive(
            meshioplusplus::measure_element(ref, opt_value(p, "element")));
        r = meshioplusplus::deviation_to_primitive(scan, type, params, o);
    } else if (has_opt(p, "patch")) {
        std::int64_t patch = 0, type = 0;
        cli_opt_int64(p, "patch", patch);
        std::array<double, 10> params{};
        cli_fitted_primitive(ref, patch, type, params);
        r = meshioplusplus::deviation_to_primitive(scan, type, params, o);
    } else {
        r = meshioplusplus::deviation(scan, ref, o);
    }
    if (p.positionals.size() == 3)
        write_mesh_cli(p.positionals[2], r.mMesh, opt_value(p, "output-format"));
    const bool failed = has_share && o.mTolerance > 0.0 && !(r.mShareWithin >= min_share);
    const char* levels[5] = {"p1", "p5", "p50", "p95", "p99"};
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_points", r.mNumPoints);
        json.Field("num_measured", r.mNumMeasured);
        json.Field("num_outside_range", r.mNumOutsideRange);
        json.Field("num_without_normal", r.mNumWithoutNormal);
        json.Field("min", r.mMin);
        json.Field("max", r.mMax);
        json.Field("mean", r.mMean);
        json.Field("rms", r.mRms);
        json.Field("sigma", r.mSigma);
        json.Field("share_within", r.mShareWithin);
        json.Field("suggested_range", r.mSuggestedRange);
        json.Key("percentiles");
        json.BeginObject();
        for (std::size_t k = 0; k < 5; ++k)
            json.Field(levels[k], r.mPercentiles[k]);
        json.EndObject();
        json.Key("histogram_edges");
        json.BeginArray();
        for (double v : r.mHistogramEdges)
            json.Number(v);
        json.EndArray();
        json.Key("histogram_counts");
        json.BeginArray();
        for (std::int64_t v : r.mHistogramCounts)
            json.Int(v);
        json.EndArray();
        cli_names_json(json, "warnings", r.mWarnings);
        if (r.mRegistered) {
            json.Field("registered", true);
            cli_matrix_json(json, "matrix", r.mMatrix);
            json.Field("registration_rms", r.mRegistrationRms);
        }
        if (has_share) {
            json.Field("min_share", min_share);
            json.Field("passed", !failed);
        }
        json.EndObject();
    } else {
        auto g = [](double v, const char* pFmt) {
            char buf[32];
            meshioplusplus::detail::snprintf_c(buf, sizeof(buf), pFmt, v);
            return std::string(buf);
        };
        std::cout << r.mNumMeasured << " of " << r.mNumPoints << " points measured\n";
        if (r.mNumMeasured > 0) {
            std::cout << "  min " << g(r.mMin, "%.9g") << ", max " << g(r.mMax, "%.9g") << ", mean "
                      << g(r.mMean, "%.9g") << ", rms " << g(r.mRms, "%.9g") << ", sigma "
                      << g(r.mSigma, "%.9g") << "\n";
            std::cout << "  ";
            for (std::size_t k = 0; k < 5; ++k)
                std::cout << (k ? ", " : "") << levels[k] << " " << g(r.mPercentiles[k], "%.6g");
            std::cout << "; suggested range +-" << g(r.mSuggestedRange, "%.6g") << "\n";
        }
        if (o.mTolerance > 0.0)
            std::cout << "  " << g(100.0 * r.mShareWithin, "%.2f") << "% within +-"
                      << g(o.mTolerance, "%g") << "\n";
        if (has_share)
            std::cout << "  " << (failed ? "FAIL" : "pass") << ": share >= " << g(min_share, "%g")
                      << "\n";
        cli_print_warnings(std::cout, "  warning: ", r.mWarnings);
    }
    return failed ? 1 : 0;
}

int cmd_deviation_regions(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"tolerance", {}, true},
                                          {"field", {}, true},
                                          {"prefix", {}, true},
                                          {"min-area", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("deviation-regions requires exactly INFILE and OUTFILE");
    if (!has_opt(p, "tolerance"))
        throw std::runtime_error("deviation-regions: --tolerance is required");
    meshioplusplus::DeviationRegionsOptions o;
    cli_opt_double(p, "tolerance", o.mTolerance);
    if (has_opt(p, "field"))
        o.mField = opt_value(p, "field");
    if (has_opt(p, "prefix"))
        o.mPrefix = opt_value(p, "prefix");
    cli_opt_double(p, "min-area", o.mMinArea);
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::DeviationRegionsResult r = meshioplusplus::deviation_regions(mesh, o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Key("regions");
        json.BeginArray();
        for (const meshioplusplus::DeviationRegionRecord& g : r.mRegions) {
            json.BeginObject();
            json.Field("name", g.mName);
            json.Field("sign", g.mSign);
            json.Field("num_cells", g.mNumCells);
            json.Field("area", g.mArea);
            json.Field("extreme", g.mExtreme);
            json.Field("mean", g.mMean);
            json.Field("volume", g.mVolume);
            json.Key("centroid");
            json.BeginArray();
            for (double v : g.mCentroid)
                json.Number(v);
            json.EndArray();
            json.Key("bounds");
            json.BeginArray();
            for (double v : g.mBounds)
                json.Number(v);
            json.EndArray();
            json.EndObject();
        }
        json.EndArray();
        json.Field("num_excess", r.mNumExcess);
        json.Field("num_missing", r.mNumMissing);
        json.Field("num_dropped", r.mNumDropped);
        cli_names_json(json, "warnings", r.mWarnings);
        json.EndObject();
    } else {
        auto g6 = [](double v) {
            char buf[32];
            meshioplusplus::detail::snprintf_c(buf, sizeof(buf), "%.6g", v);
            return std::string(buf);
        };
        std::cout << r.mNumExcess << " excess and " << r.mNumMissing
                  << " missing region(s) beyond +-" << g6(o.mTolerance) << "\n";
        for (const meshioplusplus::DeviationRegionRecord& g : r.mRegions)
            std::cout << "  " << g.mName << ": " << g.mNumCells << " cells, area " << g6(g.mArea)
                      << ", extreme " << g6(g.mExtreme) << ", volume " << g6(g.mVolume)
                      << ", centroid (" << g6(g.mCentroid[0]) << ", " << g6(g.mCentroid[1]) << ", "
                      << g6(g.mCentroid[2]) << ")\n";
        cli_print_warnings(std::cout, "  warning: ", r.mWarnings);
    }
    return 0;
}

int cmd_exaggerate(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"field", {}, true},
                                          {"scale", {}, true},
                                          {"clamp", {}, true},
                                          {"smooth-fraction", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("exaggerate requires exactly INFILE and OUTFILE");
    meshioplusplus::ExaggerateOptions o;
    if (has_opt(p, "field"))
        o.mField = opt_value(p, "field");
    cli_opt_double(p, "scale", o.mScale);
    cli_opt_double(p, "clamp", o.mClamp);
    cli_opt_double(p, "smooth-fraction", o.mSmoothFraction);
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::ExaggerateResult r = meshioplusplus::exaggerate(mesh, o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("clamp", r.mClamp);
        json.Field("radius", r.mRadius);
        json.Field("num_moved", r.mNumMoved);
        cli_names_json(json, "warnings", r.mWarnings);
        json.EndObject();
    } else {
        char a[32], b[32];
        meshioplusplus::detail::snprintf_c(a, sizeof(a), "%.6g", r.mClamp);
        meshioplusplus::detail::snprintf_c(b, sizeof(b), "%.6g", r.mRadius);
        std::cout << r.mNumMoved << " points moved; clamp +-" << a << ", smoothing radius " << b
                  << "\n";
        cli_print_warnings(std::cout, "  warning: ", r.mWarnings);
    }
    return 0;
}

int cmd_colorize(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"field", {}, true},
                                          {"cmap", {}, true},
                                          {"vmin", {}, true},
                                          {"vmax", {}, true},
                                          {"symmetric", {}, false},
                                          {"steps", {}, true},
                                          {"nan-color", {}, true},
                                          {"component", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("colorize requires exactly INFILE and OUTFILE");
    if (!has_opt(p, "field"))
        throw std::runtime_error("colorize: --field is required");
    meshioplusplus::ColorizeOptions o;
    o.mField = opt_value(p, "field");
    if (has_opt(p, "cmap"))
        o.mCmap = opt_value(p, "cmap");
    if (has_opt(p, "vmin") != has_opt(p, "vmax"))
        throw std::runtime_error("meshio++: colorize: give both vmin and vmax, or neither");
    cli_opt_double(p, "vmin", o.mVMin);
    cli_opt_double(p, "vmax", o.mVMax);
    if (has_opt(p, "vmin") && !(o.mVMin < o.mVMax))
        throw std::runtime_error("meshio++: colorize: vmin must be below vmax");
    o.mSymmetric = has_flag(p, "symmetric");
    cli_opt_int64(p, "steps", o.mSteps);
    if (has_opt(p, "nan-color"))
        o.mNanColor = opt_value(p, "nan-color");
    cli_opt_int64(p, "component", o.mComponent);
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::ColorizeResult r = meshioplusplus::colorize(mesh, o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("vmin", r.mVMin);
        json.Field("vmax", r.mVMax);
        json.Field("location", r.mLocation);
        json.EndObject();
    } else {
        char a[32], b[32];
        meshioplusplus::detail::snprintf_c(a, sizeof(a), "%.6g", r.mVMin);
        meshioplusplus::detail::snprintf_c(b, sizeof(b), "%.6g", r.mVMax);
        std::cout << o.mField << " coloured on the " << r.mLocation << "s over [" << a << ", " << b
                  << "]\n";
    }
    return 0;
}

int cmd_feature_edges(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"angle", {}, true},
                                          {"no-feature", {}, false},
                                          {"no-boundary", {}, false},
                                          {"no-non-manifold", {}, false},
                                          {"no-inconsistent", {}, false},
                                          {"region", {}, true}},
                                         report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("feature-edges requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::FeatureEdgeOptions options;
    cli_opt_double(p, "angle", options.mFeatureAngleDeg);
    options.mFeature = !has_flag(p, "no-feature");
    options.mBoundary = !has_flag(p, "no-boundary");
    options.mNonManifold = !has_flag(p, "no-non-manifold");
    options.mInconsistent = !has_flag(p, "no-inconsistent");
    options.mRegion = opt_value(p, "region");
    meshioplusplus::FeatureEdgeResult r = meshioplusplus::feature_edges(mesh, options);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    const std::size_t edges = r.mMesh.NumCellBlocks() ? r.mMesh.Cells(0).NumCells() : 0;
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("edges", edges);
        json.Field("num_feature", r.mNumFeature);
        json.Field("num_boundary", r.mNumBoundary);
        json.Field("num_non_manifold", r.mNumNonManifold);
        json.Field("num_inconsistent", r.mNumInconsistent);
        json.EndObject();
    } else if (!has_flag(p, "quiet")) {
        char deg[32];
        meshioplusplus::detail::snprintf_c(deg, sizeof(deg), "%g", options.mFeatureAngleDeg);
        std::cout << "feature edges (" << deg << " degrees): " << edges << " written\n";
        std::cout << "  sharp:        " << r.mNumFeature << "\n";
        std::cout << "  boundary:     " << r.mNumBoundary << "\n";
        std::cout << "  non-manifold: " << r.mNumNonManifold << "\n";
        std::cout << "  inconsistent: " << r.mNumInconsistent << "\n";
    }
    return 0;
}

// A segment method by name.
meshioplusplus::SegmentMethod cli_segment_method(const std::string& rName, const char* pCommand) {
    if (rName == "angle")
        return meshioplusplus::SegmentMethod::Angle;
    if (rName == "primitive")
        return meshioplusplus::SegmentMethod::Primitive;
    throw std::runtime_error(std::string(pCommand) + ": the method must be 'angle' or 'primitive'");
}

int cmd_segment(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"angle", {}, true},
                                          {"normal-tolerance", {}, true},
                                          {"curvature-tolerance", {}, true},
                                          {"min-patch-cells", {}, true},
                                          {"region", {}, true},
                                          {"prefix", {}, true},
                                          {"method", {}, true},
                                          {"tolerance", {}, true}},
                                         report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("segment requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::SegmentOptions options;
    cli_opt_double(p, "angle", options.mFeatureAngleDeg);
    cli_opt_double(p, "normal-tolerance", options.mNormalToleranceDeg);
    cli_opt_double(p, "curvature-tolerance", options.mCurvatureTolerance);
    cli_opt_int64(p, "min-patch-cells", options.mMinPatchCells);
    options.mRegion = opt_value(p, "region");
    cli_opt_string(p, "prefix", options.mPrefix);
    if (has_opt(p, "method"))
        options.mMethod = cli_segment_method(opt_value(p, "method"), "segment");
    cli_opt_double(p, "tolerance", options.mTolerance);
    meshioplusplus::SegmentResult r = meshioplusplus::segment(mesh, options);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_patches", r.mNumPatches);
        json.Field("num_merged", r.mNumMerged);
        json.Field("num_feature_edges", r.mNumFeatureEdges);
        json.Field("num_boundary_edges", r.mNumBoundaryEdges);
        json.Field("num_non_manifold_edges", r.mNumNonManifoldEdges);
        json.EndObject();
    } else if (!has_flag(p, "quiet")) {
        char deg[32];
        meshioplusplus::detail::snprintf_c(deg, sizeof(deg), "%g", options.mFeatureAngleDeg);
        std::cout << "segment ("
                  << (options.mMethod == meshioplusplus::SegmentMethod::Primitive
                          ? std::string("primitive")
                          : std::string(deg) + " degrees")
                  << "): " << r.mNumPatches << " patch(es)\n";
        std::cout << "  merged:        " << r.mNumMerged << "\n";
        std::cout << "  feature edges: " << r.mNumFeatureEdges << "\n";
        std::cout << "  open edges:    " << r.mNumBoundaryEdges << "\n";
    }
    return 0;
}

// The `1 << type` mask of a comma-separated list of primitive names.
std::uint32_t cli_fit_types(const std::string& rList, const char* pCommand) {
    static const char* const kNames[] = {"plane", "sphere", "cylinder", "cone", "torus"};
    std::uint32_t mask = 0;
    for (std::size_t at = 0; at <= rList.size();) {
        const std::size_t comma = std::min(rList.find(',', at), rList.size());
        const std::string name = rList.substr(at, comma - at);
        at = comma + 1;
        if (name.empty())
            continue;
        bool found = false;
        for (int t = 0; t < 5; ++t)
            if (name == kNames[t]) {
                mask |= 1u << (t + 1);
                found = true;
            }
        if (!found)
            throw std::runtime_error(std::string(pCommand) + ": unknown primitive type '" + name +
                                     "'");
    }
    return mask;
}

std::vector<double> parse_doubles(const std::string& rText);  // below

int cmd_fit_primitives(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"patch-data", {}, true},
                                          {"tolerance", {}, true},
                                          {"absolute", {}, false},
                                          {"min-inlier-fraction", {}, true},
                                          {"types", {}, true},
                                          {"max-iterations", {}, true},
                                          {"region", {}, true},
                                          {"seed", {}, true},
                                          {"feature-angle", {}, true},
                                          {"rim-angle", {}, true},
                                          {"output-region", {}, true},
                                          {"used-points", {}, true},
                                          {"criterion", {}, true}},
                                         report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("fit-primitives requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::FitPrimitivesOptions options;
    cli_opt_string(p, "patch-data", options.mPatchData);
    cli_opt_double(p, "tolerance", options.mTolerance);
    options.mRelative = !has_flag(p, "absolute");
    cli_opt_double(p, "min-inlier-fraction", options.mMinInlierFraction);
    cli_opt_int64(p, "max-iterations", options.mMaxIterations);
    if (has_opt(p, "types"))
        options.mTypes = cli_fit_types(opt_value(p, "types"), "fit-primitives");
    cli_opt_string(p, "region", options.mRegion);
    for (const std::string& seed : opt_values(p, "seed")) {
        const std::vector<double> xyz = parse_doubles(seed);
        if (xyz.size() != 3)
            throw std::runtime_error("fit-primitives: --seed takes X,Y,Z");
        options.mSeeds.push_back({xyz[0], xyz[1], xyz[2]});
    }
    cli_opt_double(p, "feature-angle", options.mFeatureAngleDeg);
    cli_opt_double(p, "rim-angle", options.mRimAngleDeg);
    cli_opt_string(p, "output-region", options.mOutputRegion);
    if (has_opt(p, "used-points")) {
        const std::string u = opt_value(p, "used-points");
        using meshioplusplus::FitUsedPoints;
        if (u == "auto")
            options.mUsedPoints = FitUsedPoints::Auto;
        else if (u == "all")
            options.mUsedPoints = FitUsedPoints::All;
        else if (u == "3sigma")
            options.mUsedPoints = FitUsedPoints::Sigma3;
        else if (u == "2sigma")
            options.mUsedPoints = FitUsedPoints::Sigma2;
        else if (u == "1sigma")
            options.mUsedPoints = FitUsedPoints::Sigma1;
        else
            throw std::runtime_error(
                "fit-primitives: --used-points must be auto, all, 3sigma, 2sigma or 1sigma");
    }
    if (has_opt(p, "criterion"))
        options.mCriterion = meshioplusplus::fit_criterion_from_name(opt_value(p, "criterion"));
    meshioplusplus::FitPrimitivesResult r = meshioplusplus::fit_primitives(mesh, options);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_patches", r.mNumPatches);
        json.Field("num_plane", r.mNumPlane);
        json.Field("num_sphere", r.mNumSphere);
        json.Field("num_cylinder", r.mNumCylinder);
        json.Field("num_cone", r.mNumCone);
        json.Field("num_torus", r.mNumTorus);
        json.Field("num_unfitted", r.mNumUnfitted);
        json.Field("num_feature_cells", r.mNumFeatureCells);
        cli_names_json(json, "warnings", r.mWarnings);
        json.EndObject();
    } else if (!has_flag(p, "quiet")) {
        std::cout << "fit_primitives: " << r.mNumPatches << " patch(es)\n";
        std::cout << "  plane:     " << r.mNumPlane << "\n";
        std::cout << "  sphere:    " << r.mNumSphere << "\n";
        std::cout << "  cylinder:  " << r.mNumCylinder << "\n";
        std::cout << "  cone:      " << r.mNumCone << "\n";
        std::cout << "  torus:     " << r.mNumTorus << "\n";
        std::cout << "  unfitted:  " << r.mNumUnfitted << "\n";
        if (r.mNumFeatureCells)
            std::cout << "  feature:   " << r.mNumFeatureCells << " cells\n";
        cli_print_warnings(std::cout, "  warning: ", r.mWarnings);
    }
    return 0;
}

// --- the isogeometric layer: iga-refine, iga-sample, iga-evaluate -----------------------

// A NURBS model read from MFEM, CAD JSON, STEP or IGES.
struct CliIgaModel {
    std::string mFormat;
    std::optional<meshioplusplus::NurbsInfo> mNurbs;
    std::optional<meshioplusplus::BrepInfo> mBrep;
    Mesh mMesh;
};

CliIgaModel cli_iga_read(const std::string& rPath, const std::string& rFormat,
                         const meshioplusplus::CadReadOptions& rCad = {}) {
    CliIgaModel m;
    m.mFormat = meshioplusplus::resolve_format(rPath, rFormat);
    if (m.mFormat == "mfem") {
        m.mNurbs.emplace();
        m.mMesh = meshioplusplus::read_mfem(rPath, {}, meshioplusplus::ReadOptions{}, *m.mNurbs);
        if (m.mNurbs->mPatches.empty())
            throw std::runtime_error("'" + rPath + "' is not an MFEM NURBS mesh");
    } else if (m.mFormat == "cad_json" || m.mFormat == "step" || m.mFormat == "iges") {
        m.mBrep.emplace();
        m.mMesh = m.mFormat == "cad_json" ? meshioplusplus::read_cad_json(rPath, *m.mBrep)
                  : m.mFormat == "step"   ? meshioplusplus::read_step(rPath, *m.mBrep, rCad)
                                          : meshioplusplus::read_iges(rPath, *m.mBrep, rCad);
    } else {
        throw std::runtime_error(
            "'" + m.mFormat +
            "' carries no NURBS model (use an MFEM NURBS mesh, CAD JSON, STEP or "
            "IGES)");
    }
    return m;
}

std::array<std::int32_t, 3> cli_iga_triple(const std::string& rText, const char* pName) {
    std::vector<std::int32_t> values;
    for (std::size_t at = 0; at <= rText.size();) {
        const std::size_t comma = std::min(rText.find(',', at), rText.size());
        const std::string part = rText.substr(at, comma - at);
        at = comma + 1;
        if (!part.empty())
            values.push_back(static_cast<std::int32_t>(std::stol(part)));
    }
    if (values.empty() || values.size() > 3)
        throw std::runtime_error(std::string("--") + pName + " takes one to three integers");
    return {values[0], values[std::min<std::size_t>(1, values.size() - 1)],
            values[std::min<std::size_t>(2, values.size() - 1)]};
}

meshioplusplus::IgaSampleOptions cli_iga_sample_options(const cli_parsed& rP,
                                                        const char* pSubdivisionsOption) {
    meshioplusplus::IgaSampleOptions so;
    if (has_opt(rP, pSubdivisionsOption))
        so.mSubdivisions = static_cast<std::int32_t>(std::stol(opt_value(rP, pSubdivisionsOption)));
    if (has_opt(rP, "trim-samples"))
        so.mTrimSamples = static_cast<std::int32_t>(std::stol(opt_value(rP, "trim-samples")));
    so.mEdges = !has_flag(rP, "no-edges");
    so.mTrim = !has_flag(rP, "no-trim");
    return so;
}

// Write the (sampled) mesh; a model goes back as MFEM NURBS or CAD JSON when the
// output is that format, anything else gets the cells.
void cli_iga_write(const std::string& rPath, const std::string& rFormat, const Mesh& rMesh,
                   const std::optional<meshioplusplus::NurbsInfo>& rNurbs,
                   const std::optional<meshioplusplus::BrepInfo>& rBrep) {
    const std::string to = meshioplusplus::resolve_write_format(rPath, rFormat);
    if (to == "mfem" && rNurbs)
        meshioplusplus::write_mfem(rPath, rMesh, false, *rNurbs);
    else if (to == "cad_json" && rBrep)
        meshioplusplus::write_cad_json(rPath, rMesh, *rBrep);
    else
        write_mesh_cli(rPath, rMesh, rFormat);
}

void cli_iga_summary(const cli_parsed& rP, const char* pName, const char* pModel, const Mesh& rMesh,
                     std::size_t Patches,
                     const meshioplusplus::IgaRemoveKnotsReport* pRemoved = nullptr) {
    std::size_t ncells = 0;
    for (const auto cb : rMesh.CellRange())
        ncells += cb.NumCells();
    if (has_flag(rP, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("operation", pName);
        json.Field("model", pModel);
        json.Field("num_patches", Patches);
        json.Field("num_points", rMesh.NumPoints());
        json.Field("num_cells", ncells);
        json.Key("cell_blocks");
        json.BeginArray();
        for (const auto cb : rMesh.CellRange()) {
            json.BeginObject();
            json.Field("type", std::string(cb.Type()));
            json.Field("num_cells", cb.NumCells());
            json.EndObject();
        }
        json.EndArray();
        if (pRemoved) {
            json.Key("knots");
            json.BeginArray();
            for (const double u : pRemoved->mKnots)
                json.Number(u);
            json.EndArray();
            json.Key("requested");
            json.BeginArray();
            for (const auto n : pRemoved->mRequested)
                json.Int(n);
            json.EndArray();
            json.Key("removed");
            json.BeginArray();
            for (const auto n : pRemoved->mRemoved)
                json.Int(n);
            json.EndArray();
            json.Field("num_removed", pRemoved->mNumRemoved);
        }
        json.EndObject();
    } else if (!has_flag(rP, "quiet")) {
        std::cout << pName << ": " << Patches << " patch(es), " << rMesh.NumPoints() << " points, "
                  << ncells << " cells";
        if (pRemoved)
            std::cout << ", " << pRemoved->mNumRemoved << " knot(s) removed";
        std::cout << "\n";
    }
}

int cmd_iga_refine(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"subdivisions", {"-s"}, true},
                                          {"elevate", {"-e"}, true},
                                          {"sample-subdivisions", {}, true},
                                          {"trim-samples", {}, true},
                                          {"no-edges", {}, false},
                                          {"no-trim", {}, false}},
                                         report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("iga-refine requires exactly INFILE and OUTFILE");
    CliIgaModel model = cli_iga_read(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::IgaRefineOptions ro;
    if (has_opt(p, "subdivisions"))
        ro.mSubdivisions = cli_iga_triple(opt_value(p, "subdivisions"), "subdivisions");
    if (has_opt(p, "elevate"))
        ro.mElevate = cli_iga_triple(opt_value(p, "elevate"), "elevate");
    const meshioplusplus::IgaSampleOptions so = cli_iga_sample_options(p, "sample-subdivisions");
    Mesh mesh;
    std::size_t patches = 0;
    std::optional<meshioplusplus::NurbsInfo> mapped;
    std::optional<meshioplusplus::BrepInfo> refined;
    if (model.mNurbs) {
        const meshioplusplus::NurbsInfo r = meshioplusplus::iga_refine(*model.mNurbs, ro);
        mapped.emplace();
        mesh = meshioplusplus::iga_sample(r, so, &*mapped);
        patches = r.mPatches.size();
    } else {
        refined = meshioplusplus::iga_refine(*model.mBrep, ro);
        mesh = meshioplusplus::iga_sample(*refined, so);
        patches = refined->mPatches.size();
    }
    cli_iga_write(p.positionals[1], opt_value(p, "output-format"), mesh, mapped, refined);
    cli_iga_summary(p, "iga_refine", model.mNurbs ? "nurbs" : "brep", mesh, patches);
    return 0;
}

int cmd_iga_sample(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"subdivisions", {"-s"}, true},
                                          {"trim-samples", {}, true},
                                          {"no-edges", {}, false},
                                          {"no-trim", {}, false}},
                                         report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("iga-sample requires exactly INFILE and OUTFILE");
    CliIgaModel model = cli_iga_read(p.positionals[0], opt_value(p, "input-format"));
    const meshioplusplus::IgaSampleOptions so = cli_iga_sample_options(p, "subdivisions");
    Mesh mesh;
    std::size_t patches = 0;
    std::optional<meshioplusplus::NurbsInfo> mapped;
    if (model.mNurbs) {
        mapped.emplace();
        mesh = meshioplusplus::iga_sample(*model.mNurbs, so, &*mapped);
        patches = model.mNurbs->mPatches.size();
    } else {
        mesh = meshioplusplus::iga_sample(*model.mBrep, so);
        patches = model.mBrep->mPatches.size();
    }
    cli_iga_write(p.positionals[1], opt_value(p, "output-format"), mesh, mapped, model.mBrep);
    cli_iga_summary(p, "iga_sample", model.mNurbs ? "nurbs" : "brep", mesh, patches);
    return 0;
}

int cmd_iga_closest_point(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(
        rArgs, cli_specs({input_flag_specs(),
                          {{"point", {"-p"}, true}, {"patch", {}, true}, {"json", {}, false}}}));
    if (p.positionals.size() != 1)
        throw std::runtime_error("iga-closest-point requires exactly INFILE");
    if (!has_opt(p, "point"))
        throw std::runtime_error("iga-closest-point requires at least one --point x[,y[,z]]");
    CliIgaModel model = cli_iga_read(p.positionals[0], opt_value(p, "input-format"));
    if (!model.mNurbs)
        throw std::runtime_error(
            "iga-closest-point takes a NURBS model (an MFEM NURBS mesh), not a B-rep");
    const auto patch =
        static_cast<std::size_t>(has_opt(p, "patch") ? std::stoll(opt_value(p, "patch")) : 0);
    const std::size_t sdim = patch < model.mNurbs->mPatches.size()
                                 ? model.mNurbs->mPatches[patch].mControlPoints.Shape()[1]
                                 : 0;
    std::vector<double> flat;
    for (const std::string& text : opt_values(p, "point")) {
        std::size_t n = 0;
        for (std::size_t at = 0; at <= text.size();) {
            const std::size_t comma = std::min(text.find(',', at), text.size());
            flat.push_back(meshioplusplus::detail::stod_c(text.substr(at, comma - at)));
            at = comma + 1;
            ++n;
        }
        if (sdim && n != sdim)
            throw std::runtime_error("--point needs " + std::to_string(sdim) +
                                     " numbers per point");
    }
    const std::size_t d = sdim ? sdim : 3;
    NDArray points(meshioplusplus::DType::Float64, {flat.size() / d, d});
    std::copy(flat.begin(), flat.end(), points.As<double>());
    const meshioplusplus::IgaClosestPoint r =
        meshioplusplus::iga_closest_point(*model.mNurbs, patch, points);
    meshioplusplus::cli::JsonOut json(std::cout);
    const auto array = [&](const char* pName, const NDArray& rA) {
        json.Key(pName);
        json.BeginArray();
        for (std::size_t i = 0; i < rA.Size(); ++i)
            json.Number(rA.As<double>()[i]);
        json.EndArray();
    };
    json.BeginObject();
    json.Field("num_points", points.Shape()[0]);
    json.Field("space_dim", r.mPoints.Shape()[1]);
    array("params", r.mParams);
    array("points", r.mPoints);
    array("distances", r.mDistances);
    json.EndObject();
    std::cout << "\n";
    return 0;
}

int cmd_iga_remove_knots(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"direction", {"-d"}, true},
                                          {"knot", {"-k"}, true},
                                          {"tolerance", {"-t"}, true},
                                          {"patch", {}, true},
                                          {"sample-subdivisions", {}, true}},
                                         report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("iga-remove-knots requires exactly INFILE and OUTFILE");
    CliIgaModel model = cli_iga_read(p.positionals[0], opt_value(p, "input-format"));
    if (!model.mNurbs)
        throw std::runtime_error(
            "iga-remove-knots takes a NURBS model (an MFEM NURBS mesh), not a B-rep");
    const auto patch =
        static_cast<std::size_t>(has_opt(p, "patch") ? std::stoll(opt_value(p, "patch")) : 0);
    const auto direction = static_cast<std::int32_t>(
        has_opt(p, "direction") ? std::stol(opt_value(p, "direction")) : 0);
    double tolerance = 0.0;
    if (has_opt(p, "tolerance"))
        tolerance = meshioplusplus::detail::stod_c(opt_value(p, "tolerance"));
    std::vector<double> knots;
    for (const std::string& text : opt_values(p, "knot"))
        knots.push_back(meshioplusplus::detail::stod_c(text));
    const meshioplusplus::IgaSampleOptions so = cli_iga_sample_options(p, "sample-subdivisions");
    meshioplusplus::IgaRemoveKnotsReport report;
    const meshioplusplus::NurbsInfo reduced = meshioplusplus::iga_remove_knots(
        *model.mNurbs, patch, direction, knots, tolerance, &report);
    std::optional<meshioplusplus::NurbsInfo> mapped;
    mapped.emplace();
    const Mesh mesh = meshioplusplus::iga_sample(reduced, so, &*mapped);
    cli_iga_write(p.positionals[1], opt_value(p, "output-format"), mesh, mapped, std::nullopt);
    cli_iga_summary(p, "iga_remove_knots", "nurbs", mesh, reduced.mPatches.size(), &report);
    return 0;
}

int cmd_iga_bezier(const std::vector<std::string>& rArgs) {
    auto p =
        cli_parse(rArgs, cli_specs({io_flag_specs(), {{"patch", {}, true}}, report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("iga-bezier requires exactly INFILE and OUTFILE");
    CliIgaModel model = cli_iga_read(p.positionals[0], opt_value(p, "input-format"));
    if (!model.mNurbs)
        throw std::runtime_error(
            "iga-bezier takes a NURBS model (an MFEM NURBS mesh), not a B-rep");
    const auto patch =
        static_cast<std::size_t>(has_opt(p, "patch") ? std::stoll(opt_value(p, "patch")) : 0);
    const Mesh mesh = meshioplusplus::iga_bezier_extract(*model.mNurbs, patch);
    write_mesh_cli(p.positionals[1], mesh, opt_value(p, "output-format"));
    cli_iga_summary(p, "iga_bezier_extract", "nurbs", mesh, 1);
    return 0;
}

// --- mesh generation from CAD: mesh-cad-surface ----------------------------------------

int cmd_mesh_cad_surface(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"size", {"-s"}, true},
                                          {"deflection", {}, true},
                                          {"min-points-per-edge", {}, true},
                                          {"tolerance", {}, true},
                                          {"no-face-ids", {}, false},
                                          {"no-edges", {}, false},
                                          {"no-match", {}, false},
                                          {"strict", {}, false},
                                          {"max-points", {}, true},
                                          {"min-angle", {}, true},
                                          {"smooth", {}, true},
                                          {"smooth-method", {}, true},
                                          {"order", {}, true},
                                          {"curvature-deviation", {}, true},
                                          {"cells-across-gaps", {}, true},
                                          {"grading", {}, true},
                                          {"pole-rings", {}, true},
                                          {"face-sizes", {}, true},
                                          {"edge-sizes", {}, true},
                                          {"background", {}, true},
                                          {"background-array", {}, true},
                                          {"metric-background", {}, true},
                                          {"metric-array", {}, true},
                                          {"metric-error", {}, true},
                                          {"metric", {}, true},
                                          {"virtual-edges", {}, false},
                                          {"reparam-condition-number", {}, true},
                                          {"no-model-tolerances", {}, false},
                                          {"no-virtual-faces", {}, false},
                                          // On by default since v19.0.0: still accepted.
                                          {"model-tolerances", {}, false},
                                          {"virtual-faces", {}, false},
                                          {"lop-corners", {}, false},
                                          {"untangle", {}, false},
                                          {"quads", {}, true},
                                          {"quad-pairs", {}, true},
                                          {"heal", {}, false},
                                          {"sew-tolerance", {}, true}},
                                         report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("mesh-cad-surface requires exactly INFILE and OUTFILE");
    if (!has_opt(p, "size"))
        throw std::runtime_error("mesh-cad-surface requires --size H");
    CliIgaModel model =
        cli_iga_read(p.positionals[0], opt_value(p, "input-format"), cli_cad_read_options(p));
    if (!model.mBrep)
        throw std::runtime_error("mesh-cad-surface needs a B-rep (CAD JSON, STEP or IGES), not '" +
                                 model.mFormat + "'");
    meshioplusplus::MeshCadSurfaceOptions o;
    o.mTargetSize = meshioplusplus::detail::stod_c(opt_value(p, "size"));
    cli_opt_double(p, "deflection", o.mMaxChordalDeviation);
    cli_opt_int64(p, "min-points-per-edge", o.mMinPointsPerEdge);
    cli_opt_double(p, "tolerance", o.mGeometricTolerance);
    o.mRecordFaceIds = !has_flag(p, "no-face-ids");
    o.mEdges = !has_flag(p, "no-edges");
    o.mMatchUnreferencedTrims = !has_flag(p, "no-match");
    o.mStrict = has_flag(p, "strict");
    cli_opt_int64(p, "max-points", o.mMaxPoints);
    cli_opt_double(p, "min-angle", o.mMinAngleDeg);
    cli_opt_int64(p, "smooth", o.mSmoothIterations);
    if (has_opt(p, "smooth-method")) {
        const std::string m = opt_value(p, "smooth-method");
        if (m == "laplacian")
            o.mSmoothMethod = meshioplusplus::MeshCadSmoothing::Laplacian;
        else if (m == "odt")
            o.mSmoothMethod = meshioplusplus::MeshCadSmoothing::Odt;
        else
            throw std::runtime_error("mesh-cad-surface: --smooth-method must be laplacian or odt");
    }
    if (has_opt(p, "order"))
        o.mOrder = static_cast<std::int32_t>(std::stoi(opt_value(p, "order")));
    cli_opt_double(p, "curvature-deviation", o.mCurvatureDeviation);
    cli_opt_double(p, "cells-across-gaps", o.mCellsAcrossGaps);
    cli_opt_double(p, "grading", o.mGrading);
    if (has_opt(p, "pole-rings"))
        o.mPoleRings = static_cast<std::int32_t>(std::stoi(opt_value(p, "pole-rings")));
    if (has_opt(p, "metric")) {
        const std::string m = opt_value(p, "metric");
        if (m == "mean")
            o.mMetric = meshioplusplus::MeshCadMetric::Mean;
        else if (m == "varying")
            o.mMetric = meshioplusplus::MeshCadMetric::Varying;
        else
            throw std::runtime_error("mesh-cad-surface: --metric must be mean or varying");
    }
    // Given sizes (v17.19.0): "K=H,K=H" with 0-based indices.
    meshioplusplus::MeshCadSizeSources sources;
    const auto pairs = [&](const char* pName) {
        std::vector<std::pair<std::int64_t, double>> v;
        if (!has_opt(p, pName))
            return v;
        auto list = meshioplusplus::detail::make_classic_istringstream(opt_value(p, pName));
        std::string item;
        while (std::getline(list, item, ',')) {
            const auto eq = item.find('=');
            if (eq == std::string::npos)
                throw std::runtime_error(std::string("mesh-cad-surface: --") + pName +
                                         " takes K=H pairs, comma-separated");
            v.emplace_back(std::stoll(item.substr(0, eq)),
                           meshioplusplus::detail::stod_c(item.substr(eq + 1)));
        }
        return v;
    };
    sources.mFaceSizes = pairs("face-sizes");
    sources.mEdgeSizes = pairs("edge-sizes");
    sources.mVirtualEdges = has_flag(p, "virtual-edges");
    meshioplusplus::Mesh background;
    if (has_opt(p, "background")) {
        background = read_mesh_cli(opt_value(p, "background"), "");
        sources.pBackground = &background;
        sources.mBackgroundArray = opt_value(p, "background-array", "size");
    }
    // A metric from a Hessian (roadmap 6.10.2).
    meshioplusplus::Mesh metric_background;
    if (has_opt(p, "metric-background")) {
        metric_background = read_mesh_cli(opt_value(p, "metric-background"), "");
        sources.pMetricBackground = &metric_background;
    }
    cli_opt_string(p, "metric-array", sources.mMetricArray);
    cli_opt_double(p, "metric-error", sources.mMetricError);
    // v17.20.0: the reparametrisation, model tolerances and virtual faces.
    cli_opt_double(p, "reparam-condition-number", o.mReparamConditionNumber);
    meshioplusplus::MeshCadSurfaceExtras extras;
    // On by default since v19.0.0; `--model-tolerances`/`--virtual-faces`
    // are still accepted and change nothing.
    extras.mModelTolerances = !has_flag(p, "no-model-tolerances");
    extras.mVirtualFaces = !has_flag(p, "no-virtual-faces");
    extras.mLopCorners = has_flag(p, "lop-corners");
    extras.mUntangle = has_flag(p, "untangle");
    if (has_opt(p, "quads")) {
        const std::string q = opt_value(p, "quads");
        if (q == "none")
            extras.mQuads = meshioplusplus::MeshCadQuads::None;
        else if (q == "dominant")
            extras.mQuads = meshioplusplus::MeshCadQuads::Dominant;
        else if (q == "all")
            extras.mQuads = meshioplusplus::MeshCadQuads::All;
        else
            throw std::runtime_error("mesh-cad-surface: --quads must be none, dominant or all");
    }
    if (has_opt(p, "quad-pairs")) {
        const std::string q = opt_value(p, "quad-pairs");
        if (q == "matching")
            extras.mQuadPairs = meshioplusplus::MeshCadQuadPairs::Matching;
        else if (q == "greedy")
            extras.mQuadPairs = meshioplusplus::MeshCadQuadPairs::Greedy;
        else
            throw std::runtime_error("mesh-cad-surface: --quad-pairs must be matching or greedy");
    }
    meshioplusplus::MeshCadSizeReport size_report;
    meshioplusplus::MeshCadSurfaceExtrasReport extras_report;
    const meshioplusplus::MeshCadSurfaceResult r = meshioplusplus::mesh_cad_surface(
        *model.mBrep, o, sources, extras, &size_report, &extras_report);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_points", r.mNumPoints);
        json.Field("num_triangles", r.mNumTriangles);
        json.Field("num_edge_segments", r.mNumEdgeSegments);
        json.Field("num_faces", r.mNumFaces);
        json.Field("num_failed", r.mNumFailed);
        json.Field("num_edges", r.mNumEdges);
        json.Field("num_open_edges", r.mNumOpenEdges);
        json.Field("num_non_manifold_edges", r.mNumNonManifoldEdges);
        json.Field("num_misoriented_edges", r.mNumMisorientedEdges);
        json.Field("num_degenerate_dropped", r.mNumDegenerateDropped);
        json.Field("tolerance", r.mTolerance);
        json.Field("min_angle_deg", r.mMinAngleDeg);
        json.Field("max_angle_deg", r.mMaxAngleDeg);
        json.Field("min_edge", r.mMinEdge);
        json.Field("max_edge", r.mMaxEdge);
        json.Field("max_edge_gap", r.mMaxEdgeGap);
        json.Key("faces");
        json.BeginArray();
        for (const meshioplusplus::MeshCadFaceRecord& f : r.mFaces) {
            json.BeginObject();
            json.Field("face", f.mFace);
            json.Field("id", f.mId);
            json.Field("status", meshioplusplus::mesh_cad_face_status_name(f.mStatus));
            json.Field("reason", f.mReason);
            json.Field("num_triangles", f.mNumTriangles);
            json.Field("num_interior_points", f.mNumInteriorPoints);
            json.Field("num_degenerate_dropped", f.mNumDegenerateDropped);
            json.Field("min_angle_deg", f.mMinAngleDeg);
            json.Field("max_angle_deg", f.mMaxAngleDeg);
            json.Field("min_edge", f.mMinEdge);
            json.Field("max_edge", f.mMaxEdge);
            json.Field("num_refinement_points", f.mNumRefinementPoints);
            json.Field("num_smoothed", f.mNumSmoothed);
            json.Field("min_input_angle_deg", f.mMinInputAngleDeg);
            json.Field("below_bound", f.mBelowBound);
            json.Field("bound_deg", f.mBoundDeg);
            json.Key("corners");
            json.BeginArray();
            for (const meshioplusplus::MeshCadCorner& c : f.mSmallAngleCorners) {
                json.BeginObject();
                json.Field("face", c.mFace);
                json.Field("point", c.mPoint);
                json.Field("u", c.mU);
                json.Field("v", c.mV);
                json.Key("x");
                json.BeginArray();
                for (const double x : c.mX)
                    json.Number(x);
                json.EndArray();
                json.Field("angle_deg", c.mAngleDeg);
                json.Field("min_forced_deg", c.mMinForcedDeg);
                json.Field("reach", c.mReach);
                json.Field("pole", c.mPole);
                json.EndObject();
            }
            json.EndArray();
            json.Key("limited_by_edges");
            json.BeginArray();
            const auto face = static_cast<std::size_t>(f.mFace);
            if (face < size_report.mLimitedByEdges.size())
                for (const std::int64_t e : size_report.mLimitedByEdges[face])
                    json.Int(e);
            json.EndArray();
            json.EndObject();
        }
        json.EndArray();
        cli_names_json(json, "warnings", r.mWarnings);
        json.Field("num_refinement_points", r.mNumRefinementPoints);
        json.Field("num_faces_below_bound", r.mNumFacesBelowBound);
        json.Field("num_smoothed", r.mNumSmoothed);
        json.Key("angle_histogram");
        json.BeginArray();
        for (const std::int64_t b : r.mAngleHistogram)
            json.Int(b);
        json.EndArray();
        json.Field("num_curved_straightened", r.mNumCurvedStraightened);
        json.Key("virtual_edges");
        json.BeginArray();
        for (const auto& r_chain : size_report.mVirtualEdges) {
            json.BeginArray();
            for (const std::int64_t e : r_chain)
                json.Int(e);
            json.EndArray();
        }
        json.EndArray();
        json.Key("reparametrised");
        json.BeginArray();
        for (const auto& r_f : extras_report.mReparametrised) {
            json.BeginObject();
            json.Field("face", r_f.mFace);
            json.Field("condition_number", r_f.mConditionNumber);
            json.Field("condition_number_disc", r_f.mConditionNumberDisc);
            json.Field("taken", r_f.mTaken);
            json.Field("method", std::string(r_f.mMethod == 1   ? "conformal"
                                             : r_f.mMethod == 2 ? "mean_value"
                                             : r_f.mMethod == 3 ? "annulus"
                                                                : "none"));
            json.Field("reason", r_f.mReason);
            json.EndObject();
        }
        json.EndArray();
        json.Key("merged_faces");
        json.BeginArray();
        for (const auto& r_m : extras_report.mMergedFaces) {
            json.BeginObject();
            json.Field("sliver", r_m.mSliver);
            json.Field("host", r_m.mHost);
            json.Field("width", r_m.mWidth);
            json.Key("edges");
            json.BeginArray();
            for (const std::int64_t e : r_m.mEdges)
                json.Int(e);
            json.EndArray();
            json.Field("merged", r_m.mMerged);
            json.Field("reason", r_m.mReason);
            json.EndObject();
        }
        json.EndArray();
        json.Key("tolerance_uses");
        json.BeginArray();
        for (const auto& r_t : extras_report.mToleranceUses) {
            json.BeginObject();
            json.Field("edge", r_t.mEdge);
            json.Field("declared", r_t.mDeclared);
            json.Field("gap", r_t.mGap);
            json.Field("where", r_t.mWhere);
            json.EndObject();
        }
        json.EndArray();
        json.Key("lopped_corners");
        json.BeginArray();
        for (const auto& r_c : extras_report.mLoppedCorners) {
            json.BeginObject();
            json.Field("face", r_c.mFace);
            json.Field("point", r_c.mPoint);
            json.Field("angle_deg", r_c.mAngleDeg);
            json.Field("lfs0", r_c.mLfs0);
            json.Field("lop_radius", r_c.mLopRadius);
            json.Field("turning_deg", r_c.mTurningDeg);
            json.Field("stated_bound_deg", r_c.mStatedBoundDeg);
            json.Field("num_forced", r_c.mNumForced);
            json.Field("min_forced_deg", r_c.mMinForcedDeg);
            json.Field("within_two_radii", r_c.mWithinTwoRadii);
            json.Field("guaranteed", r_c.mGuaranteed);
            json.Field("reason", r_c.mReason);
            json.EndObject();
        }
        json.EndArray();
        json.Field("num_untangled", extras_report.mNumUntangled);
        json.Field("num_quads", extras_report.mNumQuads);
        json.Field("num_leftover_triangles", extras_report.mNumLeftoverTriangles);
        json.Field("min_quad_scaled_jacobian", extras_report.mMinQuadScaledJacobian);
        json.Field("min_metric_angle", extras_report.mMinMetricAngleDeg);
        json.EndObject();
    } else if (!has_flag(p, "quiet")) {
        std::cout << "mesh_cad_surface\n"
                  << "  faces:          " << r.mNumFaces << " (" << r.mNumFailed << " failed)\n"
                  << "  points:         " << r.mNumPoints << "\n"
                  << "  triangles:      " << r.mNumTriangles << "\n"
                  << "  edge segments:  " << r.mNumEdgeSegments << "\n"
                  << "  open edges:     " << r.mNumOpenEdges << "\n";
        if (o.mMinAngleDeg > 0.0 || o.mSmoothIterations > 0)
            std::cout << "  refinement:     " << r.mNumRefinementPoints << " points, "
                      << r.mNumSmoothed << " smoothing moves, " << r.mNumFacesBelowBound
                      << " faces below the bound\n";
        if (o.mOrder > 1)
            std::cout << "  curved:         order " << o.mOrder << ", " << r.mNumCurvedStraightened
                      << " kept straight-sided"
                      << (extras.mUntangle
                              ? ", " + std::to_string(extras_report.mNumUntangled) + " untangled"
                              : std::string())
                      << "\n";
        if (extras.mQuads != meshioplusplus::MeshCadQuads::None) {
            char sj[32];
            meshioplusplus::detail::snprintf_c(sj, sizeof(sj), "%.3f",
                                               extras_report.mMinQuadScaledJacobian);
            std::cout << "  quads:          " << extras_report.mNumQuads << " ("
                      << extras_report.mNumLeftoverTriangles
                      << " triangles left), least scaled Jacobian " << sj << "\n";
        }
        if (sources.pMetricBackground) {
            char ma[32];
            meshioplusplus::detail::snprintf_c(ma, sizeof(ma), "%.2f",
                                               extras_report.mMinMetricAngleDeg);
            std::cout << "  metric angles:  from " << ma << " degrees\n";
        }
        for (const meshioplusplus::MeshCadFaceRecord& f : r.mFaces) {
            if (f.mStatus != meshioplusplus::MeshCadFaceStatus::Ok)
                std::cout << "  face " << f.mFace << ": "
                          << meshioplusplus::mesh_cad_face_status_name(f.mStatus) << ": "
                          << f.mReason << "\n";
            for (const meshioplusplus::MeshCadCorner& c : f.mSmallAngleCorners) {
                char angle[32];
                char forced[32];
                meshioplusplus::detail::snprintf_c(angle, sizeof(angle), "%.2f", c.mAngleDeg);
                meshioplusplus::detail::snprintf_c(forced, sizeof(forced), "%.2f", c.mMinForcedDeg);
                std::cout << "  face " << f.mFace << ": "
                          << (c.mPole ? std::string("pole")
                                      : std::string("corner of ") + angle + " degrees")
                          << " at point " << c.mPoint
                          << (c.mMinForcedDeg < 180.0
                                  ? std::string(" keeps triangles down to ") + forced + " degrees"
                                  : std::string(" forces no triangle"))
                          << "\n";
            }
        }
        for (const auto& r_c : extras_report.mLoppedCorners) {
            char angle[32];
            char radius[32];
            char bound[32];
            meshioplusplus::detail::snprintf_c(angle, sizeof(angle), "%.2f", r_c.mAngleDeg);
            meshioplusplus::detail::snprintf_c(radius, sizeof(radius), "%g", r_c.mLopRadius);
            meshioplusplus::detail::snprintf_c(bound, sizeof(bound), "%.2f", r_c.mStatedBoundDeg);
            std::cout << "  face " << r_c.mFace << ": corner of " << angle << " degrees at point "
                      << r_c.mPoint << " lopped at radius " << radius << "; bound " << bound
                      << " degrees "
                      << (r_c.mGuaranteed ? std::string("guaranteed")
                                          : "not stated: " + r_c.mReason)
                      << "\n";
        }
    }
    return 0;
}

int cmd_iga_evaluate(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({input_flag_specs(),
                                         {{"param", {"-p"}, true},
                                          {"patch", {}, true},
                                          {"derivatives", {}, true},
                                          {"trim-samples", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 1)
        throw std::runtime_error("iga-evaluate requires exactly INFILE");
    if (!has_opt(p, "param"))
        throw std::runtime_error("iga-evaluate requires at least one --param u[,v[,w]]");
    CliIgaModel model = cli_iga_read(p.positionals[0], opt_value(p, "input-format"));
    const auto patch =
        static_cast<std::size_t>(has_opt(p, "patch") ? std::stoll(opt_value(p, "patch")) : 0);
    const auto derivatives = static_cast<std::int32_t>(
        has_opt(p, "derivatives") ? std::stol(opt_value(p, "derivatives")) : 0);
    const auto trim_samples = static_cast<std::int32_t>(
        has_opt(p, "trim-samples") ? std::stol(opt_value(p, "trim-samples")) : 16);
    const std::size_t dim = model.mNurbs ? (patch < model.mNurbs->mPatches.size()
                                                ? model.mNurbs->mPatches[patch].mDegrees.size()
                                                : 0)
                                         : 2;
    // Every --param, point after point (the parser keeps the values of a repeated option).
    std::vector<double> flat;
    for (const std::string& text : opt_values(p, "param")) {
        std::size_t n = 0;
        for (std::size_t at = 0; at <= text.size();) {
            const std::size_t comma = std::min(text.find(',', at), text.size());
            flat.push_back(meshioplusplus::detail::stod_c(text.substr(at, comma - at)));
            at = comma + 1;
            ++n;
        }
        if (dim && n != dim)
            throw std::runtime_error("--param needs " + std::to_string(dim) + " numbers per point");
    }
    const std::size_t d = dim ? dim : 2;
    NDArray params(meshioplusplus::DType::Float64, {flat.size() / d, d});
    std::copy(flat.begin(), flat.end(), params.As<double>());
    const meshioplusplus::IgaEvaluation e =
        model.mNurbs
            ? meshioplusplus::iga_evaluate(*model.mNurbs, patch, params, derivatives)
            : meshioplusplus::iga_evaluate(*model.mBrep, patch, params, derivatives, trim_samples);
    meshioplusplus::cli::JsonOut json(std::cout);
    const auto array = [&](const char* pName, const NDArray& rA) {
        json.Key(pName);
        json.BeginArray();
        for (std::size_t i = 0; i < rA.Size(); ++i) {
            if (rA.Dtype() == meshioplusplus::DType::UInt8)
                json.Bool(rA.As<std::uint8_t>()[i] != 0);
            else
                json.Number(rA.As<double>()[i]);
        }
        json.EndArray();
    };
    json.BeginObject();
    json.Field("num_points", params.Shape()[0]);
    json.Field("space_dim", e.mPoints.Shape()[1]);
    array("points", e.mPoints);
    json.Key("fields");
    json.BeginArray();
    for (const NDArray& f : e.mFields) {
        json.BeginObject();
        json.Field("components", f.Shape()[1]);
        array("values", f);
        json.EndObject();
    }
    json.EndArray();
    if (e.mDerivatives.Size())
        array("derivatives", e.mDerivatives);
    if (e.mNormals.Size())
        array("normals", e.mNormals);
    if (e.mSecondDerivatives.Size())
        array("second_derivatives", e.mSecondDerivatives);
    if (model.mBrep)
        array("inside", e.mInside);
    json.EndObject();
    std::cout << "\n";
    return 0;
}

// A RANSAC seed: a decimal or `0x` hexadecimal integer in [0, 2^64).
std::uint64_t cli_ransac_seed(const std::string& rText, const char* pCommand) {
    const bool hex = rText.size() > 2 && rText[0] == '0' && (rText[1] == 'x' || rText[1] == 'X');
    const std::string digits = hex ? rText.substr(2) : rText;
    const char* valid = hex ? "0123456789abcdefABCDEF" : "0123456789";
    if (digits.empty() || digits.find_first_not_of(valid) != std::string::npos)
        throw std::runtime_error(std::string(pCommand) +
                                 ": --ransac-seed must be a non-negative integer, got '" + rText +
                                 "'");
    try {
        return static_cast<std::uint64_t>(std::stoull(digits, nullptr, hex ? 16 : 10));
    } catch (const std::out_of_range&) {
        throw std::runtime_error(std::string(pCommand) + ": --ransac-seed must lie in [0, 2^64)");
    }
}

// Why refinement stopped, as the reports name it.
const char* cli_refine_stop_name(meshioplusplus::RefineStop Stop) {
    switch (Stop) {
        case meshioplusplus::RefineStop::Unchanged:
            return "unchanged";
        case meshioplusplus::RefineStop::SmallGain:
            return "small_gain";
        case meshioplusplus::RefineStop::IterationCap:
            return "iteration_cap";
        case meshioplusplus::RefineStop::EnergyRose:
            return "energy_rose";
    }
    return "unchanged";
}

int cmd_refine_patches(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({input_flag_specs(),
                                         {{"tolerance", {}, true},
                                          {"absolute", {}, false},
                                          {"normal-weight", {}, true},
                                          {"epsilon", {}, true},
                                          {"feature-angle", {}, true},
                                          {"max-iterations", {}, true},
                                          {"min-patch-cells", {}, true},
                                          {"ransac-seed", {}, true},
                                          {"types", {}, true},
                                          {"no-split", {}, false},
                                          {"no-merge", {}, false},
                                          {"prefix", {}, true}},
                                         report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("refine-patches requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::RefinePatchesOptions options;
    cli_opt_double(p, "tolerance", options.mTolerance);
    options.mRelative = !has_flag(p, "absolute");
    cli_opt_double(p, "normal-weight", options.mNormalWeight);
    cli_opt_double(p, "epsilon", options.mEpsilon);
    cli_opt_double(p, "feature-angle", options.mFeatureAngleDeg);
    cli_opt_int64(p, "max-iterations", options.mMaxIterations);
    cli_opt_int64(p, "min-patch-cells", options.mMinPatchCells);
    if (has_opt(p, "ransac-seed"))
        options.mRansacSeed = cli_ransac_seed(opt_value(p, "ransac-seed"), "refine-patches");
    if (has_opt(p, "types"))
        options.mTypes = cli_fit_types(opt_value(p, "types"), "refine-patches");
    options.mAllowSplit = !has_flag(p, "no-split");
    options.mAllowMerge = !has_flag(p, "no-merge");
    cli_opt_string(p, "prefix", options.mPrefix);
    // An unsegmented surface is segmented first, at the same feature angle.
    if (!mesh.HasCellData("segment:patch")) {
        meshioplusplus::SegmentOptions so;
        so.mFeatureAngleDeg = options.mFeatureAngleDeg;
        mesh = meshioplusplus::segment(mesh, so).mMesh;
    }
    meshioplusplus::RefinePatchesResult r = meshioplusplus::refine_patches(mesh, options);
    write_mesh_cli(p.positionals[1], r.mMesh, "");
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_patches", r.mNumPatches);
        json.Field("num_iterations", r.mNumIterations);
        json.Field("num_splits", r.mNumSplits);
        json.Field("num_merges", r.mNumMerges);
        json.Field("num_absorbed", r.mNumAbsorbed);
        json.Field("num_primitive", r.mNumPrimitive);
        json.Field("num_freeform", r.mNumFreeform);
        json.Field("num_facets", r.mNumFacets);
        json.Field("tolerance", r.mTolerance);
        json.Field("explained_area_fraction", r.mExplainedAreaFraction);
        json.Field("initial_explained_area_fraction", r.mInitialExplainedAreaFraction);
        json.Field("hausdorff_max", r.mHausdorffMax);
        json.Field("hausdorff_rms", r.mHausdorffRms);
        json.Field("initial_energy", r.mInitialEnergy);
        json.Field("energy", r.mEnergy);
        json.Field("stop", cli_refine_stop_name(r.mStop));
        json.EndObject();
    } else if (!has_flag(p, "quiet")) {
        std::cout << "refine_patches: " << r.mNumPatches << " patch(es) after " << r.mNumIterations
                  << " iteration(s) (" << cli_refine_stop_name(r.mStop) << ")\n";
        std::cout << "  primitive: " << r.mNumPrimitive << "\n";
        std::cout << "  freeform:  " << r.mNumFreeform << "\n";
        std::cout << "  facets:    " << r.mNumFacets << "\n";
        std::cout << "  splits " << r.mNumSplits << ", merges " << r.mNumMerges << ", absorbed "
                  << r.mNumAbsorbed << "\n";
        std::cout << "  explained area " << r.mInitialExplainedAreaFraction << " -> "
                  << r.mExplainedAreaFraction << ", Hausdorff " << r.mHausdorffMax << " (tolerance "
                  << r.mTolerance << ")\n";
    }
    return 0;
}

int cmd_to_cad(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({input_flag_specs(),
                                         {{"segment-method", {}, true},
                                          {"segment-tolerance", {}, true},
                                          {"curvature-tolerance", {}, true},
                                          {"min-patch-cells", {}, true},
                                          {"fit-tolerance", {}, true},
                                          {"tolerance", {}, true},
                                          {"no-exact-edges", {}, false},
                                          {"types", {}, true},
                                          {"mesh-deflection", {}, true},
                                          {"max-demotion-rounds", {}, true},
                                          {"no-freeform", {}, false},
                                          {"freeform-degree", {}, true},
                                          {"freeform-max-control", {}, true},
                                          {"no-freeform-split", {}, false},
                                          {"no-fillets", {}, false},
                                          {"no-threads", {}, false},
                                          {"no-merge-faces", {}, false},
                                          {"backend", {}, true},
                                          {"refine", {}, false},
                                          {"max-refine-iterations", {}, true},
                                          {"refine-epsilon", {}, true},
                                          {"normal-weight", {}, true},
                                          {"no-refine-merge", {}, false},
                                          {"no-refine-split", {}, false},
                                          {"ransac-seed", {}, true},
                                          {"refine-tolerance", {}, true},
                                          {"freeform-general", {}, false},
                                          {"freeform-tolerance", {}, true},
                                          {"freeform-smoothing", {}, true},
                                          {"max-freeform-poles", {}, true},
                                          {"max-freeform-iterations", {}, true},
                                          {"max-freeform-splits", {}, true},
                                          {"sew-tolerance", {}, true},
                                          {"extend-surfaces", {}, false},
                                          {"snap-junctions", {}, false},
                                          {"face-deviation", {}, false},
                                          {"freeform-mode", {}, true},
                                          {"freeform-parameterization", {}, true},
                                          {"g1-tolerance", {}, true},
                                          {"extraordinary-vertex", {}, true},
                                          {"local-refine", {}, true},
                                          {"freeform-fit-schedule", {}, true},
                                          {"freeform-objective", {}, true},
                                          {"freeform-max-control-points", {}, true},
                                          {"layout-target-patch-size", {}, true},
                                          {"layout-max-valence-deviation", {}, true},
                                          {"resegment-rounds", {}, true},
                                          {"no-layout-snap-to-features", {}, false},
                                          {"no-validate-by-surface-sampling", {}, false},
                                          {"constrain-primitives", {}, false},
                                          {"validation-report", {}, false},
                                          {"validation-acceptance", {}, false},
                                          {"kinematic-surfaces", {}, false},
                                          {"freeform-g1-solve", {}, true},
                                          {"mesh-out", {}, true},
                                          {"cad-json", {}, true}},
                                         report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("to-cad requires exactly INFILE and OUTFILE.step");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    // An unlabelled skin is segmented and fitted here, so the tolerances that
    // matter most for a scan are reachable from the command line. The
    // primitive method (the default) fits at its own tolerance, as a length.
    meshioplusplus::FitPrimitivesOptions fo;
    if (!mesh.HasCellData("segment:patch")) {
        meshioplusplus::SegmentOptions so;
        so.mMethod = cli_segment_method(
            has_opt(p, "segment-method") ? opt_value(p, "segment-method") : "primitive", "to-cad");
        cli_opt_double(p, "segment-tolerance", so.mTolerance);
        cli_opt_double(p, "curvature-tolerance", so.mCurvatureTolerance);
        cli_opt_int64(p, "min-patch-cells", so.mMinPatchCells);
        mesh = meshioplusplus::segment(mesh, so).mMesh;
        if (so.mMethod == meshioplusplus::SegmentMethod::Primitive) {
            double lo[3] = {0.0, 0.0, 0.0}, hi[3] = {0.0, 0.0, 0.0};
            const NDArray& pts = mesh.Points();
            const std::size_t dim = mesh.PointDim();
            for (std::size_t i = 0; i < mesh.NumPoints(); ++i)
                for (std::size_t k = 0; k < dim && k < 3; ++k) {
                    const double v = meshioplusplus::detail::read_double(pts, i * dim + k);
                    lo[k] = i == 0 ? v : std::min(lo[k], v);
                    hi[k] = i == 0 ? v : std::max(hi[k], v);
                }
            const double diag =
                std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) +
                          (hi[2] - lo[2]) * (hi[2] - lo[2]));
            if (diag > 0.0) {
                fo.mTolerance = so.mTolerance * diag;
                fo.mRelative = false;
            }
        }
    }
    if (!mesh.HasFieldData("fit:patch_id")) {
        if (has_opt(p, "fit-tolerance")) {
            fo.mTolerance = meshioplusplus::detail::stod_c(opt_value(p, "fit-tolerance"));
            fo.mRelative = true;
        }
        mesh = meshioplusplus::fit_primitives(mesh, fo).mMesh;
    }
    meshioplusplus::FitCadOptions options;
    cli_opt_double(p, "tolerance", options.mTolerance);
    options.mExactEdges = !has_flag(p, "no-exact-edges");
    if (has_opt(p, "types"))
        options.mTypes = cli_fit_types(opt_value(p, "types"), "to-cad");
    cli_opt_double(p, "mesh-deflection", options.mMeshDeflection);
    cli_opt_int64(p, "max-demotion-rounds", options.mMaxDemotionRounds);
    options.mFreeform = !has_flag(p, "no-freeform");
    if (has_opt(p, "freeform-degree"))
        options.mFreeformDegree =
            static_cast<std::int32_t>(std::stoi(opt_value(p, "freeform-degree")));
    cli_opt_int64(p, "freeform-max-control", options.mFreeformMaxControl);
    options.mFreeformSplit = !has_flag(p, "no-freeform-split");
    options.mFillets = !has_flag(p, "no-fillets");
    options.mThreads = !has_flag(p, "no-threads");
    options.mMergeFaces = !has_flag(p, "no-merge-faces");
    if (has_opt(p, "backend")) {
        const std::string backend = opt_value(p, "backend");
        if (backend == "auto")
            options.mBackend = meshioplusplus::FitCadBackend::Auto;
        else if (backend == "occt")
            options.mBackend = meshioplusplus::FitCadBackend::Occt;
        else if (backend == "native")
            options.mBackend = meshioplusplus::FitCadBackend::Native;
        else
            throw std::runtime_error("to-cad: the backend must be 'auto', 'occt' or 'native'");
    }
    options.mRefineSegmentation = has_flag(p, "refine");
    cli_opt_int64(p, "max-refine-iterations", options.mRefine.mMaxIterations);
    cli_opt_double(p, "refine-epsilon", options.mRefine.mEpsilon);
    cli_opt_double(p, "normal-weight", options.mRefine.mNormalWeight);
    options.mRefine.mAllowMerge = !has_flag(p, "no-refine-merge");
    options.mRefine.mAllowSplit = !has_flag(p, "no-refine-split");
    if (has_opt(p, "ransac-seed"))
        options.mRefine.mRansacSeed = cli_ransac_seed(opt_value(p, "ransac-seed"), "to-cad");
    cli_opt_double(p, "refine-tolerance", options.mRefine.mTolerance);
    options.mFreeformGeneral = has_flag(p, "freeform-general");
    cli_opt_double(p, "freeform-tolerance", options.mFreeformTolerance);
    cli_opt_double(p, "freeform-smoothing", options.mFreeformSmoothing);
    cli_opt_int64(p, "max-freeform-poles", options.mMaxFreeformPoles);
    cli_opt_int64(p, "max-freeform-iterations", options.mMaxFreeformIterations);
    cli_opt_int64(p, "max-freeform-splits", options.mMaxFreeformSplits);
    cli_opt_double(p, "sew-tolerance", options.mSewTolerance);
    options.mExtendSurfaces = has_flag(p, "extend-surfaces");
    options.mSnapJunctions = has_flag(p, "snap-junctions");
    options.mFaceDeviation = has_flag(p, "face-deviation");
    // The freeform modes (v17.12.0): a keyword's position in its list.
    const auto keyword = [&](const char* pFlag, std::initializer_list<const char*> Words) {
        const std::string v = opt_value(p, pFlag);
        std::int32_t i = 0;
        std::string list;
        for (const char* w : Words) {
            if (v == w)
                return i;
            list += (i ? ", " : "") + std::string(w);
            ++i;
        }
        throw std::runtime_error(std::string("to-cad: --") + pFlag + " must be one of " + list);
    };
    if (has_opt(p, "freeform-mode"))
        options.mFreeformMode = static_cast<meshioplusplus::FitCadFreeformMode>(
            keyword("freeform-mode", {"legacy", "adaptive", "network", "auto"}));
    if (has_opt(p, "freeform-parameterization"))
        options.mFreeformParameterization = static_cast<meshioplusplus::FitCadParameterization>(
            keyword("freeform-parameterization", {"auto", "projection", "lscm", "harmonic"}));
    if (has_opt(p, "extraordinary-vertex"))
        options.mExtraordinaryVertex = static_cast<meshioplusplus::FitCadExtraordinaryVertex>(
            keyword("extraordinary-vertex", {"g0", "g1", "g1x", "g1xx"}));
    if (has_opt(p, "local-refine"))
        options.mLocalRefine = static_cast<meshioplusplus::FitCadLocalRefine>(
            keyword("local-refine", {"knots", "thb"}));
    if (has_opt(p, "freeform-fit-schedule"))
        options.mFreeformFitSchedule = static_cast<meshioplusplus::FitCadFreeformFitSchedule>(
            keyword("freeform-fit-schedule", {"legacy", "continuation"}));
    if (has_opt(p, "freeform-objective"))
        options.mFreeformObjective = static_cast<meshioplusplus::FitCadFreeformObjective>(
            keyword("freeform-objective", {"default", "pdm", "tdm", "sdm"}));
    if (has_opt(p, "freeform-g1-solve"))
        options.mFreeformG1Solve = static_cast<meshioplusplus::FitCadNetworkG1Solve>(
            keyword("freeform-g1-solve", {"sweeps", "coupled"}));
    cli_opt_double(p, "g1-tolerance", options.mFreeformG1ToleranceDeg);
    cli_opt_int64(p, "freeform-max-control-points", options.mFreeformMaxControlPoints);
    cli_opt_double(p, "layout-target-patch-size", options.mLayoutTargetPatchSize);
    cli_opt_int64(p, "layout-max-valence-deviation", options.mLayoutMaxValenceDeviation);
    cli_opt_int64(p, "resegment-rounds", options.mResegmentRounds);
    options.mLayoutSnapToFeatures = !has_flag(p, "no-layout-snap-to-features");
    options.mValidateBySurfaceSampling = !has_flag(p, "no-validate-by-surface-sampling");
    options.mConstrainPrimitives = has_flag(p, "constrain-primitives");
    options.mValidationReport = has_flag(p, "validation-report");
    options.mValidationAcceptance = has_flag(p, "validation-acceptance");
    options.mKinematicSurfaces = has_flag(p, "kinematic-surfaces");
    const bool modes = options.mFreeformMode != meshioplusplus::FitCadFreeformMode::Legacy;
    static const char* const kModes[] = {"legacy", "adaptive", "network", "auto"};
    meshioplusplus::FitCadResult r = meshioplusplus::fit_cad(mesh, p.positionals[1], options);
    const char* engine = r.mBackend == meshioplusplus::FitCadBackend::Native ? "native" : "occt";
    if (has_opt(p, "mesh-out"))
        write_mesh_cli(opt_value(p, "mesh-out"), r.mMesh, "");
    if (has_opt(p, "cad-json"))
        meshioplusplus::write_cad_json(opt_value(p, "cad-json"), r.mMesh, r.mBrep);
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("valid", r.mValid);
        json.Field("backend", std::string(engine));
        json.Field("closed", r.mClosed);
        json.Field("tolerance", r.mTolerance);
        json.Field("volume", r.mVolume);
        json.Field("skin_volume", r.mSkinVolume);
        json.Field("volume_ratio", r.mVolumeRatio);
        json.Field("max_deviation", r.mMaxDeviation);
        json.Field("num_faces", r.mCounts.mNumFaces);
        json.Field("num_plane", r.mCounts.mNumPlane);
        json.Field("num_sphere", r.mCounts.mNumSphere);
        json.Field("num_cylinder", r.mCounts.mNumCylinder);
        json.Field("num_cone", r.mCounts.mNumCone);
        json.Field("num_torus", r.mCounts.mNumTorus);
        json.Field("num_faceted_faces", r.mCounts.mNumFacetedFaces);
        json.Field("num_patches", r.mCounts.mNumPatches);
        json.Field("num_demoted", r.mCounts.mNumDemoted);
        json.Field("num_exact_edges", r.mNumExactEdges);
        json.Field("num_approx_edges", r.mNumApproxEdges);
        json.Field("num_solids", r.mNumSolids);
        json.Field("num_bspline", r.mNumBspline);
        json.Field("num_split_patches", r.mNumSplitPatches);
        json.Field("num_fillet", r.mNumFillet);
        json.Field("num_helical", r.mNumHelical);
        json.Field("num_variable_fillet", r.mNumVariableFillet);
        json.Field("num_blend", r.mNumBlend);
        json.Field("num_rounded_thread", r.mNumRoundedThread);
        json.Field("num_vertex_blend", r.mNumVertexBlend);
        json.Field("num_chamfer", r.mNumChamfer);
        json.Field("num_conic_blend", r.mNumConicBlend);
        json.Field("num_tapered_thread", r.mNumTaperedThread);
        json.Field("num_variable_pitch_thread", r.mNumVariablePitchThread);
        // Only a run that refined reports it, so the shape is otherwise unchanged.
        if (r.mRefined) {
            json.Field("refined", true);
            json.Field("refine_iterations", r.mRefineIterations);
            json.Field("num_refine_splits", r.mNumRefineSplits);
            json.Field("num_refine_merges", r.mNumRefineMerges);
            json.Field("initial_explained_area_fraction", r.mInitialExplainedAreaFraction);
            json.Field("explained_area_fraction", r.mExplainedAreaFraction);
            json.Field("refinement_kept", r.mRefinementKept);
        }
        // Likewise each Phase 3 option reports only when it is set.
        if (options.mFreeformGeneral) {
            json.Field("num_freeform_general", r.mNumFreeformGeneral);
            json.Field("num_freeform_refinements", r.mNumFreeformRefinements);
            json.Field("avg_freeform_poles", r.mAvgFreeformPoles);
        }
        if (options.mExtendSurfaces)
            json.Field("num_extended_edges", r.mNumExtendedEdges);
        if (options.mSnapJunctions)
            json.Field("num_snapped_junctions", r.mNumSnappedJunctions);
        if (options.mFaceDeviation) {
            json.Field("hausdorff_max", r.mHausdorffMax);
            json.Field("hausdorff_rms", r.mHausdorffRms);
        }
        if (options.mConstrainPrimitives) {
            json.Field("num_constrained_primitives", r.mNumConstrainedPrimitives);
            json.Field("num_constraint_groups", r.mNumConstraintGroups);
        }
        if (options.mValidationReport) {
            json.Field("validation_reported", r.mValidationReported);
            json.Field("cad_to_mesh_max", r.mCadToMeshMax);
            json.Field("cad_to_mesh_p95", r.mCadToMeshP95);
            json.Field("cad_to_mesh_p99", r.mCadToMeshP99);
            json.Field("mesh_to_cad_max", r.mMeshToCadMax);
            json.Field("mesh_to_cad_p95", r.mMeshToCadP95);
            json.Field("mesh_to_cad_p99", r.mMeshToCadP99);
            json.Field("normal_deviation_max_deg", r.mNormalDeviationMaxDeg);
            json.Field("normal_deviation_p95_deg", r.mNormalDeviationP95Deg);
            json.Field("step_round_trip_checked", r.mStepRoundTripChecked);
            json.Field("step_round_trip_valid", r.mStepRoundTripValid);
            json.Field("step_round_trip_volume_ratio", r.mStepRoundTripVolumeRatio);
            json.Field("total_freeform_control_points", r.mTotalFreeformControlPoints);
        }
        if (options.mKinematicSurfaces) {
            json.Field("num_extrusion", r.mNumExtrusion);
            json.Field("num_revolution", r.mNumRevolution);
            json.Field("num_kinematic_helical", r.mNumKinematicHelical);
        }
        // The freeform modes report only outside the legacy mode.
        if (modes) {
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
            json.Field("freeform_mode", std::string(kModes[static_cast<int>(r.mFreeformMode) & 3]));
            json.Field("brep_checked", r.mBrepChecked);
            json.Field("num_freeform_adaptive", r.mNumFreeformAdaptive);
            json.Field("num_network_patches", r.mNumNetworkPatches);
            json.Field("num_network_edges", r.mNumNetworkEdges);
            json.Field("num_extraordinary_vertices", r.mNumExtraordinaryVertices);
            json.Field("num_resegmented", r.mNumResegmented);
            json.Field("num_escalations", r.mNumEscalations);
            json.Field("facet_area_fraction", r.mFacetAreaFraction);
            json.Field("max_g1_angle_deg", r.mMaxG1AngleDeg);
            json.Field("max_g1_angle_away_deg", r.mMaxG1AngleAwayDeg);
            json.Field("max_g1_angle_at_ev_deg", r.mMaxG1AngleAtEvDeg);
            json.Field("num_coupled_regions", r.mNumCoupledRegions);
            json.Field("max_freeform_distance", r.mMaxFreeformDistance);
            json.Field("rms_freeform_distance", r.mRmsFreeformDistance);
            json.Key("faces");
            json.BeginArray();
            for (const meshioplusplus::FitCadFaceRecord& f : r.mFaces) {
                json.BeginObject();
                json.Field("patch", f.mPatch);
                json.Field("face", f.mFace);
                json.Field("kind", f.mKind);
                json.Field("param_method", kParams[static_cast<int>(f.mParamMethod)]);
                json.Field("num_ctrl", f.mNumControl);
                json.Field("iterations", f.mIterations);
                json.Field("refinements", f.mRefinements);
                json.Field("max_dist", f.mMaxDist);
                json.Field("rms_dist", f.mRmsDist);
                json.Field("reverse_max_dist", f.mReverseMaxDist);
                json.Field("max_g1_angle_deg", f.mMaxG1AngleDeg);
                json.Field("escalation_steps", f.mEscalationSteps);
                json.Field("demotion_reason", kReasons[static_cast<int>(f.mDemotionReason)]);
                json.EndObject();
            }
            json.EndArray();
        }
        json.EndObject();
    } else if (!has_flag(p, "quiet")) {
        std::cout << "to-cad (" << engine << "): " << r.mCounts.mNumFaces << " face(s) in "
                  << r.mNumSolids << " solid(s), " << (r.mValid ? "valid" : "NOT valid") << ", "
                  << (r.mClosed ? "closed" : "NOT closed") << "\n";
        std::cout << "  plane:     " << r.mCounts.mNumPlane << "\n";
        std::cout << "  sphere:    " << r.mCounts.mNumSphere << "\n";
        std::cout << "  cylinder:  " << r.mCounts.mNumCylinder << "\n";
        std::cout << "  cone:      " << r.mCounts.mNumCone << "\n";
        std::cout << "  torus:     " << r.mCounts.mNumTorus << "\n";
        std::cout << "  bspline:   " << r.mNumBspline;
        if (r.mNumSplitPatches > 0)
            std::cout << " (" << r.mNumSplitPatches << " split piece(s))";
        std::cout << "\n";
        std::cout << "  fillet:    " << r.mNumFillet;
        if (r.mNumVariableFillet > 0 || r.mNumBlend > 0)
            std::cout << " (" << r.mNumVariableFillet << " of varying radius, " << r.mNumBlend
                      << " blend(s))";
        if (r.mNumConicBlend > 0)
            std::cout << " (" << r.mNumConicBlend << " conic)";
        std::cout << "\n";
        std::cout << "  helical:   " << r.mNumHelical;
        if (r.mNumRoundedThread > 0)
            std::cout << " (" << r.mNumRoundedThread << " rounded)";
        if (r.mNumTaperedThread > 0 || r.mNumVariablePitchThread > 0)
            std::cout << " (" << r.mNumTaperedThread << " tapered, " << r.mNumVariablePitchThread
                      << " of varying pitch)";
        std::cout << "\n";
        std::cout << "  chamfer:   " << r.mNumChamfer << "\n";
        std::cout << "  vertex:    " << r.mNumVertexBlend << " vertex blend(s)\n";
        std::cout << "  facets:    " << r.mCounts.mNumFacetedFaces << "\n";
        std::cout << "  demoted:   " << r.mCounts.mNumDemoted << " patch(es)\n";
        if (r.mRefined)
            std::cout << "  refined: " << r.mNumRefineSplits << " split(s), " << r.mNumRefineMerges
                      << " merge(s) in " << r.mRefineIterations << " iteration(s); explained area "
                      << r.mInitialExplainedAreaFraction << " -> " << r.mExplainedAreaFraction
                      << (r.mRefinementKept ? "; refined patches kept" : "; original patches kept")
                      << "\n";
        if (options.mFreeformGeneral)
            std::cout << "  general freeform: " << r.mNumFreeformGeneral << " face(s), "
                      << r.mNumFreeformRefinements << " knot insertion round(s), "
                      << r.mAvgFreeformPoles << " pole(s) on average\n";
        if (options.mExtendSurfaces)
            std::cout << "  extended: " << r.mNumExtendedEdges << " surface(s)\n";
        if (options.mSnapJunctions)
            std::cout << "  snapped:  " << r.mNumSnappedJunctions << " junction(s)\n";
        if (options.mFaceDeviation)
            std::cout << "  face deviation: Hausdorff " << r.mHausdorffMax << ", RMS "
                      << r.mHausdorffRms << "\n";
        if (options.mConstrainPrimitives)
            std::cout << "  constrained: " << r.mNumConstrainedPrimitives << " primitive(s) in "
                      << r.mNumConstraintGroups << " group(s)\n";
        if (options.mValidationReport)
            std::cout << "  validation: CAD to mesh " << r.mCadToMeshMax << " (P95 "
                      << r.mCadToMeshP95 << "), mesh to CAD " << r.mMeshToCadMax << " (P95 "
                      << r.mMeshToCadP95 << "), normals " << r.mNormalDeviationMaxDeg
                      << " deg; STEP read back: "
                      << (r.mStepRoundTripChecked ? (r.mStepRoundTripValid ? "valid" : "NOT valid")
                                                  : "not checked")
                      << "\n";
        if (options.mKinematicSurfaces)
            std::cout << "  kinematic: " << r.mNumExtrusion << " extrusion(s), " << r.mNumRevolution
                      << " revolution(s), " << r.mNumKinematicHelical << " helical face(s)\n";
        if (modes)
            std::cout << "  freeform (" << kModes[static_cast<int>(r.mFreeformMode) & 3]
                      << "): " << r.mNumFreeformAdaptive << " adaptive face(s), "
                      << r.mNumNetworkPatches << " network patch(es), " << r.mNumEscalations
                      << " escalation(s), facet area " << r.mFacetAreaFraction << "\n";
        std::cout << "  volume ratio " << r.mVolumeRatio << ", max deviation " << r.mMaxDeviation
                  << " (tolerance " << r.mTolerance << ")\n";
    }
    return r.mValid ? 0 : 2;
}

int cmd_region_adjacency(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs,
                       cli_specs({io_flag_specs(), {{"regions", {}, true}}, report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("region-adjacency requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    std::vector<meshioplusplus::RegionSelector> selectors;
    for (const std::string& value : opt_values(p, "regions")) {
        std::size_t start = 0;
        while (start <= value.size()) {
            const std::size_t comma = value.find(',', start);
            const std::string name = value.substr(start, comma - start);
            if (!name.empty()) {
                meshioplusplus::RegionSelector selector;
                selector.mName = name;
                selector.mKind = static_cast<std::int32_t>(meshioplusplus::RegionKind::Cell);
                selectors.push_back(std::move(selector));
            }
            if (comma == std::string::npos)
                break;
            start = comma + 1;
        }
    }
    const Mesh out = meshioplusplus::region_adjacency(mesh, selectors);
    write_mesh_cli(p.positionals[1], out, opt_value(p, "output-format"));
    std::int64_t facets = 0;
    double area = 0.0;
    for (std::size_t b = 0; b < out.NumCellBlocks(); ++b) {
        const NDArray& measures = out.CellData("interface:measure", b);
        facets += static_cast<std::int64_t>(out.Cells(b).NumCells());
        for (std::size_t i = 0; i < measures.Size(); ++i)
            area += meshioplusplus::detail::read_double(measures, i);
    }
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("facets", facets);
        json.Field("measure", area);
        json.EndObject();
    } else if (!has_flag(p, "quiet")) {
        char measure[64];
        meshioplusplus::detail::snprintf_c(measure, sizeof(measure), "%g", area);
        std::cout << "region adjacency: " << facets << " shared facets, measure " << measure
                  << " written\n";
    }
    return 0;
}

void cli_json_side_entries(meshioplusplus::cli::JsonOut& rJson, const NDArray& rEntries) {
    rJson.BeginArray();
    const std::size_t count = rEntries.Shape().empty() ? 0 : rEntries.Shape()[0];
    for (std::size_t i = 0; i < count; ++i) {
        rJson.BeginArray();
        rJson.Int(meshioplusplus::detail::read_int(rEntries, 2 * i));
        rJson.Int(meshioplusplus::detail::read_int(rEntries, 2 * i + 1));
        rJson.EndArray();
    }
    rJson.EndArray();
}

int cmd_find_interface(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({input_flag_specs(),
                                         {{"format-b", {}, true},
                                          {"output-format", {"-o"}, true},
                                          {"region-a", {}, true},
                                          {"region-b", {}, true},
                                          {"mesh-b", {}, true},
                                          {"mode", {}, true},
                                          {"master", {}, true},
                                          {"gap-tolerance", {}, true},
                                          {"angle-tolerance", {}, true},
                                          {"overlap-tolerance", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("find-interface requires exactly INFILE and OUTFILE");
    if (!has_opt(p, "region-a") || !has_opt(p, "region-b"))
        throw std::runtime_error("find-interface requires --region-a and --region-b");
    Mesh mesh_a = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    const std::string mesh_b_path = opt_value(p, "mesh-b");
    Mesh mesh_b;
    if (!mesh_b_path.empty())
        mesh_b = read_mesh_cli(mesh_b_path, opt_value(p, "format-b"));
    meshioplusplus::RegionSelector region_a, region_b;
    region_a.mName = opt_value(p, "region-a");
    region_a.mKind = static_cast<std::int32_t>(meshioplusplus::RegionKind::Cell);
    region_b.mName = opt_value(p, "region-b");
    region_b.mKind = static_cast<std::int32_t>(meshioplusplus::RegionKind::Cell);
    meshioplusplus::FindInterfaceOptions options;
    const std::string mode = opt_value(p, "mode", "conforming");
    if (mode == "conforming")
        options.mMode = meshioplusplus::InterfaceMode::Conforming;
    else if (mode == "proximity")
        options.mMode = meshioplusplus::InterfaceMode::Proximity;
    else
        throw std::runtime_error("find-interface: --mode must be conforming or proximity");
    const std::string master = opt_value(p, "master", "a");
    if (master == "a")
        options.mMaster = meshioplusplus::InterfaceMaster::A;
    else if (master == "b")
        options.mMaster = meshioplusplus::InterfaceMaster::B;
    else
        throw std::runtime_error("find-interface: --master must be a or b");
    cli_opt_double(p, "gap-tolerance", options.mGapTolerance);
    cli_opt_double(p, "angle-tolerance", options.mAngleTolerance);
    cli_opt_double(p, "overlap-tolerance", options.mOverlapTolerance);
    auto result = mesh_b_path.empty()
                      ? meshioplusplus::find_interface(mesh_a, region_a, region_b, options)
                      : meshioplusplus::find_interface(mesh_a, region_a, mesh_b, region_b, options);
    write_mesh_cli(p.positionals[1], result.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_pairs", result.mReport.mNumPairs);
        json.Field("area", result.mReport.mArea);
        json.Field("max_gap", result.mReport.mMaxGap);
        json.Field("unmatched_a", result.mReport.mUnmatchedA);
        json.Field("unmatched_b", result.mReport.mUnmatchedB);
        json.Key("side_a");
        cli_json_side_entries(json, result.mSideA.mEntries);
        json.Key("side_b");
        cli_json_side_entries(json, result.mSideB.mEntries);
        json.EndObject();
    } else {
        char area[40], gap[40];
        meshioplusplus::detail::snprintf_c(area, sizeof(area), "%g", result.mReport.mArea);
        meshioplusplus::detail::snprintf_c(gap, sizeof(gap), "%g", result.mReport.mMaxGap);
        std::cout << "find interface: " << result.mReport.mNumPairs << " facet pair(s), area "
                  << area << ", max gap " << gap << " written\n";
    }
    return 0;
}

void cli_json_xyz(meshioplusplus::cli::JsonOut& rJson, const NDArray& rValues, std::size_t Row) {
    rJson.BeginArray();
    for (std::size_t d = 0; d < 3; ++d)
        rJson.Number(meshioplusplus::detail::read_double(rValues, 3 * Row + d));
    rJson.EndArray();
}

std::string cli_csv_number(double Value) {
    char buffer[48];
    meshioplusplus::detail::snprintf_c(buffer, sizeof(buffer), "%g", Value);
    return buffer;
}

void cli_contact_pairs_json(meshioplusplus::cli::JsonOut& rJson,
                            const meshioplusplus::ContactPairsResult& rResult) {
    const std::size_t count = rResult.mSlavePoint.Shape()[0];
    rJson.BeginObject();
    rJson.Field("num_pairs", count);
    rJson.Key("pairs");
    rJson.BeginArray();
    for (std::size_t i = 0; i < count; ++i) {
        rJson.BeginObject();
        rJson.Field("slave_point", meshioplusplus::detail::read_int(rResult.mSlavePoint, i));
        rJson.Field("master_cell", meshioplusplus::detail::read_int(rResult.mMasterCell, i));
        rJson.Field("master_facet", meshioplusplus::detail::read_int(rResult.mMasterFacet, i));
        rJson.Field("master_subfacet",
                    meshioplusplus::detail::read_int(rResult.mMasterSubfacet, i));
        rJson.Key("local_coordinates");
        cli_json_xyz(rJson, rResult.mLocalCoordinates, i);
        rJson.Key("closest_point");
        cli_json_xyz(rJson, rResult.mClosestPoint, i);
        rJson.Field("gap", meshioplusplus::detail::read_double(rResult.mGap, i));
        rJson.Key("normal");
        cli_json_xyz(rJson, rResult.mNormal, i);
        rJson.EndObject();
    }
    rJson.EndArray();
    rJson.Key("unmatched");
    rJson.BeginArray();
    for (std::size_t i = 0; i < rResult.mUnmatched.Size(); ++i)
        rJson.Int(meshioplusplus::detail::read_int(rResult.mUnmatched, i));
    rJson.EndArray();
    rJson.EndObject();
}

void cli_contact_pairs_csv(std::ostream& rStream, const meshioplusplus::ContactPairsResult& rResult,
                           bool Full) {
    if (Full)
        rStream
            << "slave_point,master_cell,master_facet,master_subfacet,u,v,w,x,y,z,gap,nx,ny,nz\n";
    else
        rStream << "slave_point,master_cell,master_facet,master_subfacet,gap\n";
    const std::size_t count = rResult.mSlavePoint.Shape()[0];
    for (std::size_t i = 0; i < count; ++i) {
        rStream << std::to_string(meshioplusplus::detail::read_int(rResult.mSlavePoint, i)) << ','
                << std::to_string(meshioplusplus::detail::read_int(rResult.mMasterCell, i)) << ','
                << std::to_string(meshioplusplus::detail::read_int(rResult.mMasterFacet, i)) << ','
                << std::to_string(meshioplusplus::detail::read_int(rResult.mMasterSubfacet, i));
        if (Full) {
            for (const NDArray* array : {&rResult.mLocalCoordinates, &rResult.mClosestPoint})
                for (std::size_t d = 0; d < 3; ++d)
                    rStream << ','
                            << cli_csv_number(
                                   meshioplusplus::detail::read_double(*array, 3 * i + d));
            rStream << ',' << cli_csv_number(meshioplusplus::detail::read_double(rResult.mGap, i));
            for (std::size_t d = 0; d < 3; ++d)
                rStream << ','
                        << cli_csv_number(
                               meshioplusplus::detail::read_double(rResult.mNormal, 3 * i + d));
        } else {
            rStream << ',' << cli_csv_number(meshioplusplus::detail::read_double(rResult.mGap, i));
        }
        rStream << '\n';
    }
}

int cmd_contact_pairs(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, {
                                  {"slave-region", {}, true},
                                  {"master-region", {}, true},
                                  {"slave-format", {}, true},
                                  {"master-format", {}, true},
                                  {"output", {"-o"}, true},
                                  {"tolerance", {}, true},
                                  {"require-complete", {}, false},
                                  {"json", {}, false},
                              });
    if (p.positionals.size() != 2)
        throw std::runtime_error("contact-pairs requires exactly SLAVE_FILE and MASTER_FILE");
    if (!has_opt(p, "slave-region") || !has_opt(p, "master-region"))
        throw std::runtime_error("contact-pairs requires --slave-region and --master-region");
    Mesh slave = read_mesh_cli(p.positionals[0], opt_value(p, "slave-format"));
    Mesh master = read_mesh_cli(p.positionals[1], opt_value(p, "master-format"));
    meshioplusplus::RegionSelector slave_region, master_region;
    slave_region.mName = opt_value(p, "slave-region");
    slave_region.mKind = static_cast<std::int32_t>(meshioplusplus::RegionKind::Point);
    master_region.mName = opt_value(p, "master-region");
    master_region.mKind = static_cast<std::int32_t>(meshioplusplus::RegionKind::Cell);
    meshioplusplus::ContactPairsOptions options;
    cli_opt_double(p, "tolerance", options.mTolerance);
    options.mRequireComplete = has_flag(p, "require-complete");
    const auto result =
        meshioplusplus::contact_pairs(slave, slave_region, master, master_region, options);
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        cli_contact_pairs_json(json, result);
        return 0;
    }
    const std::string output = opt_value(p, "output");
    if (output.empty()) {
        cli_contact_pairs_csv(std::cout, result, false);
    } else {
        auto file = meshioplusplus::detail::make_classic_ofstream(output);
        if (!file)
            throw WriteError("meshio++: contact-pairs: cannot open output '" + output + "'");
        cli_contact_pairs_csv(file, result, true);
    }
    return 0;
}

int cmd_split_interface(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"side-region", {}, true},
                                          {"side-entries", {}, true},
                                          {"add-cohesive", {}, false},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("split-interface requires exactly INFILE and OUTFILE");
    if (has_opt(p, "side-region") == has_opt(p, "side-entries"))
        throw std::runtime_error(
            "split-interface requires exactly one of --side-region and --side-entries");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::RegionSelector side;
    side.mKind = static_cast<std::int32_t>(meshioplusplus::RegionKind::Side);
    if (has_opt(p, "side-entries")) {
        const std::string& text = opt_value(p, "side-entries");
        std::vector<std::int64_t> values;
        std::size_t pos = 0;
        auto skip_space = [&]() {
            while (pos < text.size() && std::isspace(static_cast<unsigned char>(text[pos])))
                ++pos;
        };
        auto expect = [&](char c) {
            skip_space();
            if (pos >= text.size() || text[pos] != c)
                throw std::runtime_error(
                    "split-interface: --side-entries must be a JSON list of [cell, facet] pairs");
            ++pos;
        };
        auto integer = [&]() {
            skip_space();
            const std::size_t start = pos;
            if (pos < text.size() && (text[pos] == '-' || text[pos] == '+'))
                ++pos;
            const std::size_t digits = pos;
            while (pos < text.size() && text[pos] >= '0' && text[pos] <= '9')
                ++pos;
            if (digits == pos)
                throw std::runtime_error(
                    "split-interface: --side-entries contains a non-integer entry");
            return std::stoll(text.substr(start, pos - start));
        };
        expect('[');
        skip_space();
        if (pos < text.size() && text[pos] != ']') {
            while (true) {
                expect('[');
                values.push_back(integer());
                expect(',');
                values.push_back(integer());
                expect(']');
                skip_space();
                if (pos < text.size() && text[pos] == ',') {
                    ++pos;
                    continue;
                }
                break;
            }
        }
        expect(']');
        skip_space();
        if (pos != text.size())
            throw std::runtime_error("split-interface: trailing text in --side-entries");
        Mesh with_side = meshioplusplus::detail::clone_mesh(mesh);
        NDArray entries = NDArray::Uninit(DType::Int64, {values.size() / 2, 2});
        std::copy(values.begin(), values.end(), entries.As<std::int64_t>());
        with_side.AddRegion(meshioplusplus::Region(
            "cli:interface", meshioplusplus::RegionKind::Side, std::move(entries)));
        mesh = std::move(with_side);
        side.mName = "cli:interface";
    } else {
        side.mName = opt_value(p, "side-region");
    }
    meshioplusplus::SplitInterfaceOptions options;
    options.mAddCohesive = has_flag(p, "add-cohesive");
    const auto result = meshioplusplus::split_interface(mesh, side, options);
    write_mesh_cli(p.positionals[1], result.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_duplicated_points", result.mNumDuplicatedPoints);
        json.Field("num_cohesive_cells", result.mNumCohesiveCells);
        json.EndObject();
    } else {
        std::cout << "split interface: duplicated " << result.mNumDuplicatedPoints
                  << " point(s), added " << result.mNumCohesiveCells << " cohesive cell(s)\n";
    }
    return 0;
}

int cmd_hausdorff(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, {
                                  {"input-format-a", {}, true},
                                  {"input-format-b", {}, true},
                                  {"region-a", {}, true},
                                  {"region-b", {}, true},
                                  {"face-samples", {}, true},
                                  {"max", {}, true},
                                  {"json", {}, false},
                              });
    if (p.positionals.size() != 2)
        throw std::runtime_error("hausdorff requires exactly INFILE_A and INFILE_B");
    Mesh a = read_mesh_cli(p.positionals[0], opt_value(p, "input-format-a"));
    Mesh b = read_mesh_cli(p.positionals[1], opt_value(p, "input-format-b"));
    meshioplusplus::HausdorffOptions options;
    options.mRegionA = opt_value(p, "region-a");
    options.mRegionB = opt_value(p, "region-b");
    cli_opt_int64(p, "face-samples", options.mFaceSamples);
    const meshioplusplus::HausdorffResult r = meshioplusplus::hausdorff_distance(a, b, options);
    const bool has_max = has_opt(p, "max");
    const double limit = has_max ? meshioplusplus::detail::stod_c(opt_value(p, "max")) : 0.0;
    const bool failed = has_max && r.mDistance > limit;
    // "%.9g" / "%g", the Python CLI's own formats.
    auto g = [](double v) {
        char buf[32];
        meshioplusplus::detail::snprintf_c(buf, sizeof(buf), "%.9g", v);
        return std::string(buf);
    };
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("distance", r.mDistance);
        json.Field("a_to_b", r.mAtoB);
        json.Field("b_to_a", r.mBtoA);
        json.Field("mean_a_to_b", r.mMeanAtoB);
        json.Field("rms_a_to_b", r.mRmsAtoB);
        json.Field("mean_b_to_a", r.mMeanBtoA);
        json.Field("rms_b_to_a", r.mRmsBtoA);
        json.Field("num_samples_a", r.mNumSamplesA);
        json.Field("num_samples_b", r.mNumSamplesB);
        json.Key("worst_point_a");
        json.BeginArray();
        for (double v : r.mWorstPointA)
            json.Number(v);
        json.EndArray();
        json.Key("worst_point_b");
        json.BeginArray();
        for (double v : r.mWorstPointB)
            json.Number(v);
        json.EndArray();
        if (has_max) {
            json.Field("max", limit);
            json.Field("passed", !failed);
        }
        json.EndObject();
    } else {
        std::cout << "Hausdorff distance: " << g(r.mDistance) << "\n";
        std::cout << "  A -> B: max " << g(r.mAtoB) << ", mean " << g(r.mMeanAtoB) << ", rms "
                  << g(r.mRmsAtoB) << " (" << r.mNumSamplesA << " samples)\n";
        std::cout << "  B -> A: max " << g(r.mBtoA) << ", mean " << g(r.mMeanBtoA) << ", rms "
                  << g(r.mRmsBtoA) << " (" << r.mNumSamplesB << " samples)\n";
        if (has_max) {
            char lim[32];
            meshioplusplus::detail::snprintf_c(lim, sizeof(lim), "%g", limit);
            std::cout << "  " << (failed ? "FAIL" : "pass") << ": limit " << lim << "\n";
        }
    }
    return failed ? 1 : 0;
}

// Comma-separated numbers, exactly `Count` of them (any count when 0).
std::vector<double> cli_numbers(const std::string& rText, std::size_t Count, const char* pFlag) {
    std::vector<double> out;
    std::size_t start = 0;
    while (true) {
        const auto comma = rText.find(',', start);
        out.push_back(meshioplusplus::detail::stod_c(rText.substr(start, comma - start)));
        if (comma == std::string::npos)
            break;
        start = comma + 1;
    }
    if (Count != 0 && out.size() != Count)
        throw std::runtime_error(std::string("periodic: ") + pFlag + " expects " +
                                 std::to_string(Count) + " numbers, got " +
                                 std::to_string(out.size()));
    return out;
}

// metric: intersect, normalise, clamp and grade metric fields. See
// operations/metric.hpp.
int cmd_metric(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"arrays", {}, true},
                                          {"output", {}, true},
                                          {"target-vertices", {}, true},
                                          {"norm", {}, true},
                                          {"hmin", {}, true},
                                          {"hmax", {}, true},
                                          {"gradation", {}, true},
                                          {"max-sweeps", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("metric requires INFILE OUTFILE");
    meshioplusplus::PrepareMetricOptions o;
    {
        auto in = meshioplusplus::detail::make_classic_istringstream(opt_value(p, "arrays"));
        std::string name;
        while (std::getline(in, name, ','))
            if (!name.empty())
                o.mArrays.push_back(name);
    }
    cli_opt_string(p, "output", o.mOutput);
    const auto number = [&](const char* pName, double& rOut) {
        if (has_opt(p, pName))
            rOut = meshioplusplus::detail::stod_c(opt_value(p, pName));
    };
    number("target-vertices", o.mTargetVertices);
    number("norm", o.mNorm);
    number("hmin", o.mHmin);
    number("hmax", o.mHmax);
    number("gradation", o.mGradation);
    cli_opt_int64(p, "max-sweeps", o.mMaxSweeps);
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::PrepareMetricResult r = meshioplusplus::prepare_metric(mesh, o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[1]);
        json.Field("complexity_before", r.mComplexityBefore);
        json.Field("complexity_after", r.mComplexityAfter);
        json.Field("num_graded", r.mNumGraded);
        json.Field("sweeps", r.mSweeps);
        json.EndObject();
        return 0;
    }
    char buf[96];
    meshioplusplus::detail::snprintf_c(buf, sizeof(buf), "%.6g -> %.6g", r.mComplexityBefore,
                                       r.mComplexityAfter);
    std::cout << "metric complexity " << buf << "; " << r.mNumGraded << " point(s) graded\n";
    return 0;
}

// untangle: move nodes until no tetrahedron or hexahedron corner is inverted.
// See operations/untangle.hpp.
int cmd_untangle(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"no-fix-boundary", {}, false},
                                          {"rings", {}, true},
                                          {"smooth", {}, false},
                                          {"max-sweeps", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("untangle requires INFILE OUTFILE");
    meshioplusplus::UntangleOptions o;
    o.mFixBoundary = !has_flag(p, "no-fix-boundary");
    o.mSmooth = has_flag(p, "smooth");
    cli_opt_int64(p, "rings", o.mRings);
    cli_opt_int64(p, "max-sweeps", o.mMaxSweeps);
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::UntangleResult r = meshioplusplus::untangle(mesh, o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[1]);
        json.Field("num_inverted_before", r.mNumInvertedBefore);
        json.Field("num_inverted_after", r.mNumInvertedAfter);
        json.Field("min_quality_before", r.mMinQualityBefore);
        json.Field("min_quality_after", r.mMinQualityAfter);
        json.Field("sweeps", r.mSweeps);
        json.Field("moves", r.mMoves);
        json.EndObject();
        return 0;
    }
    char buf[96];
    meshioplusplus::detail::snprintf_c(buf, sizeof(buf), "%.4g -> %.4g", r.mMinQualityBefore,
                                       r.mMinQualityAfter);
    std::cout << "inverted cells " << r.mNumInvertedBefore << " -> " << r.mNumInvertedAfter
              << "; least corner scaled Jacobian " << buf << " (" << r.mSweeps << " sweep(s))\n";
    return 0;
}

// morph: move the boundary (or chosen points) by a displacement, harmonically
// extended into the mesh. See operations/morph.hpp.
int cmd_morph(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"array", {}, true},
                                          {"no-fix-boundary", {}, false},
                                          {"constrained-array", {}, true},
                                          {"stiffening", {}, true},
                                          {"steps", {}, true},
                                          {"allow-inverted", {}, false},
                                          {"tolerance", {}, true},
                                          {"max-iterations", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("morph requires INFILE OUTFILE");
    meshioplusplus::MorphOptions o;
    o.mArray = opt_value(p, "array");
    o.mFixBoundary = !has_flag(p, "no-fix-boundary");
    o.mConstrainedArray = opt_value(p, "constrained-array");
    cli_opt_double(p, "stiffening", o.mStiffening);
    cli_opt_int64(p, "steps", o.mSteps);
    o.mAllowInverted = has_flag(p, "allow-inverted");
    cli_opt_double(p, "tolerance", o.mTolerance);
    cli_opt_int64(p, "max-iterations", o.mMaxIterations);
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::MorphResult r = meshioplusplus::morph(mesh, o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[1]);
        json.Field("num_constrained", r.mNumConstrained);
        json.Field("num_free", r.mNumFree);
        json.Field("num_inverted", r.mNumInverted);
        json.Field("iterations", r.mIterations);
        json.Field("max_displacement", r.mMaxDisplacement);
        json.Field("converged", r.mConverged);
        json.EndObject();
        return 0;
    }
    char buf[64];
    meshioplusplus::detail::snprintf_c(buf, sizeof(buf), "%.9g", r.mMaxDisplacement);
    std::cout << "morphed: " << r.mNumConstrained << " constrained, " << r.mNumFree
              << " free point(s); largest displacement " << buf;
    if (r.mNumInverted > 0)
        std::cout << "; " << r.mNumInverted << " inverted cell(s)";
    std::cout << "\n";
    return 0;
}

// eigenmodes: the lowest eigenpairs of a surface's Laplace-Beltrami operator.
// See operations/eigenmodes.hpp.
int cmd_eigenmodes(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"num-modes", {"-k"}, true},
                                          {"tolerance", {}, true},
                                          {"max-iterations", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("eigenmodes requires INFILE OUTFILE");
    meshioplusplus::EigenmodeOptions o;
    cli_opt_int64(p, "num-modes", o.mNumModes);
    cli_opt_double(p, "tolerance", o.mTolerance);
    cli_opt_int64(p, "max-iterations", o.mMaxIterations);
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::EigenmodeResult r = meshioplusplus::laplacian_eigenmodes(mesh, o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[1]);
        json.Key("eigenvalues");
        json.BeginArray();
        for (const double v : r.mEigenvalues)
            json.Number(v);
        json.EndArray();
        json.Field("iterations", r.mIterations);
        json.Field("max_residual", r.mMaxResidual);
        json.Field("converged", r.mConverged);
        json.Field("num_degenerate", r.mNumDegenerate);
        json.EndObject();
        return 0;
    }
    std::cout << "eigenvalues:";
    char buf[32];
    for (const double v : r.mEigenvalues) {
        meshioplusplus::detail::snprintf_c(buf, sizeof(buf), " %.9g", v);
        std::cout << buf;
    }
    std::cout << "\n"
              << r.mIterations << " iteration(s)" << (r.mConverged ? "" : ", not converged")
              << "\n";
    return 0;
}

// register: the rigid motion laying SOURCE onto TARGET, by iterative closest
// points. See operations/registration.hpp.
int cmd_register(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, {
                                  {"input-format-source", {}, true},
                                  {"input-format-target", {}, true},
                                  {"output", {}, true},
                                  {"output-format", {"-o"}, true},
                                  {"method", {}, true},
                                  {"max-iterations", {}, true},
                                  {"tolerance", {}, true},
                                  {"max-distance", {}, true},
                                  {"initial", {}, true},
                                  {"symmetric-check", {}, false},
                                  {"source-region", {}, true},
                                  {"target-region", {}, true},
                                  {"adaptive-trim", {}, true},
                                  {"rotate-data", {}, false},
                                  {"json", {}, false},
                              });
    if (p.positionals.size() != 2)
        throw std::runtime_error("register requires SOURCE TARGET");
    meshioplusplus::RegistrationOptions o;
    if (has_opt(p, "initial")) {
        const std::string initial = opt_value(p, "initial");
        if (initial == "auto")
            o.mInitialMode = meshioplusplus::RegistrationInitial::Auto;
        else if (initial != "identity")
            throw std::runtime_error("register: --initial takes 'identity' or 'auto'");
    }
    o.mSymmetricCheck = has_flag(p, "symmetric-check");
    o.mSourceRegion = opt_value(p, "source-region");
    o.mTargetRegion = opt_value(p, "target-region");
    cli_opt_double(p, "adaptive-trim", o.mAdaptiveTrim);
    if (has_opt(p, "method"))
        o.mMethod = meshioplusplus::registration_method_from_name(opt_value(p, "method"));
    cli_opt_int64(p, "max-iterations", o.mMaxIterations);
    cli_opt_double(p, "tolerance", o.mTolerance);
    cli_opt_double(p, "max-distance", o.mMaxDistance);
    Mesh source = read_mesh_cli(p.positionals[0], opt_value(p, "input-format-source"));
    Mesh target = read_mesh_cli(p.positionals[1], opt_value(p, "input-format-target"));
    const meshioplusplus::RegistrationResult r = meshioplusplus::register_rigid(source, target, o);
    const std::string output = opt_value(p, "output");
    if (!output.empty())
        write_mesh_cli(output,
                       meshioplusplus::transform(
                           source, meshioplusplus::transform_from_matrix(r.mMatrix.data()),
                           has_flag(p, "rotate-data")),
                       opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        if (!output.empty())
            json.Field("output", output);
        json.Key("matrix");
        json.BeginArray();
        for (int row = 0; row < 4; ++row) {
            json.BeginArray();
            for (int col = 0; col < 4; ++col)
                json.Number(r.mMatrix[static_cast<std::size_t>(4 * row + col)]);
            json.EndArray();
        }
        json.EndArray();
        json.Field("initial_rms", r.mInitialRms);
        json.Field("rms", r.mRms);
        json.Field("iterations", r.mIterations);
        json.Field("num_pairs", r.mNumPairs);
        json.Field("converged", r.mConverged);
        json.Field("num_rejected", r.mNumRejected);
        cli_numbers_json(json, "candidate_rms", r.mCandidateRms);
        json.Field("chosen_candidate", r.mChosenCandidate);
        cli_names_json(json, "warnings", r.mWarnings);
        json.EndObject();
        return 0;
    }
    char line[160];
    for (int row = 0; row < 4; ++row) {
        meshioplusplus::detail::snprintf_c(line, sizeof(line), "%14.9g %14.9g %14.9g %14.9g\n",
                                           r.mMatrix[4 * row], r.mMatrix[4 * row + 1],
                                           r.mMatrix[4 * row + 2], r.mMatrix[4 * row + 3]);
        std::cout << line;
    }
    meshioplusplus::detail::snprintf_c(line, sizeof(line),
                                       "rms %.9g (from %.9g) after %lld iteration(s)%s\n", r.mRms,
                                       r.mInitialRms, static_cast<long long>(r.mIterations),
                                       r.mConverged ? "" : ", not converged");
    std::cout << line;
    for (const std::string& w : r.mWarnings)
        std::cout << "warning: " << w << "\n";
    return 0;
}

/// "x,y,z;x,y,z;..." as points.
std::vector<std::array<double, 3>> cli_triples(const std::string& rText, const char* pWhat) {
    std::vector<std::array<double, 3>> out;
    auto in = meshioplusplus::detail::make_classic_istringstream(rText);
    std::string item;
    while (std::getline(in, item, ';')) {
        if (item.find_first_not_of(" \t") == std::string::npos)
            continue;
        std::vector<double> v;
        auto row = meshioplusplus::detail::make_classic_istringstream(item);
        std::string tok;
        while (std::getline(row, tok, ','))
            v.push_back(meshioplusplus::detail::stod_c(tok));
        if (v.size() != 3)
            throw std::runtime_error(std::string("register-landmarks: ") + pWhat +
                                     " takes x,y,z;x,y,z;...");
        out.push_back({v[0], v[1], v[2]});
    }
    return out;
}

std::array<double, 3> cli_vec3(const cli_parsed& rP, const char* pName, const char* pVerb,
                               const std::array<double, 3>& rDefault);  // below

// register-landmarks: the rigid motion laying picked points onto their
// targets (roadmap 7.3.2).
int cmd_register_landmarks(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, {
                                  {"weights", {}, true},
                                  {"mesh", {}, true},
                                  {"output", {}, true},
                                  {"output-format", {"-o"}, true},
                                  {"json", {}, false},
                              });
    if (p.positionals.size() != 2)
        throw std::runtime_error("register-landmarks requires SOURCE_POINTS TARGET_POINTS");
    std::vector<double> weights;
    if (has_opt(p, "weights")) {
        auto in = meshioplusplus::detail::make_classic_istringstream(opt_value(p, "weights"));
        std::string tok;
        while (std::getline(in, tok, ','))
            if (tok.find_first_not_of(" \t") != std::string::npos)
                weights.push_back(meshioplusplus::detail::stod_c(tok));
    }
    const meshioplusplus::LandmarkResult r =
        meshioplusplus::register_landmarks(cli_triples(p.positionals[0], "the source"),
                                           cli_triples(p.positionals[1], "the target"), weights);
    const std::string mesh = opt_value(p, "mesh"), output = opt_value(p, "output");
    const bool moved = !mesh.empty() && !output.empty();
    if (moved)
        write_mesh_cli(
            output,
            meshioplusplus::transform(read_mesh_cli(mesh, ""),
                                      meshioplusplus::transform_from_matrix(r.mMatrix.data())),
            opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        if (moved)
            json.Field("output", output);
        cli_matrix_json(json, "matrix", r.mMatrix);
        cli_numbers_json(json, "residuals", r.mResiduals);
        json.Field("rms", r.mRms);
        json.EndObject();
        return 0;
    }
    char line[160];
    for (int row = 0; row < 4; ++row) {
        meshioplusplus::detail::snprintf_c(line, sizeof(line), "%14.9g %14.9g %14.9g %14.9g\n",
                                           r.mMatrix[4 * row], r.mMatrix[4 * row + 1],
                                           r.mMatrix[4 * row + 2], r.mMatrix[4 * row + 3]);
        std::cout << line;
    }
    meshioplusplus::detail::snprintf_c(line, sizeof(line), "rms %.9g over %zu pair(s)\n", r.mRms,
                                       r.mResiduals.size());
    std::cout << line;
    return 0;
}

// auto-align: pose a scan on its largest flat face, or a cylinder on its axis
// (roadmap 7.3.5).
int cmd_auto_align(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"angle-tolerance", {}, true},
                                          {"subdivisions", {}, true},
                                          {"region", {}, true},
                                          {"rotate-data", {}, false},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("auto-align requires INFILE OUTFILE");
    meshioplusplus::AutoAlignOptions o;
    cli_opt_double(p, "angle-tolerance", o.mAngleToleranceDeg);
    cli_opt_int64(p, "subdivisions", o.mSubdivisions);
    o.mRegion = opt_value(p, "region");
    o.mRotateVectorData = has_flag(p, "rotate-data");
    meshioplusplus::AutoAlignResult r = meshioplusplus::auto_align(
        read_mesh_cli(p.positionals[0], opt_value(p, "input-format")), o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        cli_matrix_json(json, "matrix", r.mMatrix);
        json.Field("mode", r.mMode);
        cli_numbers_json(json, "primary", {r.mPrimary.begin(), r.mPrimary.end()});
        cli_numbers_json(json, "secondary", {r.mSecondary.begin(), r.mSecondary.end()});
        cli_names_json(json, "warnings", r.mWarnings);
        json.Field("share", r.mShare);
        json.Field("face_share", r.mFaceShare);
        json.Field("axis_share", r.mAxisShare);
        json.Field("opening_area", r.mOpeningArea);
        json.EndObject();
        return 0;
    }
    char line[200];
    meshioplusplus::detail::snprintf_c(
        line, sizeof(line), "posed on its %s: %.4g of the area agrees (face %.4g, axis %.4g)\n",
        r.mMode == "face" ? "largest face" : "axis", r.mShare, r.mFaceShare, r.mAxisShare);
    std::cout << line;
    for (const std::string& w : r.mWarnings)
        std::cout << "warning: " << w << "\n";
    return 0;
}

// symmetry-plane: the plane a mesh is most nearly symmetric about (roadmap 7.3.6).
int cmd_symmetry_plane(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, {
                                  {"input-format", {"-i"}, true},
                                  {"seed-origin", {}, true},
                                  {"seed-normal", {}, true},
                                  {"tolerance", {}, true},
                                  {"min-share", {}, true},
                                  {"max-samples", {}, true},
                                  {"json", {}, false},
                              });
    if (p.positionals.size() != 1)
        throw std::runtime_error("symmetry-plane requires INFILE");
    if (has_opt(p, "seed-origin") != has_opt(p, "seed-normal"))
        throw std::runtime_error("symmetry-plane: --seed-origin and --seed-normal go together");
    meshioplusplus::SymmetryPlaneOptions o;
    o.mSeedOrigin = cli_vec3(p, "seed-origin", "symmetry-plane", o.mSeedOrigin);
    o.mSeedNormal = cli_vec3(p, "seed-normal", "symmetry-plane", o.mSeedNormal);
    cli_opt_double(p, "tolerance", o.mTolerance);
    cli_opt_double(p, "min-share", o.mMinShare);
    cli_opt_int64(p, "max-samples", o.mMaxSamples);
    const meshioplusplus::SymmetryPlaneResult r = meshioplusplus::find_symmetry_plane(
        read_mesh_cli(p.positionals[0], opt_value(p, "input-format")), o);
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        cli_symmetry_json(json, r);
        return 0;
    }
    char line[240];
    meshioplusplus::detail::snprintf_c(
        line, sizeof(line), "plane through (%.9g, %.9g, %.9g) normal (%.9g, %.9g, %.9g)\n",
        r.mOrigin[0], r.mOrigin[1], r.mOrigin[2], r.mNormal[0], r.mNormal[1], r.mNormal[2]);
    std::cout << line;
    meshioplusplus::detail::snprintf_c(line, sizeof(line),
                                       "rms %.9g, %.4g of the samples within %.6g\n", r.mRms,
                                       r.mShare, r.mTolerance);
    std::cout << line;
    return 0;
}

// point-normals: normals of a point cloud by local plane fits. See
// operations/point_normals.hpp.
/// A mesh's points as flat `[x, y, z, ...]` (a planar mesh's `z` is 0).
std::vector<double> cli_flat_points(const Mesh& rMesh) {
    std::vector<double> out;
    const std::size_t n = rMesh.NumPoints();
    out.reserve(3 * n);
    for (std::size_t i = 0; i < n; ++i) {
        const meshioplusplus::detail::Vec3 p = meshioplusplus::detail::read_point(
            rMesh.Points(), rMesh.PointDim(), static_cast<std::int64_t>(i));
        out.insert(out.end(), {p[0], p[1], p[2]});
    }
    return out;
}

/// A vertex mesh of `rXyz` (flat triples) carrying the given point arrays.
Mesh cli_vertex_mesh(const std::vector<double>& rXyz,
                     const std::vector<std::pair<std::string, NDArray>>& rArrays) {
    const std::size_t n = rXyz.size() / 3;
    Mesh out;
    NDArray pts =
        meshioplusplus::NDArray::Uninit(meshioplusplus::DType::Float64, {n, std::size_t{3}});
    std::copy(rXyz.begin(), rXyz.end(), pts.As<double>());
    out.AssignPoints(std::move(pts));
    NDArray conn =
        meshioplusplus::NDArray::Uninit(meshioplusplus::DType::Int64, {n, std::size_t{1}});
    for (std::size_t i = 0; i < n; ++i)
        conn.As<std::int64_t>()[i] = static_cast<std::int64_t>(i);
    out.AddCellBlock("vertex", std::move(conn));
    for (const auto& kv : rArrays)
        out.AddPointData(kv.first, kv.second);
    return out;
}

NDArray cli_i64_array(const std::vector<std::int64_t>& rV) {
    NDArray a = meshioplusplus::NDArray::Uninit(meshioplusplus::DType::Int64, {rV.size()});
    std::copy(rV.begin(), rV.end(), a.As<std::int64_t>());
    return a;
}

NDArray cli_f64_array(const std::vector<double>& rV, std::size_t Cols) {
    std::vector<std::size_t> shape = {rV.size() / Cols};
    if (Cols > 1)
        shape.push_back(Cols);
    NDArray a = meshioplusplus::NDArray::Uninit(meshioplusplus::DType::Float64, shape);
    std::copy(rV.begin(), rV.end(), a.As<double>());
    return a;
}

int cmd_filter_points(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"outliers", {}, true},
                                          {"k", {}, true},
                                          {"std-ratio", {}, true},
                                          {"radius", {}, true},
                                          {"min-neighbors", {}, true},
                                          {"voxel", {}, true},
                                          {"voxel-mode", {}, true},
                                          {"poisson", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("filter-points requires INFILE OUTFILE");
    meshioplusplus::PointFilterOptions o;
    if (has_opt(p, "outliers")) {
        if (opt_value(p, "outliers") != "statistical")
            throw std::runtime_error("filter-points: --outliers must be 'statistical'");
        o.mStatisticalK = 16;
        cli_opt_int64(p, "k", o.mStatisticalK);
    }
    cli_opt_double(p, "std-ratio", o.mStdRatio);
    cli_opt_double(p, "radius", o.mRadius);
    cli_opt_int64(p, "min-neighbors", o.mMinNeighbors);
    cli_opt_double(p, "voxel", o.mVoxelSize);
    if (has_opt(p, "voxel-mode")) {
        const std::string vm = opt_value(p, "voxel-mode");
        if (vm == "nearest")
            o.mVoxelMode = meshioplusplus::VoxelMode::Nearest;
        else if (vm == "average")
            o.mVoxelMode = meshioplusplus::VoxelMode::Average;
        else
            throw std::runtime_error("filter-points: --voxel-mode must be 'nearest' or 'average'");
    }
    cli_opt_double(p, "poisson", o.mMinDistance);
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::PointFilterResult r = meshioplusplus::filter_points(mesh, o);
    const std::int64_t kept = static_cast<std::int64_t>(r.mMesh.NumPoints());
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[1]);
        json.Field("num_kept", kept);
        json.Field("num_input", r.mNumInput);
        json.Field("num_removed_statistical", r.mNumRemovedStatistical);
        json.Field("num_removed_radius", r.mNumRemovedRadius);
        json.Field("num_removed_voxel", r.mNumRemovedVoxel);
        json.Field("num_removed_poisson", r.mNumRemovedPoisson);
        json.Key("warnings");
        json.BeginArray();
        for (const std::string& w : r.mWarnings)
            json.String(w);
        json.EndArray();
        json.EndObject();
        return 0;
    }
    std::cout << "kept " << kept << " of " << r.mNumInput << " points (statistical "
              << r.mNumRemovedStatistical << ", radius " << r.mNumRemovedRadius << ", voxel "
              << r.mNumRemovedVoxel << ", poisson " << r.mNumRemovedPoisson << " removed)\n";
    for (const std::string& w : r.mWarnings)
        std::cout << "  warning: " << w << "\n";
    return 0;
}

int cmd_cast_rays(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"direction", {}, true},
                                          {"max-distance", {}, true},
                                          {"region", {}, true},
                                          {"all-hits", {}, false},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 3)
        throw std::runtime_error("cast-rays requires SURFACE RAYS and OUTFILE");
    const Mesh surface = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    const Mesh rays = read_mesh_cli(p.positionals[1], opt_value(p, "input-format"));
    std::vector<double> directions;
    if (has_opt(p, "direction")) {
        auto in = meshioplusplus::detail::make_classic_istringstream(opt_value(p, "direction"));
        std::string item;
        while (std::getline(in, item, ','))
            directions.push_back(meshioplusplus::detail::stod_c(item));
        if (directions.size() != 3)
            throw std::runtime_error("cast-rays: --direction expects three numbers");
    } else if (rays.HasPointData("directions")) {
        const NDArray& d = rays.PointData("directions");
        for (std::size_t i = 0; i < d.Size(); ++i)
            directions.push_back(meshioplusplus::detail::read_double(d, i));
    } else {
        throw std::runtime_error(
            "cast-rays: give --direction X,Y,Z or a point array 'directions' in the rays file");
    }
    meshioplusplus::CastRaysOptions options;
    cli_opt_double(p, "max-distance", options.mMaxDistance);
    if (has_opt(p, "region"))
        options.mRegion = opt_value(p, "region");
    options.mAllHits = has_flag(p, "all-hits");
    const std::vector<double> origins = cli_flat_points(rays);
    const meshioplusplus::CastRaysResult r =
        meshioplusplus::cast_rays(surface, origins, directions, options);

    std::vector<double> xyz, distance, normal;
    std::vector<std::int64_t> index, cell;
    if (options.mAllHits) {
        xyz = r.mPoint;
        normal = r.mNormal;
        distance = r.mDistance;
        cell = r.mCell;
        index.reserve(r.mDistance.size());
        for (std::size_t i = 0; i < r.mHit.size(); ++i) {
            const std::int64_t count = r.mRayOffset[i + 1] - r.mRayOffset[i];
            for (std::int64_t k = 0; k < count; ++k)
                index.push_back(static_cast<std::int64_t>(i));
        }
    } else {
        for (std::size_t i = 0; i < r.mHit.size(); ++i) {
            if (!r.mHit[i])
                continue;
            xyz.insert(xyz.end(), r.mPoint.begin() + 3 * i, r.mPoint.begin() + 3 * i + 3);
            normal.insert(normal.end(), r.mNormal.begin() + 3 * i, r.mNormal.begin() + 3 * i + 3);
            distance.push_back(r.mDistance[i]);
            index.push_back(static_cast<std::int64_t>(i));
            cell.push_back(r.mCell[i]);
        }
    }
    const Mesh out = cli_vertex_mesh(xyz, {{"ray:index", cli_i64_array(index)},
                                           {"ray:distance", cli_f64_array(distance, 1)},
                                           {"ray:cell", cli_i64_array(cell)},
                                           {"ray:normal", cli_f64_array(normal, 3)}});
    write_mesh_cli(p.positionals[2], out, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[2]);
        json.Field("num_rays", static_cast<std::int64_t>(r.mHit.size()));
        json.Field("num_hits", r.mNumHits);
        json.EndObject();
        return 0;
    }
    std::cout << r.mNumHits << " of " << r.mHit.size() << " rays hit the surface\n";
    return 0;
}

int cmd_locate(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(
        rArgs, cli_specs({io_flag_specs(), {{"tolerance", {}, true}, {"json", {}, false}}}));
    if (p.positionals.size() != 3)
        throw std::runtime_error("locate requires MESH POINTS and OUTFILE");
    const Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    const Mesh points = read_mesh_cli(p.positionals[1], opt_value(p, "input-format"));
    meshioplusplus::LocatePointsOptions options;
    cli_opt_double(p, "tolerance", options.mTolerance);
    const std::vector<double> xyz_in = cli_flat_points(points);
    const meshioplusplus::LocatePointsResult r =
        meshioplusplus::locate_points(mesh, xyz_in, options);

    std::vector<double> xyz, bary;
    std::vector<std::int64_t> cell, nodes, index;
    for (std::size_t i = 0; i < r.mCell.size(); ++i) {
        if (r.mCell[i] < 0)
            continue;
        xyz.insert(xyz.end(), xyz_in.begin() + 3 * i, xyz_in.begin() + 3 * i + 3);
        bary.insert(bary.end(), r.mBarycentric.begin() + 4 * i, r.mBarycentric.begin() + 4 * i + 4);
        nodes.insert(nodes.end(), r.mNodes.begin() + 4 * i, r.mNodes.begin() + 4 * i + 4);
        cell.push_back(r.mCell[i]);
        index.push_back(static_cast<std::int64_t>(i));
    }
    NDArray node_array = meshioplusplus::NDArray::Uninit(meshioplusplus::DType::Int64,
                                                         {cell.size(), std::size_t{4}});
    std::copy(nodes.begin(), nodes.end(), node_array.As<std::int64_t>());
    const Mesh out = cli_vertex_mesh(xyz, {{"locate:cell", cli_i64_array(cell)},
                                           {"locate:nodes", node_array},
                                           {"locate:barycentric", cli_f64_array(bary, 4)}});
    write_mesh_cli(p.positionals[2], out, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[2]);
        json.Field("num_points", static_cast<std::int64_t>(r.mCell.size()));
        json.Field("num_located", r.mNumLocated);
        json.EndObject();
        return 0;
    }
    std::cout << r.mNumLocated << " of " << r.mCell.size() << " points lie inside the mesh\n";
    return 0;
}

std::string stats_g6(double v);  // defined with `cmd_stats` below

int cmd_mass(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({input_flag_specs(),
                                         {{"density", {}, true},
                                          {"density-array", {}, true},
                                          {"region", {}, true},
                                          {"thickness", {}, true},
                                          {"about", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 1)
        throw std::runtime_error("mass requires exactly INFILE");
    meshioplusplus::MassPropertiesOptions o;
    cli_opt_double(p, "density", o.mDensity);
    cli_opt_double(p, "thickness", o.mThickness);
    if (has_opt(p, "density-array"))
        o.mDensityArray = opt_value(p, "density-array");
    if (has_opt(p, "region"))
        o.mRegion = opt_value(p, "region");
    if (has_opt(p, "about"))
        o.mAbout = meshioplusplus::mass_about_from_name(opt_value(p, "about"));
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    const meshioplusplus::MassPropertiesReport r = meshioplusplus::mass_properties(mesh, o);

    const auto vec = [](const double* pV, std::size_t N) {
        std::string t = "[";
        for (std::size_t k = 0; k < N; ++k)
            t += (k ? ", " : "") + stats_g6(pV[k]);
        return t + "]";
    };
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        const auto array = [&](const char* pKey, const double* pV, std::size_t N) {
            json.Key(pKey);
            json.BeginArray();
            for (std::size_t k = 0; k < N; ++k)
                json.Number(pV[k]);
            json.EndArray();
        };
        const auto entry = [&](const meshioplusplus::MassProperties& rP) {
            json.BeginObject();
            json.Field("name", rP.mName);
            json.Field("num_cells", rP.mNumCells);
            json.Field("measure", rP.mMeasure);
            json.Field("mass", rP.mMass);
            array("centre", rP.mCentre.data(), 3);
            array("inertia", rP.mInertia.data(), 6);
            array("principal_moments", rP.mPrincipalMoments.data(), 3);
            array("principal_axes", rP.mPrincipalAxes.data(), 9);
            array("gyration_radii", rP.mGyrationRadii.data(), 3);
            json.EndObject();
        };
        json.BeginObject();
        json.Field("kind", r.mKind);
        json.Key("total");
        entry(r.mTotal);
        json.Key("regions");
        json.BeginArray();
        for (const auto& rp : r.mRegions)
            entry(rp);
        json.EndArray();
        json.Key("warnings");
        json.BeginArray();
        for (const std::string& w : r.mWarnings)
            json.String(w);
        json.EndArray();
        json.EndObject();
        return 0;
    }
    const auto print = [&](const meshioplusplus::MassProperties& rP, const char* pIndent) {
        std::cout << pIndent << "cells:              " << rP.mNumCells << "\n";
        std::cout << pIndent
                  << (r.mKind == "shell" ? "area:               " : "volume:             ")
                  << stats_g6(rP.mMeasure) << "\n";
        std::cout << pIndent << "mass:               " << stats_g6(rP.mMass) << "\n";
        std::cout << pIndent << "centre of mass:     " << vec(rP.mCentre.data(), 3) << "\n";
        std::cout << pIndent << "inertia xx yy zz xy yz zx: " << vec(rP.mInertia.data(), 6) << "\n";
        std::cout << pIndent << "principal moments:  " << vec(rP.mPrincipalMoments.data(), 3)
                  << "\n";
        std::cout << pIndent << "gyration radii:     " << vec(rP.mGyrationRadii.data(), 3) << "\n";
    };
    std::cout << "<meshio++ mass properties: " << r.mKind << ">\n";
    print(r.mTotal, "  ");
    for (const auto& rp : r.mRegions) {
        std::cout << "  region '" << rp.mName << "':\n";
        print(rp, "    ");
    }
    for (const std::string& w : r.mWarnings)
        std::cout << "  warning: " << w << "\n";
    return 0;
}

int cmd_point_normals(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"k", {}, true},
                                          {"orientation", {}, true},
                                          {"viewpoint", {}, true},
                                          {"variation", {}, false},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("point-normals requires INFILE OUTFILE");
    meshioplusplus::PointNormalsOptions o;
    cli_opt_int64(p, "k", o.mK);
    if (has_opt(p, "orientation"))
        o.mOrientation = meshioplusplus::normal_orientation_from_name(opt_value(p, "orientation"));
    if (has_opt(p, "viewpoint")) {
        std::vector<double> v;
        auto in = meshioplusplus::detail::make_classic_istringstream(opt_value(p, "viewpoint"));
        std::string item;
        while (std::getline(in, item, ','))
            v.push_back(meshioplusplus::detail::stod_c(item));
        if (v.size() != 3)
            throw std::runtime_error("point-normals: --viewpoint expects three numbers");
        o.mViewpoint = {v[0], v[1], v[2]};
    }
    o.mRecordVariation = has_flag(p, "variation");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::PointNormalsResult r = meshioplusplus::estimate_normals(mesh, o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[1]);
        json.Field("num_degenerate", r.mNumDegenerate);
        json.Field("num_components", r.mNumComponents);
        json.EndObject();
        return 0;
    }
    std::cout << "normals of " << mesh.NumPoints() << " points";
    if (r.mNumComponents > 0)
        std::cout << " in " << r.mNumComponents << " piece(s)";
    if (r.mNumDegenerate > 0)
        std::cout << ", " << r.mNumDegenerate << " degenerate (NaN)";
    std::cout << "\n";
    return 0;
}

// reconstruct: a triangle surface through an oriented point cloud. See
// operations/reconstruct_surface.hpp.
int cmd_reconstruct(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"normals", {}, true},
                                          {"k", {}, true},
                                          {"cell-size", {}, true},
                                          {"resolution", {}, true},
                                          {"max-distance", {}, true},
                                          {"no-estimate", {}, false},
                                          {"normals-k", {}, true},
                                          {"max-cells", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("reconstruct requires INFILE OUTFILE");
    meshioplusplus::ReconstructSurfaceOptions o;
    cli_opt_string(p, "normals", o.mNormalsName);
    cli_opt_int64(p, "k", o.mK);
    cli_opt_double(p, "cell-size", o.mCellSize);
    cli_opt_int64(p, "resolution", o.mResolution);
    cli_opt_double(p, "max-distance", o.mMaxDistance);
    o.mEstimateNormals = !has_flag(p, "no-estimate");
    cli_opt_int64(p, "normals-k", o.mNormalsK);
    cli_opt_int64(p, "max-cells", o.mMaxCells);
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::ReconstructSurfaceResult r = meshioplusplus::reconstruct_surface(mesh, o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[1]);
        json.Field("num_samples", r.mNumSamples);
        json.Field("spacing", r.mSpacing);
        json.Field("cell_size", r.mCellSize);
        json.Field("max_distance", r.mMaxDistance);
        json.Field("num_lattice_points", r.mNumLatticePoints);
        json.Field("num_undefined", r.mNumUndefined);
        json.Field("num_triangles", r.mNumTriangles);
        json.Field("num_components", r.mNumComponents);
        json.Field("estimated_normals", r.mEstimatedNormals);
        json.EndObject();
        return 0;
    }
    std::cout << r.mNumTriangles << " triangles in " << r.mNumComponents << " piece(s) through "
              << r.mNumSamples << " samples" << (r.mEstimatedNormals ? " (normals estimated)" : "")
              << "\n";
    return 0;
}

// hull: the convex hull of a mesh's points. See operations/hull.hpp.
int cmd_hull(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(
        rArgs, cli_specs({io_flag_specs(), {{"dimension", {}, true}, {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("hull requires INFILE OUTFILE");
    meshioplusplus::ConvexHullOptions o;
    if (has_opt(p, "dimension")) {
        const std::string d = opt_value(p, "dimension");
        if (d != "0" && d != "2" && d != "3")
            throw std::runtime_error("hull: --dimension must be 0, 2 or 3");
        o.mDimension = d[0] - '0';
    }
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::ConvexHullResult r = meshioplusplus::convex_hull(mesh, o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[1]);
        json.Field("dimension", static_cast<std::int64_t>(r.mDimension));
        json.Field("num_vertices", r.mNumVertices);
        json.Field("num_facets", r.mNumFacets);
        json.Field("area", r.mArea);
        json.Field("volume", r.mVolume);
        json.Field("perimeter", r.mPerimeter);
        json.EndObject();
        return 0;
    }
    std::cout << r.mDimension << "-D hull: " << r.mNumVertices << " vertices, " << r.mNumFacets
              << (r.mDimension == 3 ? " triangles" : " edges") << "\n";
    return 0;
}

// delaunay: the Delaunay triangulation of a mesh's points in the x, y plane.
// See operations/hull.hpp.
int cmd_delaunay(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(), {{"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("delaunay requires INFILE OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::Delaunay2dResult r = meshioplusplus::delaunay_2d(mesh);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[1]);
        json.Field("num_triangles", r.mNumTriangles);
        json.Field("num_duplicates", r.mNumDuplicates);
        json.Field("num_boundary", r.mNumBoundary);
        json.EndObject();
        return 0;
    }
    std::cout << "Delaunay triangulation: " << r.mNumTriangles << " triangles";
    if (r.mNumDuplicates > 0)
        std::cout << ", " << r.mNumDuplicates << " duplicate point(s) left out";
    std::cout << "\n";
    return 0;
}

// coordinates: positions, vector and tensor fields in cylindrical or spherical
// components about an axis. See operations/coordinates.hpp.
// subdivide-surface: Loop or Catmull-Clark subdivision with Hoppe crease and
// boundary rules. See operations/subdivide_surface.hpp and doc/subdivide_surface.md.
int cmd_subdivide_surface(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"scheme", {}, true},
                                          {"levels", {}, true},
                                          {"crease-angle", {}, true},
                                          {"no-preserve-boundary", {}, false},
                                          {"no-interpolate", {}, false},
                                          {"record-parent-ids", {}, false},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("subdivide-surface requires INFILE OUTFILE");
    meshioplusplus::SubdivideSurfaceOptions o;
    if (has_opt(p, "scheme"))
        o.mScheme = meshioplusplus::subdivision_scheme_from_name(opt_value(p, "scheme"));
    cli_opt_int(p, "levels", o.mLevels);
    cli_opt_double(p, "crease-angle", o.mCreaseAngle);
    o.mPreserveBoundary = !has_flag(p, "no-preserve-boundary");
    o.mInterpolatePointData = !has_flag(p, "no-interpolate");
    o.mRecordParentIds = has_flag(p, "record-parent-ids");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::SubdivideSurfaceResult r = meshioplusplus::subdivide_surface(mesh, o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[1]);
        std::int64_t num_cells = 0;
        for (std::size_t b = 0; b < r.mMesh.NumCellBlocks(); ++b)
            num_cells += static_cast<std::int64_t>(r.mMesh.Cells(b).NumCells());
        json.Field("num_cells", num_cells);
        json.Field("num_crease_edges", r.mNumCreaseEdges);
        json.Field("num_boundary_edges", r.mNumBoundaryEdges);
        json.EndObject();
        return 0;
    }
    for (const std::string& r_w : r.mWarnings)
        std::cerr << "warning: " << r_w << "\n";
    std::cout << "subdivided: " << r.mNumCreaseEdges << " crease edge(s), " << r.mNumBoundaryEdges
              << " boundary edge(s)\n";
    return 0;
}

// convert-units: every declared field (field_data "meshio:unit:<array>") and
// the points to a consistent unit system. See operations/units.hpp and doc/units.md.
int cmd_convert_units(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(
        rArgs, cli_specs({io_flag_specs(),
                          {{"system", {}, true}, {"lenient", {}, false}, {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("convert-units requires INFILE OUTFILE");
    meshioplusplus::ConvertUnitsOptions o;
    o.mSystem = opt_value(p, "system", "SI");
    o.mStrict = !has_flag(p, "lenient");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::ConvertUnitsResult r = meshioplusplus::convert_units(mesh, o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[1]);
        json.Field("system", o.mSystem);
        json.Field("num_arrays_converted", r.mNumArraysConverted);
        json.EndObject();
        return 0;
    }
    for (const std::string& r_w : r.mWarnings)
        std::cerr << "warning: " << r_w << "\n";
    std::cout << o.mSystem << ": " << r.mNumArraysConverted << " array(s) converted\n";
    return 0;
}

// mesh-boolean: A op B of two closed, oriented triangle surfaces through the
// registered boolean provider. See operations/mesh_boolean.hpp and doc/mesh_boolean.md.
int cmd_mesh_boolean(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs,
                       cli_specs({io_flag_specs(),
                                  {{"op", {}, true}, {"backend", {}, true}, {"json", {}, false}}}));
    if (p.positionals.size() != 3)
        throw std::runtime_error("mesh-boolean requires A B OUTFILE");
    meshioplusplus::MeshBooleanOptions o;
    o.mOp = meshioplusplus::boolean_op_from_name(opt_value(p, "op", "union"));
    o.mBackend = opt_value(p, "backend");
    Mesh a = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    Mesh b = read_mesh_cli(p.positionals[1], opt_value(p, "input-format"));
    meshioplusplus::MeshBooleanResult r = meshioplusplus::mesh_boolean(a, b, o);
    write_mesh_cli(p.positionals[2], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[2]);
        json.Field("backend", r.mBackend);
        json.Field("num_triangles", r.mNumTriangles);
        json.EndObject();
        return 0;
    }
    std::cout << r.mBackend << ": " << r.mNumTriangles << " triangle(s)\n";
    return 0;
}

int cmd_coordinates(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"system", {}, true},
                                          {"axis", {}, true},
                                          {"origin", {}, true},
                                          {"reference", {}, true},
                                          {"arrays", {}, true},
                                          {"inverse", {}, false},
                                          {"no-record", {}, false},
                                          {"target-crs", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("coordinates requires INFILE OUTFILE");
    meshioplusplus::CoordinateOptions o;
    const std::string system = has_opt(p, "system") ? opt_value(p, "system") : "cylindrical";
    o.mSystem = meshioplusplus::coordinate_system_from_name(system);
    const auto vec3 = [&](const char* pName, std::array<double, 3>& rOut) {
        if (!has_opt(p, pName))
            return;
        std::vector<double> v;
        auto in = meshioplusplus::detail::make_classic_istringstream(opt_value(p, pName));
        std::string item;
        while (std::getline(in, item, ','))
            v.push_back(meshioplusplus::detail::stod_c(item));
        if (v.size() != 3)
            throw std::runtime_error(std::string("coordinates: --") + pName +
                                     " expects three numbers");
        rOut = {v[0], v[1], v[2]};
    };
    vec3("axis", o.mAxis);
    vec3("origin", o.mOrigin);
    vec3("reference", o.mReference);
    if (has_opt(p, "arrays")) {
        auto in = meshioplusplus::detail::make_classic_istringstream(opt_value(p, "arrays"));
        std::string name;
        while (std::getline(in, name, ','))
            if (!name.empty())
                o.mArrays.push_back(name);
    }
    o.mInverse = has_flag(p, "inverse");
    o.mRecordCoordinates = !has_flag(p, "no-record");
    o.mTargetCrs = opt_value(p, "target-crs");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::CoordinateResult r = meshioplusplus::convert_coordinates(mesh, o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[1]);
        json.Field("system", system);
        json.Field("num_arrays", r.mNumArrays);
        json.Field("num_singular", r.mNumSingular);
        json.EndObject();
        return 0;
    }
    std::cout << system << " components: " << r.mNumArrays << " array(s) rewritten, "
              << r.mNumSingular << " point(s) on the axis\n";
    return 0;
}

// geodesic: the surface distance from source points by the heat method. See
// operations/geodesic.hpp and doc/geodesic.md.
int cmd_geodesic(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"source", {}, true},
                                          {"source-region", {}, true},
                                          {"time-factor", {}, true},
                                          {"tolerance", {}, true},
                                          {"max-iterations", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("geodesic requires INFILE OUTFILE");
    meshioplusplus::GeodesicOptions o;
    if (has_opt(p, "source")) {
        const std::string text = opt_value(p, "source");
        std::size_t at = 0;
        while (at <= text.size()) {
            const std::size_t comma = std::min(text.find(',', at), text.size());
            const std::string item = text.substr(at, comma - at);
            if (item.find_first_not_of(" \t") != std::string::npos) {
                try {
                    o.mSources.push_back(std::stoll(item));
                } catch (const std::exception&) {
                    throw std::runtime_error("geodesic: --source expects comma-separated integers");
                }
            }
            at = comma + 1;
        }
    }
    o.mSourceRegion = opt_value(p, "source-region");
    cli_opt_double(p, "time-factor", o.mTimeFactor);
    cli_opt_double(p, "tolerance", o.mTolerance);
    cli_opt_int64(p, "max-iterations", o.mMaxIterations);
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::GeodesicResult r = meshioplusplus::geodesic_distance(mesh, o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[1]);
        json.Field("num_sources", r.mNumSources);
        json.Field("num_unreached", r.mNumUnreached);
        json.Field("num_degenerate", r.mNumDegenerate);
        json.Field("max_distance", r.mMaxDistance);
        json.Field("time_step", r.mTimeStep);
        json.Field("heat_iterations", r.mHeatIterations);
        json.Field("poisson_iterations", r.mPoissonIterations);
        json.Field("converged", r.mConverged);
        json.EndObject();
        return 0;
    }
    char buf[64];
    meshioplusplus::detail::snprintf_c(buf, sizeof(buf), "%.6g", r.mMaxDistance);
    std::cout << "geodesic distance from " << r.mNumSources << " source(s): max " << buf << ", "
              << r.mNumUnreached << " unreached point(s)\n";
    return 0;
}

// streamlines: lines along a point vector field, as a mesh of segments. See
// operations/streamlines.hpp and doc/streamlines.md.
int cmd_streamlines(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"array", {}, true},
                                          {"seeds", {}, true},
                                          {"seed-points", {}, true},
                                          {"direction", {}, true},
                                          {"integrator", {}, true},
                                          {"step", {}, true},
                                          {"max-length", {}, true},
                                          {"max-steps", {}, true},
                                          {"terminal-speed", {}, true},
                                          {"tolerance", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("streamlines requires INFILE OUTFILE");
    if (!has_opt(p, "array"))
        throw std::runtime_error("streamlines requires --array NAME");
    meshioplusplus::StreamlinesOptions o;
    o.mArray = opt_value(p, "array");
    cli_opt_int64(p, "seeds", o.mSeeds);
    if (has_opt(p, "seed-points")) {
        // "x,y,z;x,y,z": one seed per semicolon-separated triple.
        const std::string text = opt_value(p, "seed-points");
        std::size_t at = 0;
        while (at <= text.size()) {
            const std::size_t semi = std::min(text.find(';', at), text.size());
            const std::string triple = text.substr(at, semi - at);
            at = semi + 1;
            if (triple.find_first_not_of(" \t") == std::string::npos)
                continue;
            std::size_t from = 0;
            std::vector<double> v;
            while (from <= triple.size()) {
                const std::size_t comma = std::min(triple.find(',', from), triple.size());
                try {
                    v.push_back(meshioplusplus::detail::stod_c(triple.substr(from, comma - from)));
                } catch (const std::exception&) {
                    throw std::runtime_error("streamlines: --seed-points expects x,y,z;x,y,z");
                }
                from = comma + 1;
            }
            if (v.size() == 2)
                v.push_back(0.0);
            if (v.size() != 3)
                throw std::runtime_error("streamlines: --seed-points expects x,y,z;x,y,z");
            o.mSeedPoints.insert(o.mSeedPoints.end(), v.begin(), v.end());
        }
    }
    const std::string direction = opt_value(p, "direction", "both");
    if (direction == "both")
        o.mDirection = meshioplusplus::StreamlineDirection::Both;
    else if (direction == "forward")
        o.mDirection = meshioplusplus::StreamlineDirection::Forward;
    else if (direction == "backward")
        o.mDirection = meshioplusplus::StreamlineDirection::Backward;
    else
        throw std::runtime_error("streamlines: --direction is both, forward or backward");
    const std::string integrator = opt_value(p, "integrator", "rk4");
    if (integrator == "rk4")
        o.mIntegrator = meshioplusplus::StreamlineIntegrator::RK4;
    else if (integrator == "rk45")
        o.mIntegrator = meshioplusplus::StreamlineIntegrator::RK45;
    else
        throw std::runtime_error("streamlines: --integrator is rk4 or rk45");
    cli_opt_double(p, "step", o.mStep);
    cli_opt_double(p, "max-length", o.mMaxLength);
    cli_opt_int64(p, "max-steps", o.mMaxSteps);
    cli_opt_double(p, "terminal-speed", o.mTerminalSpeed);
    cli_opt_double(p, "tolerance", o.mTolerance);
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::StreamlinesResult r = meshioplusplus::streamlines(mesh, o);
    const std::int64_t num_points = static_cast<std::int64_t>(r.mMesh.NumPoints());
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[1]);
        json.Field("num_lines", r.mNumLines);
        json.Field("num_points", num_points);
        json.Field("num_seeds_outside", r.mNumSeedsOutside);
        json.Field("dim", static_cast<std::int64_t>(r.mDim));
        json.EndObject();
        return 0;
    }
    std::cout << "traced " << r.mNumLines << " streamline(s), " << num_points << " point(s)";
    if (r.mNumSeedsOutside > 0)
        std::cout << ", " << r.mNumSeedsOutside << " seed(s) outside the mesh";
    std::cout << "\n";
    return 0;
}

// parameterize: a UV atlas of a triangle surface. See operations/parameterize.hpp
// and doc/parameterize.md.
// bake-texture: a point or cell array baked into a texture through uv. See
// operations/bake_texture.hpp and doc/bake_texture.md.
int cmd_bake_texture(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"array", {}, true},
                                          {"width", {}, true},
                                          {"height", {}, true},
                                          {"cmap", {}, true},
                                          {"vmin", {}, true},
                                          {"vmax", {}, true},
                                          {"component", {}, true},
                                          {"image", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("bake-texture requires INFILE OUTFILE");
    if (!has_opt(p, "array"))
        throw std::runtime_error("bake-texture requires --array NAME");
    meshioplusplus::BakeTextureOptions o;
    o.mArray = opt_value(p, "array");
    cli_opt_int64(p, "width", o.mWidth);
    cli_opt_int64(p, "height", o.mHeight);
    if (has_opt(p, "cmap"))
        o.mCmap = opt_value(p, "cmap");
    if (has_opt(p, "vmin")) {
        double v = 0.0;
        cli_opt_double(p, "vmin", v);
        o.mVMin = v;
    }
    if (has_opt(p, "vmax")) {
        double v = 0.0;
        cli_opt_double(p, "vmax", v);
        o.mVMax = v;
    }
    cli_opt_int64(p, "component", o.mComponent);
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    const meshioplusplus::BakeTextureResult r = meshioplusplus::bake_texture(mesh, o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_opt(p, "image")) {
        const meshioplusplus::NDArray& png = r.mMesh.FieldData("texture:png");
        auto os =
            meshioplusplus::detail::make_classic_ofstream(opt_value(p, "image"), std::ios::binary);
        if (!os)
            throw std::runtime_error("cannot write " + opt_value(p, "image"));
        os.write(reinterpret_cast<const char*>(png.Data()),
                 static_cast<std::streamsize>(png.Size()));
    }
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[1]);
        json.Field("vmin", r.mVMin);
        json.Field("vmax", r.mVMax);
        json.Field("covered_pixels", r.mCoveredPixels);
        json.EndObject();
        return 0;
    }
    char lo[64], hi[64];
    meshioplusplus::detail::snprintf_c(lo, sizeof(lo), "%.6g", r.mVMin);
    meshioplusplus::detail::snprintf_c(hi, sizeof(hi), "%.6g", r.mVMax);
    std::cout << r.mCoveredPixels << " pixel(s) covered, range [" << lo << ", " << hi << "]\n";
    return 0;
}

int cmd_parameterize(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"padding", {}, true},
                                          {"max-depth", {}, true},
                                          {"max-stretch", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("parameterize requires INFILE OUTFILE");
    meshioplusplus::ParameterizeOptions o;
    cli_opt_double(p, "padding", o.mPadding);
    cli_opt_int64(p, "max-depth", o.mMaxDepth);
    cli_opt_double(p, "max-stretch", o.mMaxStretch);
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::ParameterizeResult r = meshioplusplus::parameterize(mesh, o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[1]);
        json.Field("num_charts", r.mNumCharts);
        json.Field("num_flipped", r.mNumFlipped);
        json.Field("stretch", r.mStretch);
        json.Field("packing_efficiency", r.mPackingEfficiency);
        json.Field("num_seam_points", r.mNumSeamPoints);
        json.EndObject();
        return 0;
    }
    char stretch[64], packing[64];
    meshioplusplus::detail::snprintf_c(stretch, sizeof(stretch), "%.6g", r.mStretch);
    meshioplusplus::detail::snprintf_c(packing, sizeof(packing), "%.3g", r.mPackingEfficiency);
    std::cout << r.mNumCharts << " chart(s), " << r.mNumFlipped << " flipped triangle(s), stretch "
              << stretch << ", packing " << packing << ", " << r.mNumSeamPoints
              << " seam point(s)\n";
    return 0;
}

// graph: the node / clique / cell graph as a METIS or Scotch graph file. See
// operations/adjacency.hpp and doc/adjacency.md.
int cmd_graph(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(
        rArgs, cli_specs({input_flag_specs(),
                          {{"kind", {}, true}, {"format", {}, true}, {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("graph requires INFILE OUTFILE");
    const std::string kind = has_opt(p, "kind") ? opt_value(p, "kind") : "node";
    const meshioplusplus::AdjacencyKind k = meshioplusplus::adjacency_kind_from_name(kind);
    const std::string& out_path = p.positionals[1];
    const meshioplusplus::GraphFormat f =
        has_opt(p, "format") ? meshioplusplus::graph_format_from_name(opt_value(p, "format"))
                             : meshioplusplus::graph_format_for_path(out_path);
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    const meshioplusplus::GraphSummary s =
        meshioplusplus::write_graph(out_path, meshioplusplus::adjacency(mesh, k), f);
    const char* format_name = f == meshioplusplus::GraphFormat::Metis ? "metis" : "scotch";
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", out_path);
        json.Field("kind", kind);
        json.Field("format", std::string(format_name));
        json.Field("num_vertices", s.mNumVertices);
        json.Field("num_edges", s.mNumEdges);
        json.Field("max_degree", s.mMaxDegree);
        json.EndObject();
        return 0;
    }
    std::cout << kind << " graph -> " << out_path << " (" << format_name << "): " << s.mNumVertices
              << " vertices, " << s.mNumEdges << " edges, max degree " << s.mMaxDegree << "\n";
    return 0;
}

int cmd_periodic(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({input_flag_specs(),
                                         {{"slave", {}, true},
                                          {"master", {}, true},
                                          {"translate", {}, true},
                                          {"rotate", {}, true},
                                          {"origin", {}, true},
                                          {"matrix", {}, true},
                                          {"atol", {}, true},
                                          {"allow-incomplete", {}, false},
                                          {"output", {"-o"}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 1)
        throw std::runtime_error("periodic requires exactly INFILE");
    if (!has_opt(p, "slave") || !has_opt(p, "master"))
        throw std::runtime_error("periodic requires --slave and --master");
    if (!has_opt(p, "matrix") && !has_opt(p, "translate") && !has_opt(p, "rotate"))
        throw std::runtime_error("periodic: give a transform: --translate, --rotate or --matrix");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::PeriodicOptions options;
    if (has_opt(p, "matrix")) {
        const std::vector<double> m = cli_numbers(opt_value(p, "matrix"), 16, "--matrix");
        options.mTransform = meshioplusplus::transform_from_matrix(m.data());
    } else {
        meshioplusplus::AffineTransform xf;
        if (has_opt(p, "rotate")) {
            const std::string text = opt_value(p, "rotate");
            double ax = 0.0, ay = 0.0, az = 0.0, deg = 0.0;
            const auto comma = text.find(',');
            const std::string head = text.substr(0, comma);
            if (comma != std::string::npos && (head == "x" || head == "y" || head == "z")) {
                (head == "x" ? ax : head == "y" ? ay : az) = 1.0;
                deg = meshioplusplus::detail::stod_c(text.substr(comma + 1));
            } else {
                const std::vector<double> v = cli_numbers(text, 4, "--rotate");
                ax = v[0];
                ay = v[1];
                az = v[2];
                deg = v[3];
            }
            std::vector<double> o = {0.0, 0.0, 0.0};
            if (has_opt(p, "origin"))
                o = cli_numbers(opt_value(p, "origin"), 3, "--origin");
            const double rad = deg * 3.14159265358979323846 / 180.0;
            xf = meshioplusplus::transform_compose(
                meshioplusplus::transform_translation(o[0], o[1], o[2]),
                meshioplusplus::transform_compose(
                    meshioplusplus::transform_rotation(ax, ay, az, rad),
                    meshioplusplus::transform_translation(-o[0], -o[1], -o[2])));
        }
        if (has_opt(p, "translate")) {
            const std::vector<double> t = cli_numbers(opt_value(p, "translate"), 3, "--translate");
            xf = meshioplusplus::transform_compose(
                meshioplusplus::transform_translation(t[0], t[1], t[2]), xf);
        }
        options.mTransform = xf;
    }
    cli_opt_double(p, "atol", options.mAtol);
    options.mRequireComplete = !has_flag(p, "allow-incomplete");
    meshioplusplus::RegionSelector slave;
    slave.mName = opt_value(p, "slave");
    meshioplusplus::RegionSelector master;
    master.mName = opt_value(p, "master");
    const meshioplusplus::PeriodicPairs r =
        meshioplusplus::match_periodic_nodes(mesh, slave, master, options);
    const std::size_t n = r.mSlave.Size();
    const std::int64_t* ps = n ? r.mSlave.As<std::int64_t>() : nullptr;
    const std::int64_t* pm = n ? r.mMaster.As<std::int64_t>() : nullptr;

    if (has_opt(p, "output")) {
        auto out = meshioplusplus::detail::make_classic_ofstream(opt_value(p, "output"));
        if (!out)
            throw std::runtime_error("periodic: cannot open '" + opt_value(p, "output") + "'");
        out << "# slave,master\n";
        for (std::size_t i = 0; i < n; ++i)
            out << ps[i] << "," << pm[i] << "\n";
    }
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_pairs", n);
        json.Key("pairs");
        json.BeginArray();
        for (std::size_t i = 0; i < n; ++i) {
            json.BeginArray();
            json.Int(ps[i]);
            json.Int(pm[i]);
            json.EndArray();
        }
        json.EndArray();
        json.Key("unmatched");
        json.BeginArray();
        for (std::size_t i = 0; i < r.mUnmatched.Size(); ++i)
            json.Int(r.mUnmatched.As<std::int64_t>()[i]);
        json.EndArray();
        json.Field("num_fixed", r.mNumFixed);
        json.Field("max_residual", r.mMaxResidual);
        json.EndObject();
        return 0;
    }
    std::cout << "periodic pairs " << slave.mName << " -> " << master.mName << ": " << n << "\n";
    std::cout << "  unmatched slave nodes: " << r.mUnmatched.Size() << "\n";
    std::cout << "  fixed points:          " << r.mNumFixed << "\n";
    char res[32];
    meshioplusplus::detail::snprintf_c(res, sizeof(res), "%.3g", r.mMaxResidual);
    std::cout << "  max residual:          " << res << "\n";
    if (!has_opt(p, "output")) {
        for (std::size_t i = 0; i < n && i < 20; ++i)
            std::cout << "  " << ps[i] << " -> " << pm[i] << "\n";
        if (n > 20)
            std::cout << "  ... (" << n - 20 << " more; use --output or --json)\n";
    }
    return 0;
}

int cmd_repair(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"no-fix-orientation", {}, false},
                                          {"no-orient-outward", {}, false},
                                          {"no-fill-holes", {}, false},
                                          {"no-split-non-manifold", {}, false},
                                          {"max-hole-edges", {}, true},
                                          {"weld-tolerance", {}, true},
                                          {"record-provenance", {}, false},
                                          {"fill-style", {}, true},
                                          {"quiet", {"-q"}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("repair requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::RepairOptions options;
    options.mFixOrientation = !has_flag(p, "no-fix-orientation");
    options.mOrientOutward = !has_flag(p, "no-orient-outward");
    options.mFillHoles = !has_flag(p, "no-fill-holes");
    options.mSplitNonManifold = !has_flag(p, "no-split-non-manifold");
    cli_opt_int64(p, "max-hole-edges", options.mMaxHoleEdges);
    cli_opt_double(p, "weld-tolerance", options.mWeldTolerance);
    options.mRecordProvenance = has_flag(p, "record-provenance");
    if (has_opt(p, "fill-style"))
        options.mFillStyle =
            meshioplusplus::repair_fill_style_from_name(opt_value(p, "fill-style"));

    meshioplusplus::RepairResult r = meshioplusplus::repair(mesh, options);

    if (!has_flag(p, "quiet")) {
        auto quality_line = [](const meshioplusplus::SurfaceQuality& q) {
            if (q.mWatertight)
                return std::string("watertight");
            return std::to_string(q.mBoundaryEdges) + " boundary / " +
                   std::to_string(q.mNonManifoldEdges) + " non-manifold / " +
                   std::to_string(q.mInconsistentPairs) + " inconsistent edge(s), " +
                   std::to_string(q.mDegenerateTriangles) + " degenerate triangle(s)";
        };
        std::cout << "repair\n";
        std::cout << "  before:              " << quality_line(r.mQualityBefore) << "\n";
        std::cout << "  after:               " << quality_line(r.mQualityAfter) << "\n";
        std::cout << "  triangles rewound:   " << r.mNumFlipped << "\n";
        std::cout << "  components:          " << r.mNumComponents << " (largest "
                  << r.mLargestComponent << ", " << r.mNumOrientedOutward << " oriented outward, "
                  << r.mNumUnorientable << " unorientable)\n";
        std::cout << "  vertices split:      " << r.mNumVerticesSplit << "\n";
        std::cout << "  holes:               " << r.mNumHolesFilled << " filled, "
                  << r.mNumHolesSkipped << " skipped (of " << r.mNumHolesDetected << " detected)\n";
        std::cout << "  added:               " << r.mNumFacesAdded << " face(s), "
                  << r.mNumPointsAdded << " point(s)\n";
        if (r.mPointsWelded > 0)
            std::cout << "  points welded:       " << r.mPointsWelded << "\n";
    }

    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_shrinkwrap(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"target-format", {}, true},
                                          {"offset", {}, true},
                                          {"max-distance", {}, true},
                                          {"weights", {}, true},
                                          {"target-region", {}, true},
                                          {"normal-weight", {}, true},
                                          {"record-distance", {}, false},
                                          {"record-closest-cell", {}, false},
                                          {"quiet", {"-q"}, false}}}));
    if (p.positionals.size() != 3)
        throw std::runtime_error("shrinkwrap requires exactly INFILE TARGET and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    Mesh target = read_mesh_cli(p.positionals[1], opt_value(p, "target-format"));

    meshioplusplus::ShrinkwrapOptions options;
    cli_opt_double(p, "offset", options.mOffset);
    cli_opt_double(p, "max-distance", options.mMaxDistance);
    options.mWeights = opt_value(p, "weights");
    options.mTargetRegion = opt_value(p, "target-region");
    const std::string weight = opt_value(p, "normal-weight");
    options.mNormalWeight = meshioplusplus::sdf_weight_from_name(weight.empty() ? "angle" : weight);
    options.mRecordDistance = has_flag(p, "record-distance");
    options.mRecordClosestCell = has_flag(p, "record-closest-cell");

    meshioplusplus::ShrinkwrapResult r = meshioplusplus::shrinkwrap(mesh, target, options);

    if (!has_flag(p, "quiet")) {
        std::cout << "shrinkwrap\n";
        std::cout << "  points projected:    " << r.mNumProjected << "\n";
        std::cout << "  points missed:       " << r.mNumMissed << "\n";
        std::cout << "  points skipped:      " << r.mNumSkipped << "\n";
        std::cout << "  max displacement:    " << r.mMaxDisplacement << "\n";
        std::cout << "  target: ";
        if (r.mQuality.mWatertight)
            std::cout << "watertight\n";
        else
            std::cout << r.mQuality.mBoundaryEdges << " boundary / " << r.mQuality.mNonManifoldEdges
                      << " non-manifold / " << r.mQuality.mInconsistentPairs
                      << " inconsistent edge(s)\n";
    }

    write_mesh_cli(p.positionals[2], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_sobolev_deform(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"array", {}, true},
                                          {"length-scale", {}, true},
                                          {"fixed-points-array", {}, true},
                                          {"fix-boundary", {}, false},
                                          {"record-filtered", {}, false},
                                          {"max-iterations", {}, true},
                                          {"tolerance", {}, true},
                                          {"quiet", {"-q"}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("sobolev-deform requires exactly INFILE and OUTFILE");
    if (!has_opt(p, "array"))
        throw std::runtime_error("sobolev-deform requires --array NAME");
    if (!has_opt(p, "length-scale"))
        throw std::runtime_error("sobolev-deform requires --length-scale L");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::SobolevOptions options;
    options.mArrayName = opt_value(p, "array");
    options.mLengthScale = meshioplusplus::detail::stod_c(opt_value(p, "length-scale"));
    options.mFixedPointsArray = opt_value(p, "fixed-points-array");
    options.mFixBoundary = has_flag(p, "fix-boundary");
    options.mRecordFiltered = has_flag(p, "record-filtered");
    cli_opt_int(p, "max-iterations", options.mMaxIterations);
    cli_opt_double(p, "tolerance", options.mTolerance);

    meshioplusplus::SobolevResult r = meshioplusplus::sobolev_deform(mesh, options);

    if (!has_flag(p, "quiet")) {
        std::cout << "sobolev_deform\n";
        std::cout << "  iterations:          " << r.mNumIterations
                  << (r.mConverged ? " (converged)" : " (NOT converged)") << "\n";
        std::cout << "  relative residual:   " << r.mResidual << "\n";
        std::cout << "  points fixed:        " << r.mNumFixed << "\n";
        std::cout << "  points isolated:     " << r.mNumIsolated << "\n";
        std::cout << "  max displacement:    " << r.mMaxDisplacement << "\n";
    }

    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_extract_surface(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(), {{"parent-ids", {"-p"}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("extract-surface requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    Mesh surface =
        meshioplusplus::extract_surface(mesh, /*recordParentIds=*/has_flag(p, "parent-ids"));
    write_mesh_cli(p.positionals[1], surface, opt_value(p, "output-format"));
    return 0;
}

std::vector<double> parse_doubles(const std::string& rText) {
    std::vector<double> out;
    std::size_t start = 0;
    while (start <= rText.size()) {
        std::size_t comma = rText.find(',', start);
        std::string tok =
            rText.substr(start, comma == std::string::npos ? std::string::npos : comma - start);
        if (!tok.empty())
            out.push_back(meshioplusplus::detail::stod_c(tok));
        if (comma == std::string::npos)
            break;
        start = comma + 1;
    }
    return out;
}

// `--bounds 'xlo,ylo,zlo,xhi,yhi,zhi'`, `--padding` and `--padding-relative`,
// the lattice extent the grid verbs share; @p pVerb names the verb in the error.
template <class TOptions>
void cli_grid_bounds(const cli_parsed& rP, const char* pVerb, TOptions& rOptions) {
    if (rP.values.count("bounds")) {
        auto v = parse_doubles(opt_value(rP, "bounds"));
        if (v.size() != 6)
            throw std::runtime_error(std::string(pVerb) +
                                     ": --bounds expects 'xlo,ylo,zlo,xhi,yhi,zhi'");
        rOptions.mBounds = std::array<double, 6>{{v[0], v[1], v[2], v[3], v[4], v[5]}};
    }
    cli_opt_double(rP, "padding", rOptions.mPadding);
    cli_opt_double(rP, "padding-relative", rOptions.mPaddingRelative);
}

int cmd_transform(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"translate", {}, true},
                                          {"scale", {}, true},
                                          {"rotate", {}, true},
                                          {"matrix", {}, true},
                                          {"scale-units", {}, true},
                                          {"rotate-data", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("transform requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::AffineTransform xf;
    int given = 0;
    if (p.values.count("translate")) {
        auto v = parse_doubles(opt_value(p, "translate"));
        if (v.size() != 3)
            throw std::runtime_error("transform: --translate expects 'x,y,z'");
        xf = meshioplusplus::transform_translation(v[0], v[1], v[2]);
        ++given;
    }
    if (p.values.count("scale")) {
        auto v = parse_doubles(opt_value(p, "scale"));
        if (v.size() == 1)
            xf = meshioplusplus::transform_scale(v[0], v[0], v[0]);
        else if (v.size() == 3)
            xf = meshioplusplus::transform_scale(v[0], v[1], v[2]);
        else
            throw std::runtime_error("transform: --scale expects 's' or 'sx,sy,sz'");
        ++given;
    }
    if (p.values.count("rotate")) {
        auto v = parse_doubles(opt_value(p, "rotate"));
        const std::string& raw = opt_value(p, "rotate");
        double ax = 0, ay = 0, az = 0, deg = 0;
        if (v.size() == 4) {
            ax = v[0];
            ay = v[1];
            az = v[2];
            deg = v[3];
        } else if (v.size() == 2 && !raw.empty() &&
                   (raw[0] == 'x' || raw[0] == 'y' || raw[0] == 'z')) {
            ax = raw[0] == 'x' ? 1 : 0;
            ay = raw[0] == 'y' ? 1 : 0;
            az = raw[0] == 'z' ? 1 : 0;
            deg = v[0];  // parse_doubles skips the non-numeric axis token
        } else {
            throw std::runtime_error(
                "transform: --rotate expects 'axis,deg' (x|y|z) or "
                "'nx,ny,nz,deg'");
        }
        xf = meshioplusplus::transform_rotation(ax, ay, az, deg * 3.14159265358979323846 / 180.0);
        ++given;
    }
    if (p.values.count("matrix")) {
        auto v = parse_doubles(opt_value(p, "matrix"));
        if (v.size() != 16)
            throw std::runtime_error("transform: --matrix expects 16 values (row-major 4x4)");
        xf = meshioplusplus::transform_from_matrix(v.data());
        ++given;
    }
    double unit_scale = 0.0;
    if (p.values.count("scale-units")) {
        unit_scale = meshioplusplus::detail::stod_c(opt_value(p, "scale-units"));
        xf = meshioplusplus::transform_units(unit_scale);
        ++given;
    }
    if (given != 1)
        throw std::runtime_error(
            "transform: give exactly one of "
            "--translate/--scale/--rotate/--matrix/--scale-units");

    Mesh out = meshioplusplus::transform(mesh, xf, has_flag(p, "rotate-data"));
    // A unit conversion changes the unit a mesh states it is in (roadmap 7.1.4).
    if (unit_scale > 0.0)
        meshioplusplus::detail::rescale_mesh_length_unit(out, unit_scale);
    write_mesh_cli(p.positionals[1], out, opt_value(p, "output-format"));
    return 0;
}

int cmd_clean(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"atol", {}, true},
                                          {"weld", {}, false},
                                          {"remove-orphans", {}, false},
                                          {"drop-degenerate", {}, false},
                                          {"drop-duplicates", {}, false},
                                          {"quiet", {"-q"}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("clean requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::CleanOptions opts;
    const bool any_flag = has_flag(p, "weld") || has_flag(p, "remove-orphans") ||
                          has_flag(p, "drop-degenerate") || has_flag(p, "drop-duplicates");
    if (any_flag) {
        opts.weld = has_flag(p, "weld");
        opts.remove_orphans = has_flag(p, "remove-orphans");
        opts.drop_degenerate = has_flag(p, "drop-degenerate");
        opts.drop_duplicate_cells = has_flag(p, "drop-duplicates");
    } else {
        opts.weld = false;
        opts.remove_orphans = true;
        opts.drop_degenerate = true;
        opts.drop_duplicate_cells = true;
    }
    cli_opt_double(p, "atol", opts.atol);

    auto r = meshioplusplus::clean(mesh, opts);
    if (!has_flag(p, "quiet")) {
        std::cout << "cleaned mesh\n";
        std::cout << "  points welded:             " << r.mPointsWelded << "\n";
        std::cout << "  points removed (orphan):   " << r.mPointsRemovedOrphan << "\n";
        std::cout << "  cells dropped (degenerate): " << r.mCellsDroppedDegenerate << "\n";
        std::cout << "  cells dropped (duplicate):  " << r.mCellsDroppedDuplicate << "\n";
    }
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

// `NAME OP VALUE`, the spelling `crop --where` takes.
//
// Scanned longest-operator-first so "<=" is not read as "<" plus a stray "=",
// and from the start of the string, because array names routinely contain a
// colon (`sdf:distance`, `quality:scaled_jacobian`) but never an operator. The
// Python CLI's `_parse_where` implements the identical rule.
struct cli_where {
    std::string mName;
    meshioplusplus::RefineCompare mOp = meshioplusplus::RefineCompare::Less;
    double mValue = 0.0;
};

cli_where cli_parse_where(const std::string& rText, const char* pVerb) {
    static const char* ops[] = {"<=", ">=", "==", "!=", "<", ">"};
    for (const char* op : ops) {
        const std::size_t idx = rText.find(op);
        if (idx == std::string::npos || idx == 0)
            continue;
        std::string name = rText.substr(0, idx);
        std::string value = rText.substr(idx + std::strlen(op));
        const auto trim = [](std::string& s) {
            while (!s.empty() && std::isspace(static_cast<unsigned char>(s.front())))
                s.erase(s.begin());
            while (!s.empty() && std::isspace(static_cast<unsigned char>(s.back())))
                s.pop_back();
        };
        trim(name);
        trim(value);
        if (name.empty() || value.empty())
            continue;
        cli_where out;
        out.mName = name;
        out.mOp = meshioplusplus::refine_compare_from_name(op);
        out.mValue = meshioplusplus::detail::stod_c(value);
        return out;
    }
    throw std::runtime_error(std::string(pVerb) +
                             ": --where expects 'NAME OP VALUE', with OP one of "
                             "<=, >=, ==, !=, <, >");
}

int cmd_crop(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"bbox", {}, true},
                                          {"plane", {}, true},
                                          {"where", {}, true},
                                          {"mode", {}, true},
                                          {"record-ids", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("crop requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    const bool has_bbox = p.values.count("bbox") != 0;
    const bool has_plane = p.values.count("plane") != 0;
    const bool has_where = p.values.count("where") != 0;
    if (static_cast<int>(has_bbox) + static_cast<int>(has_plane) + static_cast<int>(has_where) != 1)
        throw std::runtime_error("crop: give exactly one of --bbox, --plane or --where");
    if (has_where && p.values.count("mode"))
        throw std::runtime_error(
            "crop: --mode applies to --bbox and --plane, which test points; a --where "
            "predicate is already one value per cell and has nothing to reduce");
    std::string mode_s = opt_value(p, "mode", "all");
    if (mode_s != "all" && mode_s != "any")
        throw std::runtime_error("crop: --mode must be 'all' or 'any'");
    meshioplusplus::CropMode mode =
        mode_s == "any" ? meshioplusplus::CropMode::Any : meshioplusplus::CropMode::All;
    const bool record_ids = has_flag(p, "record-ids");

    meshioplusplus::CropResult r;
    if (has_bbox) {
        auto v = parse_doubles(opt_value(p, "bbox"));
        if (v.size() != 6)
            throw std::runtime_error("crop: --bbox expects 'xmin,ymin,zmin,xmax,ymax,zmax'");
        double lo[3] = {v[0], v[1], v[2]}, hi[3] = {v[3], v[4], v[5]};
        r = meshioplusplus::crop_bbox(mesh, lo, hi, mode, record_ids);
    } else if (has_plane) {
        auto v = parse_doubles(opt_value(p, "plane"));
        if (v.size() != 6)
            throw std::runtime_error("crop: --plane expects 'px,py,pz,nx,ny,nz'");
        double point[3] = {v[0], v[1], v[2]}, normal[3] = {v[3], v[4], v[5]};
        r = meshioplusplus::crop_halfspace(mesh, point, normal, mode, record_ids);
    } else {
        const auto pred = cli_parse_where(opt_value(p, "where"), "crop");
        r = meshioplusplus::crop_predicate(mesh, pred.mName, pred.mOp, pred.mValue, record_ids);
    }
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

// `select`: one named region from geometry, data, quality, component or a
// grown patch; see operations/select.hpp.
int cmd_select(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"name", {"-n"}, true},
                                          {"kind", {}, true},
                                          {"tag", {}, true},
                                          {"box", {}, true},
                                          {"plane", {}, true},
                                          {"sphere", {}, true},
                                          {"where", {}, true},
                                          {"quality", {}, true},
                                          {"component", {}, true},
                                          {"seed", {}, true},
                                          {"feature-angle", {}, true},
                                          {"normal-tolerance", {}, true},
                                          {"mode", {}, true},
                                          {"all-facets", {}, false}},
                                         report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("select requires exactly INFILE and OUTFILE");
    if (!has_opt(p, "name"))
        throw std::runtime_error("select: --name is required");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::SelectOptions o;
    o.mName = opt_value(p, "name");
    o.mKind = meshioplusplus::region_kind_from_name(opt_value(p, "kind", "cell"));
    cli_opt_int64(p, "tag", o.mTag);
    o.mMode = meshioplusplus::select_mode_from_name(opt_value(p, "mode", "all"));
    o.mBoundaryOnly = !has_flag(p, "all-facets");
    const auto numbers = [&](const char* pKey, std::size_t N) {
        const std::vector<double> v = parse_doubles(opt_value(p, pKey));
        if (v.size() != N)
            throw std::runtime_error(std::string("select: --") + pKey + " expects " +
                                     std::to_string(N) + " comma-separated numbers");
        return v;
    };
    if (has_opt(p, "box")) {
        const auto v = numbers("box", 6);
        o.mBox = true;
        o.mBoxLo = {v[0], v[1], v[2]};
        o.mBoxHi = {v[3], v[4], v[5]};
    }
    if (has_opt(p, "plane")) {
        const auto v = numbers("plane", 6);
        o.mPlane = true;
        o.mPlanePoint = {v[0], v[1], v[2]};
        o.mPlaneNormal = {v[3], v[4], v[5]};
    }
    if (has_opt(p, "sphere")) {
        const auto v = numbers("sphere", 4);
        o.mSphere = true;
        o.mSphereCenter = {v[0], v[1], v[2]};
        o.mSphereRadius = v[3];
    }
    if (has_opt(p, "where")) {
        const auto pred = cli_parse_where(opt_value(p, "where"), "select");
        o.mWhereArray = pred.mName;
        o.mWhereOp = pred.mOp;
        o.mWhereValue = pred.mValue;
    }
    if (has_opt(p, "quality")) {
        const auto pred = cli_parse_where(opt_value(p, "quality"), "select");
        o.mQualityMetric = pred.mName;
        o.mQualityOp = pred.mOp;
        o.mQualityValue = pred.mValue;
    }
    if (has_opt(p, "component")) {
        o.mComponent = std::stoll(opt_value(p, "component"));
        if (o.mComponent < 0)
            throw std::runtime_error("select: --component must be >= 0");
    }
    if (has_opt(p, "seed")) {
        const auto v = numbers("seed", 3);
        o.mSeed = true;
        o.mSeedPoint = {v[0], v[1], v[2]};
    }
    cli_opt_double(p, "feature-angle", o.mFeatureAngleDeg);
    cli_opt_double(p, "normal-tolerance", o.mNormalToleranceDeg);
    meshioplusplus::SelectResult r = meshioplusplus::select_region(mesh, o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_candidates", r.mNumCandidates);
        json.Field("num_selected", r.mNumSelected);
        json.Field("num_grown", r.mNumGrown);
        json.Field("num_components", r.mNumComponents);
        json.EndObject();
    } else if (!has_flag(p, "quiet")) {
        std::cout << "select: " << r.mNumSelected << " of " << r.mNumCandidates << " "
                  << meshioplusplus::region_kind_name(o.mKind) << "(s) in region '" << o.mName
                  << "'\n";
        if (r.mNumGrown >= 0)
            std::cout << "  grown patch:  " << r.mNumGrown << " facet(s)\n";
        if (r.mNumComponents >= 0)
            std::cout << "  components:   " << r.mNumComponents << "\n";
    }
    return 0;
}

int cmd_slice(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"origin", {}, true},
                                          {"normal", {}, true},
                                          {"record-parent-ids", {}, false},
                                          {"chain", {}, false},
                                          {"min-length", {}, true}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("slice requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    // Negatives need the --origin=/--normal= form (the parser rule shared with
    // --bbox / --mu).
    auto o = parse_doubles(opt_value(p, "origin", "0,0,0"));
    auto n = parse_doubles(opt_value(p, "normal", "0,0,1"));
    if (o.size() != 3)
        throw std::runtime_error("slice: --origin expects 'x,y,z'");
    if (n.size() != 3)
        throw std::runtime_error("slice: --normal expects 'x,y,z'");

    meshioplusplus::SliceOptions options;
    options.mOrigin = {o[0], o[1], o[2]};
    options.mNormal = {n[0], n[1], n[2]};
    options.mRecordParentIds = has_flag(p, "record-parent-ids");
    options.mChain = has_flag(p, "chain");
    cli_opt_double(p, "min-length", options.mMinLength);
    Mesh out = meshioplusplus::slice(mesh, options);

    write_mesh_cli(p.positionals[1], out, opt_value(p, "output-format"));
    return 0;
}

// clip: cut by a plane, keep a side, cap it (roadmap 7.8.3).
int cmd_clip(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"origin", {}, true},
                                          {"normal", {}, true},
                                          {"keep", {}, true},
                                          {"no-cap", {}, false},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("clip requires INFILE and OUTFILE");
    meshioplusplus::ClipOptions o;
    for (const char* k : {"origin", "normal"})
        if (has_opt(p, k)) {
            const auto v = parse_doubles(opt_value(p, k));
            if (v.size() != 3)
                throw std::runtime_error(std::string("clip: --") + k + " expects 'x,y,z'");
            std::array<double, 3>& r_target = std::string(k) == "origin" ? o.mOrigin : o.mNormal;
            r_target = {v[0], v[1], v[2]};
        }
    if (has_opt(p, "keep")) {
        const std::string keep = opt_value(p, "keep");
        if (keep != "below" && keep != "above")
            throw std::runtime_error("clip: --keep is below or above");
        o.mKeepBelow = keep == "below";
    }
    o.mCap = !has_flag(p, "no-cap");
    meshioplusplus::ClipResult r =
        meshioplusplus::clip(read_mesh_cli(p.positionals[0], opt_value(p, "input-format")), o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_kept", r.mNumKept);
        json.Field("num_split", r.mNumSplit);
        json.Field("num_cap_triangles", r.mNumCapTriangles);
        json.Field("num_loops", r.mNumLoops);
        json.Field("num_open_chains", r.mNumOpenChains);
        cli_names_json(json, "warnings", r.mWarnings);
        json.EndObject();
        return 0;
    }
    char line[256];
    meshioplusplus::detail::snprintf_c(
        line, sizeof(line), "%lld kept, %lld split; %lld cap triangle(s) over %lld loop(s)\n",
        static_cast<long long>(r.mNumKept), static_cast<long long>(r.mNumSplit),
        static_cast<long long>(r.mNumCapTriangles), static_cast<long long>(r.mNumLoops));
    std::cout << line;
    for (const std::string& w : r.mWarnings)
        std::cout << "warning: " << w << "\n";
    return 0;
}

// flip-normals: reverse the winding of cells (roadmap 7.8.2).
int cmd_flip_normals(const std::vector<std::string>& rArgs) {
    auto p =
        cli_parse(rArgs, cli_specs({io_flag_specs(), {{"region", {}, true}, {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("flip-normals requires INFILE and OUTFILE");
    meshioplusplus::FlipNormalsResult r = meshioplusplus::flip_normals(
        read_mesh_cli(p.positionals[0], opt_value(p, "input-format")), opt_value(p, "region"));
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_flipped", r.mNumFlipped);
        json.EndObject();
        return 0;
    }
    std::cout << r.mNumFlipped << " cell(s) flipped\n";
    return 0;
}

// remove-islands: drop a scan's crumbs (roadmap 7.8.1).
int cmd_remove_islands(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"connectivity", {}, true},
                                          {"min-diagonal", {}, true},
                                          {"min-area", {}, true},
                                          {"min-cells", {}, true},
                                          {"absolute", {}, false},
                                          {"dry-run", {}, false},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("remove-islands requires INFILE and OUTFILE");
    meshioplusplus::RemoveIslandsOptions o;
    if (has_opt(p, "connectivity"))
        o.mConnectivity =
            meshioplusplus::island_connectivity_from_name(opt_value(p, "connectivity"));
    cli_opt_double(p, "min-diagonal", o.mMinDiagonal);
    cli_opt_double(p, "min-area", o.mMinArea);
    cli_opt_int64(p, "min-cells", o.mMinCells);
    o.mRelative = !has_flag(p, "absolute");
    o.mDryRun = has_flag(p, "dry-run");
    meshioplusplus::RemoveIslandsResult r = meshioplusplus::remove_islands(
        read_mesh_cli(p.positionals[0], opt_value(p, "input-format")), o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_components", r.mNumComponents);
        json.Field("num_removed", r.mNumRemoved);
        json.Field("num_cells_removed", r.mNumCellsRemoved);
        json.Field("num_points_removed", r.mNumPointsRemoved);
        json.EndObject();
        return 0;
    }
    char line[256];
    meshioplusplus::detail::snprintf_c(
        line, sizeof(line), "%lld component(s); %lld removed (%lld cell(s), %lld point(s))%s\n",
        static_cast<long long>(r.mNumComponents), static_cast<long long>(r.mNumRemoved),
        static_cast<long long>(r.mNumCellsRemoved), static_cast<long long>(r.mNumPointsRemoved),
        o.mDryRun ? " [dry run]" : "");
    std::cout << line;
    return 0;
}

// offset-surface, thicken and hollow (roadmap 7.8.4): Kind is the verb.
int cmd_offset_kind(const std::vector<std::string>& rArgs, const std::string& rKind) {
    const char* amount = rKind == "offset-surface" ? "distance"
                         : rKind == "thicken"      ? "thickness"
                                                   : "wall";
    auto p = cli_parse(
        rArgs,
        cli_specs(
            {io_flag_specs(),
             {{amount, {}, true}, {"side", {}, true}, {"smooth", {}, true}, {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error(rKind + " requires INFILE and OUTFILE");
    if (!has_opt(p, amount))
        throw std::runtime_error(rKind + " requires --" + amount);
    double value = 0.0;
    int smooth = 0;
    cli_opt_double(p, amount, value);
    cli_opt_int(p, "smooth", smooth);
    const Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::OffsetSurfaceResult r;
    if (rKind == "offset-surface") {
        r = meshioplusplus::offset_surface(mesh, {value, smooth});
    } else if (rKind == "thicken") {
        meshioplusplus::ThickenOptions o;
        o.mThickness = value;
        o.mSmoothIterations = smooth;
        if (has_opt(p, "side"))
            o.mSide = meshioplusplus::thicken_side_from_name(opt_value(p, "side"));
        r = meshioplusplus::thicken(mesh, o);
    } else {
        r = meshioplusplus::hollow(mesh, value, smooth);
    }
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_not_visible", r.mNumNotVisible);
        json.Field("num_clamped", r.mNumClamped);
        json.Field("num_folded", r.mNumFolded);
        json.Field("num_rim_quads", r.mNumRimQuads);
        json.Field("max_move", r.mMaxMove);
        cli_names_json(json, "warnings", r.mWarnings);
        json.EndObject();
        return 0;
    }
    char line[256];
    meshioplusplus::detail::snprintf_c(
        line, sizeof(line), "max move %.17g; %lld folded face(s), %lld rim quad(s)\n", r.mMaxMove,
        static_cast<long long>(r.mNumFolded), static_cast<long long>(r.mNumRimQuads));
    std::cout << line;
    for (const std::string& w : r.mWarnings)
        std::cout << "warning: " << w << "\n";
    return 0;
}

int cmd_offset_surface(const std::vector<std::string>& rArgs) {
    return cmd_offset_kind(rArgs, "offset-surface");
}

int cmd_thicken(const std::vector<std::string>& rArgs) {
    return cmd_offset_kind(rArgs, "thicken");
}

int cmd_hollow(const std::vector<std::string>& rArgs) {
    return cmd_offset_kind(rArgs, "hollow");
}

// "A:B:REL" -> a relation (roadmap 7.7.3).
meshioplusplus::PrimitiveRelation cli_relation(const std::string& rText) {
    const std::size_t i = rText.find(':');
    const std::size_t j = i == std::string::npos ? i : rText.find(':', i + 1);
    if (j == std::string::npos)
        throw std::runtime_error(
            "constrain-primitives: a relation is PATCH_A:PATCH_B:RELATION, "
            "not '" +
            rText + "'");
    return {std::stoll(rText.substr(0, i)), std::stoll(rText.substr(i + 1, j - i - 1)),
            meshioplusplus::primitive_relation_from_name(rText.substr(j + 1))};
}

// profile-solid: a sketch extruded or revolved, then filleted, chamfered or
// shelled, through a CAD provider (roadmap 7.7.4).
int cmd_profile_solid(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"features", {}, true},
                                          {"step", {}, true},
                                          {"scan", {}, true},
                                          {"provider", {}, true},
                                          {"deflection", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("profile-solid requires SKETCH and OUTFILE");
    if (!has_opt(p, "features"))
        throw std::runtime_error("profile-solid requires --features, e.g. 'extrude:10;fillet:0.5'");
    meshioplusplus::ProfileSolidOptions o;
    o.mFeatures = meshioplusplus::profile_features_from_text(opt_value(p, "features"));
    o.mProvider = opt_value(p, "provider");
    cli_opt_double(p, "deflection", o.mDeflection);
    const std::string fmt = opt_value(p, "input-format");
    const Mesh sketch = read_mesh_cli(p.positionals[0], fmt);
    Mesh scan;
    const bool has_scan = has_opt(p, "scan");
    if (has_scan)
        scan = read_mesh_cli(opt_value(p, "scan"), fmt);
    meshioplusplus::ProfileSolidResult r =
        meshioplusplus::profile_solid(sketch, opt_value(p, "step"), o, has_scan ? &scan : nullptr);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("volume", r.mVolume);
        json.Field("area", r.mArea);
        json.Field("num_faces", r.mNumFaces);
        json.Field("valid", r.mValid);
        json.Field("provider", r.mProvider);
        cli_names_json(json, "warnings", r.mWarnings);
        json.EndObject();
        return 0;
    }
    std::cout << r.mNumFaces << " face(s), volume " << r.mVolume
              << (r.mValid ? "" : " (not a valid solid)") << " [" << r.mProvider << "]\n";
    for (const std::string& w : r.mWarnings)
        std::cout << "warning: " << w << "\n";
    return 0;
}

// constrain-primitives: fitted primitives under control (roadmap 7.7.3).
int cmd_constrain_primitives(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"face-tolerance", {}, true},
                                          {"angle-tolerance", {}, true},
                                          {"distance-tolerance", {}, true},
                                          {"min-fraction", {}, true},
                                          {"force", {}, true},
                                          {"forbid", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("constrain-primitives requires INFILE and OUTFILE");
    meshioplusplus::ConstrainPrimitivesOptions o;
    cli_opt_double(p, "face-tolerance", o.mFaceTolerance);
    cli_opt_double(p, "angle-tolerance", o.mAngleToleranceDeg);
    cli_opt_double(p, "distance-tolerance", o.mDistanceTolerance);
    cli_opt_double(p, "min-fraction", o.mMinFraction);
    for (const std::string& r_v : opt_values(p, "force"))
        o.mForce.push_back(cli_relation(r_v));
    for (const std::string& r_v : opt_values(p, "forbid"))
        o.mForbid.push_back(cli_relation(r_v));
    meshioplusplus::ConstrainPrimitivesResult r = meshioplusplus::constrain_primitives(
        read_mesh_cli(p.positionals[0], opt_value(p, "input-format")), o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_constrained", r.mNumConstrained);
        json.Field("num_groups", r.mNumGroups);
        json.Field("face_tolerance", r.mFaceTolerance);
        json.Key("relations");
        json.BeginArray();
        for (const auto& r_rec : r.mRelations) {
            json.BeginObject();
            json.Field("patch_a", r_rec.mPatchA);
            json.Field("patch_b", r_rec.mPatchB);
            json.Field("relation", meshioplusplus::primitive_relation_name(r_rec.mKind));
            json.Field("angle_deg", r_rec.mAngleDeg);
            json.Field("distance", r_rec.mDistance);
            json.Field("forced", r_rec.mForced);
            json.EndObject();
        }
        json.EndArray();
        json.Key("unmet");
        json.BeginArray();
        for (const auto& r_rel : r.mUnmet) {
            json.BeginArray();
            json.Int(r_rel.mPatchA);
            json.Int(r_rel.mPatchB);
            json.String(meshioplusplus::primitive_relation_name(r_rel.mKind));
            json.EndArray();
        }
        json.EndArray();
        json.EndObject();
        return 0;
    }
    std::cout << r.mNumConstrained << " primitive(s) constrained in " << r.mNumGroups
              << " group(s); " << r.mRelations.size() << " relation(s), " << r.mUnmet.size()
              << " forced relation(s) unmet\n";
    return 0;
}

// face-support: the scan's support of each face of a fit_cad solid (roadmap 7.7.1).
int cmd_face_support(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"tolerance", {}, true},
                                          {"measured-share", {}, true},
                                          {"inferred-share", {}, true},
                                          {"hole-data", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() < 2 || p.positionals.size() > 3)
        throw std::runtime_error("face-support requires SOLID SCAN and an optional OUTFILE");
    meshioplusplus::FaceSupportOptions o;
    cli_opt_double(p, "tolerance", o.mTolerance);
    cli_opt_double(p, "measured-share", o.mMeasuredShare);
    cli_opt_double(p, "inferred-share", o.mInferredShare);
    if (has_opt(p, "hole-data"))
        o.mHoleData = opt_value(p, "hole-data");
    const std::string fmt = opt_value(p, "input-format");
    meshioplusplus::FaceSupportResult r = meshioplusplus::face_support(
        read_mesh_cli(p.positionals[0], fmt), read_mesh_cli(p.positionals[1], fmt), o);
    if (p.positionals.size() == 3)
        write_mesh_cli(p.positionals[2], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Key("face_share");
        json.BeginArray();
        for (const double v : r.mFaceShare)
            json.Number(v);
        json.EndArray();
        json.Key("face_class");
        json.BeginArray();
        for (const std::int64_t v : r.mFaceClass)
            json.Int(v);
        json.EndArray();
        json.Field("num_measured", r.mNumMeasured);
        json.Field("num_partial", r.mNumPartial);
        json.Field("num_inferred", r.mNumInferred);
        json.Field("share_within", r.mShareWithin);
        json.Field("tolerance", r.mTolerance);
        json.EndObject();
        return 0;
    }
    std::cout << r.mNumMeasured << " measured, " << r.mNumPartial << " partial, " << r.mNumInferred
              << " inferred face(s)\n";
    return 0;
}

// fit-cad-iterate: segment, fit and build in rounds towards a target (roadmap 7.7.2).
int cmd_fit_cad_iterate(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"step", {}, true},
                                          {"part-class", {}, true},
                                          {"target-within", {}, true},
                                          {"target-explained", {}, true},
                                          {"segment-tolerance", {}, true},
                                          {"fit-tolerance", {}, true},
                                          {"max-rounds", {}, true},
                                          {"worst-faces", {}, true},
                                          {"refine-factor", {}, true},
                                          {"backend", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("fit-cad-iterate requires SCAN and OUTFILE");
    meshioplusplus::FitCadIterateOptions o;
    if (has_opt(p, "part-class"))
        o.mPartClass = meshioplusplus::fit_cad_part_class_from_name(opt_value(p, "part-class"));
    cli_opt_double(p, "target-within", o.mTargetWithin);
    cli_opt_double(p, "target-explained", o.mTargetExplained);
    cli_opt_double(p, "segment-tolerance", o.mSegmentTolerance);
    cli_opt_double(p, "fit-tolerance", o.mFitTolerance);
    cli_opt_int64(p, "max-rounds", o.mMaxRounds);
    cli_opt_int64(p, "worst-faces", o.mWorstFaces);
    cli_opt_double(p, "refine-factor", o.mRefineFactor);
    const std::string backend = opt_value(p, "backend", "auto");
    if (backend == "native")
        o.mFitCad.mBackend = meshioplusplus::FitCadBackend::Native;
    else if (backend == "occt")
        o.mFitCad.mBackend = meshioplusplus::FitCadBackend::Occt;
    else if (backend != "auto")
        throw std::runtime_error("fit-cad-iterate: --backend is auto, occt or native");
    meshioplusplus::FitCadIterateResult r = meshioplusplus::fit_cad_iterate(
        read_mesh_cli(p.positionals[0], opt_value(p, "input-format")), opt_value(p, "step"), o);
    write_mesh_cli(p.positionals[1], r.mSupport.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Key("rounds");
        json.BeginArray();
        for (const auto& r_r : r.mRounds) {
            json.BeginObject();
            json.Field("share_within", r_r.mShareWithin);
            json.Field("explained", r_r.mExplained);
            json.Field("hausdorff_max", r_r.mHausdorffMax);
            json.Field("segment_tolerance", r_r.mSegmentTolerance);
            json.Field("num_patches", r_r.mNumPatches);
            json.Field("num_faces", r_r.mNumFaces);
            json.Key("resegmented");
            json.BeginArray();
            for (const std::int64_t v : r_r.mResegmented)
                json.Int(v);
            json.EndArray();
            json.EndObject();
        }
        json.EndArray();
        json.Field("best_round", r.mBestRound);
        json.Field("target_within", r.mTargetWithin);
        json.Field("target_met", r.mTargetMet);
        json.Field("stop_reason", r.mStopReason);
        json.Field("num_measured", r.mSupport.mNumMeasured);
        json.Field("num_partial", r.mSupport.mNumPartial);
        json.Field("num_inferred", r.mSupport.mNumInferred);
        json.Field("valid", r.mFit.mValid);
        json.Field("num_faces", r.mFit.mCounts.mNumFaces);
        json.EndObject();
        return 0;
    }
    std::cout << r.mRounds.size() << " round(s), best " << r.mBestRound << " (" << r.mStopReason
              << "); target " << (r.mTargetMet ? "met" : "not met") << "\n";
    return 0;
}

// measure: elements, dimensions and GD&T tolerances by a JSON spec (roadmap 7.2).
int cmd_measure(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(), {{"json", {}, false}}}));
    if (p.positionals.size() < 2 || p.positionals.size() > 3)
        throw std::runtime_error("measure requires INFILE SPEC.json and an optional OUTFILE");
    auto in = meshioplusplus::detail::make_classic_ifstream(p.positionals[1]);
    if (!in)
        throw std::runtime_error("measure: cannot open the spec '" + p.positionals[1] + "'");
    const std::string spec((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    meshioplusplus::MeasureResult r = meshioplusplus::measure(
        read_mesh_cli(p.positionals[0], opt_value(p, "input-format")), spec);
    if (p.positionals.size() == 3)
        write_mesh_cli(p.positionals[2], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        std::cout << r.mReportJson << "\n";
        return r.mNumFail > 0 ? 1 : 0;
    }
    char line[512];
    for (const meshioplusplus::MeasureElement& e : r.mElements) {
        meshioplusplus::detail::snprintf_c(line, sizeof(line), "element %-12s (%.9g, %.9g, %.9g)",
                                           e.mName.c_str(), e.mPoint[0], e.mPoint[1], e.mPoint[2]);
        std::cout << line << " " << e.mSource << "\n";
    }
    for (const auto* p_list : {&r.mDimensions, &r.mTolerances})
        for (const meshioplusplus::MeasureCheck& c : *p_list) {
            meshioplusplus::detail::snprintf_c(line, sizeof(line), "%-16s %-16s %.9g",
                                               c.mName.c_str(), c.mType.c_str(), c.mValue);
            std::cout << line;
            if (c.mHasTolerance)
                std::cout << (c.mPass ? "  PASS" : "  FAIL");
            std::cout << "\n";
        }
    for (const std::string& w : r.mWarnings)
        std::cout << "warning: " << w << "\n";
    return r.mNumFail > 0 ? 1 : 0;
}

// align-datums: the 3-2-1 datum alignment of a measured mesh (roadmap 7.3.4).
int cmd_align_datums(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"primary", {}, true},
                                          {"secondary", {}, true},
                                          {"origin", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2 || !has_opt(p, "primary") || !has_opt(p, "secondary"))
        throw std::runtime_error(
            "align-datums requires INFILE OUTFILE --primary NAME --secondary NAME");
    meshioplusplus::AlignDatumsResult r = meshioplusplus::align_datums(
        read_mesh_cli(p.positionals[0], opt_value(p, "input-format")), opt_value(p, "primary"),
        opt_value(p, "secondary"), opt_value(p, "origin"));
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Key("matrix");
        json.BeginArray();
        for (int row = 0; row < 4; ++row) {
            json.BeginArray();
            for (int col = 0; col < 4; ++col)
                json.Number(r.mMatrix[static_cast<std::size_t>(4 * row + col)]);
            json.EndArray();
        }
        json.EndArray();
        json.EndObject();
        return 0;
    }
    char line[256];
    for (int row = 0; row < 4; ++row) {
        meshioplusplus::detail::snprintf_c(line, sizeof(line), "%.17g %.17g %.17g %.17g\n",
                                           r.mMatrix[4 * row], r.mMatrix[4 * row + 1],
                                           r.mMatrix[4 * row + 2], r.mMatrix[4 * row + 3]);
        std::cout << line;
    }
    return 0;
}

// step-elements: fitted primitives as exact STEP geometry (roadmap 7.6.5).
int cmd_step_elements(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(
        rArgs, cli_specs({io_flag_specs(),
                          {{"patches", {}, true}, {"segments", {}, true}, {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("step-elements requires INFILE and OUTFILE (.step)");
    meshioplusplus::StepElementsOptions o;
    if (has_opt(p, "patches"))
        for (const double v : parse_doubles(opt_value(p, "patches")))
            o.mPatches.push_back(static_cast<std::int64_t>(v));
    cli_opt_int64(p, "segments", o.mSegments);
    const meshioplusplus::StepElementsResult r = meshioplusplus::write_step_elements(
        p.positionals[1], read_mesh_cli(p.positionals[0], opt_value(p, "input-format")), o);
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_planes", r.mNumPlanes);
        json.Field("num_spheres", r.mNumSpheres);
        json.Field("num_cylinders", r.mNumCylinders);
        json.Field("num_cones", r.mNumCones);
        json.Field("num_tori", r.mNumTori);
        json.Field("num_skipped", r.mNumSkipped);
        cli_names_json(json, "warnings", r.mWarnings);
        json.EndObject();
        return 0;
    }
    char line[256];
    meshioplusplus::detail::snprintf_c(
        line, sizeof(line),
        "%lld plane(s), %lld sphere(s), %lld cylinder(s), %lld cone(s), %lld torus/tori; %lld "
        "skipped\n",
        static_cast<long long>(r.mNumPlanes), static_cast<long long>(r.mNumSpheres),
        static_cast<long long>(r.mNumCylinders), static_cast<long long>(r.mNumCones),
        static_cast<long long>(r.mNumTori), static_cast<long long>(r.mNumSkipped));
    std::cout << line;
    for (const std::string& w : r.mWarnings)
        std::cout << "warning: " << w << "\n";
    return 0;
}

// silhouette: the outline of a part along a direction (roadmap 7.6.3).
int cmd_silhouette(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"normal", {}, true},
                                          {"clearance", {}, true},
                                          {"round-angle", {}, true},
                                          {"arc-segments", {}, true},
                                          {"extrude", {}, false},
                                          {"region", {}, true},
                                          {"merge-tolerance", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.empty() || p.positionals.size() > 2)
        throw std::runtime_error("silhouette requires INFILE and an optional OUTFILE");
    meshioplusplus::SilhouetteOptions o;
    if (has_opt(p, "normal")) {
        const auto n = parse_doubles(opt_value(p, "normal"));
        if (n.size() != 3)
            throw std::runtime_error("silhouette: --normal expects 'x,y,z'");
        o.mNormal = {n[0], n[1], n[2]};
    }
    cli_opt_double(p, "clearance", o.mClearance);
    cli_opt_double(p, "round-angle", o.mRoundAngleDeg);
    cli_opt_int64(p, "arc-segments", o.mArcSegments);
    o.mExtrude = has_flag(p, "extrude");
    cli_opt_string(p, "region", o.mRegion);
    cli_opt_double(p, "merge-tolerance", o.mMergeTolerance);
    meshioplusplus::SilhouetteResult r = meshioplusplus::silhouette(
        read_mesh_cli(p.positionals[0], opt_value(p, "input-format")), o);
    if (p.positionals.size() == 2)
        write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_loops", r.mNumLoops);
        json.Field("num_outer", r.mNumOuter);
        json.Field("num_holes", r.mNumHoles);
        json.Field("num_triangles", r.mNumTriangles);
        json.Field("area", r.mArea);
        json.Field("perimeter", r.mPerimeter);
        json.Field("min_height", r.mMinHeight);
        json.Field("max_height", r.mMaxHeight);
        cli_names_json(json, "warnings", r.mWarnings);
        json.EndObject();
        return 0;
    }
    char line[256];
    meshioplusplus::detail::snprintf_c(
        line, sizeof(line),
        "%lld loop(s): %lld outer, %lld hole(s); area %.9g, perimeter %.9g; heights %.9g to "
        "%.9g\n",
        static_cast<long long>(r.mNumLoops), static_cast<long long>(r.mNumOuter),
        static_cast<long long>(r.mNumHoles), r.mArea, r.mPerimeter, r.mMinHeight, r.mMaxHeight);
    std::cout << line;
    for (const std::string& w : r.mWarnings)
        std::cout << "warning: " << w << "\n";
    return 0;
}

// fit-curves: lines, arcs and circles from chained sections (roadmap 7.6.2).
int cmd_fit_curves(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"tolerance", {}, true},
                                          {"snap-angle", {}, true},
                                          {"normal", {}, true},
                                          {"min-arc-points", {}, true},
                                          {"min-arc-sweep", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.empty() || p.positionals.size() > 2)
        throw std::runtime_error("fit-curves requires INFILE and an optional OUTFILE");
    meshioplusplus::FitCurvesOptions o;
    cli_opt_double(p, "tolerance", o.mTolerance);
    cli_opt_double(p, "snap-angle", o.mSnapAngleDeg);
    if (has_opt(p, "normal")) {
        const auto n = parse_doubles(opt_value(p, "normal"));
        if (n.size() != 3)
            throw std::runtime_error("fit-curves: --normal expects 'x,y,z'");
        o.mNormal = {n[0], n[1], n[2]};
    }
    cli_opt_int64(p, "min-arc-points", o.mMinArcPoints);
    cli_opt_double(p, "min-arc-sweep", o.mMinArcSweepDeg);
    meshioplusplus::FitCurvesResult r = meshioplusplus::fit_curves(
        read_mesh_cli(p.positionals[0], opt_value(p, "input-format")), o);
    if (p.positionals.size() == 2)
        write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Key("pieces");
        json.BeginArray();
        for (const meshioplusplus::SketchPiece& s : r.mPieces) {
            json.BeginObject();
            json.Field("type", std::string(meshioplusplus::sketch_piece_type_name(s.mType)));
            cli_numbers_json(json, "start", {s.mStart[0], s.mStart[1]});
            cli_numbers_json(json, "end", {s.mEnd[0], s.mEnd[1]});
            cli_numbers_json(json, "centre", {s.mCentre[0], s.mCentre[1]});
            json.Field("radius", s.mRadius);
            json.Field("sweep", s.mSweepDeg);
            json.Field("residual", s.mResidual);
            json.Field("num_points", s.mNumPoints);
            json.Field("chain", s.mChain);
            json.Field("frame", s.mFrame);
            json.EndObject();
        }
        json.EndArray();
        json.Key("frames");
        json.BeginArray();
        for (const auto& f : r.mFrames) {
            json.BeginArray();
            for (int row = 0; row < 4; ++row) {
                json.BeginArray();
                for (int col = 0; col < 4; ++col)
                    json.Number(f[static_cast<std::size_t>(4 * row + col)]);
                json.EndArray();
            }
            json.EndArray();
        }
        json.EndArray();
        cli_names_json(json, "warnings", r.mWarnings);
        json.Field("num_lines", r.mNumLines);
        json.Field("num_arcs", r.mNumArcs);
        json.Field("num_circles", r.mNumCircles);
        json.Field("max_residual", r.mMaxResidual);
        json.Field("tolerance", r.mTolerance);
        json.EndObject();
        return 0;
    }
    char line[256];
    meshioplusplus::detail::snprintf_c(
        line, sizeof(line),
        "%lld line(s), %lld arc(s), %lld circle(s); max residual %.6g (tolerance %.6g)\n",
        static_cast<long long>(r.mNumLines), static_cast<long long>(r.mNumArcs),
        static_cast<long long>(r.mNumCircles), r.mMaxResidual, r.mTolerance);
    std::cout << line;
    for (const meshioplusplus::SketchPiece& s : r.mPieces) {
        meshioplusplus::detail::snprintf_c(
            line, sizeof(line), "  chain %lld %s: (%.9g, %.9g) -> (%.9g, %.9g)",
            static_cast<long long>(s.mChain), meshioplusplus::sketch_piece_type_name(s.mType),
            s.mStart[0], s.mStart[1], s.mEnd[0], s.mEnd[1]);
        std::cout << line;
        if (s.mType != meshioplusplus::SketchPieceType::Line) {
            meshioplusplus::detail::snprintf_c(line, sizeof(line),
                                               " centre (%.9g, %.9g) radius %.9g sweep %.6g",
                                               s.mCentre[0], s.mCentre[1], s.mRadius, s.mSweepDeg);
            std::cout << line;
        }
        std::cout << "\n";
    }
    for (const std::string& w : r.mWarnings)
        std::cout << "warning: " << w << "\n";
    return 0;
}

// sections: chained line sections of a surface at parallel planes (roadmap 7.6.1).
int cmd_sections(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"direction", {}, true},
                                          {"offsets", {}, true},
                                          {"min-length", {}, true},
                                          {"record-parent-ids", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("sections requires exactly INFILE and OUTFILE");
    if (!has_opt(p, "offsets"))
        throw std::runtime_error("sections: --offsets is required");
    const auto d = parse_doubles(opt_value(p, "direction", "0,0,1"));
    if (d.size() != 3)
        throw std::runtime_error("sections: --direction expects 'x,y,z'");
    meshioplusplus::SectionsOptions o;
    o.mDirection = {d[0], d[1], d[2]};
    o.mOffsets = parse_doubles(opt_value(p, "offsets"));
    cli_opt_double(p, "min-length", o.mMinLength);
    o.mRecordParentIds = has_flag(p, "record-parent-ids");
    Mesh out =
        meshioplusplus::sections(read_mesh_cli(p.positionals[0], opt_value(p, "input-format")), o);
    write_mesh_cli(p.positionals[1], out, opt_value(p, "output-format"));
    return 0;
}

int cmd_voxelize(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"resolution", {}, true},
                                          {"cell-size", {}, true},
                                          {"bounds", {}, true},
                                          {"padding", {}, true},
                                          {"padding-relative", {}, true},
                                          {"fill", {}, true},
                                          {"sign", {}, true},
                                          {"plane", {}, true},
                                          {"attach-occupancy", {}, false},
                                          {"max-cells", {}, true},
                                          {"quiet", {"-q"}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("voxelize requires exactly INFILE and OUTFILE");

    const bool has_res = p.values.count("resolution") != 0;
    const bool has_cell = p.values.count("cell-size") != 0;
    if (has_res == has_cell)
        throw std::runtime_error("voxelize: give exactly one of --resolution and --cell-size");

    meshioplusplus::VoxelOptions options;
    if (has_res) {
        // parse_doubles rather than the int64 parser, which is defined further
        // down this file; the values are small counts either way.
        auto v = parse_doubles(opt_value(p, "resolution"));
        if (v.size() == 2)
            v.push_back(0.0);  // two entries select the 2-D pixels
        if (v.size() != 3)
            throw std::runtime_error("voxelize: --resolution expects 'nx,ny,nz' (or 'nx,ny')");
        options.mResolution = std::array<std::int64_t, 3>{{static_cast<std::int64_t>(v[0]),
                                                           static_cast<std::int64_t>(v[1]),
                                                           static_cast<std::int64_t>(v[2])}};
    } else {
        options.mCellSize = meshioplusplus::detail::stod_c(opt_value(p, "cell-size"));
    }
    // Negatives need the --bounds= form (the parser rule shared with --bbox).
    cli_grid_bounds(p, "voxelize", options);
    options.mFill = meshioplusplus::voxel_fill_from_name(opt_value(p, "fill", "all"));
    options.mDistance.mSign =
        meshioplusplus::sdf_sign_from_name(opt_value(p, "sign", "pseudonormal"));
    options.mPlane = meshioplusplus::detail::planar_plane_from_name(opt_value(p, "plane", "auto"));
    options.mAttachOccupancy = has_flag(p, "attach-occupancy");
    cli_opt_int64(p, "max-cells", options.mMaxCells);
    // Only the inside fill depends on the surface being closed, so only it warns.
    options.mDistance.mWatertightCheck = options.mFill == meshioplusplus::VoxelFill::Inside
                                             ? meshioplusplus::SdfWatertightCheck::Warn
                                             : meshioplusplus::SdfWatertightCheck::Off;

    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::VoxelResult r = meshioplusplus::voxelize(mesh, options);

    if (!has_flag(p, "quiet")) {
        std::cout << "voxelized (" << opt_value(p, "fill", "all") << ")\n";
        std::cout << "  grid:           " << r.mDims[0] << " x " << r.mDims[1] << " x "
                  << r.mDims[2] << "\n";
        std::cout << "  cell size:      " << r.mSpacing[0] << ", " << r.mSpacing[1] << ", "
                  << r.mSpacing[2] << "\n";
        std::cout << "  cells kept:     " << r.mNumOccupied << "\n";
    }
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_generate(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, {
                                  {"output-format", {"-o"}, true},
                                  {"dims", {}, true},
                                  {"size", {}, true},
                                  {"origin", {}, true},
                                  {"center", {}, true},
                                  {"radius", {}, true},
                                  {"height", {}, true},
                                  {"n", {}, true},
                                  {"nu", {}, true},
                                  {"nv", {}, true},
                                  {"nxy", {}, true},
                                  {"nz", {}, true},
                                  {"subdivisions", {}, true},
                                  {"sides", {}, true},
                                  {"rings", {}, true},
                                  {"inner-radius", {}, true},
                                  {"outer-radius", {}, true},
                                  {"ntheta", {}, true},
                                  {"nr", {}, true},
                                  {"nt", {}, true},
                                  {"angle", {}, true},
                                  {"edge", {}, true},
                                  {"cell-type", {}, true},
                                  {"split", {}, true},
                                  {"order", {}, true},
                                  {"max-cells", {}, true},
                                  {"types", {}, true},
                                  {"pairs", {}, false},
                                  {"complete", {}, false},
                                  {"start", {}, true},
                                  {"end", {}, true},
                                  {"pitch", {}, true},
                                  {"turns", {}, true},
                                  {"seed", {}, true},
                                  {"major-radius", {}, true},
                                  {"minor-radius", {}, true},
                                  {"width", {}, true},
                                  {"num-twists", {}, true},
                                  {"ncap", {}, true},
                                  {"ratio", {}, true},
                                  {"name", {}, true},
                                  {"quiet", {"-q"}, false},
                              });
    if (p.positionals.size() != 2)
        throw std::runtime_error("generate requires exactly SHAPE and OUTFILE");
    const std::string& shape = p.positionals[0];

    // Which options each shape reads: an option a shape ignores is an error
    // rather than a silently dropped request.
    static const std::map<std::string, std::set<std::string>> kAllowed = {
        {"rectangle", {"dims", "size", "origin", "cell-type", "split", "order", "max-cells"}},
        {"box", {"dims", "size", "origin", "cell-type", "order", "max-cells"}},
        {"disk", {"radius", "n", "center", "cell-type", "order", "max-cells"}},
        {"uv-sphere", {"radius", "nu", "nv", "center", "cell-type", "order", "max-cells"}},
        {"icosa-sphere", {"radius", "subdivisions", "center", "order", "max-cells"}},
        {"cylinder",
         {"radius", "height", "nxy", "nz", "center", "cell-type", "order", "max-cells"}},
        {"reference-triangle", {"n", "size", "origin", "order", "max-cells"}},
        {"ngon", {"sides", "radius", "rings", "center", "order", "max-cells"}},
        {"annulus",
         {"inner-radius", "outer-radius", "ntheta", "nr", "angle", "center", "cell-type", "order",
          "max-cells"}},
        {"lshape", {"n", "size", "center", "cell-type", "order", "max-cells"}},
        {"plate-with-hole",
         {"radius", "size", "nt", "nr", "center", "cell-type", "order", "max-cells"}},
        {"honeycomb", {"dims", "edge", "origin", "max-cells"}},
        {"reference-cells", {"types", "pairs"}},
        {"line", {"n", "start", "end", "order", "max-cells"}},
        {"circle", {"radius", "n", "center", "order", "max-cells"}},
        {"helix", {"radius", "pitch", "turns", "n", "center", "order", "max-cells"}},
        {"sphere-points", {"n", "radius", "center", "max-cells"}},
        {"box-points", {"n", "size", "origin", "seed", "max-cells"}},
        {"tetra-sphere", {"radius", "subdivisions", "center", "order", "max-cells"}},
        {"octa-sphere", {"radius", "subdivisions", "center", "order", "max-cells"}},
        {"cube-sphere", {"radius", "n", "center", "cell-type", "order", "max-cells"}},
        {"geo-sphere", {"radius", "n", "center", "order", "max-cells"}},
        {"torus",
         {"major-radius", "minor-radius", "nu", "nv", "center", "cell-type", "order", "max-cells"}},
        {"moebius",
         {"radius", "width", "nu", "nv", "num-twists", "center", "cell-type", "order",
          "max-cells"}},
        {"tube", {"radius", "height", "ntheta", "nz", "center", "cell-type", "order", "max-cells"}},
        {"cone", {"radius", "height", "ntheta", "nz", "center", "cell-type", "order", "max-cells"}},
        {"capsule",
         {"radius", "height", "ntheta", "nz", "ncap", "center", "cell-type", "order", "max-cells"}},
        {"box-surface", {"dims", "size", "origin", "cell-type", "order", "max-cells"}},
        {"platonic", {"name", "radius", "center", "max-cells"}},
        {"ball", {"radius", "n", "center", "cell-type", "order", "max-cells"}},
        {"spherical-shell",
         {"inner-radius", "outer-radius", "n", "nr", "ratio", "center", "order", "max-cells"}},
        {"pipe",
         {"inner-radius", "outer-radius", "height", "ntheta", "nr", "nz", "ratio", "center",
          "order", "max-cells"}},
        {"fichera", {"n", "size", "center", "cell-type", "order", "max-cells"}},
        {"solid-torus",
         {"major-radius", "minor-radius", "n", "nu", "center", "order", "max-cells"}},
    };
    const auto allowed = kAllowed.find(shape);
    if (allowed == kAllowed.end())
        throw std::runtime_error(
            "generate: unknown shape '" + shape +
            "' (expected one of: rectangle, box, disk, uv-sphere, icosa-sphere, cylinder, "
            "reference-triangle, ngon, annulus, lshape, plate-with-hole, honeycomb, "
            "reference-cells, line, circle, helix, sphere-points, box-points, tetra-sphere, "
            "octa-sphere, cube-sphere, geo-sphere, torus, moebius, tube, cone, capsule, "
            "box-surface, platonic, ball, spherical-shell, pipe, fichera, solid-torus)");
    for (const auto& kv : p.values)
        if (kv.first != "output-format" && kv.first != "quiet" && !allowed->second.count(kv.first))
            throw std::runtime_error("generate " + shape + ": --" + kv.first + " does not apply");
    if (p.flags.count("pairs") && shape != "reference-cells")
        throw std::runtime_error("generate " + shape + ": --pairs does not apply");
    if (p.flags.count("complete") && !allowed->second.count("order"))
        throw std::runtime_error("generate " + shape + ": --complete does not apply");

    auto number = [&](const char* pName, double Default) {
        return p.values.count(pName) ? meshioplusplus::detail::stod_c(opt_value(p, pName))
                                     : Default;
    };
    auto count = [&](const char* pName, std::int64_t Default) {
        return p.values.count(pName) ? static_cast<std::int64_t>(std::stoll(opt_value(p, pName)))
                                     : Default;
    };
    auto vec3 = [&](const char* pName, std::array<double, 3> Default, bool PadZero) {
        if (!p.values.count(pName))
            return Default;
        auto v = parse_doubles(opt_value(p, pName));
        if (v.size() == 2 && PadZero)
            v.push_back(0.0);
        if (v.size() != 3)
            throw std::runtime_error(std::string("generate: --") + pName +
                                     " expects three comma-separated values");
        return std::array<double, 3>{{v[0], v[1], v[2]}};
    };
    auto vec2 = [&](const char* pName, std::array<double, 2> Default) {
        if (!p.values.count(pName))
            return Default;
        auto v = parse_doubles(opt_value(p, pName));
        if (v.size() != 2)
            throw std::runtime_error(std::string("generate: --") + pName +
                                     " expects two comma-separated values");
        return std::array<double, 2>{{v[0], v[1]}};
    };
    auto dims = [&](std::size_t N, std::int64_t Default) {
        std::vector<std::int64_t> out(N, Default);
        if (p.values.count("dims")) {
            const auto v = parse_doubles(opt_value(p, "dims"));
            if (v.size() != N)
                throw std::runtime_error("generate: --dims expects " + std::to_string(N) +
                                         " comma-separated counts");
            for (std::size_t k = 0; k < N; ++k)
                out[k] = static_cast<std::int64_t>(v[k]);
        }
        return out;
    };
    const int order = static_cast<int>(count("order", 1));
    const std::int64_t max_cells = count("max-cells", 20000000);
    const bool complete = has_flag(p, "complete");
    const std::array<double, 3> zero = {{0.0, 0.0, 0.0}};
    const std::array<double, 3> ones = {{1.0, 1.0, 1.0}};

    Mesh mesh;
    if (shape == "rectangle") {
        const auto d = dims(2, 1);
        mesh =
            meshioplusplus::rectangle({{d[0], d[1]}}, vec2("size", {{1.0, 1.0}}),
                                      vec3("origin", zero, true), opt_value(p, "cell-type", "quad"),
                                      opt_value(p, "split", "zigzag"), order, max_cells, complete);
    } else if (shape == "box") {
        const auto d = dims(3, 1);
        mesh = meshioplusplus::box({{d[0], d[1], d[2]}}, vec3("size", {{1.0, 1.0, 1.0}}, false),
                                   vec3("origin", zero, false),
                                   opt_value(p, "cell-type", "hexahedron"), order, max_cells,
                                   complete);
    } else if (shape == "disk") {
        mesh =
            meshioplusplus::disk(number("radius", 1.0), count("n", 8), vec3("center", zero, false),
                                 opt_value(p, "cell-type", "quad"), order, max_cells, complete);
    } else if (shape == "uv-sphere") {
        mesh = meshioplusplus::uv_sphere(
            number("radius", 1.0), count("nu", 16), count("nv", 8), vec3("center", zero, false),
            opt_value(p, "cell-type", "triangle"), order, max_cells, complete);
    } else if (shape == "icosa-sphere") {
        mesh =
            meshioplusplus::icosa_sphere(number("radius", 1.0), count("subdivisions", 2),
                                         vec3("center", zero, false), order, max_cells, complete);
    } else if (shape == "cylinder") {
        mesh = meshioplusplus::cylinder(
            number("radius", 1.0), number("height", 1.0), count("nxy", 8), count("nz", 8),
            vec3("center", zero, false), opt_value(p, "cell-type", "hexahedron"), order, max_cells,
            complete);
    } else if (shape == "reference-triangle") {
        mesh = meshioplusplus::reference_triangle(count("n", 4), vec2("size", {{1.0, 1.0}}),
                                                  vec3("origin", zero, true), order, max_cells,
                                                  complete);
    } else if (shape == "ngon") {
        mesh = meshioplusplus::ngon(count("sides", 6), number("radius", 1.0), count("rings", 1),
                                    vec3("center", zero, false), order, max_cells, complete);
    } else if (shape == "annulus") {
        mesh = meshioplusplus::annulus(
            number("inner-radius", 0.5), number("outer-radius", 1.0), count("ntheta", 16),
            count("nr", 4), number("angle", 6.283185307179586), vec3("center", zero, false),
            opt_value(p, "cell-type", "quad"), order, max_cells, complete);
    } else if (shape == "lshape") {
        mesh =
            meshioplusplus::lshape(count("n", 4), number("size", 2.0), vec3("center", zero, false),
                                   opt_value(p, "cell-type", "quad"), order, max_cells, complete);
    } else if (shape == "plate-with-hole") {
        mesh = meshioplusplus::plate_with_hole(
            number("radius", 0.25), number("size", 1.0), count("nt", 8), count("nr", 4),
            vec3("center", zero, false), opt_value(p, "cell-type", "quad"), order, max_cells,
            complete);
    } else if (shape == "line") {
        mesh =
            meshioplusplus::line(count("n", 8), vec3("start", zero, false),
                                 vec3("end", {{1.0, 0.0, 0.0}}, false), order, max_cells, complete);
    } else if (shape == "circle") {
        mesh = meshioplusplus::circle(number("radius", 1.0), count("n", 16),
                                      vec3("center", zero, false), order, max_cells, complete);
    } else if (shape == "helix") {
        mesh = meshioplusplus::helix(number("radius", 1.0), number("pitch", 1.0),
                                     number("turns", 2.0), count("n", 32),
                                     vec3("center", zero, false), order, max_cells, complete);
    } else if (shape == "sphere-points") {
        mesh = meshioplusplus::sphere_points(count("n", 100), number("radius", 1.0),
                                             vec3("center", zero, false), max_cells);
    } else if (shape == "box-points") {
        mesh = meshioplusplus::box_points(
            count("n", 100), vec3("size", ones, false), vec3("origin", zero, false),
            p.values.count("seed") ? std::stoull(opt_value(p, "seed")) : 0ULL, max_cells);
    } else if (shape == "tetra-sphere") {
        mesh =
            meshioplusplus::tetra_sphere(number("radius", 1.0), count("subdivisions", 3),
                                         vec3("center", zero, false), order, max_cells, complete);
    } else if (shape == "octa-sphere") {
        mesh = meshioplusplus::octa_sphere(number("radius", 1.0), count("subdivisions", 2),
                                           vec3("center", zero, false), order, max_cells, complete);
    } else if (shape == "cube-sphere") {
        mesh = meshioplusplus::cube_sphere(
            number("radius", 1.0), count("n", 4), vec3("center", zero, false),
            opt_value(p, "cell-type", "quad"), order, max_cells, complete);
    } else if (shape == "geo-sphere") {
        mesh = meshioplusplus::geo_sphere(number("radius", 1.0), count("n", 4),
                                          vec3("center", zero, false), order, max_cells, complete);
    } else if (shape == "torus") {
        mesh = meshioplusplus::torus(number("major-radius", 1.0), number("minor-radius", 0.25),
                                     count("nu", 32), count("nv", 16), vec3("center", zero, false),
                                     opt_value(p, "cell-type", "quad"), order, max_cells, complete);
    } else if (shape == "moebius") {
        mesh = meshioplusplus::moebius(
            number("radius", 1.0), number("width", 0.5), count("nu", 32), count("nv", 4),
            count("num-twists", 1), vec3("center", zero, false), opt_value(p, "cell-type", "quad"),
            order, max_cells, complete);
    } else if (shape == "tube" || shape == "cone") {
        const auto make = shape == "tube" ? &meshioplusplus::tube : &meshioplusplus::cone;
        mesh = make(number("radius", 1.0), number("height", 1.0), count("ntheta", 16),
                    count("nz", 4), vec3("center", zero, false), opt_value(p, "cell-type", "quad"),
                    order, max_cells, complete);
    } else if (shape == "capsule") {
        mesh = meshioplusplus::capsule(
            number("radius", 0.5), number("height", 1.0), count("ntheta", 16), count("nz", 4),
            count("ncap", 4), vec3("center", zero, false), opt_value(p, "cell-type", "quad"), order,
            max_cells, complete);
    } else if (shape == "box-surface") {
        const auto d = dims(3, 1);
        mesh = meshioplusplus::box_surface(
            {{d[0], d[1], d[2]}}, vec3("size", ones, false), vec3("origin", zero, false),
            opt_value(p, "cell-type", "quad"), order, max_cells, complete);
    } else if (shape == "platonic") {
        mesh = meshioplusplus::platonic(opt_value(p, "name", "icosahedron"), number("radius", 1.0),
                                        vec3("center", zero, false), max_cells);
    } else if (shape == "ball") {
        mesh = meshioplusplus::ball(
            number("radius", 1.0), count("n", 4), vec3("center", zero, false),
            opt_value(p, "cell-type", "hexahedron"), order, max_cells, complete);
    } else if (shape == "spherical-shell") {
        mesh = meshioplusplus::spherical_shell(
            number("inner-radius", 0.5), number("outer-radius", 1.0), count("n", 4), count("nr", 2),
            number("ratio", 1.0), vec3("center", zero, false), order, max_cells, complete);
    } else if (shape == "pipe") {
        mesh = meshioplusplus::pipe(number("inner-radius", 0.5), number("outer-radius", 1.0),
                                    number("height", 1.0), count("ntheta", 16), count("nr", 2),
                                    count("nz", 4), number("ratio", 1.0),
                                    vec3("center", zero, false), order, max_cells, complete);
    } else if (shape == "fichera") {
        mesh = meshioplusplus::fichera(
            count("n", 2), number("size", 2.0), vec3("center", zero, false),
            opt_value(p, "cell-type", "hexahedron"), order, max_cells, complete);
    } else if (shape == "solid-torus") {
        mesh = meshioplusplus::solid_torus(
            number("major-radius", 1.0), number("minor-radius", 0.25), count("n", 4),
            count("nu", 32), vec3("center", zero, false), order, max_cells, complete);
    } else if (shape == "honeycomb") {
        const auto d = dims(2, 4);
        mesh = meshioplusplus::honeycomb({{d[0], d[1]}}, number("edge", 1.0),
                                         vec3("origin", zero, true), max_cells);
    } else {
        std::vector<std::string> types;
        if (p.values.count("types")) {
            std::string current;
            for (char c : opt_value(p, "types") + ",") {
                if (c == ',') {
                    if (!current.empty())
                        types.push_back(current);
                    current.clear();
                } else {
                    current.push_back(c);
                }
            }
        }
        mesh = meshioplusplus::reference_cells(types, has_flag(p, "pairs"));
    }

    if (!has_flag(p, "quiet")) {
        std::cout << "generated " << shape << "\n";
        std::cout << "  points: " << mesh.NumPoints() << "\n";
        for (std::size_t b = 0; b < mesh.NumCellBlocks(); ++b)
            std::cout << "  " << mesh.Cells(b).Type() << ": " << mesh.Cells(b).NumCells() << "\n";
        for (std::size_t r = 0; r < mesh.NumRegions(); ++r)
            std::cout << "  region " << mesh.Region(r).mName << ": " << mesh.Region(r).NumEntries()
                      << "\n";
    }
    write_mesh_cli(p.positionals[1], mesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_octree(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(
        rArgs,
        cli_specs({io_flag_specs(), {{"root-cells", {}, true},    {"min-level", {}, true},
                                     {"max-level", {}, true},     {"bounds", {}, true},
                                     {"padding", {}, true},       {"padding-relative", {}, true},
                                     {"dimension", {}, true},     {"sample-distance", {}, true},
                                     {"balance", {}, true},       {"fill", {}, true},
                                     {"sign", {}, true},          {"attach-distance", {}, false},
                                     {"even-odd", {}, false},     {"max-cells", {}, true},
                                     {"transition", {}, true},    {"snap", {}, false},
                                     {"surface-level", {}, true}, {"curvature-threshold", {}, true},
                                     {"feature-angle", {}, true}, {"size-array", {}, true},
                                     {"plane", {}, true},         {"quiet", {"-q"}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("octree requires exactly INFILE and OUTFILE");

    meshioplusplus::OctreeOptions options;
    if (p.values.count("root-cells")) {
        auto v = parse_doubles(opt_value(p, "root-cells"));
        if (v.size() == 1)
            v = {v[0], v[0], v[0]};
        else if (v.size() == 2)
            v.push_back(1.0);
        if (v.size() != 3)
            throw std::runtime_error("octree: --root-cells expects 'nx,ny,nz'");
        options.mRootCells = std::array<std::int64_t, 3>{{static_cast<std::int64_t>(v[0]),
                                                          static_cast<std::int64_t>(v[1]),
                                                          static_cast<std::int64_t>(v[2])}};
    }
    cli_opt_int64(p, "min-level", options.mMinLevel);
    cli_opt_int64(p, "max-level", options.mMaxLevel);
    // Negatives need the --bounds= form (the parser rule shared with --bbox).
    cli_grid_bounds(p, "octree", options);
    cli_opt_int64(p, "dimension", options.mDimension);
    cli_opt_double(p, "sample-distance", options.mSampleDistance);
    options.mBalance = meshioplusplus::octree_balance_from_name(opt_value(p, "balance", "face"));
    options.mFill = meshioplusplus::voxel_fill_from_name(opt_value(p, "fill", "all"));
    options.mDistance.mSign =
        meshioplusplus::sdf_sign_from_name(opt_value(p, "sign", "pseudonormal"));
    options.mAttachDistance = has_flag(p, "attach-distance");
    options.mEvenOdd = has_flag(p, "even-odd");
    cli_opt_int64(p, "max-cells", options.mMaxCells);
    options.mTransition =
        meshioplusplus::octree_transition_from_name(opt_value(p, "transition", "hanging"));
    options.mSnap = has_flag(p, "snap");
    cli_opt_int64(p, "surface-level", options.mSurfaceLevel);
    cli_opt_double(p, "curvature-threshold", options.mCurvatureThreshold);
    cli_opt_double(p, "feature-angle", options.mFeatureAngle);
    options.mSizeArray = opt_value(p, "size-array", "");
    options.mPlane = meshioplusplus::detail::planar_plane_from_name(opt_value(p, "plane", "auto"));
    options.mDistance.mWatertightCheck = options.mFill == meshioplusplus::VoxelFill::Inside
                                             ? meshioplusplus::SdfWatertightCheck::Warn
                                             : meshioplusplus::SdfWatertightCheck::Off;

    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::OctreeResult r = meshioplusplus::octree(mesh, options);

    if (!has_flag(p, "quiet")) {
        std::cout << (r.mDimension == 2 ? "quadtree" : "octree") << " ("
                  << opt_value(p, "fill", "all") << ")\n";
        std::cout << "  root size:      " << r.mRootSize << "\n";
        std::cout << "  finest level:   " << r.mFinestLevel << "\n";
        std::cout << "  leaves kept:    " << r.mNumLeaves << "\n";
        std::cout << "  hanging nodes:  " << r.mNumHanging << "\n";
        if (options.mSnap)
            std::cout << "  snapped nodes:  " << r.mNumSnapped << " (" << r.mNumRefused
                      << " refused)\n";
    }
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_octree_mesh(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"output", {}, true},
                                          {"min-size", {}, true},
                                          {"max-size", {}, true},
                                          {"max-level", {}, true},
                                          {"bounds", {}, true},
                                          {"padding", {}, true},
                                          {"padding-relative", {}, true},
                                          {"curvature-angle", {}, true},
                                          {"feature-angle", {}, true},
                                          {"corner-angle", {}, true},
                                          {"feature-size", {}, true},
                                          {"gap-cells", {}, true},
                                          {"gap-outside", {}, false},
                                          {"size-array", {}, true},
                                          {"surface-region", {}, true},
                                          {"grading-layers", {}, true},
                                          {"skin-grading", {}, true},
                                          {"surface-size", {}, true},
                                          {"winding-threshold", {}, true},
                                          {"winding-beta", {}, true},
                                          {"conformity", {}, true},
                                          {"alpha-long", {}, true},
                                          {"alpha-short", {}, true},
                                          {"no-preserve-features", {}, false},
                                          {"fit-iterations", {}, true},
                                          {"no-dihedral-floor-guard", {}, false},
                                          {"fill", {}, true},
                                          {"keep-outside", {}, false},
                                          {"no-distance", {}, false},
                                          {"attach-quality", {}, false},
                                          {"no-pillow", {}, false},
                                          {"hex-grading", {}, true},
                                          {"untangle-iterations", {}, true},
                                          {"max-cells", {}, true},
                                          {"max-tets", {}, true},
                                          {"no-volume-fix", {}, false},
                                          {"zero-volume-factor", {}, true},
                                          {"cap-flatness", {}, true},
                                          {"crossing-margin", {}, true},
                                          {"crossing-gap", {}, true},
                                          {"post-adapt", {}, false},
                                          {"adapt-hmin", {}, true},
                                          {"adapt-hmax", {}, true},
                                          {"adapt-hgrad", {}, true},
                                          {"adapt-hausd", {}, true},
                                          {"adapt-max-iterations", {}, true},
                                          {"adapt-preserve-boundary", {}, false},
                                          {"adapt-boundary-sizing", {}, true}},
                                         report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("octree-mesh requires exactly INFILE and OUTFILE");
    namespace mio = meshioplusplus;
    auto num = [&](const char* pName, double Default) {
        return p.values.count(pName) ? mio::detail::stod_c(opt_value(p, pName)) : Default;
    };
    auto integer = [&](const char* pName, std::int64_t Default) {
        return p.values.count(pName) ? std::stoll(opt_value(p, pName)) : Default;
    };
    mio::OctreeMeshOptions o;
    o.mOutput = mio::octree_mesh_output_from_name(opt_value(p, "output", "tet"));
    o.mMinSize = num("min-size", o.mMinSize);
    o.mMaxSize = num("max-size", o.mMaxSize);
    o.mMaxLevel = integer("max-level", o.mMaxLevel);
    // Negatives need the --bounds= form (the parser rule shared with --bbox).
    cli_grid_bounds(p, "octree-mesh", o);
    o.mCurvatureAngle = num("curvature-angle", o.mCurvatureAngle);
    o.mFeatureAngle = num("feature-angle", o.mFeatureAngle);
    o.mCornerAngle = num("corner-angle", o.mCornerAngle);
    o.mFeatureSize = num("feature-size", o.mFeatureSize);
    o.mGapCells = num("gap-cells", o.mGapCells);
    o.mGapOutside = has_flag(p, "gap-outside");
    o.mSizeArray = opt_value(p, "size-array", "");
    o.mSurfaceRegion = opt_value(p, "surface-region", "");
    o.mGradingLayers = integer("grading-layers", o.mGradingLayers);
    o.mSkinGrading =
        mio::octree_mesh_skin_grading_from_name(opt_value(p, "skin-grading", "graded"));
    o.mSurfaceSize = num("surface-size", o.mSurfaceSize);
    o.mWindingThreshold = num("winding-threshold", o.mWindingThreshold);
    o.mWindingBeta = num("winding-beta", o.mWindingBeta);
    o.mConformity = mio::octree_mesh_conformity_from_name(opt_value(p, "conformity", "stuffing"));
    o.mAlphaLong = num("alpha-long", o.mAlphaLong);
    o.mAlphaShort = num("alpha-short", o.mAlphaShort);
    o.mPreserveFeatures = !has_flag(p, "no-preserve-features");
    o.mFitIterations = integer("fit-iterations", o.mFitIterations);
    o.mDihedralFloorGuard = !has_flag(p, "no-dihedral-floor-guard");
    o.mFill = mio::octree_mesh_fill_from_name(opt_value(p, "fill", "inside"));
    o.mKeepOutside = has_flag(p, "keep-outside");
    o.mAttachDistance = !has_flag(p, "no-distance");
    o.mAttachQuality = has_flag(p, "attach-quality");
    o.mPillow = !has_flag(p, "no-pillow");
    o.mHexGrading = mio::octree_mesh_hex_grading_from_name(opt_value(p, "hex-grading", "uniform"));
    o.mUntangleIterations = integer("untangle-iterations", o.mUntangleIterations);
    o.mMaxCells = integer("max-cells", o.mMaxCells);
    o.mMaxTets = integer("max-tets", o.mMaxTets);
    o.mVolumeFix = !has_flag(p, "no-volume-fix");
    o.mZeroVolumeFactor = num("zero-volume-factor", o.mZeroVolumeFactor);
    o.mCapFlatness = num("cap-flatness", o.mCapFlatness);
    o.mCrossingMargin = num("crossing-margin", o.mCrossingMargin);
    o.mCrossingGap = num("crossing-gap", o.mCrossingGap);
    o.mPostAdapt = has_flag(p, "post-adapt");
    o.mAdapt.mHmin = num("adapt-hmin", o.mAdapt.mHmin);
    o.mAdapt.mHmax = num("adapt-hmax", o.mAdapt.mHmax);
    o.mAdapt.mHgrad = num("adapt-hgrad", o.mAdapt.mHgrad);
    o.mAdapt.mHausd = num("adapt-hausd", o.mAdapt.mHausd);
    o.mAdapt.mMaxIterations =
        static_cast<int>(integer("adapt-max-iterations", o.mAdapt.mMaxIterations));
    o.mAdapt.mPreserveBoundary = has_flag(p, "adapt-preserve-boundary");
    o.mAdapt.mBoundarySizing =
        mio::adapt_volume_boundary_sizing_from_name(opt_value(p, "adapt-boundary-sizing", "input"));

    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    mio::OctreeMeshResult r = mio::octree_mesh(mesh, o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));

    if (has_flag(p, "json")) {
        // Timings differ from run to run; the JSON holds what is reproducible.
        mio::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", mio::octree_mesh_output_name(r.mOutput));
        json.Key("origin");
        json.BeginArray();
        for (double v : r.mOrigin)
            json.Number(v);
        json.EndArray();
        json.Key("root_cells");
        json.BeginArray();
        for (std::int64_t v : r.mRootCells)
            json.Int(v);
        json.EndArray();
        json.Field("max_level", r.mMaxLevel);
        json.Field("finest_level", r.mFinestLevel);
        json.Field("surface_level", r.mSurfaceLevel);
        json.Field("num_leaves", r.mNumLeaves);
        json.Field("num_points", r.mNumPoints);
        json.Field("num_cells", r.mNumCells);
        json.Field("num_hexahedra", r.mNumHexahedra);
        json.Field("num_tetrahedra", r.mNumTetrahedra);
        json.Field("num_inside", r.mNumInside);
        json.Field("num_boundary_cells", r.mNumBoundaryCells);
        json.Field("num_surrogate_faces", r.mNumSurrogateFaces);
        json.Field("num_hanging", r.mNumHanging);
        json.Field("num_cut_points", r.mNumCutPoints);
        json.Field("num_warped", r.mNumWarped);
        json.Field("num_warp_refused", r.mNumWarpRefused);
        json.Field("num_inverted", r.mNumInverted);
        json.Field("num_boundary_edges_open", r.mNumBoundaryEdgesOpen);
        json.Field("num_non_manifold_boundary_edges", r.mNumNonManifoldBoundaryEdges);
        json.Field("num_corners", r.mNumCorners);
        json.Field("num_corners_snapped", r.mNumCornersSnapped);
        json.Field("num_feature_chains", r.mNumFeatureChains);
        json.Field("num_feature_chains_missed", r.mNumFeatureChainsMissed);
        json.Field("num_feature_moves", r.mNumFeatureMoves);
        json.Field("num_optimized_moves", r.mNumOptimizedMoves);
        json.Field("num_flips", r.mNumFlips);
        json.Field("num_winding_rechecks", r.mNumWindingRechecks);
        json.Field("num_winding_skipped", r.mNumWindingSkipped);
        json.Field("num_gaps_filled", r.mNumGapsFilled);
        json.Field("num_gaps_skipped", r.mNumGapsSkipped);
        json.Field("num_collapsed", r.mNumCollapsed);
        json.Field("num_reordered", r.mNumReordered);
        json.Field("num_overlaps", r.mNumOverlaps);
        json.Field("num_caps_removed", r.mNumCapsRemoved);
        json.Field("num_split", r.mNumSplit);
        json.Field("num_slivers", r.mNumSlivers);
        json.Field("num_untangled", r.mNumUntangled);
        json.Field("root_size", r.mRootSize);
        json.Field("min_size", r.mMinSize);
        json.Field("max_size", r.mMaxSize);
        json.Field("min_dihedral", r.mMinDihedral);
        json.Field("max_dihedral", r.mMaxDihedral);
        json.Field("min_scaled_jacobian", r.mMinScaledJacobian);
        json.Field("hausdorff_to_skin", r.mHausdorffToSkin);
        json.Key("leaves_per_level");
        json.BeginArray();
        for (std::int64_t v : r.mLeavesPerLevel)
            json.Int(v);
        json.EndArray();
        json.Field("guarantee_applies", r.mGuaranteeApplies);
        json.Key("quality");
        json.BeginObject();
        json.Field("num_cells", r.mQuality.mNumCells);
        json.Field("num_inverted", r.mQuality.mNumInverted);
        json.Field("num_degenerate", r.mQuality.mNumDegenerate);
        json.Key("metrics");
        json.BeginObject();
        for (const auto& [name, s] : r.mQuality.mMetrics) {
            json.Key(name);
            json.BeginObject();
            json.Field("min", s.mMin);
            json.Field("max", s.mMax);
            json.Field("mean", s.mMean);
            json.Field("count", s.mCount);
            json.Key("histogram");
            json.BeginArray();
            for (std::int64_t h : s.mHistogram)
                json.Int(h);
            json.EndArray();
            json.EndObject();
        }
        json.EndObject();
        json.EndObject();
        cli_names_json(json, "warnings", r.mWarnings);
        if (r.mAdapted) {
            json.Key("adapt");
            json.BeginObject();
            cli_adapt_volume_json(json, r.mAdapt);
            json.EndObject();
        }
        json.EndObject();
    } else if (!has_flag(p, "quiet")) {
        std::cout << "octree mesh (" << mio::octree_mesh_output_name(r.mOutput) << ")\n";
        std::cout << "  root size:      " << r.mRootSize << "\n";
        std::cout << "  levels:         " << r.mFinestLevel << " of " << r.mMaxLevel << "\n";
        std::cout << "  leaves:         " << r.mNumLeaves << "\n";
        std::cout << "  cells:          " << r.mNumCells << "\n";
        if (r.mOutput == mio::OctreeMeshOutput::Castellated) {
            std::cout << "  inside:         " << r.mNumInside << "\n";
            std::cout << "  surrogate faces:" << r.mNumSurrogateFaces << "\n";
            std::cout << "  hanging nodes:  " << r.mNumHanging << "\n";
        } else {
            std::cout << "  dihedral:       " << r.mMinDihedral << " .. " << r.mMaxDihedral
                      << " deg\n";
        }
        std::cout << "  min scaled Jacobian: " << r.mMinScaledJacobian << "\n";
        cli_print_warnings(std::cout, "  warning: ", r.mWarnings);
    }
    return 0;
}

int cmd_sdf(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"structure", {}, true},
                                          {"resolution", {}, true},
                                          {"cell-size", {}, true},
                                          {"bounds", {}, true},
                                          {"padding", {}, true},
                                          {"padding-relative", {}, true},
                                          {"root-resolution", {}, true},
                                          {"max-depth", {}, true},
                                          {"band-cells", {}, true},
                                          {"sign", {}, true},
                                          {"location", {}, true},
                                          {"band", {}, true},
                                          {"watertight-check", {}, true},
                                          {"max-cells", {}, true},
                                          {"quiet", {"-q"}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("sdf requires exactly INFILE and OUTFILE");

    meshioplusplus::SdfOptions options;
    const std::string structure = opt_value(p, "structure", "voxel");
    options.mStructure = meshioplusplus::sdf_structure_from_name(structure);
    // resolution/cell_size size a voxel grid; the octree's finest cell is
    // root/2^depth and is therefore already determined. The core refuses the
    // combination by name, so this verb just forwards whatever was given.
    if (p.values.count("resolution")) {
        auto v = parse_doubles(opt_value(p, "resolution"));
        if (v.size() != 3)
            throw std::runtime_error("sdf: --resolution expects 'nx,ny,nz'");
        options.mResolution = std::array<std::int64_t, 3>{{static_cast<std::int64_t>(v[0]),
                                                           static_cast<std::int64_t>(v[1]),
                                                           static_cast<std::int64_t>(v[2])}};
    }
    cli_opt_double(p, "cell-size", options.mCellSize);
    // Negatives need the --bounds= form (the parser rule shared with --bbox).
    cli_grid_bounds(p, "sdf", options);
    cli_opt_int64(p, "root-resolution", options.mRootResolution);
    cli_opt_int64(p, "max-depth", options.mMaxDepth);
    cli_opt_double(p, "band-cells", options.mBandCells);
    cli_opt_int64(p, "max-cells", options.mMaxCells);
    options.mDistance.mSign =
        meshioplusplus::sdf_sign_from_name(opt_value(p, "sign", "pseudonormal"));
    options.mDistance.mLocation =
        meshioplusplus::sdf_location_from_name(opt_value(p, "location", "corner"));
    cli_opt_double(p, "band", options.mDistance.mBand);
    options.mDistance.mWatertightCheck =
        meshioplusplus::sdf_watertight_check_from_name(opt_value(p, "watertight-check", "warn"));

    Mesh surface = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::SdfResult r = meshioplusplus::compute_sdf(surface, options);

    if (!has_flag(p, "quiet")) {
        std::size_t cells = 0;
        for (const auto cb : r.mMesh.CellRange())
            cells += cb.NumCells();
        std::cout << "signed distance field (" << structure << ")\n";
        std::cout << "  root grid:      " << r.mDims[0] << " x " << r.mDims[1] << " x "
                  << r.mDims[2] << "\n";
        std::cout << "  finest cell:    " << r.mSpacing[0] << ", " << r.mSpacing[1] << ", "
                  << r.mSpacing[2] << "\n";
        if (r.mMaxDepth != 0)
            std::cout << "  octree depth:   " << r.mMaxDepth << "\n";
        std::cout << "  cells:          " << cells << "\n";
        if (options.mDistance.mBand > 0.0)
            std::cout << "  banded:         " << r.mNumBanded << "\n";
        if (!r.mQuality.mWatertight)
            std::cout << "  surface:        NOT watertight (" << r.mQuality.mBoundaryEdges
                      << " boundary, " << r.mQuality.mNonManifoldEdges << " non-manifold, "
                      << r.mQuality.mInconsistentPairs << " inconsistent, "
                      << r.mQuality.mDegenerateTriangles << " degenerate)\n";
    }
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_isosurface(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"array", {}, true},
                                          {"values", {}, true},
                                          {"component", {}, true},
                                          {"record-parent-ids", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("isosurface requires exactly INFILE and OUTFILE");
    const std::string array = opt_value(p, "array");
    if (array.empty())
        throw std::runtime_error("isosurface: --array NAME is required");
    const std::string values = opt_value(p, "values");
    if (values.empty())
        throw std::runtime_error("isosurface: --values 'v1,v2,...' is required");

    // Negatives need the --values= form (the parser rule shared with --bbox /
    // --origin / --mu).
    auto vals = parse_doubles(values);
    if (vals.empty())
        throw std::runtime_error("isosurface: --values expects at least one isovalue");

    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::IsosurfaceOptions options;
    options.mArrayName = array;
    options.mIsovalues = std::move(vals);
    const std::string comp = opt_value(p, "component");
    if (!comp.empty()) {
        const int c = std::stoi(comp);
        if (c >= 0)
            options.mComponent = c;
    }
    options.mRecordParentIds = has_flag(p, "record-parent-ids");
    Mesh out = meshioplusplus::isosurface(mesh, options);

    write_mesh_cli(p.positionals[1], out, opt_value(p, "output-format"));
    return 0;
}

std::string replace_key(const std::string& rPattern, const std::string& rKey) {
    const std::string token = "{key}";
    std::string out = rPattern;
    std::size_t pos = out.find(token);
    while (pos != std::string::npos) {
        out.replace(pos, token.size(), rKey);
        pos = out.find(token, pos + rKey.size());
    }
    return out;
}

int cmd_split(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(
        rArgs, cli_specs({io_flag_specs(),
                          {{"by", {}, true}, {"tag", {}, true}, {"quiet", {"-q"}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("split requires exactly INFILE and OUTPATTERN (with {key})");
    if (p.positionals[1].find("{key}") == std::string::npos)
        throw std::runtime_error("split: output pattern must contain '{key}' (e.g. out_{key}.vtu)");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    std::string by = opt_value(p, "by", "type");
    auto crit = meshioplusplus::split_by_from_name(by);
    auto result = meshioplusplus::split(mesh, crit, opt_value(p, "tag"));

    std::string out_fmt = opt_value(p, "output-format");
    if (!has_flag(p, "quiet"))
        std::cout << "split into " << result.mPieces.size() << " piece(s) by " << by << "\n";
    for (auto& piece : result.mPieces) {
        std::string path = replace_key(p.positionals[1], piece.mKey);
        std::int64_t ncells = 0;
        for (const auto cb : piece.mMesh.CellRange())
            ncells += static_cast<std::int64_t>(cb.NumCells());
        if (!has_flag(p, "quiet"))
            std::cout << "  " << piece.mKey << ": " << piece.mMesh.NumPoints() << " points, "
                      << ncells << " cells -> " << path << "\n";
        write_mesh_cli(path, piece.mMesh, out_fmt);
    }
    return 0;
}

int cmd_convert_cells(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"mode", {}, true},
                                          {"record-parent-ids", {}, false},
                                          {"order", {}, true},
                                          {"full", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("convert-cells requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::ConvertCellsOptions options;
    options.mMode = meshioplusplus::convert_cells_mode_from_name(opt_value(p, "mode", "linearize"));
    options.mRecordParentIds = has_flag(p, "record-parent-ids");
    if (options.mMode == meshioplusplus::ConvertCellsMode::Reduce)
        options.mOrder = 1;
    cli_opt_int(p, "order", options.mOrder);
    options.mFull = has_flag(p, "full");

    auto result = meshioplusplus::convert_cells(mesh, options);
    write_mesh_cli(p.positionals[1], result.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_tessellate(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"levels", {}, true},
                                          {"no-curved", {}, false},
                                          {"no-fields", {}, false},
                                          {"record-stencil", {}, false}},
                                         report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("tessellate requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::TessellateOptions options;
    cli_opt_int64(p, "levels", options.mLevels);
    options.mCurved = !has_flag(p, "no-curved");
    options.mFields = !has_flag(p, "no-fields");
    options.mRecordStencil = has_flag(p, "record-stencil");

    meshioplusplus::TessellateResult r = meshioplusplus::tessellate(mesh, options);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        // The same keys as the Python CLI's report (`Tessellation.schema`
        // without its `version`).
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("levels", options.mLevels);
        json.Field("curved", options.mCurved);
        json.Field("num_source_points", r.mNumSourcePoints);
        json.Field("num_source_cells", r.mNumSourceCells);
        json.Field("num_curved_source_cells", r.mNumCurvedSourceCells);
        json.Field("num_pass_through_source_cells", r.mNumPassThroughSourceCells);
        json.Field("num_points", r.mNumPoints);
        json.Field("num_cells", r.mNumCells);
        json.Field("stencil_width", meshioplusplus::kTessellateStencilWidth);
        json.Key("watertight");
        json.BeginObject();
        json.Field("num_boundary_facets", r.mNumBoundaryFacets);
        json.Field("num_interior_facets", r.mNumInteriorFacets);
        json.Field("num_facets_with_bad_count", r.mNumFacetsWithBadCount);
        json.EndObject();
        json.EndObject();
    } else if (!has_flag(p, "quiet")) {
        std::cout << "tessellated " << r.mNumSourcePoints << " points to " << r.mNumPoints << "\n";
        std::cout << "  curved source cells:  " << r.mNumCurvedSourceCells << "\n";
        std::cout << "  pass-through cells:   " << r.mNumPassThroughSourceCells << "\n";
        std::cout << "  output cells:         " << r.mNumCells << "\n";
        std::cout << "  watertight: ";
        if (r.mNumFacetsWithBadCount == 0)
            std::cout << "yes\n";
        else
            std::cout << "NO (" << r.mNumFacetsWithBadCount << " bad facet(s))\n";
    }
    return 0;
}

int cmd_subdivide(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(), {{"record-parent-ids", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("subdivide requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::SubdivideOptions options;
    options.mRecordParentIds = has_flag(p, "record-parent-ids");

    auto result = meshioplusplus::subdivide(mesh, options);
    write_mesh_cli(p.positionals[1], result.mMesh, opt_value(p, "output-format"));
    return 0;
}

std::int64_t total_cells(const Mesh& rMesh) {
    std::int64_t n = 0;
    for (const auto cb : rMesh.CellRange())
        n += static_cast<std::int64_t>(cb.NumCells());
    return n;
}

int cmd_agglomerate(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"target-group-size", {}, true},
                                          {"merge-coplanar-faces", {}, false},
                                          {"coplanar-angle", {}, true},
                                          {"min-sphericity", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("agglomerate requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::AgglomerateOptions options;
    options.mTargetGroupSize =
        static_cast<std::size_t>(std::stoull(opt_value(p, "target-group-size", "8")));
    options.mMergeCoplanarFaces = has_flag(p, "merge-coplanar-faces");
    cli_opt_double(p, "coplanar-angle", options.mCoplanarAngleDeg);
    cli_opt_double(p, "min-sphericity", options.mMinSphericity);

    auto result = meshioplusplus::agglomerate(mesh, options);
    write_mesh_cli(p.positionals[1], result.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("cells_in", total_cells(mesh));
        json.Field("cells_out", total_cells(result.mMesh));
        json.Field("num_faces_merged", result.mNumFacesMerged);
        json.Field("num_rejected", result.mNumRejected);
        json.EndObject();
    }
    return 0;
}

int cmd_tet_to_poly(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"feature-angle", {}, true},
                                          {"point-data-to-cell-data", {}, false},
                                          {"record-vertex-ids", {}, false},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("tet-to-poly requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::TetToPolyOptions options;
    cli_opt_double(p, "feature-angle", options.mFeatureAngleDeg);
    options.mPointDataToCellData = has_flag(p, "point-data-to-cell-data");
    options.mRecordVertexIds = has_flag(p, "record-vertex-ids");

    auto result = meshioplusplus::tet_to_poly(mesh, options);
    write_mesh_cli(p.positionals[1], result.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("cells_in", total_cells(mesh));
        json.Field("cells_out", total_cells(result.mMesh));
        json.Field("num_new_points", result.mNumNewPoints);
        json.Field("num_boundary_faces", result.mNumBoundaryFaces);
        json.Field("num_split_vertices", result.mNumSplitVertices);
        json.EndObject();
    }
    return 0;
}

int cmd_poly_to_tet(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"record-parent-ids", {}, false}, {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("poly-to-tet requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::PolyToTetOptions options;
    options.mRecordParentIds = has_flag(p, "record-parent-ids");

    auto result = meshioplusplus::poly_to_tet(mesh, options);
    write_mesh_cli(p.positionals[1], result.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("cells_in", total_cells(mesh));
        json.Field("cells_out", total_cells(result.mMesh));
        json.Field("num_exact_tets", result.mNumExactTets);
        json.Field("num_fanned_cells", result.mNumFannedCells);
        json.EndObject();
    }
    return 0;
}

int cmd_resample(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, {
                                  {"input", {}, true},
                                  {"input-format", {"-i"}, true},
                                  {"time-from", {}, true},
                                  {"times", {}, true},
                                  {"times-from", {}, true},
                                  {"method", {}, true},
                                  {"clamp", {}, false},
                                  {"blend-points", {}, false},
                                  {"json", {}, false},
                              });
    if (p.positionals.size() != 2)
        throw std::runtime_error("resample requires exactly INFILE and OUTFILE");
    if (has_opt(p, "times") == has_opt(p, "times-from"))
        throw std::runtime_error("resample needs exactly one of --times and --times-from");
    meshioplusplus::SequencePipeline pipeline;
    meshioplusplus::SequenceInput& in = pipeline.mInput;
    const std::string& infile = p.positionals[0];
    const std::vector<std::string>& extra_inputs = opt_values(p, "input");
    if (!extra_inputs.empty()) {
        in.mPaths.push_back(infile);
        for (const std::string& extra : extra_inputs)
            in.mPaths.push_back(extra);
    } else if (infile.find('*') != std::string::npos || infile.find('?') != std::string::npos) {
        in.mPattern = infile;
    } else {
        in.mPaths.push_back(infile);
    }
    in.mFormat = opt_value(p, "input-format");
    in.mTimeFrom = meshioplusplus::sequence_time_from_name(opt_value(p, "time-from"));
    pipeline.mOutput.mPath = p.positionals[1];

    // The targets: START:STOP:STEP or a comma list, or another sequence's times.
    meshioplusplus::SequenceResample rs;
    if (has_opt(p, "times")) {
        const std::string spec = opt_value(p, "times");
        if (std::count(spec.begin(), spec.end(), ':') == 2) {
            const std::size_t a = spec.find(':');
            const std::size_t b = spec.find(':', a + 1);
            rs.mTimes = meshioplusplus::resample_times_range(
                meshioplusplus::detail::stod_c(spec.substr(0, a)),
                meshioplusplus::detail::stod_c(spec.substr(a + 1, b - a - 1)),
                meshioplusplus::detail::stod_c(spec.substr(b + 1)));
        } else {
            for (const std::string& t : data_split_names(spec))
                rs.mTimes.push_back(meshioplusplus::detail::stod_c(t));
        }
    } else {
        meshioplusplus::SequenceInput other;
        other.mPattern = opt_value(p, "times-from");
        other.mTimeFrom = in.mTimeFrom;  // as the pipeline's TimesFrom resolves it
        rs.mTimes = meshioplusplus::sequence_times(other);
    }
    const std::string method = opt_value(p, "method", "linear");
    rs.mMethod = meshioplusplus::resample_method_from_name(method);
    if (has_flag(p, "clamp"))
        rs.mExtrapolate = meshioplusplus::ResampleExtrapolate::Clamp;
    rs.mBlendPoints = has_flag(p, "blend-points");
    const std::vector<double> targets = rs.mTimes;
    pipeline.mResample = rs;
    meshioplusplus::run_sequence_pipeline(pipeline);

    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("method", method);
        json.Field("num_steps", targets.size());
        json.Key("times");
        json.BeginArray();
        for (double t : targets)
            json.Number(t);
        json.EndArray();
        json.EndObject();
    } else {
        std::cout << "resample (" << method << "): " << targets.size() << " step(s) -> "
                  << pipeline.mOutput.mPath << "\n";
    }
    return 0;
}

// The comma-separated Int64 list `--cells` takes; parse_doubles' twin.
std::vector<std::int64_t> refine_parse_int64s(const std::string& rText) {
    std::vector<std::int64_t> out;
    std::size_t start = 0;
    while (start <= rText.size()) {
        const std::size_t comma = rText.find(',', start);
        const std::string tok =
            rText.substr(start, comma == std::string::npos ? std::string::npos : comma - start);
        if (!tok.empty())
            out.push_back(static_cast<std::int64_t>(std::stoll(tok)));
        if (comma == std::string::npos)
            break;
        start = comma + 1;
    }
    return out;
}

std::string refine_trim(const std::string& rText) {
    const std::size_t first = rText.find_first_not_of(" \t");
    if (first == std::string::npos)
        return "";
    return rText.substr(first, rText.find_last_not_of(" \t") - first + 1);
}

int cmd_refine(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"levels", {}, true},
                                          {"record-parent-ids", {}, false},
                                          {"cells", {}, true},
                                          {"region", {}, true},
                                          {"where", {}, true},
                                          {"closure", {}, true},
                                          {"record-levels", {}, false},
                                          {"record-hierarchy", {}, false},
                                          {"undo-green-first", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("refine requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::RefineOptions options;
    options.mLevels = std::stoi(opt_value(p, "levels", "1"));
    options.mRecordParentIds = has_flag(p, "record-parent-ids");
    options.mRecordLevels = has_flag(p, "record-levels");
    options.mRecordHierarchy = has_flag(p, "record-hierarchy");
    options.mUndoGreenFirst = has_flag(p, "undo-green-first");
    options.mClosure = meshioplusplus::refine_closure_from_name(opt_value(p, "closure"));
    if (has_opt(p, "cells"))
        options.mCells = refine_parse_int64s(opt_value(p, "cells"));
    options.mRegion = opt_value(p, "region");
    if (has_opt(p, "where")) {
        // The operator is the maximal run of <>=! characters, located from the
        // first of them: array names routinely contain ':' and '.' but never a
        // comparison character. Deliberately not a second data_calc grammar.
        const std::string where = opt_value(p, "where");
        const std::size_t start = where.find_first_of("<>=!");
        std::size_t end = start;
        while (end != std::string::npos && end < where.size() &&
               std::string("<>=!").find(where[end]) != std::string::npos)
            ++end;
        if (start == std::string::npos || start == 0 || end >= where.size())
            throw std::runtime_error("refine: cannot parse --where '" + where +
                                     "' (expected 'NAME OP VALUE', e.g. "
                                     "'quality:scaled_jacobian < 0.3')");
        options.mPredicateArray = refine_trim(where.substr(0, start));
        options.mPredicateOp =
            meshioplusplus::refine_compare_from_name(where.substr(start, end - start));
        options.mPredicateValue = meshioplusplus::detail::stod_c(refine_trim(where.substr(end)));
    }

    auto result = meshioplusplus::refine(mesh, options);
    write_mesh_cli(p.positionals[1], result.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_boundary_layer(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"first-height", {}, true},
                                          {"num-layers", {}, true},
                                          {"growth", {}, true},
                                          {"reverse", {}, false},
                                          {"collision-fraction", {}, true},
                                          {"smooth", {}, true},
                                          {"max-shrink", {}, true},
                                          {"collapse", {}, true},
                                          {"normal-smooth", {}, true},
                                          {"no-front-check", {}, false}},
                                         report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("boundary-layer requires exactly INFILE and OUTFILE");
    if (!has_opt(p, "first-height"))
        throw std::runtime_error("boundary-layer requires --first-height H");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::BoundaryLayerOptions o;
    o.mFirstHeight = meshioplusplus::detail::stod_c(opt_value(p, "first-height"));
    cli_opt_int(p, "num-layers", o.mNumLayers);
    cli_opt_double(p, "growth", o.mGrowth);
    o.mReverse = has_flag(p, "reverse");
    cli_opt_double(p, "collision-fraction", o.mCollisionFraction);
    cli_opt_int(p, "smooth", o.mSmoothIterations);
    cli_opt_int(p, "max-shrink", o.mMaxShrink);
    if (has_opt(p, "collapse")) {
        const std::string c = opt_value(p, "collapse");
        if (c == "points")
            o.mCollapse = meshioplusplus::BoundaryLayerCollapse::Points;
        else if (c == "layers")
            o.mCollapse = meshioplusplus::BoundaryLayerCollapse::Layers;
        else
            throw std::runtime_error("boundary-layer: --collapse must be points or layers, not '" +
                                     c + "'");
    }
    cli_opt_int(p, "normal-smooth", o.mNormalSmoothIterations);
    o.mFrontCheck = !has_flag(p, "no-front-check");
    auto r = meshioplusplus::boundary_layer(mesh, o);
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_cells", r.mNumCells);
        json.Field("num_wedges", r.mNumWedges);
        json.Field("num_hexahedra", r.mNumHexahedra);
        json.Field("num_pyramids", r.mNumPyramids);
        json.Field("num_tetrahedra", r.mNumTetrahedra);
        json.Field("num_shrunk", r.mNumShrunk);
        json.Field("num_collapsed", r.mNumCollapsed);
        json.Field("num_not_visible", r.mNumNotVisible);
        json.Field("num_fewer_layers", r.mNumFewerLayers);
        json.Field("num_front_crossings", r.mNumFrontCrossings);
        json.Field("min_scaled_jacobian", r.mMinScaledJacobian);
        json.Field("min_thickness", r.mMinThickness);
        json.Field("max_thickness", r.mMaxThickness);
        json.Field("cap_closed", r.mCapClosed);
        cli_names_json(json, "warnings", r.mWarnings);
        json.EndObject();
        std::cout << "\n";
    } else if (!has_flag(p, "quiet")) {
        char sj[32], t0[32], t1[32];
        meshioplusplus::detail::snprintf_c(sj, sizeof(sj), "%.3f", r.mMinScaledJacobian);
        meshioplusplus::detail::snprintf_c(t0, sizeof(t0), "%.6g", r.mMinThickness);
        meshioplusplus::detail::snprintf_c(t1, sizeof(t1), "%.6g", r.mMaxThickness);
        std::cout << r.mNumCells << " cells (" << r.mNumWedges << " wedges, " << r.mNumHexahedra
                  << " hexahedra, " << r.mNumPyramids << " pyramids, " << r.mNumTetrahedra
                  << " tetrahedra), least scaled Jacobian " << sj << "; thickness " << t0 << " to "
                  << t1 << ", " << r.mNumShrunk << " points thinner, " << r.mNumCollapsed
                  << " collapsed, " << r.mNumFewerLayers << " with fewer layers; "
                  << r.mNumFrontCrossings << " front crossings; cap "
                  << (r.mCapClosed ? "closed" : "open") << "\n";
    }
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

// The --name=x,y,z vector of a sweep or mirror verb, or its default.
std::array<double, 3> cli_vec3(const cli_parsed& rP, const char* pName, const char* pVerb,
                               const std::array<double, 3>& rDefault) {
    if (!has_opt(rP, pName))
        return rDefault;
    const auto v = parse_doubles(opt_value(rP, pName));
    if (v.size() != 3)
        throw std::runtime_error(std::string(pVerb) + ": --" + pName + " expects 'x,y,z'");
    return {v[0], v[1], v[2]};
}

void cli_sweep_report(const meshioplusplus::SweepResult& rR, const cli_parsed& rP, bool Revolve) {
    if (has_flag(rP, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_cells", rR.mNumCells);
        json.Field("num_hexahedra", rR.mNumHexahedra);
        json.Field("num_wedges", rR.mNumWedges);
        json.Field("num_pyramids", rR.mNumPyramids);
        json.Field("num_tetrahedra", rR.mNumTetrahedra);
        json.Field("num_quads", rR.mNumQuads);
        json.Field("num_triangles", rR.mNumTriangles);
        json.Field("num_flipped", rR.mNumFlipped);
        if (Revolve)
            json.Field("num_on_axis", rR.mNumOnAxis);
        json.Field("min_scaled_jacobian", rR.mMinScaledJacobian);
        if (Revolve)
            json.Field("full", rR.mFull);
        cli_names_json(json, "warnings", rR.mWarnings);
        json.EndObject();
        std::cout << "\n";
    } else if (!has_flag(rP, "quiet")) {
        char sj[32];
        meshioplusplus::detail::snprintf_c(sj, sizeof(sj), "%.3f", rR.mMinScaledJacobian);
        std::cout << rR.mNumCells << " cells (" << rR.mNumHexahedra << " hexahedra, "
                  << rR.mNumWedges << " wedges, " << rR.mNumPyramids << " pyramids, "
                  << rR.mNumTetrahedra << " tetrahedra, " << rR.mNumQuads << " quads, "
                  << rR.mNumTriangles << " triangles), " << rR.mNumFlipped
                  << " profile cells turned";
        if (Revolve)
            std::cout << ", " << rR.mNumOnAxis << " points on the axis"
                      << (rR.mFull ? ", a full turn" : "");
        std::cout << "; least scaled Jacobian " << sj << "\n";
        cli_print_warnings(std::cerr, "warning: ", rR.mWarnings);
    }
}

int cmd_extrude(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"direction", {}, true},
                                          {"num-layers", {}, true},
                                          {"ratio", {}, true},
                                          {"offsets", {}, true},
                                          {"record-layers", {}, false},
                                          {"max-cells", {}, true}},
                                         report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("extrude requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::ExtrudeOptions o;
    o.mDirection = cli_vec3(p, "direction", "extrude", o.mDirection);
    cli_opt_int(p, "num-layers", o.mNumLayers);
    cli_opt_double(p, "ratio", o.mRatio);
    if (has_opt(p, "offsets"))
        o.mOffsets = parse_doubles(opt_value(p, "offsets"));
    o.mRecordLayers = has_flag(p, "record-layers");
    cli_opt_int64(p, "max-cells", o.mMaxCells);
    auto r = meshioplusplus::extrude(mesh, o);
    cli_sweep_report(r, p, false);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_revolve(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"axis", {}, true},
                                          {"axis-point", {}, true},
                                          {"angle", {}, true},
                                          {"num-layers", {}, true},
                                          {"tolerance", {}, true},
                                          {"record-layers", {}, false},
                                          {"max-cells", {}, true}},
                                         report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("revolve requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::RevolveOptions o;
    o.mAxis = cli_vec3(p, "axis", "revolve", o.mAxis);
    o.mAxisPoint = cli_vec3(p, "axis-point", "revolve", o.mAxisPoint);
    cli_opt_double(p, "angle", o.mAngle);
    cli_opt_int(p, "num-layers", o.mNumLayers);
    cli_opt_double(p, "tolerance", o.mTolerance);
    o.mRecordLayers = has_flag(p, "record-layers");
    cli_opt_int64(p, "max-cells", o.mMaxCells);
    auto r = meshioplusplus::revolve(mesh, o);
    cli_sweep_report(r, p, true);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_mirror(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"origin", {}, true},
                                          {"normal", {}, true},
                                          {"keep-original", {}, false},
                                          {"no-weld", {}, false},
                                          {"tolerance", {}, true},
                                          {"reflect-data", {}, false},
                                          {"plane", {}, true}},
                                         report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("mirror requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::MirrorOptions o;
    o.mOrigin = cli_vec3(p, "origin", "mirror", o.mOrigin);
    o.mNormal = cli_vec3(p, "normal", "mirror", o.mNormal);
    std::optional<meshioplusplus::SymmetryPlaneResult> plane;
    if (has_opt(p, "plane")) {
        if (opt_value(p, "plane") != "auto")
            throw std::runtime_error("mirror: --plane takes 'auto'");
        plane = meshioplusplus::find_symmetry_plane(mesh);
        o.mOrigin = plane->mOrigin;
        o.mNormal = plane->mNormal;
    }
    o.mKeepOriginal = has_flag(p, "keep-original");
    o.mWeld = !has_flag(p, "no-weld");
    cli_opt_double(p, "tolerance", o.mTolerance);
    o.mReflectVectorData = has_flag(p, "reflect-data");
    auto r = meshioplusplus::mirror(mesh, o);
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_flipped_cells", r.mNumFlippedCells);
        json.Field("num_points_on_plane", r.mNumPointsOnPlane);
        json.Field("num_dropped_cells", r.mNumDroppedCells);
        json.Field("num_dropped_sides", r.mNumDroppedSides);
        cli_names_json(json, "warnings", r.mWarnings);
        if (plane) {
            json.Key("plane");
            cli_symmetry_json(json, *plane);
        }
        json.EndObject();
        std::cout << "\n";
    } else if (!has_flag(p, "quiet")) {
        std::cout << r.mNumFlippedCells << " cells reflected, " << r.mNumPointsOnPlane
                  << " points on the plane, " << r.mNumDroppedCells << " cells and "
                  << r.mNumDroppedSides << " side entries dropped\n";
        cli_print_warnings(std::cerr, "warning: ", r.mWarnings);
    }
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_tetrahedralize(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"backend", {}, true},
                                          {"max-size", {}, true},
                                          {"max-volume", {}, true},
                                          {"grading", {}, true},
                                          {"optimize-steps", {}, true},
                                          {"max-cells", {}, true},
                                          {"face-array", {}, true},
                                          {"post-optimize", {}, false}},
                                         report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("tetrahedralize requires exactly INFILE and OUTFILE");
    meshioplusplus::TetrahedralizeOptions o;
    if (has_opt(p, "backend")) {
        const std::string b = opt_value(p, "backend");
        if (b == "auto")
            o.mBackend = meshioplusplus::TetrahedralizeBackend::Auto;
        else if (b == "netgen")
            o.mBackend = meshioplusplus::TetrahedralizeBackend::Netgen;
        else if (b == "octree")
            o.mBackend = meshioplusplus::TetrahedralizeBackend::Octree;
        else if (!b.empty()) {
            // A named mesher (roadmap 7.7.2): the installed tetgen or gmsh,
            // a plugin's; an unknown name is refused listing the others.
            o.mBackend = meshioplusplus::TetrahedralizeBackend::Named;
            o.mProvider = b;
        } else
            throw std::runtime_error("tetrahedralize: --backend needs a name");
    }
    cli_opt_double(p, "max-size", o.mMaxSize);
    cli_opt_double(p, "max-volume", o.mMaxVolume);
    cli_opt_double(p, "grading", o.mGrading);
    cli_opt_int(p, "optimize-steps", o.mOptimizeSteps);
    cli_opt_int64(p, "max-cells", o.mMaxCells);
    cli_opt_string(p, "face-array", o.mFaceArray);
    o.mPostOptimize = has_flag(p, "post-optimize");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    auto r = meshioplusplus::tetrahedralize(mesh, o);
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_tetrahedra", r.mNumTetrahedra);
        json.Field("num_points", r.mNumPoints);
        json.Field("num_new_points", r.mNumNewPoints);
        json.Field("num_regions", r.mNumRegions);
        json.Field("num_boundary_triangles", r.mNumBoundaryTriangles);
        json.Field("boundary_preserved", r.mBoundaryPreserved);
        json.Field("hausdorff_to_surface", r.mHausdorffToSurface);
        json.Field("min_dihedral_deg", r.mMinDihedralDeg);
        json.Field("max_dihedral_deg", r.mMaxDihedralDeg);
        json.Field("volume", r.mVolume);
        json.Field("backend", r.mBackend);
        cli_names_json(json, "warnings", r.mWarnings);
        json.EndObject();
        std::cout << "\n";
    } else if (!has_flag(p, "quiet")) {
        char d0[32], d1[32], vol[32];
        meshioplusplus::detail::snprintf_c(d0, sizeof(d0), "%.2f", r.mMinDihedralDeg);
        meshioplusplus::detail::snprintf_c(d1, sizeof(d1), "%.2f", r.mMaxDihedralDeg);
        meshioplusplus::detail::snprintf_c(vol, sizeof(vol), "%.6g", r.mVolume);
        std::cout << r.mNumTetrahedra << " tetrahedra in " << r.mNumRegions << " region(s), "
                  << r.mNumNewPoints << " new points (" << r.mNumPoints << " in all); dihedral "
                  << d0 << " to " << d1 << " deg, volume " << vol << "; " << r.mBackend
                  << ", boundary " << (r.mBoundaryPreserved ? "preserved" : "NOT preserved") << " ("
                  << r.mNumBoundaryTriangles << " triangles)\n";
        cli_print_warnings(std::cout, "  warning: ", r.mWarnings);
    }
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_remesh_quads(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"faces", {"-f"}, true},
                                          {"backend", {}, true},
                                          {"sharp", {}, false},
                                          {"no-boundary", {}, false},
                                          {"adaptive", {}, false},
                                          {"dominant", {}, false},
                                          {"seed", {}, true},
                                          {"max-cells", {}, true}},
                                         report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("remesh-quads requires exactly INFILE and OUTFILE");
    meshioplusplus::RemeshQuadsOptions o;
    cli_opt_int64(p, "faces", o.mTargetFaces);
    cli_opt_string(p, "backend", o.mBackend);
    o.mSharp = has_flag(p, "sharp");
    o.mBoundary = !has_flag(p, "no-boundary");
    o.mAdaptive = has_flag(p, "adaptive");
    o.mDominant = has_flag(p, "dominant");
    cli_opt_int(p, "seed", o.mSeed);
    cli_opt_int64(p, "max-cells", o.mMaxCells);
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    auto r = meshioplusplus::remesh_quads(mesh, o);
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_quads", r.mNumQuads);
        json.Field("num_triangles", r.mNumTriangles);
        json.Field("num_points", r.mNumPoints);
        json.Field("min_scaled_jacobian", r.mMinScaledJacobian);
        json.Field("mean_scaled_jacobian", r.mMeanScaledJacobian);
        json.Field("hausdorff_to_surface", r.mHausdorffToSurface);
        json.Field("backend", r.mBackend);
        cli_names_json(json, "warnings", r.mWarnings);
        json.EndObject();
        std::cout << "\n";
    } else if (!has_flag(p, "quiet")) {
        char j0[32], j1[32], h[32];
        meshioplusplus::detail::snprintf_c(j0, sizeof(j0), "%.3f", r.mMinScaledJacobian);
        meshioplusplus::detail::snprintf_c(j1, sizeof(j1), "%.3f", r.mMeanScaledJacobian);
        meshioplusplus::detail::snprintf_c(h, sizeof(h), "%.6g", r.mHausdorffToSurface);
        std::cout << r.mNumQuads << " quads, " << r.mNumTriangles << " triangles, " << r.mNumPoints
                  << " points; scaled Jacobian " << j0 << " (mean " << j1 << "), " << h
                  << " from the surface; " << r.mBackend << "\n";
        cli_print_warnings(std::cout, "  warning: ", r.mWarnings);
    }
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_cut(const std::vector<std::string>& rArgs, bool Quadrature) {
    const char* p_name = Quadrature ? "cut-quadrature" : "cut";
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"level-set", {"-l"}, true},
                                          {"plane", {}, true},
                                          {"selection", {"-s"}, true},
                                          {"cut-only", {}, false},
                                          {"backend", {}, true},
                                          {"degree", {}, true},
                                          {"order", {}, true},
                                          {"triangulate", {}, false},
                                          {"no-parent-ids", {}, false}},
                                         report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error(std::string(p_name) + " requires exactly INFILE and OUTFILE");
    meshioplusplus::CutOptions o;
    o.mLevelSets = opt_values(p, "level-set");
    for (const std::string& r_text : opt_values(p, "plane")) {
        const std::vector<double> v = parse_doubles(r_text);
        if (v.size() != 6)
            throw std::runtime_error(
                std::string(p_name) +
                ": a plane is six comma-separated numbers, origin then normal");
        meshioplusplus::CutPlane pl;
        pl.mOrigin = {v[0], v[1], v[2]};
        pl.mNormal = {v[3], v[4], v[5]};
        o.mPlanes.push_back(pl);
    }
    o.mSelection = opt_value(p, "selection");
    o.mIncludeUncut = !has_flag(p, "cut-only");
    cli_opt_string(p, "backend", o.mBackend);
    cli_opt_int(p, "degree", o.mDegree);
    cli_opt_int(p, "order", o.mOrder);
    o.mTriangulate = has_flag(p, "triangulate");
    o.mRecordParentIds = !has_flag(p, "no-parent-ids");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    if (Quadrature) {
        auto r = meshioplusplus::cut_quadrature(mesh, o);
        if (has_flag(p, "json")) {
            meshioplusplus::cli::JsonOut json(std::cout);
            json.BeginObject();
            json.Field("num_rules", r.mNumRules);
            json.Field("num_points", r.mNumPoints);
            json.Field("sum_weights", r.mSumWeights);
            json.Field("dimension", static_cast<std::int64_t>(r.mDimension));
            json.Field("selection", r.mSelection);
            json.Field("backend", r.mBackend);
            cli_names_json(json, "warnings", r.mWarnings);
            json.EndObject();
            std::cout << "\n";
        } else if (!has_flag(p, "quiet")) {
            char s[32];
            meshioplusplus::detail::snprintf_c(s, sizeof(s), "%.10g", r.mSumWeights);
            std::cout << "'" << r.mSelection << "': " << r.mNumPoints << " points in "
                      << r.mNumRules << " rules, weights sum " << s << " (dimension "
                      << r.mDimension << "); " << r.mBackend << "\n";
            cli_print_warnings(std::cout, "  warning: ", r.mWarnings);
        }
        write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
        return 0;
    }
    auto r = meshioplusplus::cut_level_set(mesh, o);
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_cells", r.mNumCells);
        json.Field("num_cut_cells", r.mNumCutCells);
        json.Field("num_uncut_cells", r.mNumUncutCells);
        json.Field("num_pieces", r.mNumPieces);
        json.Field("dimension", static_cast<std::int64_t>(r.mDimension));
        json.Field("measure", r.mMeasure);
        json.Field("selection", r.mSelection);
        json.Field("backend", r.mBackend);
        cli_names_json(json, "warnings", r.mWarnings);
        json.EndObject();
        std::cout << "\n";
    } else if (!has_flag(p, "quiet")) {
        char m[32];
        meshioplusplus::detail::snprintf_c(m, sizeof(m), "%.10g", r.mMeasure);
        std::cout << "'" << r.mSelection << "': " << r.mNumPieces << " cells (" << r.mNumCutCells
                  << " of " << r.mNumCells << " cut), measure " << m << " (dimension "
                  << r.mDimension << "); " << r.mBackend << "\n";
        cli_print_warnings(std::cout, "  warning: ", r.mWarnings);
    }
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_project_to_cad(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"face-array", {}, true},
                                          {"edge-array", {}, true},
                                          {"max-distance", {}, true},
                                          {"trim-samples", {}, true}},
                                         report_flag_specs()}));
    if (p.positionals.size() != 3)
        throw std::runtime_error("project-to-cad requires exactly INFILE MODEL and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    CliIgaModel model = cli_iga_read(p.positionals[1], "");
    if (!model.mBrep)
        throw std::runtime_error("project-to-cad needs a B-rep (CAD JSON, STEP or IGES), not '" +
                                 model.mFormat + "'");
    meshioplusplus::ProjectToCadOptions o;
    cli_opt_string(p, "face-array", o.mFaceArray);
    cli_opt_string(p, "edge-array", o.mEdgeArray);
    cli_opt_double(p, "max-distance", o.mMaxDistance);
    cli_opt_int(p, "trim-samples", o.mTrimSamples);
    auto r = meshioplusplus::project_to_cad(mesh, *model.mBrep, o);
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_projected", r.mNumProjected);
        json.Field("num_on_edges", r.mNumOnEdges);
        json.Field("num_on_curves", r.mNumOnCurves);
        json.Field("num_corners", r.mNumCorners);
        json.Field("num_ambiguous", r.mNumAmbiguous);
        json.Field("num_too_far", r.mNumTooFar);
        json.Field("num_failed", r.mNumFailed);
        json.Field("num_outside_trim", r.mNumOutsideTrim);
        json.Field("max_move", r.mMaxMove);
        json.Key("outside_trim");
        json.BeginArray();
        for (const std::int64_t i : r.mOutsideTrim)
            json.Int(i);
        json.EndArray();
        cli_names_json(json, "warnings", r.mWarnings);
        json.EndObject();
        std::cout << "\n";
    } else if (!has_flag(p, "quiet")) {
        char move[32];
        meshioplusplus::detail::snprintf_c(move, sizeof(move), "%.6g", r.mMaxMove);
        std::cout << "projected " << r.mNumProjected << " point(s) (" << r.mNumOnEdges
                  << " on edges, " << r.mNumOnCurves << " onto their curves, " << r.mNumCorners
                  << " at corners), largest move " << move << "; " << r.mNumAmbiguous
                  << " ambiguous, " << r.mNumTooFar << " too far, " << r.mNumFailed << " failed, "
                  << r.mNumOutsideTrim << " outside their trims\n";
    }
    write_mesh_cli(p.positionals[2], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_undo_green(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(), {{"quiet", {"-q"}, false}}}));
    // COARSE FINE OUTFILE, or FINE OUTFILE for the single-mesh form (roadmap
    // 9.6.1), which reads the groups from FINE's refine:cell_id/parent_id.
    if (p.positionals.size() != 2 && p.positionals.size() != 3)
        throw std::runtime_error("undo-green requires COARSE FINE OUTFILE or FINE OUTFILE");
    const bool single = p.positionals.size() == 2;
    meshioplusplus::UndoGreenResult result;
    if (single) {
        Mesh fine = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
        result = meshioplusplus::undo_green(fine);
    } else {
        Mesh coarse = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
        Mesh fine = read_mesh_cli(p.positionals[1], opt_value(p, "input-format"));
        result = meshioplusplus::undo_green(coarse, fine);
    }
    if (!has_flag(p, "quiet"))
        std::cout << "undid " << result.mNumGroupsUndone << " green group(s), removing "
                  << result.mNumCellsRemoved << " cell(s)\n";
    write_mesh_cli(p.positionals.back(), result.mMesh, opt_value(p, "output-format"));
    return 0;
}

// `decimate` and `decimate-volume`: the same options and summary, apart from
// the count option and member (`--target-faces` / `--target-cells`), the
// boundary flag (`--no-preserve-boundary`, negated, against
// `--preserve-boundary`), the unit, the removed count's label and member, and
// the operation.
template <class TOptions, class TOp, class TRemoved>
int cli_decimate(const std::vector<std::string>& rArgs, const char* pVerb, const char* pCountOpt,
                 std::int64_t TOptions::*pCount, const char* pBoundaryFlag, bool BoundaryNegated,
                 const char* pUnit, const char* pRemovedLabel, TOp&& rOp, TRemoved&& rRemoved) {
    // decimate alone takes max_deviation, coverage and max_faces (roadmap 7.8.5).
    constexpr bool kBounded = std::is_same_v<TOptions, meshioplusplus::DecimateOptions>;
    std::vector<cli_opt_spec> bounded;
    if constexpr (kBounded)
        bounded = {{"max-deviation", {}, true}, {"coverage", {}, true}, {"max-faces", {}, true}};
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"ratio", {}, true},
                                          {pCountOpt, {}, true},
                                          {"max-error", {}, true},
                                          {"placement", {}, true},
                                          {"feature-angle", {}, true},
                                          {pBoundaryFlag, {}, false},
                                          {"no-preserve-features", {}, false},
                                          {"quiet", {"-q"}, false}},
                                         bounded}));
    if (p.positionals.size() != 2)
        throw std::runtime_error(std::string(pVerb) + " requires exactly INFILE and OUTFILE");
    const int num_set = (has_opt(p, "ratio") ? 1 : 0) + (has_opt(p, pCountOpt) ? 1 : 0) +
                        (has_opt(p, "max-error") ? 1 : 0) + (has_opt(p, "max-deviation") ? 1 : 0);
    if (num_set != 1 && !(num_set == 0 && has_opt(p, "max-faces")))
        throw std::runtime_error(std::string(pVerb) + ": give exactly one of --ratio, --" +
                                 pCountOpt + " or --max-error" +
                                 (kBounded ? " or --max-deviation (or --max-faces alone)" : ""));
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    TOptions options;
    // Negative values are the "unset" sentinels the operation validates.
    options.mTargetRatio = meshioplusplus::detail::stod_c(opt_value(p, "ratio", "-1"));
    options.*pCount = std::stoll(opt_value(p, pCountOpt, "-1"));
    options.mMaxError = meshioplusplus::detail::stod_c(opt_value(p, "max-error", "-1"));
    options.mPlacement =
        meshioplusplus::decimate_placement_from_name(opt_value(p, "placement", "optimal"));
    options.mFeatureAngleDeg = meshioplusplus::detail::stod_c(opt_value(p, "feature-angle", "30"));
    options.mPreserveBoundary = has_flag(p, pBoundaryFlag) != BoundaryNegated;
    options.mPreserveFeatures = !has_flag(p, "no-preserve-features");
    if constexpr (kBounded) {
        cli_opt_double(p, "max-deviation", options.mMaxDeviation);
        cli_opt_double(p, "coverage", options.mCoverage);
        cli_opt_int64(p, "max-faces", options.mMaxFaces);
    }

    auto r = rOp(mesh, options);
    if (!has_flag(p, "quiet")) {
        std::size_t cells_out = 0;
        for (const auto cb : r.mMesh.CellRange())
            cells_out += cb.NumCells();
        std::cout << "decimated to " << cells_out << " " << pUnit << "\n";
        std::cout << pRemovedLabel << rRemoved(r) << "\n";
        std::cout << "  points removed:           " << r.mPointsRemoved << "\n";
        std::cout << "  collapses rejected:       " << r.mCollapsesRejected << "\n";
        std::cout << "  max error applied:        " << r.mMaxErrorApplied << "\n";
        if constexpr (kBounded) {
            if (has_opt(p, "max-deviation") || has_opt(p, "max-faces")) {
                std::cout << "  deviation:                " << r.mDeviation
                          << (r.mDeviationMet ? "" : " (max-faces forbids max-deviation)") << "\n";
                std::cout << "  rounds:                   " << r.mRounds << "\n";
            }
        }
    }
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_decimate(const std::vector<std::string>& rArgs) {
    return cli_decimate(
        rArgs, "decimate", "target-faces", &meshioplusplus::DecimateOptions::mTargetFaces,
        "no-preserve-boundary", /*BoundaryNegated=*/true, "faces", "  faces removed:            ",
        [](const Mesh& rMesh, const meshioplusplus::DecimateOptions& rOptions) {
            return meshioplusplus::decimate(rMesh, rOptions);
        },
        [](const meshioplusplus::DecimateResult& rR) { return rR.mFacesRemoved; });
}
int cmd_decimate_volume(const std::vector<std::string>& rArgs) {
    // Unlike decimate, boundary vertices participate by default here.
    return cli_decimate(
        rArgs, "decimate-volume", "target-cells",
        &meshioplusplus::DecimateVolumeOptions::mTargetCells, "preserve-boundary",
        /*BoundaryNegated=*/false, "tets", "  tets removed:             ",
        [](const Mesh& rMesh, const meshioplusplus::DecimateVolumeOptions& rOptions) {
            return meshioplusplus::decimate_volume(rMesh, rOptions);
        },
        [](const meshioplusplus::DecimateVolumeResult& rR) { return rR.mTetsRemoved; });
}

// The options every MMG subcommand takes (roadmap 3.2).
std::vector<cli_opt_spec> cli_mmg_options(std::vector<cli_opt_spec> Extra) {
    return cli_specs({io_flag_specs(),
                      {
                          {"hmin", {}, true},
                          {"hmax", {}, true},
                          {"hausd", {}, true},
                          {"hgrad", {}, true},
                          {"hgradreq", {}, true},
                          {"angle-detection", {}, true},
                          {"optim", {}, false},
                          {"noinsert", {}, false},
                          {"noswap", {}, false},
                          {"nomove", {}, false},
                          {"nosurf", {}, false},
                          {"nreg", {}, false},
                          {"opnbdy", {}, false},
                          {"frozen", {}, true},
                          {"required", {}, true},
                          {"verbose-mmg", {}, true},
                          {"quiet", {"-q"}, false},
                      },
                      std::move(Extra)});
}

meshioplusplus::MmgParameters cli_mmg_parameters(const cli_parsed& rP, const Mesh& rMesh) {
    meshioplusplus::MmgParameters o;
    cli_opt_double(rP, "hmin", o.mHmin);
    cli_opt_double(rP, "hmax", o.mHmax);
    cli_opt_double(rP, "hausd", o.mHausd);
    cli_opt_double(rP, "hgrad", o.mHgrad);
    cli_opt_double(rP, "hgradreq", o.mHgradreq);
    cli_opt_double(rP, "angle-detection", o.mAngleDetection);
    o.mOptim = has_flag(rP, "optim");
    o.mNoInsert = has_flag(rP, "noinsert");
    o.mNoSwap = has_flag(rP, "noswap");
    o.mNoMove = has_flag(rP, "nomove");
    o.mNoSurf = has_flag(rP, "nosurf");
    o.mNreg = has_flag(rP, "nreg");
    o.mOpnbdy = has_flag(rP, "opnbdy");
    o.mVerbose = std::stoi(opt_value(rP, "verbose-mmg", "-1"));
    for (const std::string& name : meshioplusplus::cli::opt_values(rP, "required"))
        o.mRequired.push_back(name);
    if (has_opt(rP, "frozen")) {
        // A point region's name: its points are frozen.
        const std::string name = opt_value(rP, "frozen");
        const std::size_t r = rMesh.FindRegion(name, meshioplusplus::RegionKind::Point);
        if (r == Mesh::npos)
            throw std::runtime_error("--frozen: no point region named '" + name + "'");
        const meshioplusplus::Region& region = rMesh.Region(r);
        o.mFrozen.assign(rMesh.NumPoints(), 0);
        for (std::size_t k = 0; k < region.NumEntries(); ++k)
            o.mFrozen[static_cast<std::size_t>(region.Entries()[k])] = 1;
    }
    return o;
}

void cli_mmg_summary(const char* pWhat, const meshioplusplus::MmgReport& rR) {
    std::cout << pWhat << " with " << rR.mLibrary
              << (rR.mStatus == meshioplusplus::MmgStatus::Success ? " (success)"
                                                                   : " (low failure)")
              << ": " << rR.mNumPointsIn << " -> " << rR.mNumPointsOut << " points, "
              << rR.mNumElementsIn << " -> " << rR.mNumElementsOut << " elements\n";
    cli_print_warnings(std::cout, "  warning: ", rR.mWarnings);
}

int cmd_adapt(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_mmg_options({
                                  {"hsiz", {}, true},
                                  {"size", {}, true},
                                  {"metric", {}, true},
                              }));
    if (p.positionals.size() != 2)
        throw std::runtime_error("adapt requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::AdaptOptions options;
    options.mParameters = cli_mmg_parameters(p, mesh);
    cli_opt_double(p, "hsiz", options.mHsiz);
    options.mSize = opt_value(p, "size", "");
    options.mMetric = opt_value(p, "metric", "");
    auto r = meshioplusplus::adapt(mesh, options);
    if (!has_flag(p, "quiet"))
        cli_mmg_summary("adapted", r.mReport);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_discretize_levelset(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_mmg_options({
                                  {"level-set", {}, true},
                                  {"isovalue", {}, true},
                                  {"rmc", {}, true},
                                  {"material", {}, true},
                              }));
    if (p.positionals.size() != 2)
        throw std::runtime_error("discretize-levelset requires exactly INFILE and OUTFILE");
    if (!has_opt(p, "level-set"))
        throw std::runtime_error("discretize-levelset: --level-set is required");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::DiscretizeLevelsetOptions options;
    options.mParameters = cli_mmg_parameters(p, mesh);
    options.mLevelSet = opt_value(p, "level-set");
    options.mIsovalue = meshioplusplus::detail::stod_c(opt_value(p, "isovalue", "0"));
    cli_opt_double(p, "rmc", options.mRemoveSmallComponents);
    for (const std::string& text : meshioplusplus::cli::opt_values(p, "material")) {
        const std::vector<double> v = parse_doubles(text);
        if (v.size() != 4)
            throw std::runtime_error("--material expects REF,SPLIT,IN,OUT, got '" + text + "'");
        options.mMaterials.push_back(meshioplusplus::MmgMaterial{
            static_cast<std::int64_t>(v[0]), v[1] != 0.0, static_cast<std::int64_t>(v[2]),
            static_cast<std::int64_t>(v[3])});
    }
    auto r = meshioplusplus::discretize_levelset(mesh, options);
    if (!has_flag(p, "quiet"))
        cli_mmg_summary("cut", r.mReport);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_mesh_2d(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_mmg_options({
                                  {"hsiz", {}, true},
                                  {"size", {}, true},
                                  {"hole", {}, true},
                              }));
    if (p.positionals.size() != 2)
        throw std::runtime_error("mesh-2d requires exactly INFILE and OUTFILE");
    Mesh boundary = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::MeshDomainOptions options;
    options.mParameters = cli_mmg_parameters(p, boundary);
    cli_opt_double(p, "hsiz", options.mHsiz);
    options.mSize = opt_value(p, "size", "");
    for (const std::string& text : meshioplusplus::cli::opt_values(p, "hole")) {
        const std::vector<double> v = parse_doubles(text);
        if (v.size() != 2)
            throw std::runtime_error("--hole expects X,Y, got '" + text + "'");
        options.mHoles.insert(options.mHoles.end(), v.begin(), v.end());
    }
    auto r = meshioplusplus::mesh_domain(boundary, options);
    if (!has_flag(p, "quiet")) {
        cli_mmg_summary("triangulated", r.mReport);
        std::cout << "  " << r.mNumSubdomains << " subdomain(s), " << r.mNumHoles << " hole(s)\n";
    }
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_move(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_mmg_options({
                                  {"displacement", {}, true},
                                  {"moving", {}, true},
                                  {"lagrangian", {}, true},
                              }));
    if (p.positionals.size() != 2)
        throw std::runtime_error("move requires exactly INFILE and OUTFILE");
    if (!has_opt(p, "displacement") || !has_opt(p, "moving"))
        throw std::runtime_error("move: --displacement and --moving are required");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::MoveOptions options;
    options.mParameters = cli_mmg_parameters(p, mesh);
    options.mDisplacement = opt_value(p, "displacement");
    for (const std::string& name : meshioplusplus::cli::opt_values(p, "moving"))
        options.mMoving.push_back(name);
    options.mLagrangian = std::stoi(opt_value(p, "lagrangian", "1"));
    auto r = meshioplusplus::move(mesh, options);
    if (!has_flag(p, "quiet"))
        cli_mmg_summary("moved", r.mReport);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_remesh(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"num-clusters", {}, true},
                                          {"subdivide", {}, true},
                                          {"subsample-ratio", {}, true},
                                          {"max-subdivide", {}, true},
                                          {"iterations", {}, true},
                                          {"repair-passes", {}, true},
                                          {"metric", {}, true},
                                          {"gradation", {}, true},
                                          {"no-preserve-boundary", {}, false},
                                          {"max-anisotropy", {}, true},
                                          {"quiet", {"-q"}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("remesh requires exactly INFILE and OUTFILE");
    if (!has_opt(p, "num-clusters"))
        throw std::runtime_error("remesh: --num-clusters is required");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::RemeshOptions options;
    options.mNumClusters = std::stoll(opt_value(p, "num-clusters"));
    options.mSubdivide = std::stoi(opt_value(p, "subdivide", "-1"));
    options.mSubsampleRatio = meshioplusplus::detail::stod_c(opt_value(p, "subsample-ratio", "10"));
    options.mMaxSubdivide = std::stoi(opt_value(p, "max-subdivide", "4"));
    options.mMaxIterations = std::stoi(opt_value(p, "iterations", "100"));
    options.mMaxRepairPasses = std::stoi(opt_value(p, "repair-passes", "10"));
    options.mMetric = meshioplusplus::remesh_metric_from_name(opt_value(p, "metric", "isotropic"));
    options.mGradation = meshioplusplus::detail::stod_c(opt_value(p, "gradation", "0"));
    options.mPreserveBoundary = !has_flag(p, "no-preserve-boundary");
    options.mMaxAnisotropy = meshioplusplus::detail::stod_c(opt_value(
        p, "max-anisotropy", std::to_string(meshioplusplus::kRemeshDefaultMaxAnisotropy)));

    auto r = meshioplusplus::remesh(mesh, options);
    if (!has_flag(p, "quiet")) {
        std::cout << "remeshed to " << r.mNumClusters << " clusters\n";
        std::cout << "  iterations:               " << r.mNumIterations << "\n";
        std::cout << "  subdivide passes applied: " << r.mSubdivideApplied << "\n";
        std::cout << "  isolated clusters:        " << r.mNumIsolatedClusters << "\n";
        std::cout << "  non-manifold vertices:    " << r.mNumNonManifoldVertices << "\n";
    }
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_remesh_volume(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"resolution", {}, true},
                                          {"cell-size", {}, true},
                                          {"bounds", {}, true},
                                          {"padding", {}, true},
                                          {"padding-relative", {}, true},
                                          {"max-cells", {}, true},
                                          {"max-tets", {}, true},
                                          {"warp-fraction", {}, true},
                                          {"sign", {}, true},
                                          {"watertight-check", {}, true},
                                          {"quiet", {"-q"}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("remesh-volume requires exactly INFILE and OUTFILE");

    const bool has_res = p.values.count("resolution") != 0;
    const bool has_cell = p.values.count("cell-size") != 0;
    if (has_res == has_cell)
        throw std::runtime_error("remesh-volume: give exactly one of --resolution and --cell-size");

    meshioplusplus::RemeshVolumeOptions options;
    if (has_res) {
        auto v = parse_doubles(opt_value(p, "resolution"));
        if (v.size() != 3)
            throw std::runtime_error("remesh-volume: --resolution expects 'nx,ny,nz'");
        options.mResolution = std::array<std::int64_t, 3>{{static_cast<std::int64_t>(v[0]),
                                                           static_cast<std::int64_t>(v[1]),
                                                           static_cast<std::int64_t>(v[2])}};
    } else {
        options.mCellSize = meshioplusplus::detail::stod_c(opt_value(p, "cell-size"));
    }
    // Negatives need the --bounds= form, voxelize's own parser rule.
    cli_grid_bounds(p, "remesh-volume", options);
    cli_opt_int64(p, "max-cells", options.mMaxCells);
    cli_opt_int64(p, "max-tets", options.mMaxTets);
    // A negative value is rejected by the operation itself, naming the
    // option; --warp-fraction=-0.1 form is needed for a caller to trigger it.
    options.mWarpFraction = meshioplusplus::detail::stod_c(opt_value(p, "warp-fraction", "0.35"));
    options.mDistance.mSign =
        meshioplusplus::sdf_sign_from_name(opt_value(p, "sign", "pseudonormal"));
    options.mDistance.mWatertightCheck =
        meshioplusplus::sdf_watertight_check_from_name(opt_value(p, "watertight-check", "warn"));

    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::RemeshVolumeResult r = meshioplusplus::remesh_volume(mesh, options);

    if (!has_flag(p, "quiet")) {
        std::cout << "retetrahedralized\n";
        std::cout << "  tets emitted:             " << r.mNumTets << "\n";
        std::cout << "  vertices warped:          " << r.mNumVerticesWarped << "\n";
        std::cout << "  tets rejected (degen.):   " << r.mNumTetsRejected << "\n";
        std::cout << "  non-manifold edges:       " << r.mNumNonManifoldEdges << "\n";
    }
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

// adapt-volume: size-field tetrahedral remeshing. See operations/adapt_volume.hpp.
int cmd_adapt_volume(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"hmin", {}, true},
                                          {"hmax", {}, true},
                                          {"hgrad", {}, true},
                                          {"hausd", {}, true},
                                          {"hausd-relative", {}, false},
                                          {"size-array", {}, true},
                                          {"curvature-sizing", {}, false},
                                          {"feature-angle", {}, true},
                                          {"corner-angle", {}, true},
                                          {"max-normal-deviation", {}, true},
                                          {"preserve-boundary", {}, false},
                                          {"no-preserve-features", {}, false},
                                          {"quality-metric", {}, true},
                                          {"quality-min", {}, true},
                                          {"max-iterations", {}, true},
                                          {"target-min-dihedral", {}, true},
                                          {"no-collapse", {}, false},
                                          {"no-split", {}, false},
                                          {"no-swap", {}, false},
                                          {"no-smooth", {}, false},
                                          {"boundary-sizing", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("adapt-volume requires INFILE OUTFILE");
    namespace mio = meshioplusplus;
    mio::AdaptVolumeOptions o;
    const auto number = [&](const char* pName, double& rOut) {
        if (has_opt(p, pName))
            rOut = mio::detail::stod_c(opt_value(p, pName));
    };
    number("hmin", o.mHmin);
    number("hmax", o.mHmax);
    number("hgrad", o.mHgrad);
    number("hausd", o.mHausd);
    o.mHausdRelative = has_flag(p, "hausd-relative");
    cli_opt_string(p, "size-array", o.mSizeArray);
    o.mCurvatureSizing = has_flag(p, "curvature-sizing");
    number("feature-angle", o.mFeatureAngle);
    number("corner-angle", o.mCornerAngle);
    number("max-normal-deviation", o.mMaxNormalDeviation);
    o.mPreserveBoundary = has_flag(p, "preserve-boundary");
    o.mPreserveFeatures = !has_flag(p, "no-preserve-features");
    o.mQualityMetric =
        mio::adapt_volume_quality_from_name(opt_value(p, "quality-metric", "min_dihedral"));
    number("quality-min", o.mQualityMin);
    if (has_opt(p, "max-iterations"))
        o.mMaxIterations = std::stoi(opt_value(p, "max-iterations"));
    number("target-min-dihedral", o.mTargetMinDihedral);
    o.mEnableCollapse = !has_flag(p, "no-collapse");
    o.mEnableSplit = !has_flag(p, "no-split");
    o.mEnableSwap = !has_flag(p, "no-swap");
    o.mEnableSmooth = !has_flag(p, "no-smooth");
    o.mBoundarySizing =
        mio::adapt_volume_boundary_sizing_from_name(opt_value(p, "boundary-sizing", "input"));
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    mio::AdaptVolumeResult r = mio::adapt_volume(mesh, o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        mio::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("output", p.positionals[1]);
        cli_adapt_volume_json(json, r);
        json.EndObject();
        return 0;
    }
    std::cout << "tets " << r.mNumTetsBefore << " -> " << r.mNumTetsAfter << ", points "
              << r.mNumPointsBefore << " -> " << r.mNumPointsAfter << "\n";
    std::cout << "collapsed " << r.mNumCollapsed << ", split " << r.mNumSplit << ", swapped "
              << r.mNumSwapped << ", smoothed " << r.mNumSmoothed << " in " << r.mIterations
              << " iteration(s)\n";
    char buf[160];
    mio::detail::snprintf_c(buf, sizeof(buf),
                            "dihedral [%.2f, %.2f] -> [%.2f, %.2f] degrees; boundary within "
                            "%.4g (hausd %.4g)",
                            r.mMinDihedralBefore, r.mMaxDihedralBefore, r.mMinDihedralAfter,
                            r.mMaxDihedralAfter, r.mMaxBoundaryDeviation, r.mHausd);
    std::cout << buf << "\n";
    return 0;
}

int cmd_optimize_volume(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"max-iterations", {}, true},
                                          {"no-relocate", {}, false},
                                          {"no-flip", {}, false},
                                          {"no-preserve-boundary", {}, false},
                                          {"min-improvement", {}, true},
                                          {"objective", {}, true},
                                          {"max-ring-size", {}, true},
                                          {"quiet", {"-q"}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("optimize-volume requires exactly INFILE and OUTFILE");

    meshioplusplus::OptimizeVolumeOptions options;
    if (p.values.count("max-iterations"))
        options.mMaxIterations = static_cast<int>(std::stoll(opt_value(p, "max-iterations")));
    options.mRelocate = !has_flag(p, "no-relocate");
    options.mFlip = !has_flag(p, "no-flip");
    options.mPreserveBoundary = !has_flag(p, "no-preserve-boundary");
    // A negative value is rejected/ignored by the operation; --min-improvement=
    // form is needed for a caller to pass one.
    options.mMinImprovement =
        meshioplusplus::detail::stod_c(opt_value(p, "min-improvement", "0.000001"));
    options.mObjective =
        meshioplusplus::optimize_volume_objective_from_name(opt_value(p, "objective", "worst"));
    if (p.values.count("max-ring-size"))
        options.mMaxRingSize = static_cast<std::int32_t>(std::stoll(opt_value(p, "max-ring-size")));

    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::OptimizeVolumeResult r = meshioplusplus::optimize_volume(mesh, options);

    if (!has_flag(p, "quiet")) {
        std::cout << "ODT-remeshed\n";
        std::cout << "  flips (2-3 / 3-2):        " << r.mNumFlips << " (" << r.mNum23Flips << " / "
                  << r.mNum32Flips << ")\n";
        if (options.mObjective == meshioplusplus::OptimizeVolumeObjective::Worst) {
            std::cout << "  edge / multi-face removals: " << r.mNumEdgeRemovals << " / "
                      << r.mNumMultiFaceRemovals << "\n";
            std::cout << "  worst-cell smoothing moves: " << r.mNumWorstSmoothed << "\n";
        }
        std::cout << "  vertices moved:           " << r.mNumVerticesMoved << "\n";
        std::cout << "  tets:                     " << r.mNumTets << "\n";
        std::cout << "  min quality before/after: " << r.mMinQualityBefore << " / "
                  << r.mMinQualityAfter << "\n";
        std::cout << "  min dihedral before/after: " << r.mMinDihedralBefore << " / "
                  << r.mMinDihedralAfter << " degrees\n";
    }
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_smooth(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"method", {}, true},
                                          {"iterations", {}, true},
                                          {"lambda", {}, true},
                                          {"mu", {}, true},
                                          {"feature-angle", {}, true},
                                          {"no-fix-boundary", {}, false},
                                          {"no-preserve-features", {}, false},
                                          {"no-guard-inversion", {}, false},
                                          {"quiet", {"-q"}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("smooth requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::SmoothOptions options;
    options.mMethod = meshioplusplus::smooth_method_from_name(opt_value(p, "method", "taubin"));
    options.mIterations = std::stoi(opt_value(p, "iterations", "10"));
    // Negative lambda is the sentinel for "this method's own default"
    // (0.5 Laplacian / 0.33 Taubin), so it is what we pass when unset.
    options.mLambda = meshioplusplus::detail::stod_c(opt_value(p, "lambda", "-1"));
    options.mMu = meshioplusplus::detail::stod_c(opt_value(p, "mu", "-0.34"));
    options.mFeatureAngleDeg = meshioplusplus::detail::stod_c(opt_value(p, "feature-angle", "30"));
    options.mFixBoundary = !has_flag(p, "no-fix-boundary");
    options.mPreserveFeatures = !has_flag(p, "no-preserve-features");
    options.mGuardInversion = !has_flag(p, "no-guard-inversion");

    auto r = meshioplusplus::smooth(mesh, options);
    if (!has_flag(p, "quiet")) {
        std::cout << "smoothed mesh\n";
        std::cout << "  nodes moved:              " << r.mNumNodesMoved << "\n";
        std::cout << "  max displacement:         " << r.mMaxDisplacement << "\n";
        std::cout << "  skipped (inversion):      " << r.mNumSkippedInversion << "\n";
    }
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_interpolate(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"method", {}, true},
                                          {"arrays", {}, true},
                                          {"extrapolate", {}, false},
                                          {"default-value", {}, true},
                                          {"on-conflict", {}, true},
                                          {"quiet", {"-q"}, false}}}));
    if (p.positionals.size() != 3)
        throw std::runtime_error("interpolate requires exactly SOURCE TARGET and OUTFILE");
    Mesh source = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    Mesh target = read_mesh_cli(p.positionals[1], opt_value(p, "input-format"));

    meshioplusplus::InterpolateOptions options;
    options.mMethod =
        meshioplusplus::interpolate_method_from_name(opt_value(p, "method", "nearest"));
    if (has_opt(p, "arrays"))
        options.mArrays = data_split_names(opt_value(p, "arrays"));
    options.mExtrapolate = has_flag(p, "extrapolate");
    // A negative value needs the --default-value=-1 form (the parser rule
    // shared with --mu and --bbox).
    options.mDefaultValue = meshioplusplus::detail::stod_c(opt_value(p, "default-value", "0"));
    options.mOnConflict =
        meshioplusplus::interpolate_conflict_from_name(opt_value(p, "on-conflict", "error"));

    Mesh out = meshioplusplus::interpolate(source, target, options);
    if (!has_flag(p, "quiet")) {
        const std::size_t n =
            options.mArrays.empty() ? source.PointDataNames().size() : options.mArrays.size();
        std::cout << "interpolated " << n << " array(s) onto " << out.NumPoints()
                  << " target points\n";
    }
    write_mesh_cli(p.positionals[2], out, opt_value(p, "output-format"));
    return 0;
}

int cmd_conservative_interpolate(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"arrays", {}, true},
                                          {"default-value", {}, true},
                                          {"on-conflict", {}, true},
                                          {"quiet", {"-q"}, false}}}));
    if (p.positionals.size() != 3)
        throw std::runtime_error(
            "conservative-interpolate requires exactly SOURCE TARGET and OUTFILE");
    Mesh source = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    Mesh target = read_mesh_cli(p.positionals[1], opt_value(p, "input-format"));

    meshioplusplus::ConservativeInterpolateOptions options;
    if (has_opt(p, "arrays"))
        options.mArrays = data_split_names(opt_value(p, "arrays"));
    // A negative value needs the --default-value=-1 form (the parser rule
    // shared with --mu and --bbox).
    options.mDefaultValue = meshioplusplus::detail::stod_c(opt_value(p, "default-value", "0"));
    options.mOnConflict = meshioplusplus::conservative_interpolate_conflict_from_name(
        opt_value(p, "on-conflict", "error"));

    Mesh out = meshioplusplus::conservative_interpolate(source, target, options);
    if (!has_flag(p, "quiet")) {
        const std::size_t n = options.mArrays.empty()
                                  ? source.PointDataNames().size() + source.CellDataNames().size()
                                  : options.mArrays.size();
        std::cout << "conservatively interpolated " << n << " array(s) onto " << out.NumPoints()
                  << " target points\n";
    }
    write_mesh_cli(p.positionals[2], out, opt_value(p, "output-format"));
    return 0;
}

// The {part} analogue of replace_key (kept separate so split stays untouched).
std::string partition_replace_part(const std::string& rPattern, int part) {
    const std::string token = "{part}";
    const std::string value = std::to_string(part);
    std::string out = rPattern;
    std::size_t pos = out.find(token);
    while (pos != std::string::npos) {
        out.replace(pos, token.size(), value);
        pos = out.find(token, pos + value.size());
    }
    return out;
}

/// `"pvtu"` / `"pvtp"` when the output (an explicit `--output-format`, else the
/// path's extension) is a parallel index, otherwise empty.
std::string partition_index_kind(const std::string& rPath, const std::string& rFormat) {
    if (!rFormat.empty())
        return rFormat == "pvtu" || rFormat == "pvtp" ? rFormat : std::string();
    std::string ext = std::filesystem::path(rPath).extension().string();
    std::transform(ext.begin(), ext.end(), ext.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    if (ext == ".pvtu")
        return "pvtu";
    if (ext == ".pvtp")
        return "pvtp";
    return {};
}

int cmd_partition(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"nparts", {"-n"}, true},
                                          {"method", {}, true},
                                          {"imbalance", {}, true},
                                          {"mode", {}, true},
                                          {"seed", {}, true},
                                          {"weights", {}, true},
                                          {"ghost-layers", {}, true},
                                          {"record-ids", {}, false},
                                          {"connected-parts", {}, false},
                                          {"labels-only", {}, false},
                                          {"quiet", {"-q"}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error(
            "partition requires exactly INFILE and OUTPATTERN (with {part}, a .pvtu/.pvtp "
            "index, or a plain path with --labels-only)");
    if (opt_value(p, "nparts").empty())
        throw std::runtime_error("partition: --nparts N is required");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::PartitionOptions options;
    options.mNParts = std::stoi(opt_value(p, "nparts"));
    // By name: a registered graph partitioner ("metis", "scotch") resolves too.
    options.mMethodName = opt_value(p, "method", "auto");
    options.mImbalance = meshioplusplus::detail::stod_c(opt_value(p, "imbalance", "0.03"));
    options.mMode = meshioplusplus::partition_mode_from_name(opt_value(p, "mode", "eco"));
    options.mSeed = std::stoi(opt_value(p, "seed", "0"));
    options.mRecordIds = has_flag(p, "record-ids");
    options.mConnectedParts = has_flag(p, "connected-parts");
    options.mGhostLayers = std::stoi(opt_value(p, "ghost-layers", "0"));
    options.mWeightsKey = opt_value(p, "weights");

    std::string out_fmt = opt_value(p, "output-format");
    if (has_flag(p, "labels-only")) {
        std::vector<meshioplusplus::NDArray> labels =
            meshioplusplus::partition_labels(mesh, options);
        mesh.AddCellData("partition:part", std::move(labels));
        write_mesh_cli(p.positionals[1], mesh, out_fmt);
        return 0;
    }

    const bool has_token = p.positionals[1].find("{part}") != std::string::npos;
    const std::string index_kind = partition_index_kind(p.positionals[1], out_fmt);
    if (!has_token && index_kind.empty())
        throw std::runtime_error(
            "partition: output pattern must contain '{part}' (e.g. out_{part}.vtu), or be a "
            ".pvtu/.pvtp index (one file per part plus an index), or pass --labels-only");
    auto result = meshioplusplus::partition(mesh, options);
    if (!has_flag(p, "quiet"))
        std::cout << "partitioned into " << result.mPieces.size() << " piece(s)\n";
    if (!has_token) {
        // One index over every piece, so the halo layers survive as vtkGhostType.
        std::vector<const Mesh*> ptrs;
        for (const auto& piece : result.mPieces)
            ptrs.push_back(&piece.mMesh);
        const auto codec =
            meshioplusplus::detail::vtk_codec_available(meshioplusplus::detail::VtkCodec::Zlib)
                ? meshioplusplus::detail::VtkCodec::Zlib
                : meshioplusplus::detail::VtkCodec::None;
        if (index_kind == "pvtu")
            meshioplusplus::write_pvtu_pieces_codec(p.positionals[1], ptrs, /*binary=*/true, codec);
        else
            meshioplusplus::write_pvtp_pieces_codec(p.positionals[1], ptrs, /*binary=*/true, codec);
        if (!has_flag(p, "quiet"))
            std::cout << "  " << ptrs.size() << " pieces -> " << p.positionals[1] << "\n";
        return 0;
    }
    for (auto& piece : result.mPieces) {
        std::string path = partition_replace_part(p.positionals[1], piece.mPartId);
        std::int64_t ncells = 0;
        for (const auto cb : piece.mMesh.CellRange())
            ncells += static_cast<std::int64_t>(cb.NumCells());
        if (!has_flag(p, "quiet"))
            std::cout << "  " << piece.mPartId << ": " << piece.mMesh.NumPoints() << " points, "
                      << ncells << " cells -> " << path << "\n";
        write_mesh_cli(path, piece.mMesh, out_fmt);
    }
    return 0;
}

std::string stats_g6(double v) {
    char buf[32];
    meshioplusplus::detail::snprintf_c(buf, sizeof(buf), "%.6g", v);
    return buf;
}

/// Shared options for `view` and `screenshot`, which differ only in output.
std::vector<cli_opt_spec> view_common_specs() {
    return cli_specs({input_flag_specs(),
                      {
                          {"kind", {}, true},
                          {"color-by", {}, true},
                          {"name", {}, true},
                      }});
}

int cmd_tui(const std::vector<std::string>& rArgs);

int cmd_view(const std::vector<std::string>& rArgs) {
    auto specs = view_common_specs();
    specs.push_back({"backend", {}, true});
    auto p = cli_parse(rArgs, specs);
    if (p.positionals.size() != 1)
        throw std::runtime_error("view requires exactly INFILE");

    // auto: the Polyscope window when this build has one, else the terminal
    // viewer when standard input and output are terminals, else Polyscope's
    // "built without it" error (which points at `snapshot`). The native CLI has
    // no browser backend.
    std::string backend = opt_value(p, "backend", "auto");
    if (backend != "auto" && backend != "polyscope" && backend != "terminal")
        throw std::runtime_error("view: unknown backend '" + backend +
                                 "' (expected auto, polyscope or terminal)");
    if (backend == "auto")
        backend = !meshioplusplus::cli::has_polyscope() &&
                          meshioplusplus::cli::stdin_is_terminal() &&
                          meshioplusplus::cli::stdout_is_terminal()
                      ? "terminal"
                      : "polyscope";
    if (backend == "terminal") {
        std::vector<std::string> targs = {p.positionals[0]};
        if (has_opt(p, "input-format")) {
            targs.push_back("--input-format");
            targs.push_back(opt_value(p, "input-format"));
        }
        if (has_opt(p, "color-by")) {
            targs.push_back("--color-by");
            targs.push_back(opt_value(p, "color-by"));
        }
        return cmd_tui(targs);
    }

    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::cli::view_mesh(
        mesh, meshioplusplus::cli::view_kind_from_name(opt_value(p, "kind", "auto")),
        opt_value(p, "color-by"), opt_value(p, "name", "mesh"));
    return 0;
}

int cmd_screenshot(const std::vector<std::string>& rArgs) {
    auto specs = view_common_specs();
    specs.push_back({"size", {}, true});
    specs.push_back({"transparent", {}, false});
    auto p = cli_parse(rArgs, specs);
    if (p.positionals.size() != 2)
        throw std::runtime_error("screenshot requires exactly INFILE and OUTFILE");

    // WxH rather than two positionals, so the parser needs no multi-value
    // option and OUTFILE stays unambiguous.
    int width = 1280;
    int height = 960;
    const std::string size = opt_value(p, "size");
    if (!size.empty()) {
        const auto x = size.find('x');
        if (x == std::string::npos)
            throw std::runtime_error("--size expects WIDTHxHEIGHT, e.g. --size 1600x1200");
        width = std::stoi(size.substr(0, x));
        height = std::stoi(size.substr(x + 1));
    }

    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    if (!meshioplusplus::cli::has_polyscope()) {
        // No window system in this build: the software rasterizer draws the
        // PNG instead (what `snapshot` does), rather than failing.
        meshioplusplus::RenderOptions render;
        render.mWidth = width;
        render.mHeight = height;
        render.mSupersample = 2;
        render.mColorBy = opt_value(p, "color-by");
        render.mBackground = has_flag(p, "transparent")
                                 ? meshioplusplus::RenderColor{0, 0, 0, 0}
                                 : meshioplusplus::RenderColor{255, 255, 255, 255};
        meshioplusplus::log::info(
            "screenshot: no Polyscope in this build; drawing with the software "
            "rasterizer (see `snapshot` for its options)");
        meshioplusplus::write_snapshot(p.positionals[1], mesh, render);
        return 0;
    }
    meshioplusplus::cli::screenshot_mesh(
        mesh, meshioplusplus::cli::view_kind_from_name(opt_value(p, "kind", "auto")),
        opt_value(p, "color-by"), opt_value(p, "name", "mesh"), p.positionals[1], width, height,
        has_flag(p, "transparent"));
    return 0;
}

// --------------------------------------------------------------------------
// snapshot: the software rasterizer (operations/render.hpp)
// --------------------------------------------------------------------------

int cmd_snapshot(const std::vector<std::string>& rArgs) {
    const std::vector<cli_opt_spec> specs = cli_specs({render_flag_specs(),
                                                       input_flag_specs(),
                                                       {
                                                           {"width", {}, true},
                                                           {"height", {}, true},
                                                           {"cols", {}, true},
                                                           {"rows", {}, true},
                                                           {"encoding", {}, true},
                                                           {"color-depth", {}, true},
                                                           {"cell-aspect", {}, true},
                                                           {"tmux", {}, false},
                                                           {"no-notes", {}, false},
                                                           {"png-compress", {}, true},
                                                           {"cast-frames", {}, true},
                                                           {"cast-fps", {}, true},
                                                           {"cast-degrees", {}, true},
                                                       }});
    auto p = cli_parse(rArgs, specs);
    if (p.positionals.size() != 2)
        throw std::runtime_error(
            "snapshot requires exactly INFILE and OUTFILE (- for this terminal)");
    const std::string& outfile = p.positionals[1];
    const bool to_stdout = outfile == "-";

    meshioplusplus::RenderOptions render = cli_render_options(p);
    if (has_opt(p, "width"))
        render.mWidth = std::stoi(opt_value(p, "width"));
    else
        render.mWidth = 800;
    if (has_opt(p, "height"))
        render.mHeight = std::stoi(opt_value(p, "height"));
    else
        render.mHeight = 600;

    meshioplusplus::TextOptions text;
    text.mEncoding = cli_text_encoding(opt_value(p, "encoding", "halfblock"));
    text.mDepth = cli_color_depth(opt_value(p, "color-depth", to_stdout ? "auto" : "truecolor"));
    text.mNotes = !has_flag(p, "no-notes");
    text.mTmuxPassthrough = has_flag(p, "tmux");
    cli_opt_double(p, "cell-aspect", text.mCellAspect);
    // Fit the terminal this goes to (one row kept for the prompt, one per note),
    // or 100 x 40 cells for a file or a pipe.
    meshioplusplus::cli::TerminalSize term;
    const bool sized = to_stdout && meshioplusplus::cli::stdout_is_terminal() &&
                       meshioplusplus::cli::terminal_size(term);
    text.mCols = sized ? term.mCols : 100;
    text.mRows = sized ? std::max(1, term.mRows - 1 - (render.mColorBy.empty() ? 0 : 1)) : 40;
    if (sized && term.mPixelWidth > 0 && term.mPixelHeight > 0) {
        text.mCellPixelWidth = term.mPixelWidth / term.mCols;
        text.mCellPixelHeight = term.mPixelHeight / term.mRows;
        text.mCellAspect = static_cast<double>(term.mPixelHeight * term.mCols) /
                           static_cast<double>(term.mPixelWidth * term.mRows);
    }
    cli_opt_int(p, "cols", text.mCols);
    cli_opt_int(p, "rows", text.mRows);
    const bool graphics = text.mEncoding == meshioplusplus::TextEncoding::Kitty ||
                          text.mEncoding == meshioplusplus::TextEncoding::ITerm2 ||
                          text.mEncoding == meshioplusplus::TextEncoding::Sixel;
    if (graphics && meshioplusplus::cli::inside_tmux() && !text.mTmuxPassthrough)
        throw std::runtime_error(
            "snapshot: inside tmux the " + opt_value(p, "encoding") +
            " protocol needs --tmux (and `set -g allow-passthrough on`, tmux 3.3+); "
            "a cell encoding works without it");

    meshioplusplus::SnapshotOptions snap;
    cli_opt_int(p, "png-compress", snap.mPngCompress);
    cli_opt_int(p, "cast-frames", snap.mCastFrames);
    cli_opt_double(p, "cast-fps", snap.mCastFps);
    cli_opt_double(p, "cast-degrees", snap.mCastDegrees);

    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    if (to_stdout) {
        text.mFormat = meshioplusplus::TextFormat::Ansi;
        if (!meshioplusplus::cli::enable_terminal_output())
            text.mDepth = meshioplusplus::ColorDepth::Mono;
        const std::string out = meshioplusplus::render_text(mesh, render, text);
        std::cout.write(out.data(), static_cast<std::streamsize>(out.size()));
        std::cout.flush();
        return 0;
    }
    meshioplusplus::write_snapshot(outfile, mesh, render, text, snap);
    return 0;
}

// The tonic of the soundtrack: a semitone above C (0 to 11) or a note name (C, C#, Db, A, ...).
int parse_music_key(const std::string& rText) {
    static const std::vector<std::pair<std::string, int>> names = {
        {"C", 0},  {"C#", 1}, {"Db", 1},  {"D", 2},   {"D#", 3}, {"Eb", 3},
        {"E", 4},  {"F", 5},  {"F#", 6},  {"Gb", 6},  {"G", 7},  {"G#", 8},
        {"Ab", 8}, {"A", 9},  {"A#", 10}, {"Bb", 10}, {"B", 11}};
    for (const auto& [name, semitone] : names)
        if (rText == name)
            return semitone;
    try {
        std::size_t used = 0;
        const int v = std::stoi(rText, &used);
        if (used == rText.size() && v >= 0 && v <= 11)
            return v;
    } catch (const std::exception&) {
    }
    throw std::runtime_error(
        "--music-key expects a note name (C, C#, Db, ..., B) or 0 to 11, not '" + rText + "'");
}

int cmd_tui(const std::vector<std::string>& rArgs) {
    const std::vector<cli_opt_spec> specs =
        cli_specs({render_flag_specs(),
                   input_flag_specs(),
                   {
                       {"encoding", {}, true},    {"color-depth", {}, true},
                       {"cell-aspect", {}, true}, {"tmux", {}, false},
                       {"replay", {}, true},      {"cols", {}, true},
                       {"rows", {}, true},        {"compare", {}, true},
                       {"diff", {}, false},       {"separate-ranges", {}, false},
                       {"follow", {}, false},     {"follow-interval", {}, true},
                       {"settle", {}, true},      {"fps", {}, true},
                       {"session", {}, true},     {"music", {}, false},
                       {"music-out", {}, true},   {"volume", {}, true},
                       {"tempo", {}, true},       {"music-seed", {}, true},
                       {"music-key", {}, true},   {"music-over-ssh", {}, false},
                       {"pulse", {}, false},      {"reduced-motion", {}, false},
                   }});
    auto p = cli_parse(rArgs, specs);
    if (p.positionals.empty())
        throw std::runtime_error(
            "tui requires an INFILE (or several files, or a quoted glob, for a time series)");

    meshioplusplus::cli::tui::TuiOptions options;
    options.mRender = cli_render_options(p);
    options.mTitle = std::filesystem::path(p.positionals[0]).filename().string();
    meshioplusplus::TextOptions& text = options.mText;
    text.mEncoding = cli_text_encoding(opt_value(p, "encoding", "halfblock"));
    text.mDepth = cli_color_depth(opt_value(p, "color-depth", "auto"));
    text.mTmuxPassthrough = has_flag(p, "tmux");
    text.mNotes = false;  // the loop draws the notes itself
    if (has_opt(p, "cell-aspect")) {
        text.mCellAspect = meshioplusplus::detail::stod_c(opt_value(p, "cell-aspect"));
        options.mCellAspectFromTerminal = false;
    }
    const bool graphics = text.mEncoding == meshioplusplus::TextEncoding::Kitty ||
                          text.mEncoding == meshioplusplus::TextEncoding::ITerm2 ||
                          text.mEncoding == meshioplusplus::TextEncoding::Sixel;
    if (graphics && meshioplusplus::cli::inside_tmux() && !text.mTmuxPassthrough)
        throw std::runtime_error(
            "tui: inside tmux the " + opt_value(p, "encoding") +
            " protocol needs --tmux (and `set -g allow-passthrough on`, tmux 3.3+); "
            "a cell encoding works without it");
    options.mSessionPath = opt_value(p, "session");
    options.mDiff = has_flag(p, "diff");
    options.mSharedRange = !has_flag(p, "separate-ranges");
    if (has_flag(p, "follow")) {
        options.mFollowMs =
            has_opt(p, "follow-interval") ? std::stoi(opt_value(p, "follow-interval")) : 500;
        if (options.mFollowMs < 10)
            throw std::runtime_error("--follow-interval must be at least 10 (milliseconds)");
    } else if (has_opt(p, "follow-interval")) {
        throw std::runtime_error("--follow-interval requires --follow");
    }
    cli_opt_int(p, "settle", options.mFollowSettleMs);
    cli_opt_double(p, "fps", options.mPlayFps);
    if (options.mDiff && !has_opt(p, "compare"))
        throw std::runtime_error("--diff requires --compare FILE");

    // The optional soundtrack (--music, --music-out) and the theme's beat.
    meshioplusplus::detail::SynthOptions synth;
    cli_opt_double(p, "tempo", synth.mTempo);
    if (has_opt(p, "music-seed"))
        synth.mSeed = static_cast<std::uint32_t>(std::stoul(opt_value(p, "music-seed")));
    if (has_opt(p, "music-key"))
        synth.mKey = parse_music_key(opt_value(p, "music-key"));
    double volume = 0.3;
    if (has_opt(p, "volume")) {
        volume = meshioplusplus::detail::stod_c(opt_value(p, "volume"));
        if (!(volume >= 0.05 && volume <= 0.9))
            throw std::runtime_error("--volume must lie in [0.05, 0.9] (the default is 0.3)");
    }
    synth.mGain = volume;
    for (const char* flag : {"volume", "tempo", "music-seed", "music-key", "music-over-ssh"})
        if ((has_opt(p, flag) || has_flag(p, flag)) && !has_flag(p, "music") &&
            !has_opt(p, "music-out") && !(std::string(flag) == "tempo" && has_flag(p, "pulse")))
            throw std::runtime_error(std::string("--") + flag +
                                     " needs --music, --music-out or --pulse");
    meshioplusplus::detail::synth_synthwave(synth);  // refuses a tempo or key out of range
    if (has_opt(p, "music-out")) {
        meshioplusplus::cli::tui::music_write_wav(opt_value(p, "music-out"), synth);
        std::cerr << "wrote " << opt_value(p, "music-out") << " (a generated loop, "
                  << meshioplusplus::detail::synth_length(synth) / synth.mSampleRate
                  << " s; play it with your own player)\n";
    }
    const bool reduced_motion =
        has_flag(p, "reduced-motion") || meshioplusplus::cli::tui::reduced_motion_requested();
    if (options.mRender.mTheme != meshioplusplus::RenderTheme::None && !reduced_motion &&
        (has_flag(p, "pulse") || has_flag(p, "music")))
        options.mPulseTempo = synth.mTempo;
    meshioplusplus::cli::tui::MusicPlayer player(synth, volume);

    // One mesh, or a time series: several files, a quoted glob, or --follow
    // (which watches the file for being rewritten).
    const std::string format = opt_value(p, "input-format");
    Mesh mesh;  // the single mesh; unused when a series is shown
    const bool glob =
        p.positionals.size() == 1 && p.positionals[0].find_first_of("*?") != std::string::npos;
    if (glob || p.positionals.size() > 1 || options.mFollowMs > 0) {
        options.mpSeries = glob ? std::make_shared<meshioplusplus::cli::tui::PathSeries>(
                                      std::vector<std::string>{}, p.positionals[0], format)
                                : std::make_shared<meshioplusplus::cli::tui::PathSeries>(
                                      p.positionals, std::string(), format);
    } else {
        mesh = read_mesh_cli(p.positionals[0], format);
    }
    Mesh other;
    if (has_opt(p, "compare")) {
        other = read_mesh_cli(opt_value(p, "compare"), format);
        options.mpCompare = &other;
        options.mCompareTitle = std::filesystem::path(opt_value(p, "compare")).filename().string();
    }

    if (has_opt(p, "replay")) {
        // A recorded byte stream on a screen of a stated size: what the loop
        // would write is printed, for tests and for the documentation figures.
        std::string script;
        {
            auto in = meshioplusplus::detail::make_classic_ifstream(
                opt_value(p, "replay"), std::ios_base::in | std::ios_base::binary);
            if (!in)
                throw std::runtime_error("cannot open replay file '" + opt_value(p, "replay") +
                                         "'");
            script.assign(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
        }
        meshioplusplus::cli::tui::ScriptedIo io(
            script, has_opt(p, "cols") ? std::stoi(opt_value(p, "cols")) : 100,
            has_opt(p, "rows") ? std::stoi(opt_value(p, "rows")) : 40);
        meshioplusplus::cli::tui::TuiSession session(mesh, options);
        const auto report = session.Run(io);
        std::cout.write(io.Output().data(), static_cast<std::streamsize>(io.Output().size()));
        std::cout.flush();
        if (!report.mError.empty())
            std::cerr << "error: " << report.mError << "\n";
        return report.mExit;
    }

    if (!meshioplusplus::cli::stdin_is_terminal() || !meshioplusplus::cli::stdout_is_terminal())
        throw std::runtime_error(
            "tui needs a terminal on standard input and output; use `snapshot` for one frame to "
            "a file or a pipe");
    if (!meshioplusplus::cli::enable_terminal_output())
        throw std::runtime_error(
            "this console does not take escape sequences (SetConsoleMode refused "
            "ENABLE_VIRTUAL_TERMINAL_PROCESSING, as an older Windows does); use `snapshot "
            "--color-depth mono` for plain text");
    if (has_flag(p, "music")) {
        std::string why;
        std::string message;
        if (!meshioplusplus::cli::tui::music_allowed(has_flag(p, "music-over-ssh"), why))
            std::cerr << "music: " << why << "; the viewer goes on silently\n";
        else if (player.Start(message))
            options.mpMusic = &player;
        else
            std::cerr << message << "\n";
    }
    const auto report = meshioplusplus::cli::tui::run_on_terminal(mesh, options);
    player.Stop();
    if (!report.mError.empty())
        throw std::runtime_error(report.mError);
    return report.mExit;
}

int cmd_stats(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({input_flag_specs(), {{"json", {}, false}}}));
    if (p.positionals.size() != 1)
        throw std::runtime_error("stats requires exactly INFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::StatsReport s = meshioplusplus::compute_stats(mesh);

    auto vec3 = [&](const double* v) {
        return "[" + stats_g6(v[0]) + ", " + stats_g6(v[1]) + ", " + stats_g6(v[2]) + "]";
    };

    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        auto vec = [&](const char* pKey, const double* pV) {
            json.Key(pKey);
            json.BeginArray();
            for (int k = 0; k < 3; ++k)
                json.Number(pV[k]);
            json.EndArray();
        };
        json.BeginObject();
        json.Field("num_points", static_cast<std::int64_t>(s.mNumPoints));
        json.Field("num_cells", static_cast<std::int64_t>(s.mNumCells));
        vec("bbox_min", s.mBBoxMin);
        vec("bbox_max", s.mBBoxMax);
        vec("extent", s.mExtent);
        vec("centroid", s.mCentroid);
        json.Key("cell_type_counts");
        json.BeginObject();
        for (const auto& kv : s.mCellTypeCounts)
            json.Field(kv.first, static_cast<std::int64_t>(kv.second));
        json.EndObject();
        json.Field("total_area", s.mTotalArea);
        json.Field("signed_volume", s.mSignedVolume);
        json.Field("unsigned_volume", s.mUnsignedVolume);
        json.Field("num_inverted", static_cast<std::int64_t>(s.mNumInverted));
        json.EndObject();
        return 0;
    }

    std::cout << "<meshio++ geometric stats>\n";
    std::cout << "  points:          " << s.mNumPoints << "\n";
    std::cout << "  cells:           " << s.mNumCells << "\n";
    std::cout << "  bbox min:        " << vec3(s.mBBoxMin) << "\n";
    std::cout << "  bbox max:        " << vec3(s.mBBoxMax) << "\n";
    std::cout << "  extent:          " << vec3(s.mExtent) << "\n";
    std::cout << "  centroid:        " << vec3(s.mCentroid) << "\n";
    std::cout << "  cell types:\n";
    for (const auto& kv : s.mCellTypeCounts)
        std::cout << "    " << kv.first << ": " << kv.second << "\n";
    std::cout << "  total area:      " << stats_g6(s.mTotalArea) << "\n";
    std::cout << "  signed volume:   " << stats_g6(s.mSignedVolume) << "\n";
    std::cout << "  unsigned volume: " << stats_g6(s.mUnsignedVolume) << "\n";
    std::cout << "  inverted cells:  " << s.mNumInverted << "\n";
    return 0;
}

// --------------------------------------------------------------------------
// `data` — the nested verb group over the data operations
//
// These act on the mesh's point/cell/field data arrays; the geometry is never
// modified. Mirrors the Python CLI's nine verbs one-for-one, including the
// colon-splitting rules, so the two surfaces stay interchangeable.
// --------------------------------------------------------------------------

/// The three location flags every data verb accepts, in report order.
const char* const DATA_LOCATION_FLAGS[3] = {"point", "cell", "field"};

meshioplusplus::DataLocation data_location_of_flag(int i) {
    switch (i) {
        case 0:
            return meshioplusplus::DataLocation::Point;
        case 1:
            return meshioplusplus::DataLocation::Cell;
        default:
            return meshioplusplus::DataLocation::Field;
    }
}

/// "OLD:NEW" split on the LAST colon, because data names routinely contain
/// colons (`gmsh:physical`). Identical rule to the Python CLI and doc/cli.md.
std::pair<std::string, std::string> data_split_rename(const std::string& rValue) {
    const std::size_t pos = rValue.rfind(':');
    if (pos == std::string::npos || pos == 0 || pos + 1 >= rValue.size())
        throw std::runtime_error("data rename: expected OLD:NEW, got '" + rValue + "'");
    return {rValue.substr(0, pos), rValue.substr(pos + 1)};
}

/// "NAME = EXPR" split on the FIRST '='.
std::pair<std::string, std::string> data_split_assignment(const std::string& rValue) {
    const std::size_t pos = rValue.find('=');
    if (pos == std::string::npos)
        throw std::runtime_error("data calc: expected 'NAME = EXPRESSION', got '" + rValue + "'");
    auto trim = [](std::string s) {
        const std::size_t b = s.find_first_not_of(" \t");
        const std::size_t e = s.find_last_not_of(" \t");
        return b == std::string::npos ? std::string() : s.substr(b, e - b + 1);
    };
    const std::string name = trim(rValue.substr(0, pos));
    const std::string expr = trim(rValue.substr(pos + 1));
    if (name.empty() || expr.empty())
        throw std::runtime_error("data calc: expected 'NAME = EXPRESSION', got '" + rValue + "'");
    return {name, expr};
}

/// The IO options every data verb shares.
std::vector<cli_opt_spec> data_io_specs(bool with_output) {
    return with_output ? io_flag_specs() : input_flag_specs();
}

std::string data_g6(double v) {
    char buf[32];
    meshioplusplus::detail::snprintf_c(buf, sizeof(buf), "%.6g", v);
    return buf;
}

int cmd_data_info(const std::vector<std::string>& rArgs) {
    auto specs = data_io_specs(false);
    specs.push_back({"json", {}, false});
    auto p = cli_parse(rArgs, specs);
    if (p.positionals.size() != 1)
        throw std::runtime_error("data info requires exactly INFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::DataInfoReport r = meshioplusplus::data_info(mesh);

    if (has_flag(p, "json")) {
        // The keys of the Python `data_info` report, in its order.
        meshioplusplus::cli::JsonOut json(std::cout);
        auto numbers = [&](const char* pKey, const std::vector<double>& rV) {
            json.Key(pKey);
            json.BeginArray();
            for (double v : rV)
                json.Number(v);
            json.EndArray();
        };
        json.BeginArray();
        for (const auto& a : r.mArrays) {
            json.BeginObject();
            json.Field("location", meshioplusplus::data_location_name(a.mLocation));
            json.Field("name", a.mName);
            json.Field("dtype", meshioplusplus::dtype_numpy_str(a.mDtype));
            json.Key("shape");
            json.BeginArray();
            for (auto d : a.mShape)
                json.Int(static_cast<std::int64_t>(d));
            json.EndArray();
            json.Field("num_blocks", static_cast<std::int64_t>(a.mNumBlocks));
            json.Field("num_entries", static_cast<std::int64_t>(a.mNumEntries));
            json.Field("num_components", static_cast<std::int64_t>(a.mNumComponents));
            json.Field("num_values", static_cast<std::int64_t>(a.mNumValues));
            json.Field("min", a.mMin);
            json.Field("max", a.mMax);
            json.Field("mean", a.mMean);
            numbers("min_per_component", a.mMinPerComponent);
            numbers("max_per_component", a.mMaxPerComponent);
            numbers("mean_per_component", a.mMeanPerComponent);
            json.Field("num_nan", static_cast<std::int64_t>(a.mNumNan));
            json.Field("num_inf", static_cast<std::int64_t>(a.mNumInf));
            json.Field("num_finite", static_cast<std::int64_t>(a.mNumFinite));
            json.Field("inconsistent_blocks", a.mInconsistentBlocks);
            json.EndObject();
        }
        json.EndArray();
        return 0;
    }

    std::cout << "<meshio++ data summary>\n";
    if (r.mArrays.empty()) {
        std::cout << "  (the mesh carries no data arrays)\n";
        return 0;
    }
    std::cout << "  location    name                 dtype  comp  entries          min"
                 "          max         mean   nan   inf\n";
    std::cout << "  " << std::string(104, '-') << "\n";
    for (const auto& a : r.mArrays) {
        char line[512];
        std::snprintf(
            line, sizeof(line), "  %-11s %-20s %-6s %4lld %8lld %12s %12s %12s %5lld %5lld",
            meshioplusplus::data_location_name(a.mLocation), a.mName.c_str(),
            meshioplusplus::dtype_numpy_str(a.mDtype), static_cast<long long>(a.mNumComponents),
            static_cast<long long>(a.mNumEntries), data_g6(a.mMin).c_str(), data_g6(a.mMax).c_str(),
            data_g6(a.mMean).c_str(), static_cast<long long>(a.mNumNan),
            static_cast<long long>(a.mNumInf));
        std::cout << line << "\n";
        if (a.mInconsistentBlocks)
            std::cout << "              (warning: cell blocks disagree in components)\n";
    }
    return 0;
}

int cmd_data_rename(const std::vector<std::string>& rArgs) {
    auto specs = data_io_specs(true);
    for (const char* loc : DATA_LOCATION_FLAGS)
        specs.push_back({loc, {}, true});
    auto p = cli_parse(rArgs, specs);
    if (p.positionals.size() != 2)
        throw std::runtime_error("data rename requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    int total = 0;
    for (int i = 0; i < 3; ++i) {
        for (const std::string& spec : opt_values(p, DATA_LOCATION_FLAGS[i])) {
            auto [old_name, new_name] = data_split_rename(spec);
            mesh = meshioplusplus::data_rename(mesh, data_location_of_flag(i), old_name, new_name);
            std::cout << "renamed " << meshioplusplus::data_location_name(data_location_of_flag(i))
                      << " '" << old_name << "' -> '" << new_name << "'\n";
            ++total;
        }
    }
    if (total == 0)
        std::cout << "data rename: nothing to do (pass --point/--cell/--field OLD:NEW)\n";
    write_mesh_cli(p.positionals[1], mesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_data_drop(const std::vector<std::string>& rArgs) {
    auto specs = data_io_specs(true);
    for (const char* loc : DATA_LOCATION_FLAGS)
        specs.push_back({loc, {}, true});
    specs.push_back({"ignore-missing", {}, false});
    auto p = cli_parse(rArgs, specs);
    if (p.positionals.size() != 2)
        throw std::runtime_error("data drop requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    const bool ignore = has_flag(p, "ignore-missing");

    for (int i = 0; i < 3; ++i) {
        if (!has_opt(p, DATA_LOCATION_FLAGS[i]))
            continue;
        const std::vector<std::string> names =
            data_split_names(opt_value(p, DATA_LOCATION_FLAGS[i]));
        if (names.empty())
            continue;
        mesh = meshioplusplus::data_drop(mesh, data_location_of_flag(i), names, ignore);
        std::cout << "dropped " << meshioplusplus::data_location_name(data_location_of_flag(i))
                  << ": ";
        for (std::size_t k = 0; k < names.size(); ++k)
            std::cout << (k ? ", " : "") << names[k];
        std::cout << "\n";
    }
    write_mesh_cli(p.positionals[1], mesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_data_keep(const std::vector<std::string>& rArgs) {
    auto specs = data_io_specs(true);
    for (const char* loc : DATA_LOCATION_FLAGS)
        specs.push_back({loc, {}, true});
    specs.push_back({"ignore-missing", {}, false});
    auto p = cli_parse(rArgs, specs);
    if (p.positionals.size() != 2)
        throw std::runtime_error("data keep requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    const bool ignore = has_flag(p, "ignore-missing");

    for (int i = 0; i < 3; ++i) {
        // A location the user did not name is left alone; naming it with an
        // empty list means "keep nothing there".
        if (!has_opt(p, DATA_LOCATION_FLAGS[i]))
            continue;
        const std::vector<std::string> names =
            data_split_names(opt_value(p, DATA_LOCATION_FLAGS[i]));
        mesh = meshioplusplus::data_keep(mesh, data_location_of_flag(i), names, ignore);
        std::cout << "kept " << meshioplusplus::data_location_name(data_location_of_flag(i))
                  << ": ";
        if (names.empty()) {
            std::cout << "(nothing)";
        } else {
            for (std::size_t k = 0; k < names.size(); ++k)
                std::cout << (k ? ", " : "") << names[k];
        }
        std::cout << "\n";
    }
    write_mesh_cli(p.positionals[1], mesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_data_to_cell(const std::vector<std::string>& rArgs) {
    auto specs = data_io_specs(true);
    specs.push_back({"keys", {}, true});
    specs.push_back({"target-suffix", {}, true});
    auto p = cli_parse(rArgs, specs);
    if (p.positionals.size() != 2)
        throw std::runtime_error("data to-cell requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::DataAverageOptions opts;
    opts.names = data_split_names(opt_value(p, "keys"));
    opts.suffix = opt_value(p, "target-suffix");
    const std::size_t n = opts.names.empty() ? mesh.NumPointData() : opts.names.size();
    Mesh out = meshioplusplus::point_data_to_cell_data(mesh, opts);
    std::cout << "averaged " << n << " point_data array(s) onto the cells\n";
    write_mesh_cli(p.positionals[1], out, opt_value(p, "output-format"));
    return 0;
}

int cmd_data_to_point(const std::vector<std::string>& rArgs) {
    auto specs = data_io_specs(true);
    specs.push_back({"keys", {}, true});
    specs.push_back({"weighted", {}, false});
    specs.push_back({"target-suffix", {}, true});
    auto p = cli_parse(rArgs, specs);
    if (p.positionals.size() != 2)
        throw std::runtime_error("data to-point requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::DataAverageOptions opts;
    opts.names = data_split_names(opt_value(p, "keys"));
    opts.weight = has_flag(p, "weighted") ? meshioplusplus::CellPointWeight::Measure
                                          : meshioplusplus::CellPointWeight::Uniform;
    opts.suffix = opt_value(p, "target-suffix");
    const std::size_t n = opts.names.empty() ? mesh.NumCellData() : opts.names.size();
    Mesh out = meshioplusplus::cell_data_to_point_data(mesh, opts);
    std::cout << "averaged " << n << " cell_data array(s) onto the points ("
              << (has_flag(p, "weighted") ? "measure-weighted" : "unweighted") << ")\n";
    write_mesh_cli(p.positionals[1], out, opt_value(p, "output-format"));
    return 0;
}

int cmd_data_calc(const std::vector<std::string>& rArgs) {
    auto specs = data_io_specs(true);
    for (const char* loc : DATA_LOCATION_FLAGS)
        specs.push_back({loc, {}, true});
    specs.push_back({"overwrite", {}, false});
    auto p = cli_parse(rArgs, specs);
    if (p.positionals.size() != 2)
        throw std::runtime_error("data calc requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    int total = 0;
    for (int i = 0; i < 3; ++i) {
        for (const std::string& spec : opt_values(p, DATA_LOCATION_FLAGS[i])) {
            auto [name, expr] = data_split_assignment(spec);
            meshioplusplus::DataCalcOptions opts;
            opts.location = data_location_of_flag(i);
            opts.output = name;
            opts.overwrite = has_flag(p, "overwrite");
            mesh = meshioplusplus::data_calc(mesh, expr, opts);
            std::cout << "computed " << meshioplusplus::data_location_name(opts.location) << " '"
                      << name << "' = " << expr << "\n";
            ++total;
        }
    }
    if (total == 0)
        std::cout << "data calc: nothing to do (pass --point/--cell/--field 'NAME = EXPR')\n";
    write_mesh_cli(p.positionals[1], mesh, opt_value(p, "output-format"));
    return 0;
}

/// Shared body of `data clamp` and `data normalize`.
int cmd_data_condition_impl(const std::vector<std::string>& rArgs, bool clamp) {
    auto specs = data_io_specs(true);
    for (const char* loc : DATA_LOCATION_FLAGS)
        specs.push_back({loc, {}, true});
    specs.push_back({"magnitude", {}, false});
    specs.push_back({"nan", {}, true});
    specs.push_back({"nan-value", {}, true});
    specs.push_back({"suffix", {}, true});
    if (clamp) {
        specs.push_back({"min", {}, true});
        specs.push_back({"max", {}, true});
    } else {
        specs.push_back({"to", {}, true});
        specs.push_back({"zero-mean", {}, false});
    }
    auto p = cli_parse(rArgs, specs);
    const char* verb = clamp ? "data clamp" : "data normalize";
    if (p.positionals.size() != 2)
        throw std::runtime_error(std::string(verb) + " requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    const bool zero_mean = !clamp && has_flag(p, "zero-mean");
    double lo = 0.0;
    double hi = 1.0;
    if (clamp) {
        if (!has_opt(p, "min") || !has_opt(p, "max"))
            throw std::runtime_error("data clamp requires --min and --max");
        lo = meshioplusplus::detail::stod_c(opt_value(p, "min"));
        hi = meshioplusplus::detail::stod_c(opt_value(p, "max"));
    } else if (!zero_mean) {
        const std::vector<std::string> parts = data_split_names(opt_value(p, "to", "0,1"));
        if (parts.size() != 2)
            throw std::runtime_error("data normalize: --to expects LO,HI");
        lo = meshioplusplus::detail::stod_c(parts[0]);
        hi = meshioplusplus::detail::stod_c(parts[1]);
    }

    int touched = 0;
    for (int i = 0; i < 3; ++i) {
        if (!has_opt(p, DATA_LOCATION_FLAGS[i]))
            continue;
        meshioplusplus::DataConditionOptions opts;
        opts.location = data_location_of_flag(i);
        opts.names = data_split_names(opt_value(p, DATA_LOCATION_FLAGS[i]));
        opts.mode = clamp ? meshioplusplus::ConditionMode::Clamp
                          : (zero_mean ? meshioplusplus::ConditionMode::Standardize
                                       : meshioplusplus::ConditionMode::Normalize);
        opts.scope = has_flag(p, "magnitude") ? meshioplusplus::ConditionScope::Magnitude
                                              : meshioplusplus::ConditionScope::Component;
        opts.lo = lo;
        opts.hi = hi;
        opts.nan_policy = meshioplusplus::nan_policy_from_name(opt_value(p, "nan", "ignore"));
        opts.nan_replacement = meshioplusplus::detail::stod_c(opt_value(p, "nan-value", "0"));
        opts.suffix = opt_value(p, "suffix");
        mesh = meshioplusplus::data_condition(mesh, opts);
        std::cout << (clamp ? "clamped " : "normalized ")
                  << meshioplusplus::data_location_name(opts.location) << " ";
        if (opts.names.empty()) {
            std::cout << "(all)";
        } else {
            for (std::size_t k = 0; k < opts.names.size(); ++k)
                std::cout << (k ? ", " : "") << opts.names[k];
        }
        if (clamp)
            std::cout << " to [" << data_g6(lo) << ", " << data_g6(hi) << "]\n";
        else if (zero_mean)
            std::cout << " to zero mean / unit std\n";
        else
            std::cout << " to [" << data_g6(lo) << ", " << data_g6(hi) << "]\n";
        ++touched;
    }
    if (touched == 0)
        std::cout << verb << ": nothing to do (pass --point/--cell/--field NAME)\n";
    write_mesh_cli(p.positionals[1], mesh, opt_value(p, "output-format"));
    return 0;
}

// `data invariants` derives von Mises / principal / hydrostatic / deviatoric
// fields from a symmetric (6-component) or general 3x3 (9-component) tensor
// array. See doc/tensor_invariants.md.
int cmd_data_invariants(const std::vector<std::string>& rArgs) {
    auto specs = data_io_specs(true);
    specs.push_back({"point", {}, true});
    specs.push_back({"cell", {}, true});
    specs.push_back({"outputs", {}, true});
    specs.push_back({"prefix", {}, true});
    specs.push_back({"suffix", {}, true});
    specs.push_back({"no-overwrite", {}, false});
    auto p = cli_parse(rArgs, specs);
    if (p.positionals.size() != 2)
        throw std::runtime_error("data invariants requires exactly INFILE and OUTFILE");
    if (has_opt(p, "point") == has_opt(p, "cell"))
        throw std::runtime_error(
            "data invariants requires exactly one of --point NAMES or --cell NAMES");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::TensorInvariantsOptions opts;
    const bool cell = has_opt(p, "cell");
    opts.location = cell ? meshioplusplus::DataLocation::Cell : meshioplusplus::DataLocation::Point;
    opts.names = data_split_names(opt_value(p, cell ? "cell" : "point"));
    opts.outputs = has_opt(p, "outputs")
                       ? meshioplusplus::tensor_invariant_from_name(opt_value(p, "outputs"))
                       : meshioplusplus::TensorInvariant::All;
    opts.prefix = opt_value(p, "prefix");
    opts.suffix = opt_value(p, "suffix");
    opts.overwrite = !has_flag(p, "no-overwrite");

    mesh = meshioplusplus::tensor_invariants(mesh, opts);
    std::cout << "computed invariants for " << meshioplusplus::data_location_name(opts.location)
              << " ";
    if (opts.names.empty()) {
        std::cout << "(all tensor-shaped)";
    } else {
        for (std::size_t k = 0; k < opts.names.size(); ++k)
            std::cout << (k ? ", " : "") << opts.names[k];
    }
    std::cout << "\n";
    write_mesh_cli(p.positionals[1], mesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_data_clamp(const std::vector<std::string>& rArgs) {
    return cmd_data_condition_impl(rArgs, /*clamp=*/true);
}

int cmd_data_normalize(const std::vector<std::string>& rArgs) {
    return cmd_data_condition_impl(rArgs, /*clamp=*/false);
}

// `data gradient` is a slight departure from the rest of this group: it is a
// mesh operation (it reads geometry and topology), not one of the data_* family.
// It lives here because it consumes and produces data arrays, which is where a
// user looks for it. See doc/gradient.md.
int cmd_data_gradient(const std::vector<std::string>& rArgs) {
    auto specs = data_io_specs(true);
    specs.push_back({"array", {}, true});
    specs.push_back({"op", {}, true});
    specs.push_back({"method", {}, true});
    specs.push_back({"location", {}, true});
    specs.push_back({"output", {}, true});
    specs.push_back({"component", {}, true});
    specs.push_back({"overwrite", {}, false});
    specs.push_back({"quiet", {"-q"}, false});
    auto p = cli_parse(rArgs, specs);
    if (p.positionals.size() != 2)
        throw std::runtime_error("data gradient requires exactly INFILE and OUTFILE");
    if (!has_opt(p, "array"))
        throw std::runtime_error("data gradient requires --array NAME");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::GradientOptions opts;
    opts.mArrayName = opt_value(p, "array");
    // The defaults here must stay string-identical to the Python CLI's.
    opts.mOperator = meshioplusplus::gradient_operator_from_name(opt_value(p, "op", "gradient"));
    opts.mMethod = meshioplusplus::gradient_method_from_name(opt_value(p, "method", "green-gauss"));
    opts.mLocation = meshioplusplus::data_location_from_name(opt_value(p, "location", "cell"));
    opts.mOutputName = opt_value(p, "output");
    cli_opt_int(p, "component", opts.mComponent);
    opts.mOverwrite = has_flag(p, "overwrite");

    meshioplusplus::GradientResult r = meshioplusplus::gradient(mesh, opts);
    if (!has_flag(p, "quiet")) {
        const std::string name =
            opts.mOutputName.empty()
                ? opts.mArrayName + meshioplusplus::gradient_suffix(opts.mOperator)
                : opts.mOutputName;
        std::cout << "wrote " << meshioplusplus::data_location_name(opts.mLocation) << " '" << name
                  << "' (" << opt_value(p, "method", "green-gauss") << ")\n";
        std::cout << "  cells skipped (NaN):      " << r.mNumSkipped << "\n";
        std::cout << "  cells fell back to GG:    " << r.mNumFallback << "\n";
    }
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

// `data hessian` is `data gradient`'s companion one order further: a
// composition of TWO gradient() calls, not a new kernel. See
// doc/hessian.md.
int cmd_data_hessian(const std::vector<std::string>& rArgs) {
    auto specs = data_io_specs(true);
    specs.push_back({"array", {}, true});
    specs.push_back({"method", {}, true});
    specs.push_back({"location", {}, true});
    specs.push_back({"output", {}, true});
    specs.push_back({"overwrite", {}, false});
    specs.push_back({"quiet", {"-q"}, false});
    auto p = cli_parse(rArgs, specs);
    if (p.positionals.size() != 2)
        throw std::runtime_error("data hessian requires exactly INFILE and OUTFILE");
    if (!has_opt(p, "array"))
        throw std::runtime_error("data hessian requires --array NAME");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::HessianOptions opts;
    opts.mArrayName = opt_value(p, "array");
    // The defaults here must stay string-identical to the Python CLI's.
    opts.mMethod = meshioplusplus::gradient_method_from_name(opt_value(p, "method", "green-gauss"));
    opts.mLocation = meshioplusplus::data_location_from_name(opt_value(p, "location", "cell"));
    opts.mOutputName = opt_value(p, "output");
    opts.mOverwrite = has_flag(p, "overwrite");

    meshioplusplus::HessianResult r = meshioplusplus::hessian(mesh, opts);
    if (!has_flag(p, "quiet")) {
        const std::string name = opts.mOutputName.empty()
                                     ? opts.mArrayName + std::string(meshioplusplus::kHessianSuffix)
                                     : opts.mOutputName;
        std::cout << "wrote " << meshioplusplus::data_location_name(opts.mLocation) << " '" << name
                  << "' (" << opt_value(p, "method", "green-gauss") << ")\n";
        std::cout << "  cells skipped (NaN):      " << r.mNumSkipped << "\n";
        std::cout << "  cells fell back to GG:    " << r.mNumFallback << "\n";
    }
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

// `data integrate` is `data gradient`'s companion the other direction: a
// **mesh** operation (it reads cell measures), living here because it reduces
// data arrays, not because it belongs to the no-geometry data_* bundle. See
// doc/field_integration.md.
int cmd_data_integrate(const std::vector<std::string>& rArgs) {
    auto specs = data_io_specs(false);
    specs.push_back({"array", {}, true});
    specs.push_back({"json", {}, false});
    auto p = cli_parse(rArgs, specs);
    if (p.positionals.size() != 1)
        throw std::runtime_error("data integrate requires exactly INFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::DataIntegrateOptions opts;
    opts.mArrayNames = opt_values(p, "array");
    meshioplusplus::DataIntegrateReport r = meshioplusplus::data_integrate(mesh, opts);

    auto print_region = [](const meshioplusplus::FieldIntegralRegion& reg) {
        const std::string label = reg.mName.empty() ? "(whole mesh)" : reg.mName;
        char line[128];
        std::snprintf(line, sizeof(line), "    %-20s cells=%-6lld skipped=%-4lld", label.c_str(),
                      static_cast<long long>(reg.mNumCells),
                      static_cast<long long>(reg.mNumSkipped));
        std::cout << line << " total=[";
        for (std::size_t k = 0; k < reg.mTotalPerComponent.size(); ++k)
            std::cout << (k ? ", " : "") << data_g6(reg.mTotalPerComponent[k]);
        std::cout << "] mean=[";
        for (std::size_t k = 0; k < reg.mMeanPerComponent.size(); ++k)
            std::cout << (k ? ", " : "") << data_g6(reg.mMeanPerComponent[k]);
        std::cout << "]\n";
    };

    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        auto region = [&](const meshioplusplus::FieldIntegralRegion& reg) {
            auto numbers = [&](const char* pKey, const std::vector<double>& rV) {
                json.Key(pKey);
                json.BeginArray();
                for (double v : rV)
                    json.Number(v);
                json.EndArray();
            };
            json.BeginObject();
            json.Field("name", reg.mName);
            json.Field("num_cells", static_cast<std::int64_t>(reg.mNumCells));
            json.Field("num_skipped", static_cast<std::int64_t>(reg.mNumSkipped));
            numbers("domain_measure_per_component", reg.mDomainMeasurePerComponent);
            numbers("total_per_component", reg.mTotalPerComponent);
            numbers("mean_per_component", reg.mMeanPerComponent);
            json.Key("num_nan_per_component");
            json.BeginArray();
            for (auto v : reg.mNumNanPerComponent)
                json.Int(static_cast<std::int64_t>(v));
            json.EndArray();
            json.EndObject();
        };
        json.BeginArray();
        for (const auto& a : r.mArrays) {
            json.BeginObject();
            json.Field("name", a.mName);
            json.Field("num_components", static_cast<std::int64_t>(a.mNumComponents));
            json.Key("domain");
            region(a.mDomain);
            json.Key("regions");
            json.BeginArray();
            for (const auto& reg : a.mRegions)
                region(reg);
            json.EndArray();
            json.EndObject();
        }
        json.EndArray();
        return 0;
    }

    std::cout << "<meshio++ field integration>\n";
    if (r.mArrays.empty()) {
        std::cout << "  (the mesh carries no cell_data arrays)\n";
        return 0;
    }
    for (const auto& a : r.mArrays) {
        std::cout << "  " << a.mName << " (" << a.mNumComponents << " component(s))\n";
        print_region(a.mDomain);
        for (const auto& reg : a.mRegions)
            print_region(reg);
    }
    return 0;
}

// `data estimate-error` is a slight departure from the rest of this group too,
// for the same reason `data gradient` is: a mesh operation (it reads geometry
// and topology), living here because it consumes and produces data arrays. It
// composes `gradient` with the point<->cell averaging round trip to produce
// the ZZ recovery-based error indicator `refine`'s own `--where` consumes. See
// doc/error.md.
int cmd_data_estimate_error(const std::vector<std::string>& rArgs) {
    auto specs = data_io_specs(true);
    specs.push_back({"array", {}, true});
    specs.push_back({"method", {}, true});
    specs.push_back({"marking", {}, true});
    specs.push_back({"marking-value", {}, true});
    specs.push_back({"output", {}, true});
    specs.push_back({"marked", {}, true});
    specs.push_back({"overwrite", {}, false});
    specs.push_back({"quiet", {"-q"}, false});
    auto p = cli_parse(rArgs, specs);
    if (p.positionals.size() != 2)
        throw std::runtime_error("data estimate-error requires exactly INFILE and OUTFILE");
    if (!has_opt(p, "array"))
        throw std::runtime_error("data estimate-error requires --array NAME");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::ErrorOptions opts;
    opts.mArrayName = opt_value(p, "array");
    // The defaults here must stay string-identical to the Python CLI's.
    opts.mMethod = meshioplusplus::error_method_from_name(opt_value(p, "method", "zz"));
    opts.mMarking = meshioplusplus::error_marking_from_name(opt_value(p, "marking", "none"));
    cli_opt_double(p, "marking-value", opts.mMarkingValue);
    opts.mOutputName = opt_value(p, "output");
    opts.mMarkedName = opt_value(p, "marked");
    opts.mOverwrite = has_flag(p, "overwrite");

    meshioplusplus::ErrorResult r = meshioplusplus::estimate_error(mesh, opts);
    if (!has_flag(p, "quiet")) {
        const std::string name = opts.mOutputName.empty() ? "error:zz" : opts.mOutputName;
        std::cout << "wrote cell_data '" << name << "' (" << opt_value(p, "method", "zz") << ")\n";
        std::cout << "  global error:             " << r.mGlobalError << "\n";
        std::cout << "  cells skipped (NaN):      " << r.mNumSkipped << "\n";
        const std::string marking = opt_value(p, "marking", "none");
        if (marking != "none") {
            const std::string marked_name =
                opts.mMarkedName.empty() ? "error:marked" : opts.mMarkedName;
            std::cout << "  wrote cell_data '" << marked_name << "' (" << marking << ")\n";
            std::cout << "  cells marked:             " << r.mNumMarked << "\n";
        }
    }
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

// `data error-size` follows `data estimate-error`: it turns the per-cell
// indicator that command writes into the per-point size field
// `mesh-cad-surface --background` reads (Zienkiewicz and Zhu 1987, roadmap
// 6.10.2). See doc/error.md.
int cmd_data_error_size(const std::vector<std::string>& rArgs) {
    auto specs = data_io_specs(true);
    specs.push_back({"array", {}, true});
    specs.push_back({"target-error", {}, true});
    specs.push_back({"order", {}, true});
    specs.push_back({"min-size", {}, true});
    specs.push_back({"max-size", {}, true});
    specs.push_back({"output", {}, true});
    specs.push_back({"overwrite", {}, false});
    specs.push_back({"json", {}, false});
    specs.push_back({"quiet", {"-q"}, false});
    auto p = cli_parse(rArgs, specs);
    if (p.positionals.size() != 2)
        throw std::runtime_error("data error-size requires exactly INFILE and OUTFILE");
    if (!has_opt(p, "target-error"))
        throw std::runtime_error("data error-size requires --target-error E");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::ErrorSizeOptions opts;
    // The defaults here must stay string-identical to the Python CLI's.
    opts.mErrorArray = opt_value(p, "array", "error:zz");
    opts.mTargetError = meshioplusplus::detail::stod_c(opt_value(p, "target-error"));
    cli_opt_double(p, "order", opts.mOrder);
    cli_opt_double(p, "min-size", opts.mMinSize);
    cli_opt_double(p, "max-size", opts.mMaxSize);
    opts.mOutputName = opt_value(p, "output", meshioplusplus::kErrorSizeName);
    opts.mOverwrite = has_flag(p, "overwrite");

    meshioplusplus::ErrorSizeResult r = meshioplusplus::error_size(mesh, opts);
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_cells", r.mNumCells);
        json.Field("num_skipped", r.mNumSkipped);
        json.Field("num_clamped", r.mNumClamped);
        json.Field("min_size", r.mMinSize);
        json.Field("max_size", r.mMaxSize);
        json.EndObject();
        std::cout << "\n";
    } else if (!has_flag(p, "quiet")) {
        char lo[32];
        char hi[32];
        meshioplusplus::detail::snprintf_c(lo, sizeof(lo), "%.6g", r.mMinSize);
        meshioplusplus::detail::snprintf_c(hi, sizeof(hi), "%.6g", r.mMaxSize);
        std::cout << "wrote point_data '" << opts.mOutputName << "' (from '" << opts.mErrorArray
                  << "')\n";
        std::cout << "  sizes:                    " << lo << " to " << hi << "\n";
        std::cout << "  cells evaluated:          " << r.mNumCells << "\n";
        std::cout << "  cells skipped:            " << r.mNumSkipped << "\n";
        std::cout << "  sizes clamped:            " << r.mNumClamped << "\n";
    }
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

/// One report counter, printed as an integer when it is one (most are counts;
/// only e.g. Smooth's MaxDisplacement is genuinely fractional).
void pipeline_print_counter(std::ostream& rOut, double value) {
    if (value == std::floor(value) && std::abs(value) < 1e15)
        rOut << static_cast<long long>(value);
    else
        rOut << value;
}

int cmd_pipeline(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(
        rArgs, cli_specs({{{"input", {}, true}, {"output", {}, true}}, report_flag_specs()}));
    if (p.positionals.size() != 1)
        throw std::runtime_error("pipeline requires exactly SETTINGS.json");
    // Needs a build with the JSON parser (-DMESHIOPLUSPLUS_WITH_JSON=ON, the
    // default when the submodule is checked out); otherwise this throws naming
    // the flag -- the view/screenshot contract, the verb always exists.
    // One parse for both document shapes: a sequence document (a glob/list
    // Input, a {step} Output, Mode/Parallel/Workers) runs through the sequence
    // driver, and a plain single-file one takes the physically unchanged
    // v9.11.0 path -- so nobody has to know which kind of document they hold.
    meshioplusplus::SequencePipeline pipeline =
        meshioplusplus::parse_sequence_file(p.positionals[0]);
    if (has_opt(p, "input")) {
        pipeline.mInput.mPaths = {opt_value(p, "input")};
        pipeline.mInput.mPattern.clear();
    }
    cli_opt_string(p, "output", pipeline.mOutput.mPath);
    meshioplusplus::PipelineReport report;
    if (pipeline.mVersion == 2) {
        // Spatial v2 has one current mesh, not an implicit time/branch cross-product.
        auto spatial = meshioplusplus::parse_pipeline_file(p.positionals[0]);
        cli_opt_string(p, "input", spatial.mInput.mPath);
        cli_opt_string(p, "output", spatial.mOutput.mPath);
        report = meshioplusplus::run_pipeline(spatial);
    } else {
        report = meshioplusplus::run_sequence_pipeline(pipeline);
    }

    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Key("steps");
        json.BeginArray();
        for (const auto& step : report.mSteps) {
            json.BeginObject();
            json.Field("op", step.mOp);
            for (const auto& counter : step.mCounters) {
                // A counter is a count unless it has a fractional part.
                const double v = counter.second;
                json.Key(counter.first);
                if (std::isfinite(v) && v == std::floor(v) && std::fabs(v) < 9.0e15)
                    json.Int(static_cast<std::int64_t>(v));
                else
                    json.Number(v);
            }
            json.EndObject();
        }
        json.EndArray();
        json.Key("warnings");
        json.BeginArray();
        for (const auto& warning : report.mWarnings)
            json.String(warning);
        json.EndArray();
        json.EndObject();
    } else if (!has_flag(p, "quiet")) {
        for (std::size_t i = 0; i < report.mSteps.size(); ++i) {
            const auto& step = report.mSteps[i];
            std::cout << "step " << (i + 1) << ": " << step.mOp;
            for (std::size_t c = 0; c < step.mCounters.size(); ++c) {
                std::cout << (c ? ", " : " (") << step.mCounters[c].first << "=";
                pipeline_print_counter(std::cout, step.mCounters[c].second);
                if (c + 1 == step.mCounters.size())
                    std::cout << ")";
            }
            std::cout << "\n";
        }
        for (const auto& warning : report.mWarnings)
            std::cout << "warning: " << warning << "\n";
        std::cout << "wrote " << pipeline.mOutput.mPath << "\n";
    }
    return 0;
}

void print_data_usage(std::ostream& rOut) {
    rOut << "usage: meshioplusplus data <subcommand> [options]\n\n"
            "Operations on a mesh's data arrays (the geometry is never modified).\n\n"
            "subcommands:\n"
            "  info        Summarize every data array (dtype/shape/min/max/mean/NaN)\n"
            "  rename      Rename data arrays (--point OLD:NEW, split on the last ':')\n"
            "  drop        Drop data arrays by name (--point A,B)\n"
            "  keep        Keep only the named data arrays (--point T,p)\n"
            "  to-cell     Average point_data onto the cells\n"
            "  to-point    Average cell_data onto the points (--weighted)\n"
            "  calc        Derive an array from an expression (--point 'n = norm(v)')\n"
            "  clamp       Clamp values into [--min, --max]\n"
            "  normalize   Rescale to --to LO,HI (or --zero-mean)\n"
            "  gradient    Differentiate a point_data field (--array NAME --op "
            "gradient|divergence|curl|vorticity_magnitude|q_criterion|lambda2|strain_rate|"
            "green_lagrange|helicity)\n"
            "  hessian     Second derivative of a scalar point_data field "
            "(--array NAME), gradient's companion one order further\n"
            "  integrate   Cell-measure-weighted total/mean of a cell_data field, "
            "whole mesh and per named Cell region (--array NAME, repeatable)\n"
            "  estimate-error  ZZ recovery-based error indicator (--array NAME "
            "--marking none|absolute|fraction|dorfler)\n"
            "  error-size  Per-point size field from a per-cell error indicator "
            "(--target-error E [--array error:zz] [--order P] [--min-size H] "
            "[--max-size H] [--output size] [--json])\n\n";
}

int cmd_data(const std::vector<std::string>& rArgs) {
    if (rArgs.empty()) {
        print_data_usage(std::cerr);
        return 2;
    }
    const std::string sub = rArgs[0];
    const std::vector<std::string> rest(rArgs.begin() + 1, rArgs.end());
    if (sub == "-h" || sub == "--help") {
        print_data_usage(std::cout);
        return 0;
    }
    if (sub == "info")
        return cmd_data_info(rest);
    if (sub == "rename")
        return cmd_data_rename(rest);
    if (sub == "drop")
        return cmd_data_drop(rest);
    if (sub == "keep")
        return cmd_data_keep(rest);
    if (sub == "to-cell")
        return cmd_data_to_cell(rest);
    if (sub == "to-point")
        return cmd_data_to_point(rest);
    if (sub == "calc")
        return cmd_data_calc(rest);
    if (sub == "clamp")
        return cmd_data_clamp(rest);
    if (sub == "normalize")
        return cmd_data_normalize(rest);
    if (sub == "invariants")
        return cmd_data_invariants(rest);
    if (sub == "gradient")
        return cmd_data_gradient(rest);
    if (sub == "hessian")
        return cmd_data_hessian(rest);
    if (sub == "integrate")
        return cmd_data_integrate(rest);
    if (sub == "estimate-error")
        return cmd_data_estimate_error(rest);
    if (sub == "error-size")
        return cmd_data_error_size(rest);
    std::cerr << "error: unknown data subcommand '" << sub << "'\n\n";
    print_data_usage(std::cerr);
    return 2;
}

int cmd_reorder(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(
        rArgs, cli_specs({io_flag_specs(), {{"method", {"-m"}, true}, {"report", {"-r"}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("reorder requires exactly INFILE and OUTFILE");
    std::string method_name = opt_value(p, "method", "rcm");
    auto method = meshioplusplus::reorder_method_from_name(method_name);
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    std::int64_t before = 0;
    bool report = has_flag(p, "report");
    if (report)
        before = meshioplusplus::compute_bandwidth(mesh);
    auto result = meshioplusplus::reorder(mesh, method);
    if (report) {
        std::int64_t after = meshioplusplus::compute_bandwidth(result.mMesh);
        std::cout << "bandwidth (" << method_name << "): " << before << " -> " << after << "\n";
    }
    write_mesh_cli(p.positionals[1], result.mMesh, opt_value(p, "output-format"));
    return 0;
}

std::string sci3(double v) {
    char buf[32];
    meshioplusplus::detail::snprintf_c(buf, sizeof(buf), "%.3e", v);
    return buf;
}

void print_data_diff(const std::string& rSection, const meshioplusplus::DataDiff& rDd) {
    if (!rDd.mOnlyInA.empty())
        std::cout << rSection << ": only in A: " << join(rDd.mOnlyInA) << "\n";
    if (!rDd.mOnlyInB.empty())
        std::cout << rSection << ": only in B: " << join(rDd.mOnlyInB) << "\n";
    for (const auto& ad : rDd.mShared) {
        if (ad.mShapeMismatch)
            std::cout << rSection << "['" << ad.mName << "']: shape mismatch\n";
        else if (!ad.mExact)
            std::cout << rSection << "['" << ad.mName << "']: max_abs=" << sci3(ad.mMaxAbsError)
                      << " max_rel=" << sci3(ad.mMaxRelError) << " exceeding=" << ad.mNumExceeding
                      << "\n";
    }
}

// `diff --json`: the Python `diff` report (the pybind dict), with `regions`;
// the object is left open so the caller can add `equal`.
void cli_diff_json(meshioplusplus::cli::JsonOut& rJson, const meshioplusplus::DiffReport& rRep) {
    auto array_diff = [&](const meshioplusplus::ArrayDiff& rAd) {
        rJson.BeginObject();
        rJson.Field("name", rAd.mName);
        rJson.Field("shape_mismatch", rAd.mShapeMismatch);
        rJson.Field("size_a", static_cast<std::int64_t>(rAd.mSizeA));
        rJson.Field("size_b", static_cast<std::int64_t>(rAd.mSizeB));
        rJson.Field("max_abs_error", rAd.mMaxAbsError);
        rJson.Field("max_rel_error", rAd.mMaxRelError);
        rJson.Field("worst_index", static_cast<std::int64_t>(rAd.mWorstIndex));
        rJson.Field("num_exceeding", static_cast<std::int64_t>(rAd.mNumExceeding));
        rJson.Field("exact", rAd.mExact);
        rJson.EndObject();
    };
    auto data_diff = [&](const char* pKey, const meshioplusplus::DataDiff& rDd) {
        rJson.Key(pKey);
        rJson.BeginObject();
        cli_names_json(rJson, "only_in_a", rDd.mOnlyInA);
        cli_names_json(rJson, "only_in_b", rDd.mOnlyInB);
        rJson.Key("shared");
        rJson.BeginArray();
        for (const auto& ad : rDd.mShared)
            array_diff(ad);
        rJson.EndArray();
        rJson.EndObject();
    };
    rJson.BeginObject();
    rJson.Field("verdict", meshioplusplus::diff_verdict_name(rRep.mVerdict));
    rJson.Field("unordered", rRep.mUnordered);
    rJson.Field("correspondence_failed", rRep.mCorrespondenceFailed);
    rJson.Field("point_count_mismatch", rRep.mPointCountMismatch);
    rJson.Field("num_points_a", static_cast<std::int64_t>(rRep.mNumPointsA));
    rJson.Field("num_points_b", static_cast<std::int64_t>(rRep.mNumPointsB));
    rJson.Key("points");
    array_diff(rRep.mPoints);
    rJson.Field("block_count_mismatch", rRep.mBlockCountMismatch);
    rJson.Field("num_blocks_a", static_cast<std::int64_t>(rRep.mNumBlocksA));
    rJson.Field("num_blocks_b", static_cast<std::int64_t>(rRep.mNumBlocksB));
    rJson.Key("blocks");
    rJson.BeginArray();
    for (const auto& bd : rRep.mBlocks) {
        rJson.BeginObject();
        rJson.Field("block", static_cast<std::int64_t>(bd.mBlock));
        rJson.Field("type_a", bd.mTypeA);
        rJson.Field("type_b", bd.mTypeB);
        rJson.Field("count_a", static_cast<std::int64_t>(bd.mCountA));
        rJson.Field("count_b", static_cast<std::int64_t>(bd.mCountB));
        rJson.Field("type_mismatch", bd.mTypeMismatch);
        rJson.Field("count_mismatch", bd.mCountMismatch);
        rJson.Field("conn_mismatch_count", static_cast<std::int64_t>(bd.mConnMismatchCount));
        rJson.Key("first_mismatches");
        rJson.BeginArray();
        for (auto f : bd.mFirstMismatches)
            rJson.Int(static_cast<std::int64_t>(f));
        rJson.EndArray();
        rJson.EndObject();
    }
    rJson.EndArray();
    data_diff("point_data", rRep.mPointData);
    data_diff("cell_data", rRep.mCellData);
    data_diff("field_data", rRep.mFieldData);
    rJson.Key("regions");
    rJson.BeginObject();
    cli_names_json(rJson, "only_in_a", rRep.mRegions.mOnlyInA);
    cli_names_json(rJson, "only_in_b", rRep.mRegions.mOnlyInB);
    cli_names_json(rJson, "changed", rRep.mRegions.mChanged);
    rJson.EndObject();
    cli_names_json(rJson, "messages", rRep.mMessages);
}

int cmd_diff(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, {
                                  {"input-format-a", {}, true},
                                  {"input-format-b", {}, true},
                                  {"atol", {}, true},
                                  {"rtol", {}, true},
                                  {"unordered", {}, false},
                                  {"exact", {}, false},
                                  {"quiet", {"-q"}, false},
                                  {"json", {}, false},
                              });
    if (p.positionals.size() != 2)
        throw std::runtime_error("diff requires exactly two mesh files A and B");
    Mesh a = read_mesh_cli(p.positionals[0], opt_value(p, "input-format-a"));
    Mesh b = read_mesh_cli(p.positionals[1], opt_value(p, "input-format-b"));

    meshioplusplus::DiffOptions opts;
    cli_opt_double(p, "atol", opts.atol);
    cli_opt_double(p, "rtol", opts.rtol);
    opts.unordered = has_flag(p, "unordered");
    auto report = meshioplusplus::diff(a, b, opts);
    if (has_flag(p, "json")) {
        const bool equal = report.mVerdict == meshioplusplus::DiffVerdict::Identical ||
                           (report.mVerdict == meshioplusplus::DiffVerdict::EqualWithinTolerance &&
                            !has_flag(p, "exact"));
        meshioplusplus::cli::JsonOut json(std::cout);
        cli_diff_json(json, report);
        // cli_diff_json leaves the object open for the CLI's own key.
        json.Field("equal", equal);
        json.EndObject();
        return equal ? 0 : 1;
    }

    if (!has_flag(p, "quiet")) {
        std::cout << "verdict: " << meshioplusplus::diff_verdict_name(report.mVerdict) << "\n";
        for (const auto& msg : report.mMessages)
            std::cout << "  note: " << msg << "\n";
        if (report.mPointCountMismatch) {
            std::cout << "points: count/dim differ (" << report.mNumPointsA << " vs "
                      << report.mNumPointsB << ")\n";
        } else if (report.mPoints.mShapeMismatch) {
            std::cout << "points: shape mismatch\n";
        } else if (!report.mPoints.mExact) {
            std::cout << "points: max_abs=" << sci3(report.mPoints.mMaxAbsError)
                      << " max_rel=" << sci3(report.mPoints.mMaxRelError)
                      << " exceeding=" << report.mPoints.mNumExceeding
                      << " worst_index=" << report.mPoints.mWorstIndex << "\n";
        }
        if (report.mBlockCountMismatch)
            std::cout << "cells: block count differs (" << report.mNumBlocksA << " vs "
                      << report.mNumBlocksB << ")\n";
        for (const auto& bd : report.mBlocks) {
            if (bd.mTypeMismatch)
                std::cout << "cells[" << bd.mBlock << "]: type " << bd.mTypeA << " vs " << bd.mTypeB
                          << "\n";
            else if (bd.mCountMismatch)
                std::cout << "cells[" << bd.mBlock << "] (" << bd.mTypeA << "): count "
                          << bd.mCountA << " vs " << bd.mCountB << "\n";
            else if (bd.mConnMismatchCount > 0) {
                std::cout << "cells[" << bd.mBlock << "] (" << bd.mTypeA
                          << "): " << bd.mConnMismatchCount << " connectivity mismatch(es)";
                if (!bd.mFirstMismatches.empty()) {
                    std::cout << " [first: ";
                    for (std::size_t i = 0; i < bd.mFirstMismatches.size(); ++i)
                        std::cout << (i ? ", " : "") << bd.mFirstMismatches[i];
                    std::cout << "]";
                }
                std::cout << "\n";
            }
        }
        print_data_diff("point_data", report.mPointData);
        print_data_diff("cell_data", report.mCellData);
        print_data_diff("field_data", report.mFieldData);

        // Named regions (doc/regions.md). This used to be the Python shim's
        // job alone -- sets never reached the C++ core, so the native CLI's
        // diff simply omitted them.
        const meshioplusplus::RegionDiff& rd = report.mRegions;
        if (rd.Differs()) {
            std::cout << "regions:\n";
            if (!rd.mOnlyInA.empty())
                std::cout << "  only in A: " << join(rd.mOnlyInA) << "\n";
            if (!rd.mOnlyInB.empty())
                std::cout << "  only in B: " << join(rd.mOnlyInB) << "\n";
            if (!rd.mChanged.empty())
                std::cout << "  differing membership: " << join(rd.mChanged) << "\n";
        }
    }

    bool exact = has_flag(p, "exact");
    bool equal = report.mVerdict == meshioplusplus::DiffVerdict::Identical ||
                 (report.mVerdict == meshioplusplus::DiffVerdict::EqualWithinTolerance && !exact);
    return equal ? 0 : 1;
}

// `merge-partitions PIECE... OUTFILE` (roadmap 10.4): the pieces of one
// decomposition, halos dropped, merged back by global ids.
int cmd_merge_partitions(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"keep-ghosts", {}, false}, {"quiet", {"-q"}, false}}}));
    if (p.positionals.size() < 2)
        throw std::runtime_error(
            "merge-partitions: need at least one piece and an output file "
            "(e.g. `meshioplusplus merge-partitions p0.vtu p1.vtu out.vtu`)");
    const std::string in_fmt = opt_value(p, "input-format");
    std::vector<Mesh> pieces;
    pieces.reserve(p.positionals.size() - 1);
    for (std::size_t i = 0; i + 1 < p.positionals.size(); ++i)
        pieces.push_back(read_mesh_cli(p.positionals[i], in_fmt));
    std::vector<const Mesh*> ptrs;
    ptrs.reserve(pieces.size());
    for (const Mesh& m : pieces)
        ptrs.push_back(&m);
    meshioplusplus::MergePartitionsOptions options;
    options.mDropGhosts = !has_flag(p, "keep-ghosts");
    meshioplusplus::MergePartitionsResult result = meshioplusplus::merge_partitions(ptrs, options);
    if (!has_flag(p, "quiet")) {
        std::cout << "merged " << result.mNumPieces << " piece(s), dropping "
                  << result.mNumGhostCells << " ghost cell(s)\n";
        std::cout << "  points out: " << result.mMesh.NumPoints() << "\n";
        std::cout << "  cells out:  " << total_cells(result.mMesh) << "\n";
    }
    write_mesh_cli(p.positionals.back(), result.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_merge(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"atol", {}, true},
                                          {"data-policy", {}, true},
                                          {"weld", {}, false},
                                          {"drop-duplicate-cells", {}, false},
                                          {"no-source-tag", {}, false},
                                          {"quiet", {"-q"}, false}}}));
    if (p.positionals.size() < 2)
        throw std::runtime_error(
            "merge: need at least one input mesh and an output file "
            "(e.g. `meshioplusplus merge a.vtu b.vtu out.vtu`)");
    std::string in_fmt = opt_value(p, "input-format");
    std::string out_fmt = opt_value(p, "output-format");
    std::string out_path = p.positionals.back();

    std::vector<Mesh> meshes;
    meshes.reserve(p.positionals.size() - 1);
    for (std::size_t i = 0; i + 1 < p.positionals.size(); ++i)
        meshes.push_back(read_mesh_cli(p.positionals[i], in_fmt));

    std::int64_t total_in_points = 0, total_in_cells = 0;
    for (const auto& m : meshes) {
        total_in_points += static_cast<std::int64_t>(m.NumPoints());
        total_in_cells += total_cells(m);
    }

    meshioplusplus::MergeOptions opts;
    opts.weld = has_flag(p, "weld");
    cli_opt_double(p, "atol", opts.atol);
    opts.source_tag = !has_flag(p, "no-source-tag");
    opts.drop_duplicate_cells = has_flag(p, "drop-duplicate-cells");
    std::string policy = opt_value(p, "data-policy", "intersection");
    if (policy == "fill")
        opts.data_policy = meshioplusplus::MergeDataPolicy::Fill;
    else if (policy == "intersection")
        opts.data_policy = meshioplusplus::MergeDataPolicy::Intersection;
    else
        throw std::runtime_error("merge: --data-policy must be 'intersection' or 'fill'");

    std::vector<const Mesh*> ptrs;
    ptrs.reserve(meshes.size());
    for (const auto& m : meshes)
        ptrs.push_back(&m);
    auto result = meshioplusplus::merge(ptrs, opts);

    std::int64_t out_points = static_cast<std::int64_t>(result.mMesh.NumPoints());
    std::int64_t out_cells = total_cells(result.mMesh);
    if (!has_flag(p, "quiet")) {
        std::cout << "merged " << meshes.size() << " meshes\n";
        std::cout << "  points in:  " << total_in_points << "\n";
        std::cout << "  cells in:   " << total_in_cells << "\n";
        if (opts.weld)
            std::cout << "  points welded: " << (total_in_points - out_points) << "\n";
        std::cout << "  points out: " << out_points << "\n";
        std::cout << "  cells out:  " << out_cells << "\n";
    }
    write_mesh_cli(out_path, result.mMesh, out_fmt);
    return 0;
}

}  // namespace

// The verb dispatch: `kUnknownVerb` when @p rCmd names no verb.
constexpr int kUnknownVerb = -0x7fff;
int cmd_completion(const std::vector<std::string>& rArgs);

// One native CLI verb: its name, its alias (or nullptr), its block of the
// usage text and its handler. The rows are in usage order; print_usage and
// cli_run_verb read this table, and the completion scripts read the usage text.
struct CliVerb {
    const char* mName;
    const char* mAlias;
    const char* mUsage;
    int (*mRun)(const std::vector<std::string>&);
};

const CliVerb kCliVerbs[] = {
    {"convert", "c",
     "  convert (c)             Convert between mesh formats\n"
     "                            --points-only / --arrays a,b narrow what is read\n"
     "                            --time-step=N picks a step of a multi-step file\n"
     "                            --mesh-name=NAME selects a named MED mesh\n"
     "                            --piece=N keeps one piece of a partitioned file\n"
     "                            --lenient skips constructs the reader cannot represent\n"
     "                            --drop-ghosts removes a .pvtu/.pvd halo (vtkGhostType)\n"
     "                            --heal [--sew-tolerance T] heals a STEP/IGES shape\n"
     "                            (ShapeFix, then sewing) before it is read\n"
     "                            --appended writes a .vtu's arrays as raw binary in\n"
     "                            one <AppendedData> section (no base64)\n"
     "                            --compression gzip gzips an OpenFOAM case's files\n"
     "                            'out_*.vtu' (quoted) or repeated --input fans a\n"
     "                            sequence IN; an out_{step}.vtu output fans one OUT\n"
     "                            (--times, --time-from, --sequence/--no-sequence)\n"
     "                            --color-by NAME colours svg/tikz output by a data\n"
     "                            array (--component --cmap --vmin --vmax\n"
     "                            --nan-color --colorbar)\n",
     &cmd_convert},
    {"info", "i", "  info (i)                Print mesh info (--fast summarizes from the header)\n",
     &cmd_info},
    {"ascii", "a", "  ascii (a)               Rewrite a file in its ASCII variant (in place)\n",
     [](const std::vector<std::string>& rArgs) {
         return cmd_ascii_binary(rArgs, /*binary=*/false);
     }},
    {"binary", "b", "  binary (b)              Rewrite a file in its binary variant (in place)\n",
     [](const std::vector<std::string>& rArgs) {
         return cmd_ascii_binary(rArgs, /*binary=*/true);
     }},
    {"compress", nullptr,
     "  compress                Compress a mesh file (in place)\n"
     "                            --codec zlib|lz4|zstd for vti/vtu/vtp\n",
     &cmd_compress},
    {"decompress", nullptr, "  decompress              Decompress a mesh file (in place)\n",
     &cmd_decompress},
    {"quality", "q", "  quality (q)             Print mesh quality metrics\n", &cmd_quality},
    {"check", nullptr,
     "  check                   Quality gate: exit 1 when cells break thresholds\n"
     "                            (--require 'scaled_jacobian >= 0.2; ...', --gate FILE,\n"
     "                            --max-inverted/--max-degenerate; exit 2: not checked)\n",
     &cmd_check},
    {"check-conformity", nullptr,
     "  check-conformity        Hanging nodes, T-junctions, partial overlaps: exit 1 when\n"
     "                            not conforming (INFILE [OUTFILE] --tolerance --json)\n",
     &cmd_check_conformity},
    {"check-tetrahedra", nullptr,
     "  check-tetrahedra        Inverted, degenerate and overlapping tetrahedra: exit 1 when\n"
     "                            any (INFILE --zero-volume-factor --json)\n",
     &cmd_check_tetrahedra},
    {"find-intersections", nullptr,
     "  find-intersections      Self-intersections of a surface, or where two meet\n"
     "                            (--other FILE): exit 1 when any (INFILE [OUTFILE]\n"
     "                            [--segments FILE] [--max-pairs N] --json)\n",
     &cmd_find_intersections},
    {"thickness", nullptr,
     "  thickness               Wall thickness / clearance per facet by a ray:\n"
     "                            INFILE [OUTFILE] [--other FILE]\n"
     "                            [--direction auto|inward|outward]\n"
     "                            [--max-distance D] [--min T] [--json]\n",
     &cmd_thickness},
    {"deviation", nullptr,
     "  deviation               Signed deviation of a scan from a reference:\n"
     "                            SCAN REFERENCE [OUTFILE] [--patch ID]\n"
     "                            [--tolerance T] [--min-share S] [--bins N]\n"
     "                            [--range LO,HI] [--max-normal-angle DEG] [--json]\n",
     &cmd_deviation},
    {"deviation-regions", nullptr,
     "  deviation-regions       Excess / missing-material regions beyond a tolerance:\n"
     "                            INFILE OUTFILE --tolerance T [--field F]\n"
     "                            [--prefix P] [--min-area A] [--json]\n",
     &cmd_deviation_regions},
    {"exaggerate", nullptr,
     "  exaggerate              Points moved along their normals by a scaled deviation:\n"
     "                            INFILE OUTFILE [--field F] [--scale S] [--clamp C]\n"
     "                            [--smooth-fraction F] [--json]\n",
     &cmd_exaggerate},
    {"colorize", nullptr,
     "  colorize                Bake a field into red/green/blue through a colormap:\n"
     "                            INFILE OUTFILE --field F [--cmap NAME] [--vmin V --vmax V]\n"
     "                            [--symmetric] [--steps N] [--nan-color #rrggbb] [--json]\n",
     &cmd_colorize},
    {"curvature", nullptr,
     "  curvature               Per-vertex mean/Gaussian curvature of a surface\n", &cmd_curvature},
    {"normals", nullptr,
     "  normals                 Point/cell normals of a surface, optionally split at creases\n",
     &cmd_normals},
    {"feature-edges", nullptr,
     "  feature-edges           Sharp/open/non-manifold edges of a surface as a line mesh\n",
     &cmd_feature_edges},
    {"segment", nullptr,
     "  segment                 Split a surface into smooth patches (regions)\n", &cmd_segment},
    {"fit-primitives", nullptr,
     "  fit-primitives          Fit a plane/sphere/cylinder/cone/torus to each patch\n",
     &cmd_fit_primitives},
    {"refine-patches", nullptr,
     "  refine-patches          Refine a segmentation until one surface explains each\n"
     "                            patch (variational shape approximation; segments\n"
     "                            first without segment:patch)\n",
     &cmd_refine_patches},
    {"iga-refine", nullptr,
     "  iga-refine              Refine a NURBS model exactly (knot insertion, degree\n"
     "                            elevation); MFEM NURBS, CAD JSON, STEP, IGES\n",
     &cmd_iga_refine},
    {"iga-sample", nullptr, "  iga-sample              Sample a NURBS model into Lagrange cells\n",
     &cmd_iga_sample},
    {"iga-closest-point", nullptr,
     "  iga-closest-point       Closest point of a NURBS patch to query points (JSON)\n",
     &cmd_iga_closest_point},
    {"iga-remove-knots", nullptr,
     "  iga-remove-knots        Remove knots from a NURBS patch within a tolerance\n",
     &cmd_iga_remove_knots},
    {"iga-bezier", nullptr,
     "  iga-bezier              Bezier extraction of a NURBS patch into VTK Bezier cells\n",
     &cmd_iga_bezier},
    {"iga-evaluate", nullptr,
     "  iga-evaluate            Evaluate a NURBS patch at parametric coordinates (JSON)\n",
     &cmd_iga_evaluate},
    {"to-cad", nullptr,
     "  to-cad                  Fitted patches as a STEP solid with analytic and\n"
     "                            freeform B-spline, fillet and thread faces (--cad-json: as\n"
     "                            Kratos CAD JSON too; without OpenCASCADE, analytic\n"
     "                            faces, and B-spline faces in the freeform modes;\n"
     "                            --refine refines the patches first)\n",
     &cmd_to_cad},
    {"region-adjacency", nullptr,
     "  region-adjacency        Shared facets between Cell regions or cell blocks\n",
     &cmd_region_adjacency},
    {"find-interface", nullptr,
     "  find-interface         Match boundary facets of two Cell regions\n", &cmd_find_interface},
    {"contact-pairs", nullptr,
     "  contact-pairs          Project slave Point regions onto master facets\n",
     &cmd_contact_pairs},
    {"split-interface", nullptr, "  split-interface        Split point fans along a Side region\n",
     &cmd_split_interface},
    {"hausdorff", nullptr,
     "  hausdorff               Hausdorff distance between two surfaces\n"
     "                            (--max D: nonzero exit when it is exceeded)\n",
     &cmd_hausdorff},
    {"completion", nullptr,
     "  completion              Print a bash, zsh or fish completion script\n", &cmd_completion},
    {"subdivide-surface", nullptr,
     "  subdivide-surface       Loop or Catmull-Clark subdivision with crease rules\n",
     &cmd_subdivide_surface},
    {"convert-units", nullptr,
     "  convert-units           Convert declared field units to a consistent system\n",
     &cmd_convert_units},
    {"mesh-boolean", nullptr,
     "  mesh-boolean            Union/difference/intersection of two closed surfaces\n",
     &cmd_mesh_boolean},
    {"coordinates", nullptr,
     "  coordinates             Fields in cylindrical/spherical components about an axis,\n"
     "                            or a CRS reprojection (--system crs --target-crs)\n",
     &cmd_coordinates},
    {"hull", nullptr,
     "  hull                    Convex hull of the points (3-D surface or 2-D loop)\n", &cmd_hull},
    {"filter-points", nullptr,
     "  filter-points           Outlier removal and thinning of a point cloud\n",
     &cmd_filter_points},
    {"cast-rays", nullptr, "  cast-rays               The nearest surface hit of a batch of rays\n",
     &cmd_cast_rays},
    {"locate", nullptr, "  locate                  The cell containing each point of a file\n",
     &cmd_locate},
    {"mass", nullptr, "  mass                    Mass, centre of mass and inertia of a body\n",
     &cmd_mass},
    {"point-normals", nullptr,
     "  point-normals           Normals of a point cloud by local plane fits\n",
     &cmd_point_normals},
    {"reconstruct", nullptr,
     "  reconstruct             A triangle surface through an oriented point cloud\n",
     &cmd_reconstruct},
    {"register", nullptr,
     "  register                Rigid registration of one mesh onto another (ICP)\n",
     &cmd_register},
    {"register-landmarks", nullptr,
     "  register-landmarks      The rigid motion laying picked points onto their targets\n",
     &cmd_register_landmarks},
    {"auto-align", nullptr,
     "  auto-align              Pose a scan on its largest flat face, or a cylinder on its axis\n",
     &cmd_auto_align},
    {"symmetry-plane", nullptr,
     "  symmetry-plane          The plane a mesh is most nearly symmetric about\n",
     &cmd_symmetry_plane},
    {"eigenmodes", nullptr,
     "  eigenmodes              Lowest eigenpairs of a surface's Laplace-Beltrami operator\n",
     &cmd_eigenmodes},
    {"morph", nullptr,
     "  morph                   Move the boundary by a displacement, carried into the mesh\n",
     &cmd_morph},
    {"untangle", nullptr,
     "  untangle                Move nodes until no tetrahedron or hexahedron is inverted\n",
     &cmd_untangle},
    {"metric", nullptr,
     "  metric                  Intersect, normalise, clamp and grade metric fields\n",
     &cmd_metric},
    {"delaunay", nullptr,
     "  delaunay                Delaunay triangulation of the points in the x, y plane\n",
     &cmd_delaunay},
    {"geodesic", nullptr,
     "  geodesic                Surface distance from source points (heat method)\n",
     &cmd_geodesic},
    {"streamlines", nullptr,
     "  streamlines             Lines along a point vector field, as a mesh of segments\n",
     &cmd_streamlines},
    {"bake-texture", nullptr,
     "  bake-texture            Bake a point or cell array into a texture through uv\n",
     &cmd_bake_texture},
    {"parameterize", nullptr,
     "  parameterize            A UV atlas of a triangle surface (texture coordinates)\n",
     &cmd_parameterize},
    {"graph", nullptr,
     "  graph                   Write a mesh's node or cell graph as a METIS or Scotch file\n",
     &cmd_graph},
    {"periodic", nullptr,
     "  periodic                Match the nodes of two regions a transform maps together\n",
     &cmd_periodic},
    {"repair", nullptr,
     "  repair                  Fix a surface's orientation, holes and bowties\n", &cmd_repair},
    {"shrinkwrap", nullptr,
     "  shrinkwrap              Project a mesh's points onto a target surface\n", &cmd_shrinkwrap},
    {"sobolev-deform", nullptr,
     "  sobolev-deform          Filter a displacement field and apply it\n", &cmd_sobolev_deform},
    {"extract-surface", "surface",
     "  extract-surface (surface)  Extract the boundary surface/edges\n", &cmd_extract_surface},
    {"detect", nullptr,
     "  detect                  Rank the formats a file could be (certain / likely / guess)\n",
     &cmd_detect},
    {"reorder", nullptr,
     "  reorder                 Renumber nodes/elements (RCM / Morton / Hilbert)\n", &cmd_reorder},
    {"diff", nullptr, "  diff                    Compare two meshes (nonzero exit if different)\n",
     &cmd_diff},
    {"merge", nullptr, "  merge                   Merge two or more meshes into one\n", &cmd_merge},
    {"merge-partitions", nullptr,
     "  merge-partitions        Merge the pieces of a decomposition back into one mesh\n",
     &cmd_merge_partitions},
    {"transform", nullptr,
     "  transform               Affine transform (translate/scale/rotate/matrix/units)\n",
     &cmd_transform},
    {"clean", nullptr, "  clean                   Weld / prune / de-dup a mesh\n", &cmd_clean},
    {"crop", nullptr,
     "  crop                    Subset by bounding box, half-space or a data\n"
     "                            predicate: --bbox / --plane / --where 'N < V'\n",
     &cmd_crop},
    {"select", nullptr,
     "  select                  Write a named point/cell/side region (--name) chosen by\n"
     "                            --box / --plane / --sphere / --where / --quality /\n"
     "                            --component / a patch grown from --seed X,Y,Z\n",
     &cmd_select},
    {"slice", nullptr,
     "  slice                   Planar cross-section (volume->surface, surface->lines)\n",
     &cmd_slice},
    {"clip", nullptr,
     "  clip                    Cut a surface by a plane, keep a side and cap it\n", &cmd_clip},
    {"offset-surface", nullptr,
     "  offset-surface          Move a surface's points along their offset directions\n",
     &cmd_offset_surface},
    {"thicken", nullptr,
     "  thicken                 Turn a surface into a closed shell of a thickness\n", &cmd_thicken},
    {"hollow", nullptr, "  hollow                  Give a closed surface an inner wall\n",
     &cmd_hollow},
    {"profile-solid", nullptr,
     "  profile-solid           Extrude or revolve a sketch into a solid (a CAD provider)\n",
     &cmd_profile_solid},
    {"constrain-primitives", nullptr,
     "  constrain-primitives    Fit related primitives together under control\n",
     &cmd_constrain_primitives},
    {"face-support", nullptr,
     "  face-support            The scan's support of each face of a fitted solid\n",
     &cmd_face_support},
    {"fit-cad-iterate", nullptr,
     "  fit-cad-iterate         Segment, fit and build a solid in rounds towards a target\n",
     &cmd_fit_cad_iterate},
    {"flip-normals", nullptr,
     "  flip-normals            Reverse the winding of every cell, or of a region's\n",
     &cmd_flip_normals},
    {"remove-islands", nullptr,
     "  remove-islands          Drop the small connected components (a scan's crumbs)\n",
     &cmd_remove_islands},
    {"measure", nullptr,
     "  measure                 Elements, dimensions and GD&T tolerances by a JSON spec\n",
     &cmd_measure},
    {"align-datums", nullptr,
     "  align-datums            The 3-2-1 datum alignment of a measured mesh\n", &cmd_align_datums},
    {"step-elements", nullptr,
     "  step-elements           Fitted primitives as exact STEP planes, balls, cylinders, cones, "
     "tori\n",
     &cmd_step_elements},
    {"silhouette", nullptr,
     "  silhouette              The outline of a part along a direction, optionally offset or a "
     "prism\n",
     &cmd_silhouette},
    {"fit-curves", nullptr,
     "  fit-curves              Lines, arcs and circles from chained sections (a sketch)\n",
     &cmd_fit_curves},
    {"sections", nullptr,
     "  sections                Chained line sections of a surface at parallel planes\n",
     &cmd_sections},
    {"generate", nullptr,
     "  generate                Build a mesh from parameters: SHAPE OUTFILE with\n"
     "                            rectangle | box | disk | uv-sphere | icosa-sphere |\n"
     "                            cylinder | reference-triangle | ngon | annulus |\n"
     "                            lshape | plate-with-hole | honeycomb |\n"
     "                            reference-cells | line | circle | helix |\n"
     "                            sphere-points | box-points | tetra-sphere |\n"
     "                            octa-sphere | cube-sphere | geo-sphere | torus |\n"
     "                            moebius | tube | cone | capsule | box-surface |\n"
     "                            platonic | ball | spherical-shell | pipe |\n"
     "                            fichera | solid-torus; --order 2 for curved\n"
     "                            quadratic cells (--complete: full Lagrange),\n"
     "                            3..10 for VTK Lagrange\n",
     &cmd_generate},
    {"voxelize", nullptr,
     "  voxelize                Regular hexahedron grid around a mesh\n"
     "                            exactly one of --resolution/--cell-size;\n"
     "                            --fill all|surface|inside\n",
     &cmd_voxelize},
    {"octree", nullptr,
     "  octree                  Octree / quadtree around a skin, fine only where\n"
     "                            the skin is: --max-level N --balance none|face|full\n"
     "                            --fill all|surface|inside\n",
     &cmd_octree},
    {"octree-mesh", nullptr,
     "  octree-mesh             Volume mesh of a skin's inside on a balanced\n"
     "                            octree: --output castellated|tet|hex\n"
     "                            --min-size H --max-size H [--json]\n",
     &cmd_octree_mesh},
    {"mesh-cad-surface", nullptr,
     "  mesh-cad-surface        Conforming triangle mesh of a CAD model's faces\n"
     "                            (CAD JSON, STEP, IGES): --size H [--deflection D]\n"
     "                            [--min-angle DEG] [--smooth N]\n"
     "                            [--smooth-method laplacian|odt] [--order 1|2|3]\n"
     "                            [--curvature-deviation D] [--cells-across-gaps N]\n"
     "                            [--grading G] [--pole-rings M]\n"
     "                            [--face-sizes K=H,...] [--edge-sizes K=H,...]\n"
     "                            [--background PATH [--background-array NAME]]\n"
     "                            [--metric-background PATH --metric-array NAME\n"
     "                             --metric-error E]\n"
     "                            [--metric mean|varying] [--virtual-edges]\n"
     "                            [--reparam-condition-number K]\n"
     "                            [--no-model-tolerances] [--no-virtual-faces]\n"
     "                            [--lop-corners] [--untangle]\n"
     "                            [--quads none|dominant|all]\n"
     "                            [--quad-pairs matching|greedy]\n"
     "                            [--heal] [--sew-tolerance T]\n"
     "                            [--strict] [--json]\n",
     &cmd_mesh_cad_surface},
    {"boundary-layer", nullptr,
     "  boundary-layer          Prismatic layers grown from a triangle and quad\n"
     "                            surface: --first-height H [--num-layers N]\n"
     "                            [--growth G] [--reverse] [--collision-fraction F]\n"
     "                            [--smooth N] [--max-shrink N]\n"
     "                            [--collapse points|layers] [--normal-smooth N]\n"
     "                            [--no-front-check] [--json]\n",
     &cmd_boundary_layer},
    {"extrude", nullptr,
     "  extrude                 Sweep a surface into a volume (or a curve into a\n"
     "                            surface) along a vector: [--direction=x,y,z]\n"
     "                            [--num-layers N] [--ratio R] [--offsets a,b,..]\n"
     "                            [--record-layers] [--max-cells N] [--json]\n",
     &cmd_extrude},
    {"revolve", nullptr,
     "  revolve                 Sweep a surface (or a curve) around an axis:\n"
     "                            [--axis=x,y,z] [--axis-point=x,y,z]\n"
     "                            [--angle DEG] [--num-layers N] [--tolerance T]\n"
     "                            [--record-layers] [--max-cells N] [--json]\n",
     &cmd_revolve},
    {"mirror", nullptr,
     "  mirror                  Reflect across a plane, cells right side out:\n"
     "                            [--origin=x,y,z] [--normal=x,y,z]\n"
     "                            [--keep-original] [--no-weld] [--tolerance T]\n"
     "                            [--reflect-data] [--json]\n",
     &cmd_mirror},
    {"tetrahedralize", nullptr,
     "  tetrahedralize          Fill a closed triangle surface with tetrahedra,\n"
     "                            its triangles kept (Netgen): [--max-size H]\n"
     "                            [--max-volume V] [--grading G]\n"
     "                            [--optimize-steps N] [--max-cells N]\n"
     "                            [--face-array NAME] [--post-optimize]\n"
     "                            [--backend auto|netgen|octree|tetgen|gmsh|ftetwild]\n"
     "                            [--json]\n",
     &cmd_tetrahedralize},
    {"remesh-quads", nullptr,
     "  remesh-quads            Field-aligned quads from a triangle surface through\n"
     "                            an installed QuadriFlow or Instant Meshes:\n"
     "                            [--faces N] [--backend auto|quadriflow|\n"
     "                            instant_meshes] [--sharp] [--no-boundary]\n"
     "                            [--adaptive] [--dominant] [--seed S]\n"
     "                            [--max-cells N] [--json]\n",
     &cmd_remesh_quads},
    {"cut", nullptr,
     "  cut                     Cut a mesh by level sets (CutCells): the part a\n"
     "                            selection picks: [--level-set NAME]...\n"
     "                            [--plane OX,OY,OZ,NX,NY,NZ]... [--selection EXPR]\n"
     "                            [--cut-only] [--backend auto|lut|quadrays]\n"
     "                            [--degree K] [--triangulate] [--no-parent-ids]\n"
     "                            [--json]\n",
     [](const std::vector<std::string>& rArgs) { return cmd_cut(rArgs, false); }},
    {"cut-quadrature", nullptr,
     "  cut-quadrature          Quadrature points on that part: the options of\n"
     "                            cut, and [--order K]\n",
     [](const std::vector<std::string>& rArgs) { return cmd_cut(rArgs, true); }},
    {"project-to-cad", nullptr,
     "  project-to-cad          Move a mesh's points back onto the CAD faces and\n"
     "                            edges its cells name: INFILE MODEL OUTFILE\n"
     "                            [--face-array NAME] [--edge-array NAME]\n"
     "                            [--max-distance D] [--trim-samples N] [--json]\n",
     &cmd_project_to_cad},
    {"isosurface", nullptr,
     "  isosurface              Level set of a scalar point_data field (contours)\n"
     "                            --array NAME --values v1,v2 [--component I]\n",
     &cmd_isosurface},
    {"sdf", nullptr,
     "  sdf                     Signed distance field: a grid over a surface,\n"
     "                            filled -- --structure voxel|octree\n",
     &cmd_sdf},
    {"split", nullptr,
     "  split                   Partition into multiple files (type/region/regions/component)\n"
     "                            --by regions is one piece per named Cell region\n"
     "                            (not a partition -- overlapping regions overlap)\n",
     &cmd_split},
    {"regions", nullptr,
     "  regions                 List a mesh's named regions (name/kind/dim/tag/entries),\n"
     "                            or edit them into OUTFILE: --union/--intersection/\n"
     "                            --difference OUT=A,B --rename OLD=NEW\n"
     "                            --retag NAME=TAG[:DIM] --delete NAME\n",
     &cmd_regions},
    {"convert-cells", nullptr,
     "  convert-cells           Convert elements (linearize/simplexify/elevate/\n"
     "                            reduce; --order N, --full)\n",
     &cmd_convert_cells},
    {"tessellate", nullptr,
     "  tessellate              Subdivide curved (quadratic) cells onto a reference\n"
     "                            lattice through their own shape functions\n",
     &cmd_tessellate},
    {"subdivide", nullptr,
     "  subdivide               Polyhedrally refine: one polyhedral child per 3D\n"
     "                            cell face, connected to a new interior point\n",
     &cmd_subdivide},
    {"agglomerate", nullptr,
     "  agglomerate             Polyhedrally coarsen: merge groups of cells into\n"
     "                            single larger polyhedral cells\n",
     &cmd_agglomerate},
    {"tet-to-poly", nullptr,
     "  tet-to-poly             Convert a tetrahedral mesh into its polyhedral\n"
     "                            (median) dual: one polyhedron per vertex\n",
     &cmd_tet_to_poly},
    {"poly-to-tet", nullptr,
     "  poly-to-tet             Decompose a polyhedral mesh into tetrahedra\n", &cmd_poly_to_tet},
    {"resample", nullptr,
     "  resample                Resample a sequence onto new times (--times\n"
     "                            START:STOP:STEP | --times-from PATTERN)\n",
     &cmd_resample},
    {"refine", nullptr,
     "  refine                  Subdivide cells into same-type children (all, or a\n"
     "                          selected subset with a conforming closure)\n",
     &cmd_refine},
    {"undo-green", nullptr,
     "  undo-green              Restore a transitional (green) cell to its coarse\n"
     "                            parent: COARSE FINE OUTFILE, or FINE OUTFILE\n",
     &cmd_undo_green},
    {"decimate", nullptr,
     "  decimate                Reduce a surface mesh's face count (QEM edge collapse)\n"
     "                            exactly one of --ratio/--target-faces/--max-error\n",
     &cmd_decimate},
    {"decimate-volume", nullptr,
     "  decimate-volume         Reduce a tet mesh's cell count (QEM tet-edge collapse)\n"
     "                            exactly one of --ratio/--target-cells/--max-error\n",
     &cmd_decimate_volume},
    {"adapt", nullptr,
     "  adapt                   Remesh to a size or a metric with MMG (a build with\n"
     "                            MESHIOPLUSPLUS_WITH_MMG); --hsiz, --size or --metric\n",
     &cmd_adapt},
    {"discretize-levelset", nullptr,
     "  discretize-levelset     Embed a level set conformally and remesh both sides\n"
     "                            with MMG; --level-set NAME, --isovalue, --material\n",
     &cmd_discretize_levelset},
    {"mesh-2d", nullptr,
     "  mesh-2d                 Triangulate the planar domain a line mesh bounds with\n"
     "                            MMG; --hsiz or --size, --hole X,Y (repeatable)\n",
     &cmd_mesh_2d},
    {"move", nullptr,
     "  move                    Move a mesh by a boundary displacement and remesh with\n"
     "                            MMG (needs ELAS); --displacement NAME, --moving REGION\n",
     &cmd_move},
    {"remesh", nullptr,
     "  remesh                  Replace a surface's triangulation with a new,\n"
     "                            well-shaped one (ACVD clustering); --num-clusters\n"
     "                            is required, --metric isotropic|quadric|anisotropic\n",
     &cmd_remesh},
    {"remesh-volume", nullptr,
     "  remesh-volume           Retetrahedralize a volume (or closed surface) by\n"
     "                            isosurface stuffing; --cell-size or --resolution\n"
     "                            is required, --warp-fraction trades boundary\n"
     "                            quality for a small chance of non-manifold edges\n",
     &cmd_remesh_volume},
    {"optimize-volume", nullptr,
     "  optimize-volume         ODT-remesh a tetrahedral mesh: relocate vertices and\n"
     "                            flip connectivity to raise the least dihedral angle\n"
     "                            (--objective worst, the default) or the ODT energy\n",
     &cmd_optimize_volume},
    {"adapt-volume", nullptr,
     "  adapt-volume            Remesh a tetrahedral mesh to a graded size field: collapse,\n"
     "                            split, swap and smooth under a Hausdorff bound\n",
     &cmd_adapt_volume},
    {"partition", nullptr,
     "  partition               Decompose into N balanced parts (SFC / KaHIP)\n"
     "                            OUT pattern needs {part}, or is a .pvtu/.pvtp index\n"
     "                            over every part; --labels-only writes one file\n"
     "                            with the partition:part cell_data instead\n",
     &cmd_partition},
    {"smooth", nullptr,
     "  smooth                  Relax node positions (Laplacian / Taubin / ODT)\n", &cmd_smooth},
    {"interpolate", nullptr,
     "  interpolate             Sample data arrays from a source mesh onto a target\n"
     "                            (nearest / barycentric; --arrays a,b names them)\n",
     &cmd_interpolate},
    {"conservative-interpolate", nullptr,
     "  conservative-interpolate Mass-preserving (overlap-measure weighted) transfer\n"
     "                            from a source mesh onto a target mesh\n",
     &cmd_conservative_interpolate},
    {"stats", nullptr, "  stats                   Print geometric statistics (bbox/area/volume)\n",
     &cmd_stats},
    {"view", nullptr,
     "  view                    Open a mesh in an interactive viewer (--backend\n"
     "                            polyscope|terminal|auto; auto falls back to the\n"
     "                            terminal viewer when built without Polyscope)\n",
     &cmd_view},
    {"screenshot", nullptr, "  screenshot              Render a mesh to a PNG without a window\n",
     &cmd_screenshot},
    {"snapshot", nullptr,
     "  snapshot                Draw a mesh in this terminal (OUT = -) or to a\n"
     "                            .png/.txt/.ansi/.html/.cast file, with no display\n"
     "                            or GPU (--encoding --color-depth --view --edges\n"
     "                            --shading --color-by ...; see doc/tui.md)\n",
     &cmd_snapshot},
    {"tui", nullptr,
     "  tui                     Orbit, zoom and pan a mesh in this terminal: drag or\n"
     "                            arrows to move, wheel or +/- to zoom, ? for help,\n"
     "                            q to quit (takes snapshot's flags; several files or a\n"
     "                            quoted glob make a time series: [ ] step, space plays;\n"
     "                            --compare FILE, --follow, --session FILE; see doc/tui.md)\n",
     &cmd_tui},
    {"data", nullptr,
     "  data <verb>             Inspect / rename / average / compute on data arrays\n", &cmd_data},
    {"pipeline", nullptr,
     "  pipeline                Run a settings.json operation chain (read -> ops ->\n"
     "                          write; see doc/pipeline.md). --input/--output\n"
     "                          override the paths in the file; --json for a\n"
     "                          machine-readable report. A Pattern/Paths Input\n"
     "                          or a {step} Output runs the chain per step over a\n"
     "                          whole transient dataset (see doc/sequences.md)\n",
     &cmd_pipeline},
};

void print_usage(std::ostream& os) {
    os << "usage: meshioplusplus <command> [options]\n"
          "\n"
          "Mesh input/output tools (native C++ CLI, no Python required).\n"
          "\n"
          "commands:\n";
    for (const CliVerb& r_verb : kCliVerbs)
        os << r_verb.mUsage;
    os << "\n"
          "  -v, --version           Display version information\n"
          "  -h, --help              Show this message\n"
          "\n"
          "notes: convert -s/-d converts region-backed point/cell sets and integer data.\n"
          "       view/screenshot need a build with -DMESHIOPLUSPLUS_WITH_POLYSCOPE=ON;\n"
          "       they are listed in every build but otherwise report that.\n";
}

int cli_run_verb(const std::string& cmd, const std::vector<std::string>& rest) {
    for (const CliVerb& r_verb : kCliVerbs)
        if (cmd == r_verb.mName || (r_verb.mAlias && cmd == r_verb.mAlias))
            return r_verb.mRun(rest);
    return kUnknownVerb;
}

// --- shell completions (roadmap 7.6.2) ----------------------------------------

struct CompletionVerb {
    std::string mName;
    std::vector<std::string> mAliases;
    std::vector<std::string> mOptions;
    std::vector<std::string> mSubverbs;
};

// The verbs a usage text lists under @p rSection: lines "  name (alias)   ...".
std::vector<std::pair<std::string, std::string>> completion_listed(const std::string& rText,
                                                                   const std::string& rSection) {
    std::vector<std::pair<std::string, std::string>> out;
    auto in = meshioplusplus::detail::make_classic_istringstream(rText);
    std::string line;
    bool inside = false;
    while (std::getline(in, line)) {
        if (line == rSection) {
            inside = true;
            continue;
        }
        if (!inside)
            continue;
        if (!line.empty() && line[0] != ' ')
            break;
        if (line.size() < 3 || line[0] != ' ' || line[1] != ' ' ||
            !std::islower(static_cast<unsigned char>(line[2])))
            continue;
        std::size_t end = 2;
        while (end < line.size() &&
               (std::islower(static_cast<unsigned char>(line[end])) ||
                std::isdigit(static_cast<unsigned char>(line[end])) || line[end] == '-'))
            ++end;
        std::string alias;
        if (line.compare(end, 2, " (") == 0) {
            const std::size_t close = line.find(')', end);
            if (close != std::string::npos)
                alias = line.substr(end + 2, close - end - 2);
        }
        out.emplace_back(line.substr(2, end - 2), alias);
    }
    return out;
}

// The options of @p rCmd (with @p rArgs, for a group's sub-verb), from the
// table its own `cli_parse` call holds.
std::vector<std::string> completion_options(const std::string& rCmd,
                                            const std::vector<std::string>& rArgs) {
    std::vector<std::string> out;
    meshioplusplus::cli::set_cli_describe(true);
    try {
        cli_run_verb(rCmd, rArgs);
    } catch (const meshioplusplus::cli::cli_describe_request& r) {
        for (const cli_opt_spec& spec : r.specs) {
            out.push_back("--" + spec.canonical);
            for (const std::string& alias : spec.aliases)
                out.push_back(alias);
        }
    } catch (...) {
        // A verb that fails before parsing (a group without its sub-verb) has
        // no options of its own to offer.
    }
    meshioplusplus::cli::set_cli_describe(false);
    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end()), out.end());
    return out;
}

std::vector<CompletionVerb> completion_verbs() {
    auto usage = meshioplusplus::detail::make_classic_ostringstream();
    print_usage(usage);
    std::vector<CompletionVerb> verbs;
    for (const auto& [name, alias] : completion_listed(usage.str(), "commands:")) {
        if (name == "completion")
            continue;  // its shells are written out by cmd_completion itself
        CompletionVerb v;
        v.mName = name;
        if (!alias.empty())
            v.mAliases.push_back(alias);
        if (name == "data") {
            auto sub = meshioplusplus::detail::make_classic_ostringstream();
            print_data_usage(sub);
            for (const auto& entry : completion_listed(sub.str(), "subcommands:")) {
                v.mSubverbs.push_back(entry.first);
                for (const std::string& o : completion_options("data", {entry.first}))
                    v.mOptions.push_back(o);
            }
            std::sort(v.mOptions.begin(), v.mOptions.end());
            v.mOptions.erase(std::unique(v.mOptions.begin(), v.mOptions.end()), v.mOptions.end());
        } else {
            v.mOptions = completion_options(name, {});
        }
        verbs.push_back(std::move(v));
    }
    return verbs;
}

std::string completion_join(const std::vector<std::string>& rItems) {
    std::string out;
    for (const std::string& item : rItems)
        out += (out.empty() ? "" : " ") + item;
    return out;
}

// `meshioplusplus completion bash|zsh|fish`: a script the shell sources.
int cmd_completion(const std::vector<std::string>& rArgs) {
    if (rArgs.size() != 1 || (rArgs[0] != "bash" && rArgs[0] != "zsh" && rArgs[0] != "fish"))
        throw std::runtime_error("completion requires one of: bash, zsh, fish");
    const std::string& shell = rArgs[0];
    const std::vector<CompletionVerb> verbs = completion_verbs();
    std::vector<std::string> names;
    for (const CompletionVerb& v : verbs) {
        names.push_back(v.mName);
        names.insert(names.end(), v.mAliases.begin(), v.mAliases.end());
    }
    names.push_back("completion");
    std::ostream& o = std::cout;
    const std::string prog = "meshioplusplus";
    if (shell == "bash") {
        o << "# bash completion for " << prog << " (meshioplusplus completion bash)\n"
          << "_meshioplusplus() {\n"
          << "    local cur=\"${COMP_WORDS[COMP_CWORD]}\" opts=\"\" subs=\"\"\n"
          << "    if [ \"$COMP_CWORD\" -eq 1 ]; then\n"
          << "        COMPREPLY=($(compgen -W \"" << completion_join(names) << "\" -- \"$cur\"))\n"
          << "        return\n"
          << "    fi\n"
          << "    case \"${COMP_WORDS[1]}\" in\n";
        for (const CompletionVerb& v : verbs) {
            std::string pattern = v.mName;
            for (const std::string& a : v.mAliases)
                pattern += "|" + a;
            o << "        " << pattern << ") opts=\"" << completion_join(v.mOptions) << "\" subs=\""
              << completion_join(v.mSubverbs) << "\";;\n";
        }
        o << "        completion) subs=\"bash zsh fish\";;\n"
          << "    esac\n"
          << "    if [ \"$COMP_CWORD\" -eq 2 ] && [ -n \"$subs\" ]; then\n"
          << "        COMPREPLY=($(compgen -W \"$subs\" -- \"$cur\"))\n"
          << "    elif [[ \"$cur\" == -* ]]; then\n"
          << "        COMPREPLY=($(compgen -W \"$opts\" -- \"$cur\"))\n"
          << "    else\n"
          << "        COMPREPLY=($(compgen -f -- \"$cur\"))\n"
          << "    fi\n"
          << "}\n"
          << "complete -o filenames -F _meshioplusplus " << prog << "\n";
    } else if (shell == "zsh") {
        o << "#compdef " << prog << "\n"
          << "# zsh completion for " << prog << " (meshioplusplus completion zsh)\n"
          << "_meshioplusplus() {\n"
          << "    local -a opts subs\n"
          << "    if (( CURRENT == 2 )); then\n"
          << "        compadd -- " << completion_join(names) << "\n"
          << "        return\n"
          << "    fi\n"
          << "    case $words[2] in\n";
        for (const CompletionVerb& v : verbs) {
            std::string pattern = v.mName;
            for (const std::string& a : v.mAliases)
                pattern += "|" + a;
            o << "        " << pattern << ") opts=(" << completion_join(v.mOptions) << ") subs=("
              << completion_join(v.mSubverbs) << ");;\n";
        }
        o << "        completion) subs=(bash zsh fish);;\n"
          << "    esac\n"
          << "    if (( CURRENT == 3 )) && (( ${#subs} )); then\n"
          << "        compadd -- $subs\n"
          << "    elif [[ $PREFIX == -* ]]; then\n"
          << "        compadd -- $opts\n"
          << "    else\n"
          << "        _files\n"
          << "    fi\n"
          << "}\n"
          << "compdef _meshioplusplus " << prog << "\n";
    } else {
        o << "# fish completion for " << prog << " (meshioplusplus completion fish)\n"
          << "complete -c " << prog << " -f\n"
          << "complete -c " << prog << " -n __fish_use_subcommand -a '" << completion_join(names)
          << "'\n";
        for (const CompletionVerb& v : verbs) {
            std::string seen = v.mName;
            for (const std::string& a : v.mAliases)
                seen += " " + a;
            if (!v.mSubverbs.empty())
                o << "complete -c " << prog << " -n '__fish_seen_subcommand_from " << seen
                  << "' -a '" << completion_join(v.mSubverbs) << "'\n";
            for (const std::string& opt : v.mOptions) {
                o << "complete -c " << prog << " -n '__fish_seen_subcommand_from " << seen << "' ";
                if (opt.rfind("--", 0) == 0)
                    o << "-l " << opt.substr(2);
                else if (opt.size() == 2)
                    o << "-s " << opt.substr(1);
                else
                    o << "-o " << opt.substr(1);
                o << "\n";
            }
            o << "complete -c " << prog << " -n '__fish_seen_subcommand_from " << seen << "' -F\n";
        }
        o << "complete -c " << prog
          << " -n '__fish_seen_subcommand_from completion' -a 'bash zsh fish'\n";
    }
    return 0;
}

int main(int argc, char** argv) {
    std::vector<std::string> args(argv + (argc > 0 ? 1 : 0), argv + argc);

    if (args.empty()) {
        print_usage(std::cerr);
        return 2;
    }
    std::string cmd = args[0];
    std::vector<std::string> rest(args.begin() + 1, args.end());

    if (cmd == "-v" || cmd == "--version") {
        std::cout << kVersionText << "\n";
        // The backends this run has: built in, or loaded from a plugin
        // (MESHIOPLUSPLUS_PLUGIN_PATH, see doc/cli.md).
        const auto yes_no = [](bool Has) { return Has ? "yes" : "no"; };
        std::cout << "providers: OpenCASCADE " << yes_no(meshioplusplus::cad_read_has_occt())
                  << ", Netgen " << yes_no(meshioplusplus::tetrahedralize_has_netgen()) << ", MMG "
                  << yes_no(meshioplusplus::mmg_available()) << "\n";
        std::string meshers;
        for (const std::string& r_name : meshioplusplus::tetrahedralize_backends())
            meshers += (meshers.empty() ? "" : ", ") + r_name;
        std::cout << "tetrahedralize backends: auto, " << meshers << "\n";
        std::string quads;
        for (const std::string& r_name : meshioplusplus::remesh_quads_backends())
            quads += (quads.empty() ? "" : ", ") + r_name;
        std::cout << "quad remeshers: " << (quads.empty() ? std::string("none") : quads) << "\n";
        return 0;
    }
    if (cmd == "-h" || cmd == "--help") {
        print_usage(std::cout);
        return 0;
    }

    try {
        const int rc = cli_run_verb(cmd, rest);
        if (rc != kUnknownVerb)
            return rc;
    } catch (const std::exception& e) {
        std::cerr << "error: " << e.what() << "\n";
        return 1;
    }

    std::cerr << "error: unknown command '" << cmd << "'\n\n";
    print_usage(std::cerr);
    return 2;
}
