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
// Shared declarations for the split native CLI translation units (roadmap 3.24.1).
#ifndef MESHIOPLUSPLUS_CLI_INTERNAL_HPP
#define MESHIOPLUSPLUS_CLI_INTERNAL_HPP

// System includes
#include <algorithm>
#include <cctype>
#include <cmath>
#include <numbers>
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

#include "terminal.hpp"
#include "view_payload.hpp"
#include "viewers.hpp"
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
#include "meshioplusplus/operations/adapt_surface.hpp"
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
#include "meshioplusplus/operations/diagnose.hpp"
#include "meshioplusplus/operations/split_non_manifold.hpp"
#include "meshioplusplus/operations/fill_holes.hpp"
#include "meshioplusplus/operations/fix_cell_orientation.hpp"
#include "meshioplusplus/operations/stitch.hpp"
#include "meshioplusplus/operations/remove_degenerate_faces.hpp"
#include "meshioplusplus/operations/resolve_self_intersections.hpp"
#include "meshioplusplus/operations/wrap.hpp"
#include "meshioplusplus/operations/repair_ladder.hpp"
#include "meshioplusplus/operations/check_tetrahedra.hpp"
#include "meshioplusplus/operations/find_intersections.hpp"
#include "meshioplusplus/operations/thickness.hpp"
#include "meshioplusplus/operations/tile.hpp"
#include "meshioplusplus/operations/deviation.hpp"
#include "meshioplusplus/operations/colorize.hpp"
#include "meshioplusplus/operations/feature_edges.hpp"
#include "meshioplusplus/operations/fit_cad.hpp"
#include "meshioplusplus/providers.hpp"
#include "meshioplusplus/formats/cad_json.hpp"
#include "meshioplusplus/formats/iges.hpp"
#include "meshioplusplus/formats/openscad.hpp"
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
#include "meshioplusplus/operations/recognize_holes.hpp"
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
#include "meshioplusplus/operations/deform_arap.hpp"
#include "meshioplusplus/operations/deform_cage.hpp"
#include "meshioplusplus/operations/untangle.hpp"
#include "meshioplusplus/operations/metric.hpp"
#include "meshioplusplus/operations/geodesic.hpp"
#include "meshioplusplus/operations/streamlines.hpp"
#include "meshioplusplus/operations/parameterize.hpp"
#include "meshioplusplus/operations/periodic.hpp"
#include "meshioplusplus/operations/quality_gate.hpp"
#include "meshioplusplus/operations/region_ops.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/mcp.hpp"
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

namespace meshioplusplus::cli_verbs {

using meshioplusplus::DType;
using meshioplusplus::Mesh;
using meshioplusplus::NDArray;
using meshioplusplus::ReadError;
using meshioplusplus::WriteError;

using meshioplusplus::cli::cli_color_depth;
using meshioplusplus::cli::cli_color_values;
using meshioplusplus::cli::cli_parse;
using meshioplusplus::cli::cli_render_options;
using meshioplusplus::cli::cli_specs;
using meshioplusplus::cli::cli_text_encoding;
using meshioplusplus::cli::CliOptSpec;
using meshioplusplus::cli::CliParsed;
using meshioplusplus::cli::color_flag_specs;
using meshioplusplus::cli::has_flag;
using meshioplusplus::cli::has_opt;
using meshioplusplus::cli::input_flag_specs;
using meshioplusplus::cli::io_flag_specs;
using meshioplusplus::cli::opt_value;
using meshioplusplus::cli::opt_values;
using meshioplusplus::cli::render_flag_specs;
using meshioplusplus::cli::report_flag_specs;

inline const char* kVersionText = "meshio++ " MESHIOPLUSPLUS_CLI_VERSION
                                  " [C++ native]\n"
                                  "Copyright (c) 2015-2021 Nico Schlomer et al. (as meshio)\n"
                                  "Copyright (c) 2025 Vicente Mataix Ferrandiz\n"
                                  "Copyright (c) 2026 the meshio++ contributors";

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

template <class T>
void cli_opt_double(const CliParsed& rP, const char* pName, T& rOut) {
    if (has_opt(rP, pName))
        rOut = meshioplusplus::detail::stod_c(opt_value(rP, pName));
}
template <class T>
void cli_opt_int64(const CliParsed& rP, const char* pName, T& rOut) {
    if (has_opt(rP, pName))
        rOut = static_cast<T>(std::stoll(opt_value(rP, pName)));
}
template <class T>
void cli_opt_int(const CliParsed& rP, const char* pName, T& rOut) {
    if (has_opt(rP, pName))
        rOut = std::stoi(opt_value(rP, pName));
}
template <class T>
void cli_opt_string(const CliParsed& rP, const char* pName, T& rOut) {
    if (has_opt(rP, pName))
        rOut = opt_value(rP, pName);
}

std::vector<double> parse_doubles(const std::string& rText);

template <class TOptions>
void cli_grid_bounds(const CliParsed& rP, const char* pVerb, TOptions& rOptions) {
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

std::string compiled_out_hint(const std::string& rFormat);
Mesh read_mesh_cli(const std::string& rPath, const std::string& rFormat,
                   const meshioplusplus::ReadOptions& rOpts = {});
void write_mesh_cli(const std::string& rPath, const Mesh& rMesh, const std::string& rFormat);
bool write_binary_variant(const std::string& rPath, const Mesh& rMesh, const std::string& rFormat,
                          bool binary, const std::string& rFloatFmt);
void write_pcd_in_place(const std::string& rPath, const Mesh& rMesh, meshioplusplus::PcdData data);
bool cli_is_colorable_format(const std::string& rFormat);
bool write_colored_variant(const std::string& rPath, const Mesh& rMesh, const std::string& rFormat,
                           const std::string& rColorBy, const std::optional<int>& rComponent,
                           const std::string& rCmap, const std::optional<double>& rVMin,
                           const std::optional<double>& rVMax, const std::string& rNanColor,
                           bool colorbar);
std::string file_size_mb(const std::string& rPath);
std::string join(const std::vector<std::string>& rNames);
std::vector<std::string> data_split_names(const std::string& rValue);
void cli_regions_json(meshioplusplus::cli::JsonOut& rJson, const std::string& rName,
                      meshioplusplus::RegionKind Kind, int Dim, std::int64_t Tag,
                      std::size_t NumEntries);
void cli_print_warnings(std::ostream& rOs, const char* pPrefix,
                        const std::vector<std::string>& rWarnings);
void cli_names_json(meshioplusplus::cli::JsonOut& rJson, const char* pKey,
                    const std::vector<std::string>& rNames);
void cli_adapt_volume_json(meshioplusplus::cli::JsonOut& rJson,
                           const meshioplusplus::AdaptVolumeResult& rR);
void cli_matrix_json(meshioplusplus::cli::JsonOut& rJson, const char* pKey,
                     const std::array<double, 16>& rM);
void cli_numbers_json(meshioplusplus::cli::JsonOut& rJson, const char* pKey,
                      const std::vector<double>& rV);
void cli_symmetry_json(meshioplusplus::cli::JsonOut& rJson,
                       const meshioplusplus::SymmetryPlaneResult& rR);
void cli_metadata_json(meshioplusplus::cli::JsonOut& rJson,
                       const meshioplusplus::MeshMetadata& rMeta);
void cli_mesh_summary_json(meshioplusplus::cli::JsonOut& rJson, const Mesh& rMesh);
int convert_sequence(const CliParsed& rParsed, const std::string& rInfile,
                     const std::string& rOutfile, const std::string& rInFmt,
                     const std::string& rOutFmt, const meshioplusplus::ReadOptions& rOpts,
                     bool Ascii, bool Appended, const std::string& rFloatFmt,
                     const std::vector<std::string>& rExtraInputs);
meshioplusplus::CadReadOptions cli_cad_read_options(const CliParsed& rP);
// Cross-unit verb helpers
std::string stats_g6(double v);
std::vector<double> cli_numbers(const std::string& rText, std::size_t Count, const char* pFlag);
std::vector<std::array<double, 3>> cli_triples(const std::string& rText, const char* pWhat);
std::array<double, 3> cli_vec3(const CliParsed& rP, const char* pName, const char* pVerb,
                               const std::array<double, 3>& rDefault);
std::array<double, 3> cli_vec3(const CliParsed& rP, const char* pName, const char* pVerb);
meshioplusplus::SegmentMethod cli_segment_method(const std::string& rName, const char* pCommand);
std::uint32_t cli_fit_types(const std::string& rList, const char* pCommand);
std::uint64_t cli_ransac_seed(const std::string& rText, const char* pCommand);
void cli_fitted_primitive(const Mesh& rMesh, std::int64_t Patch, std::int64_t& rType,
                          std::array<double, 3>& rAxis, std::array<double, 3>& rOrigin,
                          double& rParam);
std::int64_t total_cells(const Mesh& rMesh);
std::string refine_trim(const std::string& rText);
std::vector<std::int64_t> refine_parse_int64s(const std::string& rText);
void cli_print_regions_json(meshioplusplus::cli::JsonOut& rJson, const Mesh& rMesh);
void cli_quality_gate_json(meshioplusplus::cli::JsonOut& rJson,
                           const meshioplusplus::QualityGateResult& rRep);
void print_data_usage(std::ostream& rOut);
meshioplusplus::PrimitiveRelation cli_relation(const std::string& rText);

struct CliIgaModel {
    std::string mFormat;
    std::optional<meshioplusplus::NurbsInfo> mNurbs;
    std::optional<meshioplusplus::BrepInfo> mBrep;
    Mesh mMesh;
};
CliIgaModel cli_iga_read(const std::string& rPath, const std::string& rFormat,
                         const meshioplusplus::CadReadOptions& rCad = {});

// Verb entry points
int cmd_convert(const std::vector<std::string>& rArgs);
int cmd_detect(const std::vector<std::string>& rArgs);
int cmd_info(const std::vector<std::string>& rArgs);
int cmd_regions(const std::vector<std::string>& rArgs);
int cmd_ascii_binary(const std::vector<std::string>& rArgs, bool binary);
int cmd_compress(const std::vector<std::string>& rArgs);
int cmd_decompress(const std::vector<std::string>& rArgs);
int cmd_quality(const std::vector<std::string>& rArgs);
int cmd_curvature(const std::vector<std::string>& rArgs);
int cmd_normals(const std::vector<std::string>& rArgs);
int cmd_check(const std::vector<std::string>& rArgs);
int cmd_check_conformity(const std::vector<std::string>& rArgs);
int cmd_diagnose(const std::vector<std::string>& rArgs);
int cmd_check_tetrahedra(const std::vector<std::string>& rArgs);
int cmd_find_intersections(const std::vector<std::string>& rArgs);
int cmd_thickness(const std::vector<std::string>& rArgs);
int cmd_deviation(const std::vector<std::string>& rArgs);
int cmd_deviation_regions(const std::vector<std::string>& rArgs);
int cmd_exaggerate(const std::vector<std::string>& rArgs);
int cmd_colorize(const std::vector<std::string>& rArgs);
int cmd_feature_edges(const std::vector<std::string>& rArgs);
int cmd_segment(const std::vector<std::string>& rArgs);
int cmd_fit_primitives(const std::vector<std::string>& rArgs);
int cmd_iga_refine(const std::vector<std::string>& rArgs);
int cmd_iga_sample(const std::vector<std::string>& rArgs);
int cmd_iga_closest_point(const std::vector<std::string>& rArgs);
int cmd_iga_remove_knots(const std::vector<std::string>& rArgs);
int cmd_iga_bezier(const std::vector<std::string>& rArgs);
int cmd_mesh_cad_surface(const std::vector<std::string>& rArgs);
int cmd_iga_evaluate(const std::vector<std::string>& rArgs);
int cmd_refine_patches(const std::vector<std::string>& rArgs);
int cmd_to_cad(const std::vector<std::string>& rArgs);
int cmd_region_adjacency(const std::vector<std::string>& rArgs);
int cmd_find_interface(const std::vector<std::string>& rArgs);
int cmd_contact_pairs(const std::vector<std::string>& rArgs);
int cmd_split_interface(const std::vector<std::string>& rArgs);
int cmd_hausdorff(const std::vector<std::string>& rArgs);
int cmd_metric(const std::vector<std::string>& rArgs);
int cmd_error_metric(const std::vector<std::string>& rArgs);
int cmd_vortex_criteria(const std::vector<std::string>& rArgs);
int cmd_vector_field_topology(const std::vector<std::string>& rArgs);
int cmd_helmholtz_hodge(const std::vector<std::string>& rArgs);
int cmd_pod(const std::vector<std::string>& rArgs);
int cmd_dmd(const std::vector<std::string>& rArgs);
int cmd_untangle(const std::vector<std::string>& rArgs);
int cmd_morph(const std::vector<std::string>& rArgs);
int cmd_deform_arap(const std::vector<std::string>& rArgs);
int cmd_deform_cage(const std::vector<std::string>& rArgs);
int cmd_eigenmodes(const std::vector<std::string>& rArgs);
int cmd_register(const std::vector<std::string>& rArgs);
int cmd_register_landmarks(const std::vector<std::string>& rArgs);
int cmd_auto_align(const std::vector<std::string>& rArgs);
int cmd_symmetry_plane(const std::vector<std::string>& rArgs);
int cmd_filter_points(const std::vector<std::string>& rArgs);
int cmd_cast_rays(const std::vector<std::string>& rArgs);
int cmd_locate(const std::vector<std::string>& rArgs);
int cmd_mass(const std::vector<std::string>& rArgs);
int cmd_point_normals(const std::vector<std::string>& rArgs);
int cmd_reconstruct(const std::vector<std::string>& rArgs);
int cmd_hull(const std::vector<std::string>& rArgs);
int cmd_delaunay(const std::vector<std::string>& rArgs);
int cmd_delaunay_3d(const std::vector<std::string>& rArgs);
int cmd_subdivide_surface(const std::vector<std::string>& rArgs);
int cmd_convert_units(const std::vector<std::string>& rArgs);
int cmd_mesh_boolean(const std::vector<std::string>& rArgs);
int cmd_coordinates(const std::vector<std::string>& rArgs);
int cmd_geodesic(const std::vector<std::string>& rArgs);
int cmd_streamlines(const std::vector<std::string>& rArgs);
int cmd_bake_texture(const std::vector<std::string>& rArgs);
int cmd_parameterize(const std::vector<std::string>& rArgs);
int cmd_graph(const std::vector<std::string>& rArgs);
int cmd_periodic(const std::vector<std::string>& rArgs);
int cmd_repair(const std::vector<std::string>& rArgs);
int cmd_split_non_manifold(const std::vector<std::string>& rArgs);
int cmd_fill_holes(const std::vector<std::string>& rArgs);
int cmd_fix_cell_orientation(const std::vector<std::string>& rArgs);
int cmd_stitch(const std::vector<std::string>& rArgs);
int cmd_remove_degenerate_faces(const std::vector<std::string>& rArgs);
int cmd_resolve_self_intersections(const std::vector<std::string>& rArgs);
int cmd_wrap(const std::vector<std::string>& rArgs);
int cmd_repair_ladder(const std::vector<std::string>& rArgs);
int cmd_shrinkwrap(const std::vector<std::string>& rArgs);
int cmd_sobolev_deform(const std::vector<std::string>& rArgs);
int cmd_extract_surface(const std::vector<std::string>& rArgs);
int cmd_transform(const std::vector<std::string>& rArgs);
int cmd_clean(const std::vector<std::string>& rArgs);
int cmd_crop(const std::vector<std::string>& rArgs);
int cmd_select(const std::vector<std::string>& rArgs);
int cmd_slice(const std::vector<std::string>& rArgs);
int cmd_clip(const std::vector<std::string>& rArgs);
int cmd_flip_normals(const std::vector<std::string>& rArgs);
int cmd_remove_islands(const std::vector<std::string>& rArgs);
int cmd_offset_kind(const std::vector<std::string>& rArgs, const std::string& rKind);
int cmd_offset_surface(const std::vector<std::string>& rArgs);
int cmd_thicken(const std::vector<std::string>& rArgs);
int cmd_hollow(const std::vector<std::string>& rArgs);
int cmd_profile_solid(const std::vector<std::string>& rArgs);
int cmd_constrain_primitives(const std::vector<std::string>& rArgs);
int cmd_recognize_holes(const std::vector<std::string>& rArgs);
int cmd_face_support(const std::vector<std::string>& rArgs);
int cmd_fit_cad_iterate(const std::vector<std::string>& rArgs);
int cmd_measure(const std::vector<std::string>& rArgs);
int cmd_align_datums(const std::vector<std::string>& rArgs);
int cmd_step_elements(const std::vector<std::string>& rArgs);
int cmd_tile(const std::vector<std::string>& rArgs);
int cmd_silhouette(const std::vector<std::string>& rArgs);
int cmd_fit_curves(const std::vector<std::string>& rArgs);
int cmd_sections(const std::vector<std::string>& rArgs);
int cmd_voxelize(const std::vector<std::string>& rArgs);
int cmd_generate(const std::vector<std::string>& rArgs);
int cmd_octree(const std::vector<std::string>& rArgs);
int cmd_octree_mesh(const std::vector<std::string>& rArgs);
int cmd_sdf(const std::vector<std::string>& rArgs);
int cmd_isosurface(const std::vector<std::string>& rArgs);
int cmd_split(const std::vector<std::string>& rArgs);
int cmd_convert_cells(const std::vector<std::string>& rArgs);
int cmd_tessellate(const std::vector<std::string>& rArgs);
int cmd_subdivide(const std::vector<std::string>& rArgs);
int cmd_agglomerate(const std::vector<std::string>& rArgs);
int cmd_tet_to_poly(const std::vector<std::string>& rArgs);
int cmd_poly_to_tet(const std::vector<std::string>& rArgs);
int cmd_resample(const std::vector<std::string>& rArgs);
int cmd_refine(const std::vector<std::string>& rArgs);
int cmd_boundary_layer(const std::vector<std::string>& rArgs);
int cmd_extrude(const std::vector<std::string>& rArgs);
int cmd_check_curved_jacobian(const std::vector<std::string>& rArgs);
int cmd_untangle_curved(const std::vector<std::string>& rArgs);
int cmd_sweep_path(const std::vector<std::string>& rArgs);
int cmd_loft(const std::vector<std::string>& rArgs);
int cmd_sweep_hex(const std::vector<std::string>& rArgs);
int cmd_clean_quads(const std::vector<std::string>& rArgs);
int cmd_pillow_hex(const std::vector<std::string>& rArgs);
int cmd_revolve(const std::vector<std::string>& rArgs);
int cmd_mirror(const std::vector<std::string>& rArgs);
int cmd_tetrahedralize(const std::vector<std::string>& rArgs);
int cmd_remesh_quads(const std::vector<std::string>& rArgs);
int cmd_cut(const std::vector<std::string>& rArgs, bool Quadrature);
int cmd_project_to_cad(const std::vector<std::string>& rArgs);
int cmd_undo_green(const std::vector<std::string>& rArgs);
int cmd_decimate(const std::vector<std::string>& rArgs);
int cmd_decimate_volume(const std::vector<std::string>& rArgs);
int cmd_adapt(const std::vector<std::string>& rArgs);
int cmd_discretize_levelset(const std::vector<std::string>& rArgs);
int cmd_mesh_2d(const std::vector<std::string>& rArgs);
int cmd_move(const std::vector<std::string>& rArgs);
int cmd_remesh(const std::vector<std::string>& rArgs);
int cmd_remesh_volume(const std::vector<std::string>& rArgs);
int cmd_adapt_volume(const std::vector<std::string>& rArgs);
int cmd_adapt_surface(const std::vector<std::string>& rArgs);
int cmd_optimize_volume(const std::vector<std::string>& rArgs);
int cmd_smooth(const std::vector<std::string>& rArgs);
int cmd_interpolate(const std::vector<std::string>& rArgs);
int cmd_conservative_interpolate(const std::vector<std::string>& rArgs);
int cmd_partition(const std::vector<std::string>& rArgs);
int cmd_view(const std::vector<std::string>& rArgs);
int cmd_screenshot(const std::vector<std::string>& rArgs);
int cmd_snapshot(const std::vector<std::string>& rArgs);
int cmd_tui(const std::vector<std::string>& rArgs);
int cmd_stats(const std::vector<std::string>& rArgs);
int cmd_data_info(const std::vector<std::string>& rArgs);
int cmd_data_rename(const std::vector<std::string>& rArgs);
int cmd_data_drop(const std::vector<std::string>& rArgs);
int cmd_data_keep(const std::vector<std::string>& rArgs);
int cmd_data_to_cell(const std::vector<std::string>& rArgs);
int cmd_data_to_point(const std::vector<std::string>& rArgs);
int cmd_data_calc(const std::vector<std::string>& rArgs);
int cmd_data_condition_impl(const std::vector<std::string>& rArgs, bool clamp);
int cmd_data_invariants(const std::vector<std::string>& rArgs);
int cmd_data_clamp(const std::vector<std::string>& rArgs);
int cmd_data_normalize(const std::vector<std::string>& rArgs);
int cmd_data_gradient(const std::vector<std::string>& rArgs);
int cmd_data_hessian(const std::vector<std::string>& rArgs);
int cmd_data_integrate(const std::vector<std::string>& rArgs);
int cmd_data_estimate_error(const std::vector<std::string>& rArgs);
int cmd_data_error_size(const std::vector<std::string>& rArgs);
int cmd_pipeline(const std::vector<std::string>& rArgs);
int cmd_mcp(const std::vector<std::string>& rArgs);
int cmd_data(const std::vector<std::string>& rArgs);
int cmd_reorder(const std::vector<std::string>& rArgs);
int cmd_diff(const std::vector<std::string>& rArgs);
int cmd_merge_partitions(const std::vector<std::string>& rArgs);
int cmd_merge(const std::vector<std::string>& rArgs);

}  // namespace meshioplusplus::cli_verbs

#endif  // MESHIOPLUSPLUS_CLI_INTERNAL_HPP
