"""
meshio++ C++ core (pybind11)
"""

from __future__ import annotations

import collections.abc
import typing

import numpy
import numpy.typing

__all__: list[str] = [
    "AbaqusFilSeriesWriter",
    "AnsysRstSeriesWriter",
    "BlockWriter",
    "CancelToken",
    "CgnsSeriesWriter",
    "EnsightSeriesWriter",
    "ExodusTimeSeriesWriter",
    "FemapSeriesWriter",
    "FrdSeriesWriter",
    "GltfSeriesWriter",
    "GmshSeriesWriter",
    "LsdynaBinoutSeriesWriter",
    "LsdynaD3plotSeriesWriter",
    "MarcT19SeriesWriter",
    "McpServer",
    "MedSeriesWriter",
    "NastranH5SeriesWriter",
    "NastranOp2SeriesWriter",
    "OpenFoamSeriesWriter",
    "RadiossAnimSeriesWriter",
    "RadiossThSeriesWriter",
    "SelafinSeriesWriter",
    "SurfaceQuery",
    "TecplotSeriesWriter",
    "UgridNcSeriesWriter",
    "UnvSeriesWriter",
    "VtkhdfTimeSeriesWriter",
    "XdmfTimeSeriesWriter",
    "XpltSeriesWriter",
    "abaqus_fil_read",
    "abaqus_fil_time_values",
    "abaqus_fil_write",
    "abaqus_read",
    "abaqus_write",
    "adapt",
    "adapt_surface",
    "adapt_volume",
    "adcirc_read",
    "adcirc_time_values",
    "adcirc_write",
    "adjacency",
    "agglomerate",
    "align_datums",
    "amrex_read",
    "amrex_write",
    "annulus",
    "ansys_read",
    "ansys_rst_read",
    "ansys_rst_time_values",
    "ansys_rst_write",
    "ansys_write",
    "ansysinp_read",
    "ansysinp_write",
    "arrow_array",
    "arrow_columns",
    "arrow_ragged",
    "attach_fvm_quality",
    "attach_quality",
    "auto_align",
    "avsucd_read",
    "avsucd_write",
    "bake_texture",
    "ball",
    "bistride_hierarchy",
    "blend_steps",
    "boundary_layer",
    "box",
    "box_points",
    "box_surface",
    "brep_sample",
    "cad_json_read",
    "cad_json_read_info",
    "cad_json_write",
    "capsule",
    "cast_rays",
    "cell_data_to_point_data",
    "cells_to_sides",
    "cgns_read",
    "cgns_read_base",
    "cgns_write",
    "change_basis",
    "check_conformity",
    "check_curved_jacobian",
    "check_quality",
    "check_tetrahedra",
    "circle",
    "clean",
    "clean_quads",
    "clip",
    "code_aster_read",
    "code_aster_write",
    "colorize",
    "colormap_names",
    "colormap_table",
    "compression_available",
    "compute_bandwidth",
    "compute_curvature",
    "compute_fvm_quality",
    "compute_normals",
    "compute_quality",
    "compute_sdf",
    "compute_stats",
    "cone",
    "conservative_interpolate",
    "constrain_primitives",
    "contact_pairs",
    "convert_cells",
    "convert_coordinates",
    "convert_units",
    "convex_hull",
    "critical_points",
    "crop_bbox",
    "crop_plane",
    "crop_predicate",
    "cube_sphere",
    "cut_level_set",
    "cut_quadrature",
    "cylinder",
    "data_calc",
    "data_condition",
    "data_info",
    "data_integrate",
    "data_manage",
    "data_to_sets",
    "dec_operators",
    "decimate",
    "decimate_bounded",
    "decimate_volume",
    "decompress",
    "deform_arap",
    "deform_cage",
    "deform_ffd",
    "deform_rbf",
    "delaunay_2d",
    "delaunay_3d",
    "denoise_surface",
    "detect_color_depth",
    "detect_format",
    "deviation",
    "deviation_regions",
    "dex_read",
    "dex_write",
    "diagnose",
    "diff",
    "discretize_levelset",
    "disk",
    "distance_to_surface",
    "dolfin_read",
    "dolfin_write",
    "dxf_read",
    "dxf_write",
    "e57_read",
    "e57_write",
    "edit_regions",
    "egrid_read",
    "egrid_time_values",
    "egrid_write",
    "elmer_read",
    "elmer_write",
    "encode_cast",
    "encode_png",
    "encode_text",
    "ensight_read",
    "ensight_write",
    "error_metric",
    "error_size",
    "estimate_error",
    "estimate_normals",
    "evaluate_cells",
    "exaggerate",
    "exodus_read",
    "exodus_write",
    "extract_skeleton",
    "extract_skin",
    "extract_surface",
    "extrude",
    "face_support",
    "farthest_point_order",
    "feature_edges",
    "febio_read",
    "febio_write",
    "femap_read",
    "femap_time_values",
    "femap_write",
    "fichera",
    "field_unit_from_name",
    "field_unit_from_text",
    "field_unit_name",
    "fill_holes",
    "filter_points",
    "find_interface",
    "find_intersections",
    "find_symmetry_plane",
    "fit_cad",
    "fit_cad_iterate",
    "fit_curves",
    "fit_primitives",
    "fix_cell_orientation",
    "flac3d_read",
    "flac3d_write",
    "flip_normals",
    "fluent_h5_read",
    "fluent_h5_write",
    "flux_read",
    "flux_write",
    "frd_read",
    "frd_write",
    "freefem_read",
    "freefem_write",
    "freesurfer_read",
    "freesurfer_write",
    "freesurfer_write_annot",
    "freesurfer_write_curv",
    "geo_sphere",
    "geodesic_distance",
    "geodesic_voronoi",
    "gid_read",
    "gid_write",
    "gid_write_series",
    "gifti_read",
    "gifti_write",
    "gltf_read",
    "gltf_write",
    "gmsh22_write",
    "gmsh41_write",
    "gmsh_read",
    "gradient",
    "graph_partitioner_names",
    "grdecl_read",
    "grdecl_write",
    "grid",
    "h5m_read",
    "h5m_write",
    "has_boolean_provider",
    "has_crs_provider",
    "hausdorff_distance",
    "helix",
    "helmholtz_hodge",
    "hessian",
    "hmf_read",
    "hmf_write",
    "honeycomb",
    "icosa_sphere",
    "iga_bezier_extract_brep",
    "iga_bezier_extract_nurbs",
    "iga_bezier_extract_operators_brep",
    "iga_bezier_extract_operators_nurbs",
    "iga_closest_point_brep",
    "iga_closest_point_nurbs",
    "iga_evaluate_brep",
    "iga_evaluate_nurbs",
    "iga_refine_brep",
    "iga_refine_nurbs",
    "iga_remove_knots_brep",
    "iga_remove_knots_nurbs",
    "iga_sample_brep",
    "iga_sample_nurbs",
    "iges_read",
    "interpolate",
    "intrinsic_delaunay",
    "ip_read",
    "ip_to_cells",
    "ip_to_points",
    "ip_write",
    "isosurface",
    "laplacian_eigenmodes",
    "las_read",
    "las_write",
    "laz_write",
    "libmesh_read",
    "libmesh_write",
    "line",
    "locate_points",
    "loft",
    "lsdyna_binout_read",
    "lsdyna_binout_time_values",
    "lsdyna_binout_write",
    "lsdyna_d3plot_read",
    "lsdyna_d3plot_time_values",
    "lsdyna_d3plot_write",
    "lsdyna_read",
    "lsdyna_write",
    "lshape",
    "marc_read",
    "marc_t19_read",
    "marc_t19_time_values",
    "marc_t19_write",
    "marc_write",
    "mass_properties",
    "match_periodic_nodes",
    "mdpa_cad_json_path",
    "mdpa_read",
    "mdpa_read_info",
    "mdpa_write",
    "mdpa_write_info",
    "measure",
    "measure_element_primitive",
    "med_mesh_names",
    "med_read",
    "med_read_named",
    "med_write",
    "med_write_multi",
    "medit_read_ascii",
    "medit_read_binary",
    "medit_sol_read",
    "medit_sol_read_into",
    "medit_sol_write",
    "medit_write_ascii",
    "medit_write_binary",
    "merge",
    "merge_partitions",
    "mesh_boolean",
    "mesh_cad_surface",
    "mesh_domain",
    "mesh_operator",
    "meshes_equal",
    "metric_from_hessian",
    "mfem_read",
    "mfem_write",
    "mff_read",
    "mff_write",
    "mfm_read",
    "mfm_write",
    "mirror",
    "moebius",
    "morph",
    "mortar_interface",
    "move",
    "mphbin_read",
    "mphbin_write",
    "mphtxt_read",
    "mphtxt_write",
    "multiscale_graph",
    "nastran_h5_read",
    "nastran_h5_write",
    "nastran_op2_read",
    "nastran_op2_time_values",
    "nastran_op2_write",
    "nastran_read",
    "nastran_write",
    "neighbor_pairs",
    "nek5000_read",
    "nek5000_time_values",
    "nek5000_write",
    "netgen_read",
    "netgen_write",
    "neuroglancer_read",
    "neuroglancer_write",
    "ngon",
    "node_order_table",
    "num_nodes_per_cell",
    "obj_read",
    "obj_write",
    "octa_sphere",
    "octree",
    "octree_mesh",
    "off_read",
    "off_write",
    "offset_surface",
    "openfoam_read",
    "openfoam_read_cloud",
    "openfoam_read_region_properties",
    "openfoam_write",
    "openfoam_write_region_properties",
    "openscad_available",
    "openscad_read",
    "openvdb_read",
    "openvdb_write",
    "optimize_volume",
    "parameterize",
    "parse_quality_thresholds",
    "partition",
    "partition_labels",
    "patran_read",
    "patran_write",
    "pcd_read",
    "pcd_write",
    "permas_read",
    "permas_write",
    "pillow_hex",
    "pipe",
    "pipeline_op_table",
    "pipeline_v2_op_table",
    "plate_with_hole",
    "platonic",
    "plot3d_read",
    "plot3d_write",
    "ply_read",
    "ply_write",
    "pmsh_read",
    "pmsh_write",
    "point_data_to_cell_data",
    "points_to_ip",
    "poly_to_tet",
    "prepare_metric",
    "profile_solid",
    "profile_solid_provider_names",
    "project_to_cad",
    "provenance_add_operation",
    "provenance_begin_write",
    "provenance_current_mode",
    "provenance_current_record",
    "provenance_default_mode",
    "provenance_lines",
    "provenance_note",
    "provenance_scope_pop",
    "provenance_scope_push",
    "provenance_set_default_mode",
    "provenance_set_source",
    "provenance_set_target",
    "pvd_read",
    "pvd_write_codec",
    "pvti_read",
    "pvti_write",
    "pvtp_read",
    "pvtp_write_codec",
    "pvtp_write_pieces_codec",
    "pvtr_read",
    "pvtr_write",
    "pvts_read",
    "pvts_write",
    "pvtu_read",
    "pvtu_write_codec",
    "pvtu_write_pieces_codec",
    "pyfr_read",
    "pyfr_write",
    "radioss_anim_read",
    "radioss_anim_write",
    "radioss_read",
    "radioss_th_read",
    "radioss_th_time_values",
    "radioss_th_write",
    "radioss_write",
    "read_metadata",
    "read_provenance_lines",
    "reader_supports_options",
    "recognize_holes",
    "reconstruct_surface",
    "rectangle",
    "reference_cells",
    "reference_triangle",
    "refine",
    "refine_mask_table",
    "refine_patches",
    "refine_promote_mask",
    "region_adjacency",
    "register_landmarks",
    "register_rigid",
    "registry_formats",
    "remesh",
    "remesh_quads",
    "remesh_quads_backends",
    "remesh_volume",
    "remove_degenerate_faces",
    "remove_islands",
    "render",
    "render_text",
    "reorder",
    "repair",
    "repair_ladder",
    "resample_plan",
    "resolve_self_intersections",
    "resolve_write_format",
    "revolve",
    "run_pipeline_file",
    "run_pipeline_json",
    "run_sequence_file",
    "run_sequence_json",
    "sample_distance",
    "sections",
    "segment",
    "selafin_read",
    "selafin_time_values",
    "selafin_write",
    "select_region",
    "sequence_dmd",
    "sequence_entries",
    "sequence_expand_pattern",
    "sequence_glob_match",
    "sequence_natural_less",
    "sequence_pod",
    "sets_to_data",
    "shortest_path",
    "shrinkwrap",
    "sides_to_cells",
    "silhouette",
    "slice",
    "smooth",
    "smooth_field",
    "sniff_format",
    "sobolev_deform",
    "solid_torus",
    "spectral_descriptors",
    "sphere_points",
    "spherical_shell",
    "split",
    "split_interface",
    "split_non_manifold",
    "srgb_to_linear_table",
    "step_read",
    "step_write",
    "step_write_elements",
    "stitch",
    "stl_read",
    "stl_write",
    "streamlines",
    "su2_read",
    "su2_write",
    "subdivide",
    "subdivide_surface",
    "subsample_points",
    "surface_watertight_check",
    "svg_read",
    "svg_write",
    "sweep_hex",
    "sweep_path",
    "tecplot_read",
    "tecplot_write",
    "tensor_invariants",
    "tessellate",
    "tet_to_poly",
    "tetgen_read",
    "tetgen_write",
    "tetra_sphere",
    "tetrahedralize",
    "tetrahedralize_backends",
    "text_frame_size",
    "thickness",
    "threemf_read",
    "threemf_write",
    "tikz_read",
    "tikz_write",
    "tile",
    "topological_dimension",
    "torus",
    "transfer_operator",
    "transform",
    "triangle_read",
    "triangle_write",
    "triangulate_polygon_2d",
    "tube",
    "tui",
    "ugrid_nc_read",
    "ugrid_nc_time_values",
    "ugrid_nc_write",
    "ugrid_read",
    "ugrid_write",
    "undo_green",
    "untangle",
    "untangle_curved",
    "unv_read",
    "unv_write",
    "uv_sphere",
    "vector_field_topology",
    "vortex_criteria",
    "voxelize",
    "vti_read",
    "vti_write",
    "vti_write_codec",
    "vtk_read",
    "vtk_write",
    "vtkhdf_read",
    "vtkhdf_write",
    "vtm_read",
    "vtm_write",
    "vtm_write_codec",
    "vtp_read",
    "vtp_write",
    "vtp_write_codec",
    "vtpc_read",
    "vtpc_write",
    "vtpc_write_codec",
    "vtpd_read",
    "vtpd_write",
    "vtpd_write_codec",
    "vtr_read",
    "vtr_write",
    "vtr_write_codec",
    "vts_read",
    "vts_write",
    "vts_write_codec",
    "vtu_read",
    "vtu_write",
    "vtu_write_appended",
    "vtu_write_codec",
    "wkt_read",
    "wkt_write",
    "wrap",
    "write_graph",
    "write_snapshot",
    "xdmf_read",
    "xdmf_write",
    "xplt_read",
    "xplt_time_values",
    "xplt_write",
    "xyz_read",
    "xyz_write",
    "z88_read",
    "z88_write",
    "zarr_read",
    "zarr_write",
]

class CancelToken:
    def __init__(self) -> None: ...
    def cancel(self) -> None: ...
    def reset(self) -> None: ...
    @property
    def is_cancelled(self) -> bool: ...

class SurfaceQuery:
    def __init__(self, mesh: typing.Any, region: str = "") -> None: ...
    def cast_rays(
        self,
        origins: typing.Annotated[numpy.typing.ArrayLike, numpy.float64],
        directions: typing.Annotated[numpy.typing.ArrayLike, numpy.float64],
        max_distance: typing.SupportsFloat | typing.SupportsIndex = 0.0,
        all_hits: bool = False,
    ) -> dict: ...
    def closest_points(
        self, points: typing.Annotated[numpy.typing.ArrayLike, numpy.float64]
    ) -> dict: ...
    @property
    def num_triangles(self) -> int: ...

class SelafinSeriesWriter:
    def __init__(self, path: str) -> None: ...
    def close(self) -> None: ...
    def write(
        self, time: typing.SupportsFloat | typing.SupportsIndex, mesh: typing.Any
    ) -> None: ...
    @property
    def num_steps(self) -> int: ...

class FemapSeriesWriter:
    def __init__(self, path: str) -> None: ...
    def finalize(self) -> None: ...
    def num_steps(self) -> int: ...
    def write(
        self, time: typing.SupportsFloat | typing.SupportsIndex, mesh: typing.Any
    ) -> None: ...

class MedSeriesWriter:
    def __init__(self, path: str) -> None: ...
    def finalize(self) -> None: ...
    def num_steps(self) -> int: ...
    def write(
        self, time: typing.SupportsFloat | typing.SupportsIndex, mesh: typing.Any
    ) -> None: ...

class CgnsSeriesWriter:
    def __init__(
        self, path: str, gzip_level: typing.SupportsInt | typing.SupportsIndex = 4
    ) -> None: ...
    def finalize(self) -> None: ...
    def num_steps(self) -> int: ...
    def write(
        self, time: typing.SupportsFloat | typing.SupportsIndex, mesh: typing.Any
    ) -> None: ...

class TecplotSeriesWriter:
    def __init__(self, path: str) -> None: ...
    def finalize(self) -> None: ...
    def num_steps(self) -> int: ...
    def write(
        self, time: typing.SupportsFloat | typing.SupportsIndex, mesh: typing.Any
    ) -> None: ...

class EnsightSeriesWriter:
    def __init__(
        self, path: str, binary: bool = True, fortran: bool = False
    ) -> None: ...
    def finalize(self) -> None: ...
    def num_steps(self) -> int: ...
    def write(
        self, time: typing.SupportsFloat | typing.SupportsIndex, mesh: typing.Any
    ) -> None: ...

class GmshSeriesWriter:
    def __init__(
        self, path: str, version41: bool = True, binary: bool = False
    ) -> None: ...
    def finalize(self) -> None: ...
    def num_steps(self) -> int: ...
    def write(
        self, time: typing.SupportsFloat | typing.SupportsIndex, mesh: typing.Any
    ) -> None: ...

class UnvSeriesWriter:
    def __init__(
        self,
        path: str,
        code_aster: bool = False,
        node_dataset: typing.SupportsInt | typing.SupportsIndex = 2411,
    ) -> None: ...
    def finalize(self) -> None: ...
    def num_steps(self) -> int: ...
    def write(
        self, time: typing.SupportsFloat | typing.SupportsIndex, mesh: typing.Any
    ) -> None: ...

class FrdSeriesWriter:
    def __init__(
        self, path: str, long_ids: bool = True, binary: bool = False
    ) -> None: ...
    def finalize(self) -> None: ...
    def num_steps(self) -> int: ...
    def write(
        self, time: typing.SupportsFloat | typing.SupportsIndex, mesh: typing.Any
    ) -> None: ...

class NastranH5SeriesWriter:
    def __init__(self, path: str) -> None: ...
    def finalize(self) -> None: ...
    def num_steps(self) -> int: ...
    def write(
        self, time: typing.SupportsFloat | typing.SupportsIndex, mesh: typing.Any
    ) -> None: ...

class NastranOp2SeriesWriter:
    def __init__(self, path: str) -> None: ...
    def finalize(self) -> None: ...
    def num_steps(self) -> int: ...
    def write(
        self, time: typing.SupportsFloat | typing.SupportsIndex, mesh: typing.Any
    ) -> None: ...

class AbaqusFilSeriesWriter:
    def __init__(
        self,
        path: str,
        binary: bool = False,
        big_endian: bool = False,
        marker_size: typing.SupportsInt | typing.SupportsIndex = 4,
    ) -> None: ...
    def finalize(self) -> None: ...
    def num_steps(self) -> int: ...
    def write(
        self, time: typing.SupportsFloat | typing.SupportsIndex, mesh: typing.Any
    ) -> None: ...

class LsdynaBinoutSeriesWriter:
    def __init__(
        self,
        path: str,
        split_size: typing.SupportsInt | typing.SupportsIndex = 0,
        word_size: typing.SupportsInt | typing.SupportsIndex = 8,
        big_endian: bool = False,
    ) -> None: ...
    def finalize(self) -> None: ...
    def num_steps(self) -> int: ...
    def write(
        self, time: typing.SupportsFloat | typing.SupportsIndex, mesh: typing.Any
    ) -> None: ...

class MarcT19SeriesWriter:
    def __init__(self, path: str) -> None: ...
    def finalize(self) -> None: ...
    def num_steps(self) -> int: ...
    def write(
        self, time: typing.SupportsFloat | typing.SupportsIndex, mesh: typing.Any
    ) -> None: ...

class RadiossThSeriesWriter:
    def __init__(self, path: str) -> None: ...
    def finalize(self) -> None: ...
    def num_steps(self) -> int: ...
    def write(
        self, time: typing.SupportsFloat | typing.SupportsIndex, mesh: typing.Any
    ) -> None: ...

class LsdynaD3plotSeriesWriter:
    def __init__(
        self,
        path: str,
        max_file_bytes: typing.SupportsInt | typing.SupportsIndex = 1073741824,
        double: bool = False,
    ) -> None: ...
    def finalize(self) -> None: ...
    def num_steps(self) -> int: ...
    def write(
        self, time: typing.SupportsFloat | typing.SupportsIndex, mesh: typing.Any
    ) -> None: ...

class AnsysRstSeriesWriter:
    def __init__(self, path: str) -> None: ...
    def finalize(self) -> None: ...
    def num_steps(self) -> int: ...
    def write(
        self, time: typing.SupportsFloat | typing.SupportsIndex, mesh: typing.Any
    ) -> None: ...

class XpltSeriesWriter:
    def __init__(self, path: str, compress: bool = False) -> None: ...
    def finalize(self) -> None: ...
    def num_steps(self) -> int: ...
    def write(
        self, time: typing.SupportsFloat | typing.SupportsIndex, mesh: typing.Any
    ) -> None: ...

class RadiossAnimSeriesWriter:
    def __init__(self, path: str) -> None: ...
    def finalize(self) -> None: ...
    def num_steps(self) -> int: ...
    def write(
        self, time: typing.SupportsFloat | typing.SupportsIndex, mesh: typing.Any
    ) -> None: ...

class BlockWriter:
    def __init__(
        self,
        arg0: str,
        arg1: str,
        arg2: typing.SupportsInt | typing.SupportsIndex,
        arg3: typing.SupportsInt | typing.SupportsIndex,
        arg4: numpy.dtype[typing.Any],
        arg5: collections.abc.Sequence[
            tuple[
                str, typing.SupportsInt | typing.SupportsIndex, numpy.dtype[typing.Any]
            ]
        ],
        arg6: collections.abc.Sequence[
            tuple[
                str,
                numpy.dtype[typing.Any],
                collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex],
            ]
        ],
        arg7: collections.abc.Sequence[
            tuple[
                str,
                numpy.dtype[typing.Any],
                collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex],
            ]
        ],
        arg8: typing.Any,
        arg9: dict,
        arg10: str,
        arg11: typing.SupportsInt | typing.SupportsIndex,
        arg12: str,
    ) -> None: ...
    def abandon(self) -> None: ...
    def finish(self) -> None: ...
    def write_cell_data(
        self,
        arg0: str,
        arg1: typing.SupportsInt | typing.SupportsIndex,
        arg2: typing.Any,
    ) -> None: ...
    def write_cells(
        self, arg0: typing.SupportsInt | typing.SupportsIndex, arg1: typing.Any
    ) -> None: ...
    def write_point_data(self, arg0: str, arg1: typing.Any) -> None: ...
    def write_points(self, arg0: typing.Any) -> None: ...
    @property
    def finished(self) -> bool: ...

class ExodusTimeSeriesWriter:
    def __enter__(self) -> typing.Any: ...
    def __exit__(
        self, arg0: typing.Any, arg1: typing.Any, arg2: typing.Any
    ) -> bool: ...
    def __init__(self, path: str) -> None: ...
    def finalize(self) -> None: ...
    def flush(self) -> None: ...
    def write_data(
        self, time: typing.SupportsFloat | typing.SupportsIndex, mesh: typing.Any
    ) -> None: ...
    def write_points_cells(self, mesh: typing.Any) -> None: ...
    @property
    def finalized(self) -> bool: ...
    @property
    def num_steps(self) -> int: ...

class XdmfTimeSeriesWriter:
    """
    Transient XDMF3 writer: one static grid plus one <Grid> per time step.

    The C++ core's writer, reachable explicitly. It is *not* what
    ``meshioplusplus.xdmf.TimeSeriesWriter`` uses — that one is the pure-Python
    reference writer and keeps its own behaviour untouched.

    Unlike the Python writer, both methods take a whole ``Mesh``:
    ``write_points_cells`` uses its points/cells/fixed regions, ``write_data`` its
    ``point_data``/``cell_data``. Usable as a context manager; ``__exit__``
    finalizes.

    >>> with _core.XdmfTimeSeriesWriter("out.xdmf") as w:
    ...     w.write_points_cells(mesh)
    ...     for k in range(3):
    ...         w.write_data(k * 0.5, mesh)
    """

    def __enter__(self) -> typing.Any: ...
    def __exit__(
        self, arg0: typing.Any, arg1: typing.Any, arg2: typing.Any
    ) -> bool: ...
    def __init__(
        self,
        path: str,
        data_format: str = "HDF",
        gzip_level: typing.SupportsInt | typing.SupportsIndex = -1,
        mode: str = "truncate",
    ) -> None: ...
    def finalize(self) -> None:
        """
        Write the .xdmf light data and close the heavy-data container. Idempotent; the destructor would do this too, but only an explicit call can raise on failure.
        """

    def flush(self) -> None:
        """
        Write the .xdmf as it currently stands without finalizing, so a run that is killed or still going leaves a readable file covering every flushed step. Safe to call repeatedly.
        """

    def write_data(
        self, time: typing.SupportsFloat | typing.SupportsIndex, mesh: typing.Any
    ) -> None:
        """
        Append one step's point_data/cell_data at simulation time `time`.
        """

    def write_data_arrays(
        self,
        time: typing.SupportsFloat | typing.SupportsIndex,
        point_data: dict,
        cell_data: dict = {},
    ) -> None:
        """
        Append one step from name -> array dicts, with no Mesh in between -- the granularity a solver has once write_points_cells has fixed the geometry. Arrays are emitted in dict order.
        """

    def write_points_cells(self, mesh: typing.Any) -> None:
        """
        Write the static grid (points + cells). Once, before write_data.
        """

    @property
    def auto_flush(self) -> bool:
        """
        Flush after every write_data (default False). Off by default because a flush re-serializes the whole document, making per-step flushing quadratic in the step count.
        """

    @auto_flush.setter
    def auto_flush(self, arg1: bool) -> None: ...
    @property
    def finalized(self) -> bool:
        """
        Whether finalize() has already run.
        """

    @property
    def num_steps(self) -> int:
        """
        How many steps have been written so far.
        """

class VtkhdfTimeSeriesWriter:
    """
    Transient VTKHDF writer: one static grid, then one step at a time.

    The C++ core's writer, reachable explicitly. Both methods take a whole ``Mesh``:
    ``write_points_cells`` uses its points/cells, ``write_data`` its point/cell/field
    data. Usable as a context manager; ``__exit__`` finalizes.

    >>> with _core.VtkhdfTimeSeriesWriter("out.vtkhdf") as w:
    ...     w.write_points_cells(mesh)
    ...     for k in range(3):
    ...         w.write_data(k * 0.5, mesh)
    """

    def __enter__(self) -> typing.Any: ...
    def __exit__(
        self, arg0: typing.Any, arg1: typing.Any, arg2: typing.Any
    ) -> bool: ...
    def __init__(
        self,
        path: str,
        gzip_level: typing.SupportsInt | typing.SupportsIndex = -1,
        mode: str = "truncate",
        dataset_type: str = "UnstructuredGrid",
    ) -> None: ...
    def finalize(self) -> None:
        """
        Flush and close the file. Idempotent; the destructor would do this too, but only an explicit call can raise on failure.
        """

    def flush(self) -> None:
        """
        H5Fflush: everything written so far is durable. Cheap.
        """

    def write_data(
        self, time: typing.SupportsFloat | typing.SupportsIndex, mesh: typing.Any
    ) -> None:
        """
        Append one step's point_data/cell_data/field_data at simulation time `time`.
        """

    def write_data_arrays(
        self,
        time: typing.SupportsFloat | typing.SupportsIndex,
        point_data: dict,
        cell_data: dict = {},
    ) -> None:
        """
        Append one step from name -> array dicts, with no Mesh in between. Arrays are written in dict order.
        """

    def write_points_cells(self, mesh: typing.Any) -> None:
        """
        Write the static grid (points + cells). Once, before write_data.
        """

    @property
    def auto_flush(self) -> bool:
        """
        Flush after every write_data (default True: a flush here is cheap, and a run that is killed leaves a file ParaView opens).
        """

    @auto_flush.setter
    def auto_flush(self, arg1: bool) -> None: ...
    @property
    def finalized(self) -> bool:
        """
        Whether finalize() has already run.
        """

    @property
    def num_steps(self) -> int:
        """
        How many steps have been written so far.
        """

class UgridNcSeriesWriter:
    def __init__(self, path: str) -> None: ...
    def close(self) -> None: ...
    def write_data(
        self, arg0: typing.SupportsFloat | typing.SupportsIndex, arg1: typing.Any
    ) -> None: ...
    def write_points_cells(self, arg0: typing.Any) -> None: ...
    def write_step(
        self, arg0: typing.SupportsFloat | typing.SupportsIndex, arg1: typing.Any
    ) -> None: ...

class OpenFoamSeriesWriter:
    def __init__(
        self,
        path: str,
        cell_tags: dict = {},
        patch_types: dict = {},
        binary: bool = False,
        label_bits: typing.SupportsInt | typing.SupportsIndex = 32,
        scalar_bits: typing.SupportsInt | typing.SupportsIndex = 64,
        region: str = "",
        compress: bool = False,
    ) -> None: ...
    def finalize(self) -> None: ...
    def num_steps(self) -> int: ...
    def write(
        self, time: typing.SupportsFloat | typing.SupportsIndex, mesh: typing.Any
    ) -> None: ...

class GltfSeriesWriter:
    def __init__(
        self,
        path: str,
        container: str = "auto",
        up_axis: str = "auto",
        recenter: bool = True,
        scale: typing.SupportsFloat | typing.SupportsIndex = 1.0,
        by_region: bool = True,
        split_angle: typing.SupportsFloat | typing.SupportsIndex = 30.0,
        normal_weight: str = "angle",
        normals: bool = True,
        fields: bool = True,
        compression: str = "none",
    ) -> None: ...
    def finalize(self) -> None: ...
    def num_steps(self) -> int: ...
    def write(
        self, time: typing.SupportsFloat | typing.SupportsIndex, mesh: typing.Any
    ) -> None: ...

class McpServer:
    def __init__(
        self,
        root: str = "",
        cache_bytes: typing.SupportsInt | typing.SupportsIndex = -1,
        tools: collections.abc.Sequence[str] = [],
    ) -> None: ...
    def add_tool(
        self,
        name: str,
        description: str,
        schema: str,
        callback: collections.abc.Callable[[str], str],
    ) -> None: ...
    def handle(self, message: str) -> str: ...
    def tool_names(self) -> list[str]: ...

def _pop_progress_context(arg0: tuple) -> None: ...
def _push_progress_context(
    arg0: typing.Any, arg1: CancelToken
) -> tuple[typing.Any, CancelToken]: ...
def _roundtrip(pymesh: typing.Any, allow_ragged: bool = False) -> typing.Any: ...
def abaqus_fil_read(
    path: str,
    points_only: bool = False,
    arrays: typing.Any = None,
    time_step: typing.SupportsInt | typing.SupportsIndex = 0,
) -> typing.Any: ...
def abaqus_fil_time_values(arg0: str) -> list[float]: ...
def abaqus_fil_write(
    path: str,
    mesh: typing.Any,
    binary: bool = False,
    big_endian: bool = False,
    marker_size: typing.SupportsInt | typing.SupportsIndex = 4,
) -> None: ...
def abaqus_read(arg0: str) -> typing.Any: ...
def abaqus_write(arg0: str, arg1: typing.Any) -> None: ...
def adapt(
    mesh: typing.Any,
    hsiz: typing.SupportsFloat | typing.SupportsIndex = -1.0,
    size: str = "",
    metric: str = "",
    params: dict = {},
) -> dict: ...
def adapt_surface(
    mesh: typing.Any,
    hmin: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    hmax: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    hgrad: typing.SupportsFloat | typing.SupportsIndex = 1.3,
    hausd: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    hausd_relative: bool = False,
    size_array: str = "",
    sizing: str = "geometry",
    min_angle: typing.SupportsFloat | typing.SupportsIndex = 30.0,
    feature_angle: typing.SupportsFloat | typing.SupportsIndex = 30.0,
    corner_angle: typing.SupportsFloat | typing.SupportsIndex = 30.0,
    max_normal_deviation: typing.SupportsFloat | typing.SupportsIndex = 30.0,
    preserve_boundary: bool = False,
    preserve_features: bool = True,
    max_iterations: typing.SupportsInt | typing.SupportsIndex = 10,
    frozen: typing.Any = None,
    material_arrays: collections.abc.Sequence[str] = [],
    collapse: bool = True,
    split: bool = True,
    swap: bool = True,
    smooth: bool = True,
    avoid_intersections: bool = False,
) -> dict: ...
def adapt_volume(mesh: typing.Any, **kwargs) -> dict: ...
def adcirc_read(
    path: str,
    results: collections.abc.Sequence[str] = [],
    siblings: bool = True,
    time_step: typing.SupportsInt | typing.SupportsIndex = 0,
) -> typing.Any: ...
def adcirc_time_values(path: str) -> list[float]: ...
def adcirc_write(arg0: str, arg1: typing.Any) -> None: ...
def adjacency(
    mesh: typing.Any, kind: str = "node"
) -> tuple[numpy.ndarray, numpy.ndarray]: ...
def agglomerate(
    mesh: typing.Any,
    target_group_size: typing.SupportsInt | typing.SupportsIndex = 8,
    merge_coplanar_faces: bool = False,
    coplanar_angle: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    min_sphericity: typing.SupportsFloat | typing.SupportsIndex = 0.0,
) -> dict: ...
def align_datums(
    mesh: typing.Any, primary: str, secondary: str, origin: str = ""
) -> dict: ...
def amrex_read(
    path: str,
    points_only: bool = False,
    arrays: typing.Any = None,
    time_step: typing.SupportsInt | typing.SupportsIndex = 0,
) -> typing.Any: ...
def amrex_write(arg0: str, arg1: typing.Any) -> None: ...
def annulus(
    inner_radius: typing.SupportsFloat | typing.SupportsIndex = 0.5,
    outer_radius: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    ntheta: typing.SupportsInt | typing.SupportsIndex = 16,
    nr: typing.SupportsInt | typing.SupportsIndex = 4,
    angle: typing.SupportsFloat | typing.SupportsIndex = 6.283185307179586,
    center: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 0.0],
    cell_type: str = "quad",
    order: typing.SupportsInt | typing.SupportsIndex = 1,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
    complete: bool = False,
) -> typing.Any: ...
def ansys_read(path: str, data: str = "", sibling_data: bool = True) -> typing.Any: ...
def ansys_rst_read(
    path: str,
    points_only: bool = False,
    arrays: typing.Any = None,
    time_step: typing.SupportsInt | typing.SupportsIndex = 0,
    lenient: bool = False,
    cyclic: bool = False,
) -> typing.Any: ...
def ansys_rst_time_values(arg0: str) -> list[float]: ...
def ansys_rst_write(arg0: str, arg1: typing.Any) -> None: ...
def ansys_write(arg0: str, arg1: typing.Any, arg2: bool) -> None: ...
def ansysinp_read(path: str, lenient: bool = False) -> typing.Any: ...
def ansysinp_write(
    path: str,
    mesh: typing.Any,
    point_sets: collections.abc.Mapping[
        str, collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex]
    ] = {},
    cell_sets: collections.abc.Mapping[
        str,
        collections.abc.Sequence[
            collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex]
        ],
    ] = {},
) -> None: ...
def arrow_array(values: numpy.ndarray, stream: bool = False) -> typing.Any: ...
def arrow_columns(
    columns: list,
    metadata: collections.abc.Sequence[tuple[str, str]],
    stream: bool = False,
) -> typing.Any: ...
def arrow_ragged(
    cell_type: str, rows: typing.Any, stream: bool = False
) -> typing.Any: ...
def attach_fvm_quality(mesh: typing.Any) -> typing.Any: ...
def attach_quality(mesh: typing.Any) -> typing.Any: ...
def auto_align(
    mesh: typing.Any,
    angle_tolerance: typing.SupportsFloat | typing.SupportsIndex = 10.0,
    subdivisions: typing.SupportsInt | typing.SupportsIndex = 3,
    region: str = "",
    rotate_vector_data: bool = False,
) -> dict: ...
def avsucd_read(arg0: str) -> typing.Any: ...
def avsucd_write(arg0: str, arg1: typing.Any) -> None: ...
def bake_texture(
    mesh: typing.Any,
    array: str,
    width: typing.SupportsInt | typing.SupportsIndex = 512,
    height: typing.SupportsInt | typing.SupportsIndex = 512,
    cmap: str = "viridis",
    vmin: typing.SupportsFloat | typing.SupportsIndex | None = None,
    vmax: typing.SupportsFloat | typing.SupportsIndex | None = None,
    component: typing.SupportsInt | typing.SupportsIndex = -1,
) -> dict: ...
def ball(
    radius: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    n: typing.SupportsInt | typing.SupportsIndex = 4,
    center: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 0.0],
    cell_type: str = "hexahedron",
    order: typing.SupportsInt | typing.SupportsIndex = 1,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
    complete: bool = False,
) -> typing.Any: ...
def bistride_hierarchy(
    edge_index: numpy.ndarray,
    positions: numpy.ndarray,
    num_levels: typing.SupportsInt | typing.SupportsIndex,
) -> tuple[list, list]: ...
def blend_steps(
    a: typing.Any,
    b: typing.Any,
    w: typing.SupportsFloat | typing.SupportsIndex,
    blend_points: bool = False,
) -> typing.Any: ...
def boundary_layer(
    mesh: typing.Any,
    first_height: typing.SupportsFloat | typing.SupportsIndex,
    growth: typing.SupportsFloat | typing.SupportsIndex = 1.2,
    num_layers: typing.SupportsInt | typing.SupportsIndex = 3,
    reverse: bool = False,
    collision_fraction: typing.SupportsFloat | typing.SupportsIndex = 0.45,
    smooth_iterations: typing.SupportsInt | typing.SupportsIndex = 5,
    max_shrink: typing.SupportsInt | typing.SupportsIndex = 6,
    collapse: str = "points",
    normal_smooth_iterations: typing.SupportsInt | typing.SupportsIndex = 0,
    front_check: bool = True,
) -> dict: ...
def box(
    dims: typing.Annotated[
        collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [1, 1, 1],
    size: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [1.0, 1.0, 1.0],
    origin: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 0.0],
    cell_type: str = "hexahedron",
    order: typing.SupportsInt | typing.SupportsIndex = 1,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
    complete: bool = False,
) -> typing.Any: ...
def box_points(
    n: typing.SupportsInt | typing.SupportsIndex = 100,
    size: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [1.0, 1.0, 1.0],
    origin: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 0.0],
    seed: typing.SupportsInt | typing.SupportsIndex = 0,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
) -> typing.Any: ...
def box_surface(
    dims: typing.Annotated[
        collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [1, 1, 1],
    size: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [1.0, 1.0, 1.0],
    origin: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 0.0],
    cell_type: str = "quad",
    order: typing.SupportsInt | typing.SupportsIndex = 1,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
    complete: bool = False,
) -> typing.Any: ...
def brep_sample(
    brep: typing.Any,
    subdivisions: typing.SupportsInt | typing.SupportsIndex = 0,
    trim_samples: typing.SupportsInt | typing.SupportsIndex = 16,
    edges: bool = True,
    trim: bool = True,
) -> typing.Any: ...
def cad_json_read(
    path: str,
    subdivisions: typing.SupportsInt | typing.SupportsIndex = 0,
    trim_samples: typing.SupportsInt | typing.SupportsIndex = 16,
    edges: bool = True,
    trim: bool = True,
) -> typing.Any: ...
def cad_json_read_info(arg0: str) -> dict: ...
def cad_json_write(path: str, mesh: typing.Any, brep: typing.Any = None) -> None: ...
def capsule(
    radius: typing.SupportsFloat | typing.SupportsIndex = 0.5,
    height: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    ntheta: typing.SupportsInt | typing.SupportsIndex = 16,
    nz: typing.SupportsInt | typing.SupportsIndex = 4,
    ncap: typing.SupportsInt | typing.SupportsIndex = 4,
    center: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 0.0],
    cell_type: str = "quad",
    order: typing.SupportsInt | typing.SupportsIndex = 1,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
    complete: bool = False,
) -> typing.Any: ...
def cast_rays(
    mesh: typing.Any,
    origins: typing.Annotated[numpy.typing.ArrayLike, numpy.float64],
    directions: typing.Annotated[numpy.typing.ArrayLike, numpy.float64],
    max_distance: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    region: str = "",
    all_hits: bool = False,
) -> dict: ...
def cell_data_to_point_data(
    mesh: typing.Any,
    names: collections.abc.Sequence[str] = [],
    weight: str = "uniform",
    prefix: str = "",
    suffix: str = "",
    overwrite: bool = True,
    nan_policy: str = "ignore",
    nan_replacement: typing.SupportsFloat | typing.SupportsIndex = 0.0,
) -> typing.Any: ...
def cells_to_sides(
    mesh: typing.Any, region_name: str = "", drop_facet_blocks: bool = False
) -> tuple[typing.Any, dict]: ...
def cgns_read(
    path: str,
    time_step: typing.SupportsInt | typing.SupportsIndex = 0,
    piece: typing.SupportsInt | typing.SupportsIndex | None = None,
) -> typing.Any: ...
def cgns_read_base(
    path: str, base: str, time_step: typing.SupportsInt | typing.SupportsIndex = 0
) -> typing.Any: ...
def cgns_write(
    arg0: str, arg1: typing.Any, arg2: typing.SupportsInt | typing.SupportsIndex
) -> None: ...
def change_basis(
    mesh: typing.Any, target: str = "bezier", transform_fields: bool = True
) -> dict: ...
def check_conformity(
    mesh: typing.Any,
    tolerance: typing.SupportsFloat | typing.SupportsIndex = 1e-09,
    attach_flags: bool = True,
) -> dict: ...
def check_curved_jacobian(
    mesh: typing.Any,
    attach: bool = True,
    tighten: bool = False,
    max_parts: typing.SupportsInt | typing.SupportsIndex = 4096,
) -> dict: ...
def check_quality(
    mesh: typing.Any,
    thresholds: list,
    max_inverted: typing.SupportsInt | typing.SupportsIndex = 0,
    max_degenerate: typing.SupportsInt | typing.SupportsIndex = 0,
) -> dict: ...
def check_tetrahedra(
    mesh: typing.Any,
    zero_volume_factor: typing.SupportsFloat | typing.SupportsIndex = 1e-06,
) -> dict: ...
def circle(
    radius: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    n: typing.SupportsInt | typing.SupportsIndex = 16,
    center: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 0.0],
    order: typing.SupportsInt | typing.SupportsIndex = 1,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
    complete: bool = False,
) -> typing.Any: ...
def clean(
    mesh: typing.Any,
    weld: bool = False,
    atol: typing.SupportsFloat | typing.SupportsIndex = 1e-08,
    remove_orphans: bool = True,
    drop_degenerate: bool = True,
    drop_duplicate_cells: bool = True,
    rtol: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    degenerate_area: typing.SupportsFloat | typing.SupportsIndex = -1.0,
    point_data_merge: str = "first",
) -> dict: ...
def clean_quads(
    mesh: typing.Any,
    doublets: bool = True,
    flat_corners: bool = True,
    valence: bool = True,
    feature_angle: typing.SupportsFloat | typing.SupportsIndex = 30.0,
    flat_corner_angle: typing.SupportsFloat | typing.SupportsIndex = 165.0,
    min_quality: typing.SupportsFloat | typing.SupportsIndex = 0.2,
    max_iterations: typing.SupportsInt | typing.SupportsIndex = 20,
) -> dict: ...
def clip(
    mesh: typing.Any,
    origin: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ],
    normal: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ],
    keep_below: bool = True,
    cap: bool = True,
) -> dict: ...
def code_aster_read(arg0: str) -> typing.Any: ...
def code_aster_write(arg0: str, arg1: typing.Any) -> None: ...
def colorize(
    mesh: typing.Any,
    field: str,
    cmap: str = "viridis",
    vmin: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    vmax: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    symmetric: bool = False,
    steps: typing.SupportsInt | typing.SupportsIndex = 0,
    nan_color: str = "#808080",
    component: typing.SupportsInt | typing.SupportsIndex = -1,
) -> dict: ...
def colormap_names() -> list[str]: ...
def colormap_table(name: str) -> bytes: ...
def compression_available(arg0: str) -> bool: ...
def compute_bandwidth(mesh: typing.Any) -> int: ...
def compute_curvature(
    mesh: typing.Any,
    mean: bool = True,
    gaussian: bool = True,
    dual_area: str = "mixed-voronoi",
    include_boundary: bool = False,
    record_area: bool = False,
    record_principal: bool = False,
    region: str = "",
) -> dict: ...
def compute_fvm_quality(mesh: typing.Any) -> dict: ...
def compute_normals(
    mesh: typing.Any,
    point_normals: bool = True,
    cell_normals: bool = False,
    weight: str = "angle",
    split: bool = False,
    split_angle: typing.SupportsFloat | typing.SupportsIndex = 30.0,
    record_parent_ids: bool = False,
    region: str = "",
) -> dict: ...
def compute_quality(mesh: typing.Any) -> dict: ...
def compute_sdf(
    surface: typing.Any,
    structure: str = "voxel",
    resolution: typing.Any = None,
    cell_size: typing.Any = None,
    bounds: typing.Any = None,
    padding: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    padding_relative: typing.SupportsFloat | typing.SupportsIndex = 0.1,
    root_resolution: typing.SupportsInt | typing.SupportsIndex = 8,
    max_depth: typing.SupportsInt | typing.SupportsIndex = 4,
    band_cells: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    record_levels: bool = True,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
    sign: str = "pseudonormal",
    weight: str = "angle",
    location: str = "corner",
    band: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    record_closest_cell: bool = False,
    record_inside: bool = False,
    watertight_check: str = "warn",
    surface_region: str = "",
    grid_cell_size: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    max_winding_work: typing.SupportsFloat | typing.SupportsIndex = 2000000000.0,
) -> dict: ...
def compute_stats(mesh: typing.Any) -> dict: ...
def cone(
    radius: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    height: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    ntheta: typing.SupportsInt | typing.SupportsIndex = 16,
    nz: typing.SupportsInt | typing.SupportsIndex = 4,
    center: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 0.0],
    cell_type: str = "quad",
    order: typing.SupportsInt | typing.SupportsIndex = 1,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
    complete: bool = False,
) -> typing.Any: ...
def conservative_interpolate(
    source: typing.Any,
    target: typing.Any,
    arrays: typing.Any = None,
    default_value: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    on_conflict: str = "error",
) -> typing.Any: ...
def constrain_primitives(
    mesh: typing.Any,
    face_tolerance: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    angle_tolerance: typing.SupportsFloat | typing.SupportsIndex = -1.0,
    distance_tolerance: typing.SupportsFloat | typing.SupportsIndex = -1.0,
    min_fraction: typing.SupportsFloat | typing.SupportsIndex = -1.0,
    force: collections.abc.Sequence[
        tuple[
            typing.SupportsInt | typing.SupportsIndex,
            typing.SupportsInt | typing.SupportsIndex,
            str,
        ]
    ] = [],
    forbid: collections.abc.Sequence[
        tuple[
            typing.SupportsInt | typing.SupportsIndex,
            typing.SupportsInt | typing.SupportsIndex,
            str,
        ]
    ] = [],
) -> dict: ...
def contact_pairs(
    slave_mesh: typing.Any,
    slave_points: typing.Any,
    master_mesh: typing.Any,
    master_cells: typing.Any,
    tolerance: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    require_complete: bool = False,
) -> dict: ...
def convert_cells(
    mesh: typing.Any,
    mode: str = "linearize",
    record_parent_ids: bool = False,
    order: typing.SupportsInt | typing.SupportsIndex = 2,
    full: bool = False,
) -> dict: ...
def convert_coordinates(
    mesh: typing.Any,
    system: str = "cylindrical",
    axis: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 1.0],
    origin: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 0.0],
    reference: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [1.0, 0.0, 0.0],
    arrays: collections.abc.Sequence[str] = [],
    inverse: bool = False,
    record_coordinates: bool = True,
    target_crs: str = "",
) -> dict: ...
def convert_units(
    mesh: typing.Any, system: str = "SI", strict: bool = True
) -> dict: ...
def convex_hull(
    mesh: typing.Any, dimension: typing.SupportsInt | typing.SupportsIndex = 0
) -> dict: ...
def critical_points(
    mesh: typing.Any,
    array: str,
    tolerance: typing.SupportsFloat | typing.SupportsIndex = 1e-10,
    max_iterations: typing.SupportsInt | typing.SupportsIndex = 30,
    merge_tolerance: typing.SupportsFloat | typing.SupportsIndex = 1e-06,
    seed_subdivisions: typing.SupportsInt | typing.SupportsIndex = 0,
) -> dict: ...
def crop_bbox(
    mesh: typing.Any,
    lo: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
    hi: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
    mode: str = "all",
    record_ids: bool = False,
) -> dict: ...
def crop_plane(
    mesh: typing.Any,
    point: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
    normal: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
    mode: str = "all",
    record_ids: bool = False,
) -> dict: ...
def crop_predicate(
    mesh: typing.Any,
    array: str,
    compare: str = "<",
    value: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    record_ids: bool = False,
) -> dict: ...
def cube_sphere(
    radius: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    n: typing.SupportsInt | typing.SupportsIndex = 4,
    center: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 0.0],
    cell_type: str = "quad",
    order: typing.SupportsInt | typing.SupportsIndex = 1,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
    complete: bool = False,
) -> typing.Any: ...
def cut_level_set(
    mesh: typing.Any,
    level_sets: collections.abc.Sequence[str] = [],
    planes: collections.abc.Sequence[
        tuple[
            typing.Annotated[
                collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
                "FixedSize(3)",
            ],
            typing.Annotated[
                collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
                "FixedSize(3)",
            ],
        ]
    ] = [],
    selection: str = "",
    include_uncut: bool = True,
    backend: str = "auto",
    degree: typing.SupportsInt | typing.SupportsIndex = 2,
    triangulate: bool = False,
    record_parent_ids: bool = True,
) -> dict: ...
def cut_quadrature(
    mesh: typing.Any,
    level_sets: collections.abc.Sequence[str] = [],
    planes: collections.abc.Sequence[
        tuple[
            typing.Annotated[
                collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
                "FixedSize(3)",
            ],
            typing.Annotated[
                collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
                "FixedSize(3)",
            ],
        ]
    ] = [],
    selection: str = "",
    include_uncut: bool = True,
    backend: str = "auto",
    order: typing.SupportsInt | typing.SupportsIndex = 2,
    triangulate: bool = False,
    record_parent_ids: bool = True,
) -> dict: ...
def cylinder(
    radius: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    height: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    nxy: typing.SupportsInt | typing.SupportsIndex = 8,
    nz: typing.SupportsInt | typing.SupportsIndex = 8,
    center: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 0.0],
    cell_type: str = "hexahedron",
    order: typing.SupportsInt | typing.SupportsIndex = 1,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
    complete: bool = False,
) -> typing.Any: ...
def data_calc(
    mesh: typing.Any,
    expression: str,
    location: str = "point",
    output: str = "",
    overwrite: bool = False,
) -> typing.Any: ...
def data_condition(
    mesh: typing.Any,
    location: str = "point",
    names: collections.abc.Sequence[str] = [],
    mode: str = "clamp",
    scope: str = "component",
    lo: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    hi: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    nan_policy: str = "ignore",
    nan_replacement: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    suffix: str = "",
    preserve_dtype: bool = True,
) -> typing.Any: ...
def data_info(mesh: typing.Any) -> list: ...
def data_integrate(mesh: typing.Any, arrays: typing.Any = None) -> list: ...
def data_manage(
    mesh: typing.Any,
    keep: collections.abc.Sequence[tuple[str, str]] = [],
    drop: collections.abc.Sequence[tuple[str, str]] = [],
    rename: collections.abc.Sequence[tuple[str, str, str]] = [],
    ignore_missing: bool = False,
) -> dict: ...
def data_to_sets(mesh: typing.Any, location: str, key: str) -> typing.Any: ...
def dec_operators(
    mesh: typing.Any, star: str = "cotan", positive: bool = False
) -> dict: ...
def decimate(
    mesh: typing.Any,
    target_ratio: typing.SupportsFloat | typing.SupportsIndex = -1.0,
    target_faces: typing.SupportsInt | typing.SupportsIndex = -1,
    max_error: typing.SupportsFloat | typing.SupportsIndex = -1.0,
    placement: str = "optimal",
    preserve_boundary: bool = True,
    preserve_features: bool = True,
    feature_angle: typing.SupportsFloat | typing.SupportsIndex = 30.0,
    frozen: typing.Any = None,
) -> dict: ...
def decimate_bounded(
    mesh: typing.Any,
    target_ratio: typing.SupportsFloat | typing.SupportsIndex = -1.0,
    target_faces: typing.SupportsInt | typing.SupportsIndex = -1,
    max_error: typing.SupportsFloat | typing.SupportsIndex = -1.0,
    placement: str = "optimal",
    preserve_boundary: bool = True,
    preserve_features: bool = True,
    feature_angle: typing.SupportsFloat | typing.SupportsIndex = 30.0,
    frozen: typing.Any = None,
    max_deviation: typing.SupportsFloat | typing.SupportsIndex = -1.0,
    coverage: typing.SupportsFloat | typing.SupportsIndex = 0.999,
    max_faces: typing.SupportsInt | typing.SupportsIndex = -1,
) -> dict: ...
def decimate_volume(
    mesh: typing.Any,
    target_ratio: typing.SupportsFloat | typing.SupportsIndex = -1.0,
    target_cells: typing.SupportsInt | typing.SupportsIndex = -1,
    max_error: typing.SupportsFloat | typing.SupportsIndex = -1.0,
    placement: str = "optimal",
    preserve_boundary: bool = False,
    preserve_features: bool = True,
    feature_angle: typing.SupportsFloat | typing.SupportsIndex = 30.0,
    frozen: typing.Any = None,
) -> dict: ...
def decompress(suffix: str, data: bytes) -> bytes: ...
def deform_arap(
    mesh: typing.Any,
    handle_points: collections.abc.Sequence[
        typing.SupportsInt | typing.SupportsIndex
    ] = [],
    handle_positions: collections.abc.Sequence[
        typing.SupportsFloat | typing.SupportsIndex
    ] = [],
    handle_array: str = "",
    fixed_region: str = "",
    fixed_points: collections.abc.Sequence[
        typing.SupportsInt | typing.SupportsIndex
    ] = [],
    max_iterations: typing.SupportsInt | typing.SupportsIndex = 25,
    tolerance: typing.SupportsFloat | typing.SupportsIndex = 1e-05,
    spokes_and_rims: bool = True,
) -> dict: ...
def deform_cage(
    mesh: typing.Any,
    cage: typing.Any,
    cage_deformed: typing.Any,
    coordinates: str = "mean_value",
) -> dict: ...
def deform_ffd(
    mesh: typing.Any,
    grid_dims: typing.Annotated[
        collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex],
        "FixedSize(3)",
    ],
    displacements: collections.abc.Sequence[
        typing.SupportsFloat | typing.SupportsIndex
    ],
    degrees: typing.Annotated[
        collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [-1, -1, -1],
    box_min: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex] = [],
    box_max: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex] = [],
    region: str = "",
) -> dict: ...
def deform_rbf(
    mesh: typing.Any,
    control_points: collections.abc.Sequence[
        typing.SupportsFloat | typing.SupportsIndex
    ],
    displacements: collections.abc.Sequence[
        typing.SupportsFloat | typing.SupportsIndex
    ],
    kernel: str = "tps",
    radius: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    polynomial: bool = True,
    regularization: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    region: str = "",
) -> dict: ...
def delaunay_2d(
    mesh: typing.Any,
    alpha: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    constraints: bool = False,
    min_angle: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    max_size: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    max_points: typing.SupportsInt | typing.SupportsIndex = 1000000,
) -> dict: ...
def delaunay_3d(
    mesh: typing.Any, alpha: typing.SupportsFloat | typing.SupportsIndex = 0.0
) -> dict: ...
def denoise_surface(
    mesh: typing.Any,
    method: str = "bilateral",
    normal_iterations: typing.SupportsInt | typing.SupportsIndex = 10,
    vertex_iterations: typing.SupportsInt | typing.SupportsIndex = 10,
    sigma_spatial: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    sigma_normal: typing.SupportsFloat | typing.SupportsIndex = 0.35,
    fix_boundary: bool = True,
    guard_foldover: bool = True,
    region: str = "",
) -> dict: ...
def detect_color_depth(
    no_color: typing.Any = None, color_term: typing.Any = None, term: typing.Any = None
) -> str: ...
def detect_format(path: str) -> list: ...
def deviation(
    scan: typing.Any,
    reference: typing.Any = None,
    primitive_type: typing.SupportsInt | typing.SupportsIndex = 0,
    primitive_params: collections.abc.Sequence[
        typing.SupportsFloat | typing.SupportsIndex
    ] = [],
    tolerance: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    bins: typing.SupportsInt | typing.SupportsIndex = 20,
    range_min: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    range_max: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    max_normal_angle: typing.SupportsFloat | typing.SupportsIndex = 90.0,
    reference_region: str = "",
    attach: bool = True,
    register: bool = False,
) -> dict: ...
def deviation_regions(
    mesh: typing.Any,
    tolerance: typing.SupportsFloat | typing.SupportsIndex,
    field: str = "deviation:distance",
    prefix: str = "deviation:",
    min_area: typing.SupportsFloat | typing.SupportsIndex = 0.0,
) -> dict: ...
def dex_read(arg0: str) -> typing.Any: ...
def dex_write(arg0: str, arg1: typing.Any) -> None: ...
def diagnose(
    mesh: typing.Any,
    tolerance: typing.SupportsFloat | typing.SupportsIndex = 1e-09,
    relative: bool = True,
    check_intersections: bool = True,
    quality: bool = True,
    needle_ratio: typing.SupportsFloat | typing.SupportsIndex = 0.01,
    cap_angle: typing.SupportsFloat | typing.SupportsIndex = 177.0,
    max_listed: typing.SupportsInt | typing.SupportsIndex = 100,
    fail_on: collections.abc.Sequence[str] = [],
) -> dict: ...
def diff(
    mesh_a: typing.Any,
    mesh_b: typing.Any,
    atol: typing.SupportsFloat | typing.SupportsIndex = 1e-12,
    rtol: typing.SupportsFloat | typing.SupportsIndex = 1e-09,
    unordered: bool = False,
    max_reported: typing.SupportsInt | typing.SupportsIndex = 10,
) -> dict: ...
def discretize_levelset(
    mesh: typing.Any,
    level_set: str,
    isovalue: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    remove_small_components: typing.SupportsFloat | typing.SupportsIndex = -1.0,
    materials: list = [],
    params: dict = {},
) -> dict: ...
def disk(
    radius: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    n: typing.SupportsInt | typing.SupportsIndex = 8,
    center: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 0.0],
    cell_type: str = "quad",
    order: typing.SupportsInt | typing.SupportsIndex = 1,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
    complete: bool = False,
) -> typing.Any: ...
def distance_to_surface(
    query: typing.Any,
    surface: typing.Any,
    sign: str = "pseudonormal",
    weight: str = "angle",
    location: str = "corner",
    band: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    record_closest_cell: bool = False,
    record_inside: bool = False,
    watertight_check: str = "warn",
    surface_region: str = "",
    grid_cell_size: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    max_winding_work: typing.SupportsFloat | typing.SupportsIndex = 2000000000.0,
) -> dict: ...
def dolfin_read(arg0: str) -> typing.Any: ...
def dolfin_write(arg0: str, arg1: typing.Any) -> None: ...
def dxf_read(arg0: str) -> typing.Any: ...
def dxf_write(arg0: str, arg1: typing.Any) -> None: ...
def e57_read(
    path: str,
    scan: typing.SupportsInt | typing.SupportsIndex = -1,
    apply_pose: bool = True,
) -> typing.Any: ...
def e57_write(arg0: str, arg1: typing.Any) -> None: ...
def edit_regions(mesh: typing.Any, edits: list) -> typing.Any: ...
def egrid_read(
    path: str,
    pinch_tolerance: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    drop_inactive: bool = False,
    mapaxes: bool = False,
    siblings: bool = True,
    points_only: bool = False,
    arrays: typing.Any = None,
    time_step: typing.SupportsInt | typing.SupportsIndex = 0,
) -> typing.Any: ...
def egrid_time_values(path: str) -> list[float]: ...
def egrid_write(
    path: str,
    mesh: typing.Any,
    dims: (
        typing.Annotated[
            collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex],
            "FixedSize(3)",
        ]
        | None
    ) = None,
) -> None: ...
def elmer_read(
    path: str,
    points_only: bool = False,
    arrays: typing.Any = None,
    piece: typing.Any = None,
    lenient: bool = False,
) -> typing.Any: ...
def elmer_write(path: str, mesh: typing.Any, halo: bool = False) -> None: ...
def encode_cast(
    mesh: typing.Any, options: dict = {}, text: dict = {}, snapshot: dict = {}
) -> str: ...
def encode_png(
    image: typing.Annotated[numpy.typing.ArrayLike, numpy.uint8],
    compress: typing.SupportsInt | typing.SupportsIndex = 0,
) -> bytes: ...
def encode_text(
    image: typing.Annotated[numpy.typing.ArrayLike, numpy.uint8],
    text: dict = {},
    notes: collections.abc.Sequence[str] = [],
) -> str: ...
def ensight_read(
    path: str, time_step: typing.SupportsInt | typing.SupportsIndex = 0
) -> typing.Any: ...
def ensight_write(
    path: str, mesh: typing.Any, binary: bool = True, fortran: bool = False
) -> None: ...
def error_metric(
    mesh: typing.Any,
    array: str,
    target_vertices: typing.SupportsFloat | typing.SupportsIndex,
    norm: typing.SupportsFloat | typing.SupportsIndex = 2.0,
    hmin: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    hmax: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    gradation: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    output: str = "metric",
    overwrite: bool = False,
) -> dict: ...
def error_size(
    mesh: typing.Any,
    error_array: str = "error:zz",
    target_error: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    order: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    min_size: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    max_size: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    output: str = "size",
    overwrite: bool = False,
) -> dict: ...
def estimate_error(
    mesh: typing.Any,
    array: str,
    method: str = "zz",
    marking: str = "none",
    marking_value: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    output: str = "",
    marked_name: str = "",
    overwrite: bool = False,
) -> dict: ...
def estimate_normals(
    mesh: typing.Any,
    k: typing.SupportsInt | typing.SupportsIndex = 16,
    orientation: str = "consistent",
    viewpoint: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 0.0],
    record_variation: bool = False,
) -> dict: ...
def evaluate_cells(
    mesh: typing.Any,
    cells: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex],
    reference_points: collections.abc.Sequence[
        typing.SupportsFloat | typing.SupportsIndex
    ],
    fields: collections.abc.Sequence[str] = [],
    derivatives: bool = False,
) -> dict: ...
def exaggerate(
    mesh: typing.Any,
    field: str = "deviation:distance",
    scale: typing.SupportsFloat | typing.SupportsIndex = 10.0,
    clamp: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    smooth_fraction: typing.SupportsFloat | typing.SupportsIndex = 0.01,
) -> dict: ...
def exodus_read(
    path: str,
    time_step: typing.SupportsInt | typing.SupportsIndex = 0,
    piece: typing.Any = None,
) -> typing.Any: ...
def exodus_write(arg0: str, arg1: typing.Any) -> None: ...
def extract_skeleton(
    mesh: typing.Any,
    max_iterations: typing.SupportsInt | typing.SupportsIndex = 10,
    contraction_weight: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    attraction_weight: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    volume_tolerance: typing.SupportsFloat | typing.SupportsIndex = 0.0001,
    merge_tolerance: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    recenter: bool = True,
) -> dict: ...
def extract_skin(mesh: typing.Any, linearize: bool = False) -> typing.Any: ...
def extract_surface(
    mesh: typing.Any, record_parent_ids: bool = False
) -> typing.Any: ...
def extrude(
    mesh: typing.Any,
    direction: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 1.0],
    num_layers: typing.SupportsInt | typing.SupportsIndex = 1,
    ratio: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    offsets: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex] = [],
    record_layers: bool = False,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
) -> dict: ...
def face_support(
    solid: typing.Any,
    scan: typing.Any,
    tolerance: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    measured_share: typing.SupportsFloat | typing.SupportsIndex = 0.9,
    inferred_share: typing.SupportsFloat | typing.SupportsIndex = 0.1,
    hole_data: str = "repair:hole",
) -> dict: ...
def farthest_point_order(
    points: typing.Annotated[numpy.typing.ArrayLike, numpy.float64],
    count: typing.SupportsInt | typing.SupportsIndex,
    first: typing.SupportsInt | typing.SupportsIndex,
) -> tuple[numpy.typing.NDArray[numpy.int64], int]: ...
def feature_edges(
    mesh: typing.Any,
    feature_angle: typing.SupportsFloat | typing.SupportsIndex = 30.0,
    feature: bool = True,
    boundary: bool = True,
    non_manifold: bool = True,
    inconsistent: bool = True,
    region: str = "",
) -> dict: ...
def febio_read(
    path: str,
    points_only: bool = False,
    arrays: typing.Any = None,
    lenient: bool = False,
) -> typing.Any: ...
def febio_write(arg0: str, arg1: typing.Any) -> None: ...
def femap_read(
    path: str,
    points_only: bool = False,
    arrays: typing.Any = None,
    time_step: typing.SupportsInt | typing.SupportsIndex = 0,
) -> typing.Any: ...
def femap_time_values(arg0: str) -> list[float]: ...
def femap_write(arg0: str, arg1: typing.Any) -> None: ...
def fichera(
    n: typing.SupportsInt | typing.SupportsIndex = 2,
    size: typing.SupportsFloat | typing.SupportsIndex = 2.0,
    center: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 0.0],
    cell_type: str = "hexahedron",
    order: typing.SupportsInt | typing.SupportsIndex = 1,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
    complete: bool = False,
) -> typing.Any: ...
def field_unit_from_name(
    name: str,
) -> typing.Annotated[list[float], "FixedSize(8)"]: ...
def field_unit_from_text(text: str) -> typing.Any: ...
def field_unit_name(
    unit: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(8)",
    ]
) -> str: ...
def fill_holes(
    mesh: typing.Any,
    max_hole_edges: typing.SupportsInt | typing.SupportsIndex,
    max_hole_size: typing.SupportsFloat | typing.SupportsIndex,
    relative: bool,
    fill_style: str,
    refine: bool,
    density: typing.SupportsFloat | typing.SupportsIndex,
    keep_boundaries: collections.abc.Sequence[str],
    fill_value: typing.SupportsFloat | typing.SupportsIndex,
    region_for_new_cells: str,
    record_parent_ids: bool,
) -> dict: ...
def filter_points(
    mesh: typing.Any,
    statistical_k: typing.SupportsInt | typing.SupportsIndex = 0,
    std_ratio: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    radius: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    min_neighbors: typing.SupportsInt | typing.SupportsIndex = 4,
    voxel_size: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    min_distance: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    voxel_mode: str = "nearest",
) -> dict: ...
def find_interface(
    mesh: typing.Any,
    region_a: typing.Any,
    region_b: typing.Any,
    mesh_b: typing.Any = None,
    mode: str = "conforming",
    master: str = "a",
    gap_tolerance: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    angle_tolerance: typing.SupportsFloat | typing.SupportsIndex = 30.0,
    overlap_tolerance: typing.SupportsFloat | typing.SupportsIndex = 0.0,
) -> dict: ...
def find_intersections(
    mesh: typing.Any,
    other: typing.Any = None,
    region: str = "",
    region_other: str = "",
    attach_flags: bool = True,
    segments: bool = True,
    max_pairs: typing.SupportsInt | typing.SupportsIndex = 0,
) -> dict: ...
def find_symmetry_plane(
    mesh: typing.Any,
    seed_origin: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 0.0],
    seed_normal: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 0.0],
    tolerance: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    min_share: typing.SupportsFloat | typing.SupportsIndex = 0.9,
    max_samples: typing.SupportsInt | typing.SupportsIndex = 4000,
    max_iterations: typing.SupportsInt | typing.SupportsIndex = 50,
) -> dict: ...
def fit_cad(
    mesh: typing.Any,
    path: str = "",
    tolerance: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    exact_edges: bool = True,
    types: typing.SupportsInt | typing.SupportsIndex = 62,
    mesh_deflection: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    max_demotion_rounds: typing.SupportsInt | typing.SupportsIndex = 8,
    freeform: bool = True,
    freeform_degree: typing.SupportsInt | typing.SupportsIndex = 3,
    freeform_max_control: typing.SupportsInt | typing.SupportsIndex = 64,
    freeform_split: bool = True,
    fillets: bool = True,
    threads: bool = True,
    merge_faces: bool = True,
    backend: str = "auto",
    refine_segmentation: bool = False,
    refine_tolerance: typing.SupportsFloat | typing.SupportsIndex = 0.001,
    relative_tolerance: bool = True,
    normal_weight: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    refine_epsilon: typing.SupportsFloat | typing.SupportsIndex = 0.001,
    max_refine_iterations: typing.SupportsInt | typing.SupportsIndex = 10,
    allow_split: bool = True,
    allow_merge: bool = True,
    ransac_seed: typing.SupportsInt | typing.SupportsIndex = 7882833615064607531,
    freeform_general: bool = False,
    freeform_tolerance: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    freeform_smoothing: typing.SupportsFloat | typing.SupportsIndex = 1e-12,
    max_freeform_poles: typing.SupportsInt | typing.SupportsIndex = 40,
    max_freeform_iterations: typing.SupportsInt | typing.SupportsIndex = 30,
    max_freeform_splits: typing.SupportsInt | typing.SupportsIndex = 2,
    sew_tolerance: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    extend_surfaces: bool = False,
    snap_junctions: bool = False,
    face_deviation: bool = False,
    freeform_mode: str = "legacy",
    freeform_parameterization: str = "auto",
    extraordinary_vertex: str = "g1x",
    local_refine: str = "knots",
    freeform_g1_tolerance_deg: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    freeform_max_control_points: typing.SupportsInt | typing.SupportsIndex = 400,
    layout_target_patch_size: typing.SupportsFloat | typing.SupportsIndex = 0.1,
    layout_max_valence_deviation: typing.SupportsInt | typing.SupportsIndex = 2,
    resegment_rounds: typing.SupportsInt | typing.SupportsIndex = 2,
    layout_snap_to_features: bool = True,
    validate_by_surface_sampling: bool = True,
    constrain_primitives: bool = False,
    validation_report: bool = False,
    validation_acceptance: bool = False,
    freeform_fit_schedule: str = "legacy",
    freeform_objective: str = "default",
    kinematic_surfaces: bool = False,
    freeform_g1_solve: str = "sweeps",
) -> dict: ...
def fit_cad_iterate(
    scan: typing.Any,
    step_path: str = "",
    segment_tolerance: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    fit_tolerance: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    target_within: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    target_explained: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    part_class: str = "any",
    max_rounds: typing.SupportsInt | typing.SupportsIndex = 4,
    worst_faces: typing.SupportsInt | typing.SupportsIndex = 3,
    refine_factor: typing.SupportsFloat | typing.SupportsIndex = 0.25,
    min_patch_cells: typing.SupportsInt | typing.SupportsIndex = 1,
    backend: str = "auto",
) -> dict: ...
def fit_curves(
    mesh: typing.Any,
    tolerance: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    snap_angle: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    normal: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 0.0],
    min_arc_points: typing.SupportsInt | typing.SupportsIndex = 4,
    min_arc_sweep: typing.SupportsFloat | typing.SupportsIndex = 5.0,
) -> dict: ...
def fit_primitives(
    mesh: typing.Any,
    patch_data: str = "segment:patch",
    tolerance: typing.SupportsFloat | typing.SupportsIndex = 0.001,
    relative: bool = True,
    min_inlier_fraction: typing.SupportsFloat | typing.SupportsIndex = 0.9,
    types: typing.SupportsInt | typing.SupportsIndex = 62,
    max_iterations: typing.SupportsInt | typing.SupportsIndex = 50,
    region: str = "",
    seeds: collections.abc.Sequence[
        typing.Annotated[
            collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
            "FixedSize(3)",
        ]
    ] = [],
    feature_angle: typing.SupportsFloat | typing.SupportsIndex = 30.0,
    rim_angle: typing.SupportsFloat | typing.SupportsIndex = 15.0,
    output_region: str = "fit:feature",
    used_points: str = "auto",
    criterion: str = "least_squares",
) -> dict: ...
def fix_cell_orientation(
    mesh: typing.Any, types: collections.abc.Sequence[str]
) -> dict: ...
def flac3d_read(arg0: str) -> typing.Any: ...
def flac3d_write(arg0: str, arg1: typing.Any, arg2: str, arg3: bool) -> None: ...
def flip_normals(mesh: typing.Any, region: str = "") -> dict: ...
def fluent_h5_read(
    path: str, data: str = "", sibling_data: bool = True
) -> typing.Any: ...
def fluent_h5_write(arg0: str, arg1: typing.Any) -> None: ...
def flux_read(arg0: str) -> typing.Any: ...
def flux_write(arg0: str, arg1: typing.Any) -> None: ...
def frd_read(
    path: str,
    points_only: bool = False,
    arrays: typing.Any = None,
    time_step: typing.SupportsInt | typing.SupportsIndex = 0,
    derived: bool = False,
) -> typing.Any: ...
def frd_write(
    path: str, mesh: typing.Any, long_ids: bool = True, binary: bool = False
) -> None: ...
def freefem_read(arg0: str) -> typing.Any: ...
def freefem_write(arg0: str, arg1: typing.Any) -> None: ...
def freesurfer_read(
    path: str, curv: collections.abc.Sequence[str] = [], annot: str = ""
) -> typing.Any: ...
def freesurfer_write(arg0: str, arg1: typing.Any) -> None: ...
def freesurfer_write_annot(
    path: str, mesh: typing.Any, array_name: str = "freesurfer:annot"
) -> None: ...
def freesurfer_write_curv(path: str, mesh: typing.Any, array_name: str) -> None: ...
def geo_sphere(
    radius: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    n: typing.SupportsInt | typing.SupportsIndex = 4,
    center: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 0.0],
    order: typing.SupportsInt | typing.SupportsIndex = 1,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
    complete: bool = False,
) -> typing.Any: ...
def geodesic_distance(
    mesh: typing.Any,
    sources: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex] = [],
    source_region: str = "",
    time_factor: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    tolerance: typing.SupportsFloat | typing.SupportsIndex = 1e-10,
    max_iterations: typing.SupportsInt | typing.SupportsIndex = 0,
    intrinsic_delaunay: bool = False,
) -> dict: ...
def geodesic_voronoi(
    mesh: typing.Any,
    sources: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex] = [],
    seed_points: collections.abc.Sequence[
        typing.SupportsFloat | typing.SupportsIndex
    ] = [],
    attach_cell_labels: bool = True,
) -> dict: ...
def gid_read(
    path: str, time_step: typing.SupportsInt | typing.SupportsIndex = 0
) -> typing.Any: ...
def gid_write(
    path: str,
    mesh: typing.Any,
    mode: str = "auto",
    analysis_name: str = "meshio++",
    step: typing.SupportsFloat | typing.SupportsIndex = 1.0,
) -> None: ...
def gid_write_series(
    path: str,
    next_step: collections.abc.Callable,
    mode: str = "auto",
    analysis_name: str = "meshio++",
) -> None: ...
def gifti_read(arg0: str) -> typing.Any: ...
def gifti_write(arg0: str, arg1: typing.Any) -> None: ...
def gltf_read(
    path: str,
    points_only: bool = False,
    arrays: typing.Any = None,
    weld: bool = False,
    time_step: typing.SupportsInt | typing.SupportsIndex = 0,
) -> typing.Any: ...
def gltf_write(
    path: str,
    mesh: typing.Any,
    container: str = "auto",
    up_axis: str = "auto",
    normal_weight: str = "angle",
    normals: bool = True,
    fields: bool = True,
    recenter: bool = True,
    by_region: bool = True,
    unlit: bool = True,
    split_angle: typing.SupportsFloat | typing.SupportsIndex = 30.0,
    scale: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    color_by: str = "",
    component: typing.SupportsInt | typing.SupportsIndex | None = None,
    cmap: str = "viridis",
    vmin: typing.SupportsFloat | typing.SupportsIndex | None = None,
    vmax: typing.SupportsFloat | typing.SupportsIndex | None = None,
    nan_color: str = "#808080",
    compression: str = "none",
) -> None: ...
def gmsh22_write(arg0: str, arg1: typing.Any, arg2: bool) -> None: ...
def gmsh41_write(
    path: str, mesh: typing.Any, binary: bool, bounding_entities: typing.Any = None
) -> None: ...
def gmsh_read(
    path: str,
    points_only: bool = False,
    arrays: typing.Any = None,
    time_step: typing.SupportsInt | typing.SupportsIndex = 0,
) -> typing.Any: ...
def gradient(
    mesh: typing.Any,
    array: str,
    operator_: str = "gradient",
    method: str = "green-gauss",
    location: str = "cell",
    output: str = "",
    component: typing.SupportsInt | typing.SupportsIndex = -1,
    overwrite: bool = False,
) -> dict: ...
def graph_partitioner_names() -> list[str]: ...
def grdecl_read(
    path: str,
    pinch_tolerance: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    drop_inactive: bool = False,
    mapaxes: bool = False,
    siblings: bool = True,
    points_only: bool = False,
    arrays: typing.Any = None,
    time_step: typing.SupportsInt | typing.SupportsIndex = 0,
) -> typing.Any: ...
def grdecl_write(
    path: str,
    mesh: typing.Any,
    dims: (
        typing.Annotated[
            collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex],
            "FixedSize(3)",
        ]
        | None
    ) = None,
) -> None: ...
def grid(
    dims: typing.Annotated[
        collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex],
        "FixedSize(3)",
    ],
    origin: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 0.0],
    spacing: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [1.0, 1.0, 1.0],
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
) -> typing.Any: ...
def h5m_read(arg0: str) -> typing.Any: ...
def h5m_write(
    arg0: str,
    arg1: typing.Any,
    arg2: bool,
    arg3: typing.SupportsInt | typing.SupportsIndex,
) -> None: ...
def has_boolean_provider() -> bool: ...
def has_crs_provider() -> bool: ...
def hausdorff_distance(
    a: typing.Any,
    b: typing.Any,
    face_samples: typing.SupportsInt | typing.SupportsIndex = 0,
    region_a: str = "",
    region_b: str = "",
    grid_cell_size: typing.SupportsFloat | typing.SupportsIndex = 0.0,
) -> dict: ...
def helix(
    radius: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    pitch: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    turns: typing.SupportsFloat | typing.SupportsIndex = 2.0,
    n: typing.SupportsInt | typing.SupportsIndex = 32,
    center: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 0.0],
    order: typing.SupportsInt | typing.SupportsIndex = 1,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
    complete: bool = False,
) -> typing.Any: ...
def helmholtz_hodge(
    mesh: typing.Any,
    array: str,
    location: str = "point",
    star: str = "cotan",
    tolerance: typing.SupportsFloat | typing.SupportsIndex = 1e-13,
    overwrite: bool = False,
) -> dict: ...
def hessian(
    mesh: typing.Any,
    array: str,
    method: str = "green-gauss",
    location: str = "cell",
    output: str = "",
    overwrite: bool = False,
) -> dict: ...
def hmf_read(arg0: str) -> typing.Any: ...
def hmf_write(
    arg0: str, arg1: typing.Any, arg2: typing.SupportsInt | typing.SupportsIndex
) -> None: ...
def honeycomb(
    dims: typing.Annotated[
        collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex],
        "FixedSize(2)",
    ] = [4, 4],
    edge: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    origin: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 0.0],
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
) -> typing.Any: ...
def icosa_sphere(
    radius: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    subdivisions: typing.SupportsInt | typing.SupportsIndex = 2,
    center: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 0.0],
    order: typing.SupportsInt | typing.SupportsIndex = 1,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
    complete: bool = False,
) -> typing.Any: ...
def iga_bezier_extract_brep(
    brep: typing.Any, face: typing.SupportsInt | typing.SupportsIndex = 0
) -> typing.Any: ...
def iga_bezier_extract_nurbs(
    nurbs: typing.Any, patch: typing.SupportsInt | typing.SupportsIndex = 0
) -> typing.Any: ...
def iga_bezier_extract_operators_brep(
    brep: typing.Any, face: typing.SupportsInt | typing.SupportsIndex = 0
) -> dict: ...
def iga_bezier_extract_operators_nurbs(
    nurbs: typing.Any, patch: typing.SupportsInt | typing.SupportsIndex = 0
) -> dict: ...
def iga_closest_point_brep(
    brep: typing.Any,
    face: typing.SupportsInt | typing.SupportsIndex,
    points: typing.Any,
) -> dict: ...
def iga_closest_point_nurbs(
    nurbs: typing.Any,
    patch: typing.SupportsInt | typing.SupportsIndex,
    points: typing.Any,
) -> dict: ...
def iga_evaluate_brep(
    brep: typing.Any,
    face: typing.SupportsInt | typing.SupportsIndex,
    params: typing.Any,
    derivatives: typing.SupportsInt | typing.SupportsIndex = 0,
    trim_samples: typing.SupportsInt | typing.SupportsIndex = 16,
) -> dict: ...
def iga_evaluate_nurbs(
    nurbs: typing.Any,
    patch: typing.SupportsInt | typing.SupportsIndex,
    params: typing.Any,
    derivatives: typing.SupportsInt | typing.SupportsIndex = 0,
) -> dict: ...
def iga_refine_brep(
    brep: typing.Any,
    subdivisions: typing.Annotated[
        collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [1, 1, 1],
    elevate: typing.Annotated[
        collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0, 0, 0],
    sample_subdivisions: typing.SupportsInt | typing.SupportsIndex = 0,
    trim_samples: typing.SupportsInt | typing.SupportsIndex = 16,
    edges: bool = True,
    trim: bool = True,
) -> typing.Any: ...
def iga_refine_nurbs(
    nurbs: typing.Any,
    subdivisions: typing.Annotated[
        collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [1, 1, 1],
    elevate: typing.Annotated[
        collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0, 0, 0],
    sample_subdivisions: typing.SupportsInt | typing.SupportsIndex = 0,
) -> typing.Any: ...
def iga_remove_knots_brep(
    brep: typing.Any,
    face: typing.SupportsInt | typing.SupportsIndex = 0,
    direction: typing.SupportsInt | typing.SupportsIndex = 0,
    knots: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex] = [],
    tolerance: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    sample_subdivisions: typing.SupportsInt | typing.SupportsIndex = 0,
) -> tuple[typing.Any, dict]: ...
def iga_remove_knots_nurbs(
    nurbs: typing.Any,
    patch: typing.SupportsInt | typing.SupportsIndex = 0,
    direction: typing.SupportsInt | typing.SupportsIndex = 0,
    knots: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex] = [],
    tolerance: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    sample_subdivisions: typing.SupportsInt | typing.SupportsIndex = 0,
) -> tuple[typing.Any, dict]: ...
def iga_sample_brep(
    brep: typing.Any,
    subdivisions: typing.SupportsInt | typing.SupportsIndex = 0,
    trim_samples: typing.SupportsInt | typing.SupportsIndex = 16,
    edges: bool = True,
    trim: bool = True,
) -> typing.Any: ...
def iga_sample_nurbs(
    nurbs: typing.Any, subdivisions: typing.SupportsInt | typing.SupportsIndex = 0
) -> typing.Any: ...
def iges_read(
    path: str,
    deflection: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    angular_deflection: typing.SupportsFloat | typing.SupportsIndex = 0.5,
    heal: bool = False,
    sew_tolerance: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    geometry: str = "auto",
) -> typing.Any: ...
def interpolate(
    source: typing.Any,
    target: typing.Any,
    method: str = "nearest",
    arrays: typing.Any = None,
    extrapolate: bool = False,
    default_value: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    on_conflict: str = "error",
) -> typing.Any: ...
def intrinsic_delaunay(
    mesh: typing.Any, max_flips: typing.SupportsInt | typing.SupportsIndex = 0
) -> dict: ...
def ip_read(arg0: str) -> typing.Any: ...
def ip_to_cells(
    mesh: typing.Any,
    arrays: collections.abc.Sequence[str] = [],
    drop_metadata: bool = True,
) -> tuple[typing.Any, dict]: ...
def ip_to_points(
    mesh: typing.Any,
    arrays: collections.abc.Sequence[str] = [],
    drop_source: bool = False,
) -> tuple[typing.Any, dict]: ...
def ip_write(arg0: str, arg1: typing.Any) -> None: ...
def isosurface(
    mesh: typing.Any,
    array: str,
    isovalues: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
    component: typing.SupportsInt | typing.SupportsIndex = -1,
    record_parent_ids: bool = False,
    method: str = "tetra",
    gradient: str = "",
    return_report: bool = False,
) -> typing.Any: ...
def laplacian_eigenmodes(
    mesh: typing.Any,
    num_modes: typing.SupportsInt | typing.SupportsIndex = 10,
    tolerance: typing.SupportsFloat | typing.SupportsIndex = 1e-08,
    max_iterations: typing.SupportsInt | typing.SupportsIndex = 0,
    intrinsic_delaunay: bool = False,
) -> dict: ...
def las_read(
    path: str,
    every: typing.SupportsInt | typing.SupportsIndex = 1,
    arrays: typing.Any = None,
    points_only: bool = False,
) -> typing.Any: ...
def las_write(arg0: str, arg1: typing.Any) -> None: ...
def laz_write(arg0: str, arg1: typing.Any) -> None: ...
def libmesh_read(arg0: str) -> typing.Any: ...
def libmesh_write(arg0: str, arg1: typing.Any) -> None: ...
def line(
    n: typing.SupportsInt | typing.SupportsIndex = 8,
    start: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 0.0],
    end: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [1.0, 0.0, 0.0],
    order: typing.SupportsInt | typing.SupportsIndex = 1,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
    complete: bool = False,
) -> typing.Any: ...
def locate_points(
    mesh: typing.Any,
    points: typing.Annotated[numpy.typing.ArrayLike, numpy.float64],
    tolerance: typing.SupportsFloat | typing.SupportsIndex = 1e-12,
) -> dict: ...
def loft(
    sections: collections.abc.Sequence[typing.Any],
    subdivisions_per_span: typing.SupportsInt | typing.SupportsIndex = 4,
    interpolation: str = "catmull-rom",
    closed: bool = False,
    cap_ends: bool = True,
    allow_folded: bool = False,
    record_layers: bool = False,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
) -> dict: ...
def lsdyna_binout_read(
    path: str,
    points_only: bool = False,
    arrays: typing.Any = None,
    time_step: typing.SupportsInt | typing.SupportsIndex = 0,
) -> typing.Any: ...
def lsdyna_binout_time_values(arg0: str) -> list[float]: ...
def lsdyna_binout_write(
    path: str,
    mesh: typing.Any,
    split_size: typing.SupportsInt | typing.SupportsIndex = 0,
    word_size: typing.SupportsInt | typing.SupportsIndex = 8,
    big_endian: bool = False,
) -> None: ...
def lsdyna_d3plot_read(
    path: str,
    points_only: bool = False,
    arrays: typing.Any = None,
    time_step: typing.SupportsInt | typing.SupportsIndex = 0,
) -> typing.Any: ...
def lsdyna_d3plot_time_values(arg0: str) -> list[float]: ...
def lsdyna_d3plot_write(
    path: str,
    mesh: typing.Any,
    max_file_bytes: typing.SupportsInt | typing.SupportsIndex = 1073741824,
    double: bool = False,
) -> None: ...
def lsdyna_read(arg0: str) -> typing.Any: ...
def lsdyna_write(arg0: str, arg1: typing.Any) -> None: ...
def lshape(
    n: typing.SupportsInt | typing.SupportsIndex = 4,
    size: typing.SupportsFloat | typing.SupportsIndex = 2.0,
    center: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 0.0],
    cell_type: str = "quad",
    order: typing.SupportsInt | typing.SupportsIndex = 1,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
    complete: bool = False,
) -> typing.Any: ...
def marc_read(arg0: str) -> typing.Any: ...
def marc_t19_read(
    path: str,
    points_only: bool = False,
    arrays: typing.Any = None,
    time_step: typing.SupportsInt | typing.SupportsIndex = 0,
) -> typing.Any: ...
def marc_t19_time_values(arg0: str) -> list[float]: ...
def marc_t19_write(path: str, mesh: typing.Any) -> None: ...
def marc_write(path: str, mesh: typing.Any) -> None: ...
def mass_properties(
    mesh: typing.Any,
    density: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    density_array: str = "",
    region: str = "",
    thickness: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    about: str = "centroid",
) -> dict: ...
def match_periodic_nodes(
    mesh: typing.Any,
    slave: dict,
    master: dict,
    matrix: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
    atol: typing.SupportsFloat | typing.SupportsIndex = 1e-08,
    require_complete: bool = True,
) -> dict: ...
def mdpa_cad_json_path(arg0: str) -> str: ...
def mdpa_read(arg0: str) -> typing.Any: ...
def mdpa_read_info(path: str, lenient: bool = False) -> tuple[typing.Any, dict]: ...
def mdpa_write(arg0: str, arg1: typing.Any) -> None: ...
def mdpa_write_info(path: str, mesh: typing.Any, info: dict) -> None: ...
def measure(mesh: typing.Any, spec: str) -> dict: ...
def measure_element_primitive(
    mesh: typing.Any, name: str
) -> tuple[int, list[float]]: ...
def med_mesh_names(arg0: str) -> list[str]: ...
def med_read(
    path: str,
    time_step: typing.SupportsInt | typing.SupportsIndex = 0,
    lenient: bool = False,
) -> typing.Any: ...
def med_read_named(
    path: str, name: str, time_step: typing.SupportsInt | typing.SupportsIndex = 0
) -> typing.Any: ...
def med_write(
    arg0: str,
    arg1: typing.Any,
    arg2: collections.abc.Mapping[
        typing.SupportsInt | typing.SupportsIndex, collections.abc.Sequence[str]
    ],
    arg3: collections.abc.Mapping[
        typing.SupportsInt | typing.SupportsIndex, collections.abc.Sequence[str]
    ],
    arg4: collections.abc.Sequence[collections.abc.Sequence[str]],
    arg5: str,
    arg6: str,
    arg7: str,
    arg8: str,
    arg9: collections.abc.Mapping[typing.SupportsInt | typing.SupportsIndex, str],
    arg10: collections.abc.Mapping[typing.SupportsInt | typing.SupportsIndex, str],
    arg11: str,
) -> None: ...
def med_write_multi(
    arg0: str, arg1: list, arg2: collections.abc.Sequence[str], arg3: str
) -> None: ...
def medit_read_ascii(arg0: str) -> typing.Any: ...
def medit_read_binary(arg0: str) -> typing.Any: ...
def medit_sol_read(arg0: str) -> typing.Any: ...
def medit_sol_read_into(arg0: str, arg1: typing.Any) -> typing.Any: ...
def medit_sol_write(arg0: str, arg1: typing.Any) -> None: ...
def medit_write_ascii(arg0: str, arg1: typing.Any) -> None: ...
def medit_write_binary(arg0: str, arg1: typing.Any) -> None: ...
def merge(
    meshes: collections.abc.Sequence,
    weld: bool = False,
    atol: typing.SupportsFloat | typing.SupportsIndex = 1e-08,
    source_tag: bool = True,
    data_policy: str = "intersection",
    drop_duplicate_cells: bool = False,
) -> dict: ...
def merge_partitions(
    pieces: collections.abc.Sequence, drop_ghosts: bool = True
) -> dict: ...
def mesh_boolean(
    a: typing.Any, b: typing.Any, op: str = "union", backend: str = ""
) -> dict: ...
def mesh_cad_surface(
    brep: typing.Any,
    target_size: typing.SupportsFloat | typing.SupportsIndex,
    max_chordal_deviation: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    min_points_per_edge: typing.SupportsInt | typing.SupportsIndex = 0,
    tolerance: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    record_face_ids: bool = True,
    edges: bool = True,
    match_unreferenced_trims: bool = True,
    strict: bool = False,
    max_points: typing.SupportsInt | typing.SupportsIndex = 50000000,
    min_angle: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    smooth_iterations: typing.SupportsInt | typing.SupportsIndex = 0,
    smooth_method: str = "laplacian",
    order: typing.SupportsInt | typing.SupportsIndex = 1,
    grading: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    curvature_deviation: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    cells_across_gaps: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    pole_rings: typing.SupportsInt | typing.SupportsIndex = 0,
    face_sizes: typing.Any = None,
    edge_sizes: typing.Any = None,
    background: typing.Any = None,
    background_array: str = "size",
    virtual_edges: bool = False,
    metric: str = "mean",
    reparam_condition_number: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    model_tolerances: bool = True,
    virtual_faces: bool = True,
    lop_corners: bool = False,
    metric_background: typing.Any = None,
    metric_array: str = "",
    metric_error: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    untangle: bool = False,
    quads: str = "none",
    quad_pairs: str = "matching",
) -> dict: ...
def mesh_domain(
    mesh: typing.Any,
    hsiz: typing.SupportsFloat | typing.SupportsIndex = -1.0,
    size: str = "",
    holes: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex] = [],
    params: dict = {},
) -> dict: ...
def mesh_operator(
    mesh: typing.Any,
    kind: typing.SupportsInt | typing.SupportsIndex = 0,
    intrinsic_delaunay: bool = False,
) -> dict: ...
def meshes_equal(
    mesh_a: typing.Any,
    mesh_b: typing.Any,
    atol: typing.SupportsFloat | typing.SupportsIndex = 1e-12,
    rtol: typing.SupportsFloat | typing.SupportsIndex = 1e-09,
) -> bool: ...
def metric_from_hessian(
    mesh: typing.Any,
    hessian: str,
    error: typing.SupportsFloat | typing.SupportsIndex = 0.01,
    hmin: typing.SupportsFloat | typing.SupportsIndex = 0.001,
    hmax: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    output: str = "metric",
) -> typing.Any: ...
def mfem_read(
    path: str,
    grid_functions: collections.abc.Sequence[tuple[str, str]] = [],
    piece: typing.Any = None,
) -> typing.Any: ...
def mfem_write(
    path: str, mesh: typing.Any, grid_functions: bool = False, nurbs: typing.Any = None
) -> None: ...
def mff_read(arg0: str) -> typing.Any: ...
def mff_write(arg0: str, arg1: typing.Any) -> None: ...
def mfm_read(arg0: str) -> typing.Any: ...
def mfm_write(arg0: str, arg1: typing.Any, arg2: str) -> None: ...
def mirror(
    mesh: typing.Any,
    origin: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 0.0],
    normal: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [1.0, 0.0, 0.0],
    keep_original: bool = False,
    weld: bool = True,
    tolerance: typing.SupportsFloat | typing.SupportsIndex = 1e-09,
    reflect_vector_data: bool = False,
) -> dict: ...
def moebius(
    radius: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    width: typing.SupportsFloat | typing.SupportsIndex = 0.5,
    nu: typing.SupportsInt | typing.SupportsIndex = 32,
    nv: typing.SupportsInt | typing.SupportsIndex = 4,
    num_twists: typing.SupportsInt | typing.SupportsIndex = 1,
    center: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 0.0],
    cell_type: str = "quad",
    order: typing.SupportsInt | typing.SupportsIndex = 1,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
    complete: bool = False,
) -> typing.Any: ...
def morph(
    mesh: typing.Any,
    array: str,
    fix_boundary: bool = True,
    constrained: collections.abc.Sequence[
        typing.SupportsInt | typing.SupportsIndex
    ] = [],
    constrained_array: str = "",
    stiffening: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    steps: typing.SupportsInt | typing.SupportsIndex = 1,
    allow_inverted: bool = False,
    tolerance: typing.SupportsFloat | typing.SupportsIndex = 1e-10,
    max_iterations: typing.SupportsInt | typing.SupportsIndex = 0,
) -> dict: ...
def mortar_interface(
    slave: typing.Any,
    master: typing.Any,
    slave_region: str = "",
    master_region: str = "",
    basis: str = "dual",
    max_gap: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    normal_angle: typing.SupportsFloat | typing.SupportsIndex = 45.0,
    order: typing.SupportsInt | typing.SupportsIndex = 0,
    return_quadrature: bool = False,
) -> dict: ...
def move(
    mesh: typing.Any,
    displacement: str,
    moving: collections.abc.Sequence[str],
    lagrangian: typing.SupportsInt | typing.SupportsIndex = 1,
    params: dict = {},
) -> dict: ...
def mphbin_read(arg0: str) -> typing.Any: ...
def mphbin_write(arg0: str, arg1: typing.Any) -> None: ...
def mphtxt_read(arg0: str) -> typing.Any: ...
def mphtxt_write(arg0: str, arg1: typing.Any) -> None: ...
def multiscale_graph(
    mesh: typing.Any,
    num_levels: typing.SupportsInt | typing.SupportsIndex,
    coarsening: str,
    kind: str,
    ratio: typing.SupportsFloat | typing.SupportsIndex,
    edge_features: bool,
    world_radius: typing.SupportsFloat | typing.SupportsIndex,
) -> tuple[list, typing.Any, typing.Any]: ...
def nastran_h5_read(
    path: str,
    points_only: bool = False,
    arrays: typing.Any = None,
    time_step: typing.SupportsInt | typing.SupportsIndex = 0,
) -> typing.Any: ...
def nastran_h5_write(arg0: str, arg1: typing.Any) -> None: ...
def nastran_op2_read(
    path: str,
    points_only: bool = False,
    arrays: typing.Any = None,
    time_step: typing.SupportsInt | typing.SupportsIndex = 0,
) -> typing.Any: ...
def nastran_op2_time_values(arg0: str) -> list[float]: ...
def nastran_op2_write(arg0: str, arg1: typing.Any) -> None: ...
def nastran_read(arg0: str) -> typing.Any: ...
def nastran_write(arg0: str, arg1: typing.Any) -> None: ...
def neighbor_pairs(
    points: numpy.ndarray,
    method: str,
    radius: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    k: typing.SupportsInt | typing.SupportsIndex = 0,
    box: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex] = [],
    cell_size: typing.SupportsFloat | typing.SupportsIndex = 0.0,
) -> tuple[numpy.ndarray, numpy.ndarray]: ...
def nek5000_read(
    path: str,
    points_only: bool = False,
    arrays: typing.Any = None,
    time_step: typing.SupportsInt | typing.SupportsIndex = 0,
) -> typing.Any: ...
def nek5000_time_values(arg0: str) -> list[float]: ...
def nek5000_write(arg0: str, arg1: typing.Any) -> None: ...
def netgen_read(arg0: str) -> typing.Any: ...
def netgen_write(arg0: str, arg1: typing.Any, arg2: str) -> None: ...
def neuroglancer_read(arg0: str) -> typing.Any: ...
def neuroglancer_write(arg0: str, arg1: typing.Any) -> None: ...
def ngon(
    sides: typing.SupportsInt | typing.SupportsIndex = 6,
    radius: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    rings: typing.SupportsInt | typing.SupportsIndex = 1,
    center: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 0.0],
    order: typing.SupportsInt | typing.SupportsIndex = 1,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
    complete: bool = False,
) -> typing.Any: ...
def node_order_table() -> dict: ...
def num_nodes_per_cell() -> dict[str, int]: ...
def obj_read(arg0: str) -> typing.Any: ...
def obj_write(arg0: str, arg1: typing.Any) -> None: ...
def octa_sphere(
    radius: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    subdivisions: typing.SupportsInt | typing.SupportsIndex = 2,
    center: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 0.0],
    order: typing.SupportsInt | typing.SupportsIndex = 1,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
    complete: bool = False,
) -> typing.Any: ...
def octree(
    mesh: typing.Any,
    root_cells: typing.Annotated[
        collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [1, 1, 1],
    min_level: typing.SupportsInt | typing.SupportsIndex = 0,
    max_level: typing.SupportsInt | typing.SupportsIndex = 4,
    bounds: typing.Any = None,
    padding: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    padding_relative: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    dimension: typing.SupportsInt | typing.SupportsIndex = 0,
    sample_distance: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    balance: str = "face",
    fill: str = "all",
    attach_distance: bool = False,
    even_odd: bool = False,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
    sign: str = "pseudonormal",
    watertight_check: str = "warn",
    transition: str = "hanging",
    snap: bool = False,
    surface_level: typing.SupportsInt | typing.SupportsIndex = -1,
    curvature_threshold: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    feature_angle: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    size_array: str = "",
    plane: str = "auto",
) -> dict: ...
def octree_mesh(
    mesh: typing.Any,
    output: str = "tet",
    min_size: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    max_size: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    max_level: typing.SupportsInt | typing.SupportsIndex = -1,
    bounds: typing.Any = None,
    padding: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    padding_relative: typing.SupportsFloat | typing.SupportsIndex = 0.1,
    curvature_angle: typing.SupportsFloat | typing.SupportsIndex = 15.0,
    feature_angle: typing.SupportsFloat | typing.SupportsIndex = 30.0,
    corner_angle: typing.SupportsFloat | typing.SupportsIndex = 30.0,
    feature_size: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    gap_cells: typing.SupportsFloat | typing.SupportsIndex = 2.0,
    gap_outside: bool = False,
    size_array: str = "",
    surface_region: str = "",
    grading_layers: typing.SupportsInt | typing.SupportsIndex = 1,
    skin_grading: str = "graded",
    surface_size: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    winding_threshold: typing.SupportsFloat | typing.SupportsIndex = 0.5,
    winding_beta: typing.SupportsFloat | typing.SupportsIndex = 2.0,
    conformity: str = "stuffing",
    alpha_long: typing.SupportsFloat | typing.SupportsIndex = 0.24799,
    alpha_short: typing.SupportsFloat | typing.SupportsIndex = 0.40173,
    preserve_features: bool = True,
    fit_iterations: typing.SupportsInt | typing.SupportsIndex = 5,
    dihedral_floor_guard: bool = True,
    fill: str = "inside",
    keep_outside: bool = False,
    attach_distance: bool = True,
    attach_quality: bool = False,
    pillow: bool = True,
    hex_grading: str = "uniform",
    untangle_iterations: typing.SupportsInt | typing.SupportsIndex = 50,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
    max_tets: typing.SupportsInt | typing.SupportsIndex = 100000000,
    volume_fix: bool = True,
    zero_volume_factor: typing.SupportsFloat | typing.SupportsIndex = 1e-06,
    cap_flatness: typing.SupportsFloat | typing.SupportsIndex = 0.01,
    crossing_margin: typing.SupportsFloat | typing.SupportsIndex = 0.01,
    crossing_gap: typing.SupportsFloat | typing.SupportsIndex = 0.05,
    post_adapt: bool = False,
    adapt: dict = {},
    hex_retries: typing.SupportsInt | typing.SupportsIndex = 4,
    hex_balance: str = "strong",
) -> dict: ...
def off_read(arg0: str) -> typing.Any: ...
def off_write(arg0: str, arg1: typing.Any) -> None: ...
def offset_surface(
    mesh: typing.Any,
    kind: str,
    amount: typing.SupportsFloat | typing.SupportsIndex,
    side: str = "inward",
    smooth_iterations: typing.SupportsInt | typing.SupportsIndex = 0,
) -> dict: ...
def openfoam_read(
    path: str,
    region: str = "",
    points_only: bool = False,
    arrays: typing.Any = None,
    time_step: typing.SupportsInt | typing.SupportsIndex = 0,
) -> typing.Any: ...
def openfoam_read_cloud(
    path: str,
    cloud: str,
    points_only: bool = False,
    arrays: typing.Any = None,
    time_step: typing.SupportsInt | typing.SupportsIndex = 0,
) -> typing.Any: ...
def openfoam_read_region_properties(path: str) -> dict: ...
def openfoam_write(
    path: str,
    mesh: typing.Any,
    cell_tags: dict = {},
    patch_types: dict = {},
    binary: bool = False,
    label_bits: typing.SupportsInt | typing.SupportsIndex = 32,
    scalar_bits: typing.SupportsInt | typing.SupportsIndex = 64,
    region: str = "",
    decomposed: bool = False,
    compress: bool = False,
) -> None: ...
def openfoam_write_region_properties(path: str, regions: dict) -> None: ...
def openscad_available(binary: str = "") -> bool: ...
def openscad_read(
    path: str,
    deflection: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    angular_deflection: typing.SupportsFloat | typing.SupportsIndex = 0.5,
    heal: bool = False,
    sew_tolerance: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    use_max_fn: typing.SupportsInt | typing.SupportsIndex = 16,
    defines: collections.abc.Sequence[tuple[str, str]] = [],
    backend: str = "",
    library_paths: collections.abc.Sequence[str] = [],
    binary: str = "",
    timeout_ms: typing.SupportsInt | typing.SupportsIndex = 120000,
) -> typing.Any: ...
def openvdb_read(path: str) -> typing.Any:
    """
    Read an OpenVDB (.vdb) sparse-volume file.
    """

def openvdb_write(path: str, mesh: typing.Any) -> None:
    """
    Write a uniform 3D lattice mesh to OpenVDB (.vdb).
    """

def optimize_volume(
    mesh: typing.Any,
    max_iterations: typing.SupportsInt | typing.SupportsIndex = 10,
    relocate: bool = True,
    flip: bool = True,
    preserve_boundary: bool = True,
    min_improvement: typing.SupportsFloat | typing.SupportsIndex = 1e-06,
    frozen: typing.Any = None,
    objective: str = "worst",
    max_ring_size: typing.SupportsInt | typing.SupportsIndex = 7,
    insert_vertices: bool = False,
    reconnect: bool = False,
    improve_below: typing.SupportsFloat | typing.SupportsIndex = 20.0,
) -> dict: ...
def parameterize(
    mesh: typing.Any,
    padding: typing.SupportsFloat | typing.SupportsIndex = 0.02,
    max_depth: typing.SupportsInt | typing.SupportsIndex = 8,
    max_stretch: typing.SupportsFloat | typing.SupportsIndex = 2.0,
    method: str = "lscm",
    slim_iterations: typing.SupportsInt | typing.SupportsIndex = 20,
    pack_method: str = "shelf",
) -> dict: ...
def parse_quality_thresholds(spec: str) -> list: ...
def partition(
    mesh: typing.Any,
    nparts: typing.SupportsInt | typing.SupportsIndex,
    method: str = "auto",
    imbalance: typing.SupportsFloat | typing.SupportsIndex = 0.03,
    mode: str = "eco",
    seed: typing.SupportsInt | typing.SupportsIndex = 0,
    record_ids: bool = False,
    ghost_layers: typing.SupportsInt | typing.SupportsIndex = 0,
    weights_key: str = "",
    connected_parts: bool = False,
) -> list: ...
def partition_labels(
    mesh: typing.Any,
    nparts: typing.SupportsInt | typing.SupportsIndex,
    method: str = "auto",
    imbalance: typing.SupportsFloat | typing.SupportsIndex = 0.03,
    mode: str = "eco",
    seed: typing.SupportsInt | typing.SupportsIndex = 0,
    weights_key: str = "",
    connected_parts: bool = False,
) -> list: ...
def patran_read(
    path: str, results: collections.abc.Sequence[tuple[str, str]] = []
) -> typing.Any: ...
def patran_write(arg0: str, arg1: typing.Any) -> None: ...
def pcd_read(path: str, drop_invalid: bool = False) -> typing.Any: ...
def pcd_write(
    path: str, mesh: typing.Any, data: str = "binary", float64_points: bool = False
) -> None: ...
def permas_read(arg0: str) -> typing.Any: ...
def permas_write(arg0: str, arg1: typing.Any) -> None: ...
def pillow_hex(
    mesh: typing.Any,
    region: str = "",
    thickness: typing.SupportsFloat | typing.SupportsIndex = 0.3,
    iterations: typing.SupportsInt | typing.SupportsIndex = 3,
    rings: typing.SupportsInt | typing.SupportsIndex = 4,
    hold_interfaces: bool = True,
    record_layer: bool = False,
) -> dict: ...
def pipe(
    inner_radius: typing.SupportsFloat | typing.SupportsIndex = 0.5,
    outer_radius: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    height: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    ntheta: typing.SupportsInt | typing.SupportsIndex = 16,
    nr: typing.SupportsInt | typing.SupportsIndex = 2,
    nz: typing.SupportsInt | typing.SupportsIndex = 4,
    ratio: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    center: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 0.0],
    order: typing.SupportsInt | typing.SupportsIndex = 1,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
    complete: bool = False,
) -> typing.Any: ...
def pipeline_op_table() -> dict: ...
def pipeline_v2_op_table() -> dict: ...
def plate_with_hole(
    radius: typing.SupportsFloat | typing.SupportsIndex = 0.25,
    size: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    nt: typing.SupportsInt | typing.SupportsIndex = 8,
    nr: typing.SupportsInt | typing.SupportsIndex = 4,
    center: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 0.0],
    cell_type: str = "quad",
    order: typing.SupportsInt | typing.SupportsIndex = 1,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
    complete: bool = False,
) -> typing.Any: ...
def platonic(
    name: str = "icosahedron",
    radius: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    center: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 0.0],
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
) -> typing.Any: ...
def plot3d_read(
    path: str,
    solution: str = "",
    function: str = "",
    precision: typing.SupportsInt | typing.SupportsIndex = 0,
    multiblock: typing.SupportsInt | typing.SupportsIndex = -1,
    iblank: typing.SupportsInt | typing.SupportsIndex = -1,
    dimensions: typing.SupportsInt | typing.SupportsIndex = 0,
) -> typing.Any: ...
def plot3d_write(arg0: str, arg1: typing.Any) -> None: ...
def ply_read(arg0: str) -> typing.Any: ...
def ply_write(
    path: str, mesh: typing.Any, binary: bool = True, skin: bool = True
) -> None: ...
def pmsh_read(path: str) -> tuple[typing.Any, list[str], list]: ...
def pmsh_write(
    path: str,
    mesh: typing.Any,
    manifold_dim: typing.SupportsInt | typing.SupportsIndex = -1,
    float32: bool = True,
) -> list[str]: ...
def point_data_to_cell_data(
    mesh: typing.Any,
    names: collections.abc.Sequence[str] = [],
    prefix: str = "",
    suffix: str = "",
    overwrite: bool = True,
    nan_policy: str = "ignore",
    nan_replacement: typing.SupportsFloat | typing.SupportsIndex = 0.0,
) -> typing.Any: ...
def points_to_ip(
    mesh: typing.Any,
    arrays: collections.abc.Sequence[str] = [],
    rule_id: typing.SupportsInt | typing.SupportsIndex = 2,
    drop_source: bool = False,
) -> tuple[typing.Any, dict]: ...
def poly_to_tet(mesh: typing.Any, record_parent_ids: bool = False) -> dict: ...
def prepare_metric(
    mesh: typing.Any,
    arrays: collections.abc.Sequence[str],
    output: str = "metric",
    target_vertices: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    norm: typing.SupportsFloat | typing.SupportsIndex = 2.0,
    hmin: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    hmax: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    gradation: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    max_sweeps: typing.SupportsInt | typing.SupportsIndex = 100,
) -> dict: ...
def profile_solid(
    sketch: typing.Any,
    features: list,
    step_path: str = "",
    provider: str = "",
    deflection: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    scan: typing.Any = None,
) -> dict: ...
def profile_solid_provider_names() -> list[str]: ...
def project_to_cad(
    mesh: typing.Any,
    brep: typing.Any,
    face_array: str = "cad:face",
    edge_array: str = "cad:edge",
    max_distance: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    trim_samples: typing.SupportsInt | typing.SupportsIndex = 16,
) -> dict: ...
def provenance_add_operation(arg0: str) -> None: ...
def provenance_begin_write() -> None: ...
def provenance_current_mode() -> int: ...
def provenance_current_record() -> dict: ...
def provenance_default_mode() -> int: ...
def provenance_lines(arg0: typing.SupportsInt | typing.SupportsIndex) -> list[str]: ...
def provenance_note(arg0: str, arg1: str) -> None: ...
def provenance_scope_pop() -> None: ...
def provenance_scope_push(
    arg0: typing.SupportsInt | typing.SupportsIndex, arg1: dict
) -> None: ...
def provenance_set_default_mode(
    arg0: typing.SupportsInt | typing.SupportsIndex,
) -> None: ...
def provenance_set_source(arg0: str, arg1: str) -> None: ...
def provenance_set_target(arg0: str, arg1: str, arg2: str, arg3: str) -> None: ...
def pvd_read(
    path: str,
    points_only: bool = False,
    arrays: typing.Any = None,
    time_step: typing.SupportsInt | typing.SupportsIndex = 0,
    piece: typing.Any = None,
    ghosts: str = "keep",
) -> typing.Any: ...
def pvd_write_codec(
    path: str, mesh: typing.Any, binary: bool = True, codec: str = "zlib"
) -> None: ...
def pvti_read(
    path: str,
    points_only: bool = False,
    arrays: typing.Any = None,
    piece: typing.Any = None,
) -> typing.Any: ...
def pvti_write(path: str, mesh: typing.Any, binary: bool = True) -> None: ...
def pvtp_read(
    path: str,
    points_only: bool = False,
    arrays: typing.Any = None,
    piece: typing.Any = None,
    ghosts: str = "keep",
) -> typing.Any: ...
def pvtp_write_codec(
    path: str,
    mesh: typing.Any,
    binary: bool = True,
    codec: str = "zlib",
    part_key: str = "partition:part",
) -> None: ...
def pvtp_write_pieces_codec(
    path: str, pieces: list, binary: bool = True, codec: str = "zlib"
) -> None: ...
def pvtr_read(
    path: str,
    points_only: bool = False,
    arrays: typing.Any = None,
    piece: typing.Any = None,
) -> typing.Any: ...
def pvtr_write(path: str, mesh: typing.Any, binary: bool = True) -> None: ...
def pvts_read(
    path: str,
    points_only: bool = False,
    arrays: typing.Any = None,
    piece: typing.Any = None,
) -> typing.Any: ...
def pvts_write(path: str, mesh: typing.Any, binary: bool = True) -> None: ...
def pvtu_read(
    path: str,
    points_only: bool = False,
    arrays: typing.Any = None,
    piece: typing.Any = None,
    ghosts: str = "keep",
) -> typing.Any: ...
def pvtu_write_codec(
    path: str,
    mesh: typing.Any,
    binary: bool = True,
    codec: str = "zlib",
    part_key: str = "partition:part",
) -> None: ...
def pvtu_write_pieces_codec(
    path: str, pieces: list, binary: bool = True, codec: str = "zlib"
) -> None: ...
def pyfr_read(
    path: str, solution: str = "", discontinuous: bool = False
) -> typing.Any: ...
def pyfr_write(arg0: str, arg1: typing.Any) -> None: ...
def radioss_anim_read(arg0: str) -> typing.Any: ...
def radioss_anim_write(arg0: str, arg1: typing.Any) -> None: ...
def radioss_read(arg0: str) -> typing.Any: ...
def radioss_th_read(
    path: str,
    points_only: bool = False,
    arrays: typing.Any = None,
    time_step: typing.SupportsInt | typing.SupportsIndex = 0,
) -> typing.Any: ...
def radioss_th_time_values(arg0: str) -> list[float]: ...
def radioss_th_write(arg0: str, arg1: typing.Any) -> None: ...
def radioss_write(path: str, mesh: typing.Any, stubs: bool = False) -> None: ...
def read_metadata(path: str, format: str = "") -> dict: ...
def read_provenance_lines(
    path: str, max_bytes: typing.SupportsInt | typing.SupportsIndex = 8192
) -> tuple[list[str], bool]: ...
def reader_supports_options(format: str) -> bool: ...
def recognize_holes(
    skin: typing.Any,
    solid: typing.Any = None,
    tolerance: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    angle_tolerance: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    units: str = "",
) -> dict: ...
def reconstruct_surface(
    mesh: typing.Any,
    normals: str = "normals",
    k: typing.SupportsInt | typing.SupportsIndex = 8,
    cell_size: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    resolution: typing.SupportsInt | typing.SupportsIndex = 0,
    max_distance: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    estimate_normals: bool = True,
    normals_k: typing.SupportsInt | typing.SupportsIndex = 16,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
    method: str = "tangent_plane",
    depth: typing.SupportsInt | typing.SupportsIndex = 8,
    point_weight: typing.SupportsFloat | typing.SupportsIndex = 4.0,
    samples_per_node: typing.SupportsFloat | typing.SupportsIndex = 1.5,
    radii: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex] = [],
) -> dict: ...
def rectangle(
    dims: typing.Annotated[
        collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex],
        "FixedSize(2)",
    ] = [1, 1],
    size: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(2)",
    ] = [1.0, 1.0],
    origin: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 0.0],
    cell_type: str = "quad",
    split: str = "zigzag",
    order: typing.SupportsInt | typing.SupportsIndex = 1,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
    complete: bool = False,
) -> typing.Any: ...
def reference_cells(
    types: collections.abc.Sequence[str] = [], pairs: bool = False
) -> typing.Any: ...
def reference_triangle(
    n: typing.SupportsInt | typing.SupportsIndex = 4,
    size: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(2)",
    ] = [1.0, 1.0],
    origin: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 0.0],
    order: typing.SupportsInt | typing.SupportsIndex = 1,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
    complete: bool = False,
) -> typing.Any: ...
def refine(
    mesh: typing.Any,
    levels: typing.SupportsInt | typing.SupportsIndex = 1,
    record_parent_ids: bool = False,
    cells: typing.Any = None,
    region: str = "",
    predicate_array: str = "",
    predicate_op: str = "<",
    predicate_value: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    closure: str = "redgreen",
    record_levels: bool = False,
    record_hierarchy: bool = False,
    undo_green_first: bool = False,
) -> dict: ...
def refine_mask_table(cell_type: str) -> dict: ...
def refine_patches(
    mesh: typing.Any,
    tolerance: typing.SupportsFloat | typing.SupportsIndex = 0.001,
    relative: bool = True,
    normal_weight: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    epsilon: typing.SupportsFloat | typing.SupportsIndex = 0.001,
    feature_angle: typing.SupportsFloat | typing.SupportsIndex = 30.0,
    max_iterations: typing.SupportsInt | typing.SupportsIndex = 10,
    min_patch_cells: typing.SupportsInt | typing.SupportsIndex = 3,
    ransac_seed: typing.SupportsInt | typing.SupportsIndex = 7882833615064607531,
    types: typing.SupportsInt | typing.SupportsIndex = 62,
    allow_split: bool = True,
    allow_merge: bool = True,
    prefix: str = "patch",
) -> dict: ...
def refine_promote_mask(
    cell_type: str,
    mask: typing.SupportsInt | typing.SupportsIndex,
    propagate: bool = False,
) -> int: ...
def region_adjacency(mesh: typing.Any, regions: typing.Any = None) -> typing.Any: ...
def register_landmarks(
    source: collections.abc.Sequence[
        typing.Annotated[
            collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
            "FixedSize(3)",
        ]
    ],
    target: collections.abc.Sequence[
        typing.Annotated[
            collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
            "FixedSize(3)",
        ]
    ],
    weights: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex] = [],
) -> dict: ...
def register_rigid(
    source: typing.Any,
    target: typing.Any,
    method: str = "point_to_point",
    max_iterations: typing.SupportsInt | typing.SupportsIndex = 50,
    tolerance: typing.SupportsFloat | typing.SupportsIndex = 1e-10,
    max_distance: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    initial: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(16)",
    ] = [
        1.0,
        0.0,
        0.0,
        0.0,
        0.0,
        1.0,
        0.0,
        0.0,
        0.0,
        0.0,
        1.0,
        0.0,
        0.0,
        0.0,
        0.0,
        1.0,
    ],
    initial_mode: str = "matrix",
    symmetric_check: bool = False,
    symmetric_tolerance: typing.SupportsFloat | typing.SupportsIndex = 0.05,
    source_region: str = "",
    target_region: str = "",
    adaptive_trim: typing.SupportsFloat | typing.SupportsIndex = 0.0,
) -> dict: ...
def registry_formats() -> dict: ...
def remesh(
    mesh: typing.Any,
    num_clusters: typing.SupportsInt | typing.SupportsIndex,
    subdivide: typing.SupportsInt | typing.SupportsIndex = -1,
    subsample_ratio: typing.SupportsFloat | typing.SupportsIndex = 10.0,
    max_subdivide: typing.SupportsInt | typing.SupportsIndex = 4,
    max_iterations: typing.SupportsInt | typing.SupportsIndex = 100,
    max_repair_passes: typing.SupportsInt | typing.SupportsIndex = 10,
    metric: str = "isotropic",
    gradation: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    preserve_boundary: bool = True,
    max_anisotropy: typing.SupportsFloat | typing.SupportsIndex = 4.0,
) -> dict: ...
def remesh_quads(
    mesh: typing.Any,
    target_faces: typing.SupportsInt | typing.SupportsIndex = 0,
    backend: str = "auto",
    sharp: bool = False,
    boundary: bool = True,
    adaptive: bool = False,
    dominant: bool = False,
    seed: typing.SupportsInt | typing.SupportsIndex = 0,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 50000000,
) -> dict: ...
def remesh_quads_backends() -> list[str]:
    """
    The quad remeshers remesh_quads accepts besides auto (roadmap 7.7.3).
    """

def remesh_volume(
    mesh: typing.Any,
    resolution: typing.Any = None,
    cell_size: typing.Any = None,
    bounds: typing.Any = None,
    padding: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    padding_relative: typing.SupportsFloat | typing.SupportsIndex = 0.1,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
    max_tets: typing.SupportsInt | typing.SupportsIndex = 20000000,
    warp_fraction: typing.SupportsFloat | typing.SupportsIndex = 0.35,
    sign: str = "pseudonormal",
    weight: str = "angle",
    watertight_check: str = "warn",
    surface_region: str = "",
    grid_cell_size: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    max_winding_work: typing.SupportsFloat | typing.SupportsIndex = 2000000000.0,
    method: str = "stuffing",
) -> dict: ...
def remove_degenerate_faces(
    mesh: typing.Any,
    needle_ratio: typing.SupportsFloat | typing.SupportsIndex,
    cap_angle: typing.SupportsFloat | typing.SupportsIndex,
    max_iterations: typing.SupportsInt | typing.SupportsIndex,
    preserve_boundary: bool,
    preserve_features: bool,
    feature_angle: typing.SupportsFloat | typing.SupportsIndex,
    record_parent_ids: bool,
) -> dict: ...
def remove_islands(
    mesh: typing.Any,
    connectivity: str = "edge",
    min_diagonal: typing.SupportsFloat | typing.SupportsIndex = 0.01,
    min_area: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    min_cells: typing.SupportsInt | typing.SupportsIndex = 0,
    relative: bool = True,
    dry_run: bool = False,
) -> dict: ...
def render(mesh: typing.Any, options: dict = {}) -> dict: ...
def render_text(mesh: typing.Any, options: dict = {}, text: dict = {}) -> str: ...
def reorder(mesh: typing.Any, method: str = "rcm") -> dict: ...
def repair(
    mesh: typing.Any,
    fix_orientation: bool = True,
    orient_outward: bool = True,
    fill_holes: bool = True,
    split_non_manifold: bool = True,
    max_hole_edges: typing.SupportsInt | typing.SupportsIndex = 10,
    weld_tolerance: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    record_provenance: bool = False,
    fill_style: str = "fan",
    orient: str = "",
    max_hole_size: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    refine: bool = True,
) -> dict: ...
def repair_ladder(
    mesh: typing.Any,
    steps: collections.abc.Sequence[str],
    max_rounds: typing.SupportsInt | typing.SupportsIndex,
    weld_tolerance: typing.SupportsFloat | typing.SupportsIndex,
    relative: bool,
    check_intersections: bool,
    resolve_self_intersections: bool,
    remove_islands: bool,
    stitch_tolerance: typing.SupportsFloat | typing.SupportsIndex,
    max_hole_edges: typing.SupportsInt | typing.SupportsIndex,
    max_hole_size: typing.SupportsFloat | typing.SupportsIndex,
    fill_style: str,
    keep_boundaries: collections.abc.Sequence[str],
    needle_ratio: typing.SupportsFloat | typing.SupportsIndex,
    cap_angle: typing.SupportsFloat | typing.SupportsIndex,
    feature_angle: typing.SupportsFloat | typing.SupportsIndex,
    ring: typing.SupportsInt | typing.SupportsIndex,
    min_island_diagonal: typing.SupportsFloat | typing.SupportsIndex,
    fill_value: typing.SupportsFloat | typing.SupportsIndex,
    region_for_new_cells: str,
    record_parent_ids: bool,
    fallback: str,
    fallback_cell_size: typing.SupportsFloat | typing.SupportsIndex,
    fallback_sharp_edges: bool,
) -> dict: ...
def resample_plan(
    source: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
    targets: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
    method: str = "linear",
    clamp: bool = False,
) -> list: ...
def resolve_self_intersections(
    mesh: typing.Any,
    ring: typing.SupportsInt | typing.SupportsIndex,
    max_iterations: typing.SupportsInt | typing.SupportsIndex,
    max_hole_edges: typing.SupportsInt | typing.SupportsIndex,
    fill_value: typing.SupportsFloat | typing.SupportsIndex,
    region_for_new_cells: str,
    record_parent_ids: bool,
) -> dict: ...
def resolve_write_format(path: str, format: str = "") -> str: ...
def revolve(
    mesh: typing.Any,
    axis: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 1.0, 0.0],
    axis_point: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 0.0],
    angle: typing.SupportsFloat | typing.SupportsIndex = 360.0,
    num_layers: typing.SupportsInt | typing.SupportsIndex = 16,
    tolerance: typing.SupportsFloat | typing.SupportsIndex = 1e-09,
    record_layers: bool = False,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
) -> dict: ...
def run_pipeline_file(path: str) -> dict: ...
def run_pipeline_json(text: str) -> dict: ...
def run_sequence_file(path: str) -> dict: ...
def run_sequence_json(text: str) -> dict: ...
def sample_distance(
    surface: typing.Any,
    points: numpy.ndarray,
    sign: str = "pseudonormal",
    weight: str = "angle",
    band: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    watertight_check: str = "warn",
    surface_region: str = "",
    grid_cell_size: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    max_winding_work: typing.SupportsFloat | typing.SupportsIndex = 2000000000.0,
) -> numpy.ndarray: ...
def sections(
    mesh: typing.Any,
    direction: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ],
    offsets: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
    min_length: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    record_parent_ids: bool = False,
) -> typing.Any: ...
def segment(
    mesh: typing.Any,
    feature_angle: typing.SupportsFloat | typing.SupportsIndex = 30.0,
    normal_tolerance: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    curvature_tolerance: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    min_patch_cells: typing.SupportsInt | typing.SupportsIndex = 1,
    region: str = "",
    prefix: str = "patch",
    method: str = "angle",
    tolerance: typing.SupportsFloat | typing.SupportsIndex = 0.001,
) -> dict: ...
def selafin_read(
    path: str, time_step: typing.SupportsInt | typing.SupportsIndex = 0
) -> typing.Any: ...
def selafin_time_values(path: str) -> list[float]: ...
def selafin_write(arg0: str, arg1: typing.Any) -> None: ...
def select_region(
    mesh: typing.Any,
    name: str,
    kind: str = "cell",
    tag: typing.SupportsInt | typing.SupportsIndex = -1,
    mode: str = "all",
    boundary_only: bool = True,
    box: typing.Any = None,
    plane: typing.Any = None,
    sphere: typing.Any = None,
    where: typing.Any = None,
    quality: typing.Any = None,
    component: typing.SupportsInt | typing.SupportsIndex = -1,
    seed: typing.Any = None,
    feature_angle: typing.SupportsFloat | typing.SupportsIndex = 30.0,
    normal_tolerance: typing.SupportsFloat | typing.SupportsIndex = 0.0,
) -> dict: ...
def sequence_dmd(
    times: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
    read: collections.abc.Callable,
    field: str,
    location: str = "point",
    rank: typing.SupportsInt | typing.SupportsIndex = 0,
    tolerance: typing.SupportsFloat | typing.SupportsIndex = 1e-10,
    delays: typing.SupportsInt | typing.SupportsIndex = 1,
    sparsity: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    time_step: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    method: str = "auto",
    oversampling: typing.SupportsInt | typing.SupportsIndex = 10,
    power_iterations: typing.SupportsInt | typing.SupportsIndex = 1,
    seed: typing.SupportsInt | typing.SupportsIndex = 0,
    max_snapshots: typing.SupportsInt | typing.SupportsIndex = 64,
    max_directions: typing.SupportsInt | typing.SupportsIndex = 64,
    subtract_mean: bool = False,
    mass_weighted: bool = True,
) -> dict: ...
def sequence_entries(
    paths: collections.abc.Sequence[str] = [],
    pattern: str = "",
    file_format: str = "",
    times: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex] = [],
    time_from: str = "auto",
    sort: bool = False,
) -> list: ...
def sequence_expand_pattern(
    pattern: str,
    index: typing.SupportsInt | typing.SupportsIndex,
    count: typing.SupportsInt | typing.SupportsIndex,
) -> str: ...
def sequence_glob_match(pattern: str, name: str) -> bool: ...
def sequence_natural_less(a: str, b: str) -> bool: ...
def sequence_pod(
    times: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
    read: collections.abc.Callable,
    field: str,
    location: str = "point",
    num_modes: typing.SupportsInt | typing.SupportsIndex = 10,
    method: str = "auto",
    oversampling: typing.SupportsInt | typing.SupportsIndex = 10,
    power_iterations: typing.SupportsInt | typing.SupportsIndex = 1,
    seed: typing.SupportsInt | typing.SupportsIndex = 0,
    max_snapshots: typing.SupportsInt | typing.SupportsIndex = 64,
    subtract_mean: bool = True,
    mass_weighted: bool = True,
) -> dict: ...
def sets_to_data(
    mesh: typing.Any,
    location: str,
    name: str | None = None,
    join: str = "-",
    order: collections.abc.Sequence[str] = [],
) -> typing.Any: ...
def shortest_path(
    mesh: typing.Any,
    source: typing.SupportsInt | typing.SupportsIndex = -1,
    target: typing.SupportsInt | typing.SupportsIndex = -1,
    source_point: collections.abc.Sequence[
        typing.SupportsFloat | typing.SupportsIndex
    ] = [],
    target_point: collections.abc.Sequence[
        typing.SupportsFloat | typing.SupportsIndex
    ] = [],
    method: str = "dijkstra",
    time_factor: typing.SupportsFloat | typing.SupportsIndex = 1.0,
) -> dict: ...
def shrinkwrap(
    mesh: typing.Any,
    target: typing.Any,
    offset: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    max_distance: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    weights: str = "",
    target_region: str = "",
    normal_weight: str = "angle",
    record_distance: bool = False,
    record_closest_cell: bool = False,
    grid_cell_size: typing.SupportsFloat | typing.SupportsIndex = 0.0,
) -> dict: ...
def sides_to_cells(mesh: typing.Any, region: str = "") -> tuple[typing.Any, dict]: ...
def silhouette(
    mesh: typing.Any,
    normal: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 1.0],
    clearance: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    round_angle: typing.SupportsFloat | typing.SupportsIndex = 180.0,
    arc_segments: typing.SupportsInt | typing.SupportsIndex = 64,
    extrude: bool = False,
    region: str = "",
    merge_tolerance: typing.SupportsFloat | typing.SupportsIndex = 1e-09,
) -> dict: ...
def slice(
    mesh: typing.Any,
    origin: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
    normal: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
    record_parent_ids: bool = False,
    chain: bool = False,
    min_length: typing.SupportsFloat | typing.SupportsIndex = 0.0,
) -> typing.Any: ...
def smooth(
    mesh: typing.Any,
    method: str = "taubin",
    iterations: typing.SupportsInt | typing.SupportsIndex = 10,
    lambda_: typing.SupportsFloat | typing.SupportsIndex = -1.0,
    mu: typing.SupportsFloat | typing.SupportsIndex = -0.34,
    fix_boundary: bool = True,
    preserve_features: bool = True,
    feature_angle: typing.SupportsFloat | typing.SupportsIndex = 30.0,
    guard_inversion: bool = True,
    frozen: typing.Any = None,
) -> dict: ...
def smooth_field(
    mesh: typing.Any,
    array: str,
    length: typing.SupportsFloat | typing.SupportsIndex,
    output: str = "",
    tolerance: typing.SupportsFloat | typing.SupportsIndex = 1e-12,
    max_iterations: typing.SupportsInt | typing.SupportsIndex = 0,
) -> dict: ...
def sniff_format(path: str) -> str: ...
def sobolev_deform(
    mesh: typing.Any,
    array: str,
    length_scale: typing.SupportsFloat | typing.SupportsIndex,
    fixed_points: typing.Any = None,
    fixed_points_array: str = "",
    fix_boundary: bool = False,
    record_filtered: bool = False,
    max_iterations: typing.SupportsInt | typing.SupportsIndex = 128,
    tolerance: typing.SupportsFloat | typing.SupportsIndex = 1e-10,
) -> dict: ...
def solid_torus(
    major_radius: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    minor_radius: typing.SupportsFloat | typing.SupportsIndex = 0.25,
    n: typing.SupportsInt | typing.SupportsIndex = 4,
    nu: typing.SupportsInt | typing.SupportsIndex = 32,
    center: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 0.0],
    order: typing.SupportsInt | typing.SupportsIndex = 1,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
    complete: bool = False,
) -> typing.Any: ...
def spectral_descriptors(
    mesh: typing.Any,
    kind: str = "hks",
    num_modes: typing.SupportsInt | typing.SupportsIndex = 32,
    num_scales: typing.SupportsInt | typing.SupportsIndex = 16,
    scale_invariant: bool = False,
    reuse_eigenmodes: bool = True,
    wks_variance: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    tolerance: typing.SupportsFloat | typing.SupportsIndex = 1e-08,
    max_iterations: typing.SupportsInt | typing.SupportsIndex = 0,
    output: str = "",
    intrinsic_delaunay: bool = False,
) -> dict: ...
def sphere_points(
    n: typing.SupportsInt | typing.SupportsIndex = 100,
    radius: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    center: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 0.0],
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
) -> typing.Any: ...
def spherical_shell(
    inner_radius: typing.SupportsFloat | typing.SupportsIndex = 0.5,
    outer_radius: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    n: typing.SupportsInt | typing.SupportsIndex = 4,
    nr: typing.SupportsInt | typing.SupportsIndex = 2,
    ratio: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    center: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 0.0],
    order: typing.SupportsInt | typing.SupportsIndex = 1,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
    complete: bool = False,
) -> typing.Any: ...
def split(mesh: typing.Any, by: str, tag_name: str = "") -> list: ...
def split_interface(
    mesh: typing.Any, side: typing.Any, add_cohesive: bool = False
) -> dict: ...
def split_non_manifold(
    mesh: typing.Any, vertices: bool, edges: bool, record_parent_ids: bool
) -> dict: ...
def srgb_to_linear_table() -> list[int]: ...
def step_read(
    path: str,
    deflection: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    angular_deflection: typing.SupportsFloat | typing.SupportsIndex = 0.5,
    heal: bool = False,
    sew_tolerance: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    geometry: str = "auto",
) -> typing.Any: ...
def step_write(
    path: str,
    mesh: typing.Any,
    faces: str = "auto",
    tolerance: typing.SupportsFloat | typing.SupportsIndex = 0.0,
) -> None: ...
def step_write_elements(
    path: str,
    mesh: typing.Any,
    patches: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex] = [],
    segments: typing.SupportsInt | typing.SupportsIndex = 64,
) -> dict: ...
def stitch(
    mesh: typing.Any,
    tolerance: typing.SupportsFloat | typing.SupportsIndex,
    relative: bool,
    t_junctions: bool,
    only_within_component: bool,
    record_parent_ids: bool,
) -> dict: ...
def stl_read(arg0: str) -> typing.Any: ...
def stl_write(
    path: str, mesh: typing.Any, binary: bool = False, skin: bool = True
) -> None: ...
def streamlines(
    mesh: typing.Any,
    array: str,
    seeds: typing.SupportsInt | typing.SupportsIndex = 40,
    seed_points: collections.abc.Sequence[
        typing.SupportsFloat | typing.SupportsIndex
    ] = [],
    direction: str = "both",
    integrator: str = "rk4",
    step: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    max_length: typing.SupportsFloat | typing.SupportsIndex = 0.5,
    max_steps: typing.SupportsInt | typing.SupportsIndex = 0,
    terminal_speed: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    tolerance: typing.SupportsFloat | typing.SupportsIndex = 1e-06,
) -> dict: ...
def su2_read(arg0: str) -> typing.Any: ...
def su2_write(arg0: str, arg1: typing.Any) -> None: ...
def subdivide(mesh: typing.Any, record_parent_ids: bool = False) -> dict: ...
def subdivide_surface(
    mesh: typing.Any,
    scheme: str = "loop",
    levels: typing.SupportsInt | typing.SupportsIndex = 1,
    crease_angle: typing.SupportsFloat | typing.SupportsIndex = 60.0,
    preserve_boundary: bool = True,
    interpolate_point_data: bool = True,
    record_parent_ids: bool = False,
) -> tuple[typing.Any, dict]: ...
def subsample_points(
    mesh: typing.Any,
    count: typing.SupportsInt | typing.SupportsIndex,
    method: str = "farthest",
    seed: typing.SupportsInt | typing.SupportsIndex = 0,
    start: typing.Any = 0,
    bounds: typing.Any = None,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 16000000,
    record_ids: bool = False,
) -> dict: ...
def surface_watertight_check(surface: typing.Any) -> dict: ...
def svg_read(
    path: str, points_only: bool = False, arrays: typing.Any = None, strict: bool = True
) -> typing.Any: ...
def svg_write(
    path: str,
    mesh: typing.Any,
    float_fmt: str = ".3f",
    stroke_width: str | None = None,
    image_width: typing.SupportsFloat | typing.SupportsIndex | None = 100.0,
    fill: str = "#c8c5bd",
    stroke: str = "#000080",
    azimuth: typing.SupportsFloat | typing.SupportsIndex = 45.0,
    elevation: typing.SupportsFloat | typing.SupportsIndex = 35.264389682754654,
    roll: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    color_by: str = "",
    component: typing.SupportsInt | typing.SupportsIndex | None = None,
    cmap: str = "viridis",
    vmin: typing.SupportsFloat | typing.SupportsIndex | None = None,
    vmax: typing.SupportsFloat | typing.SupportsIndex | None = None,
    nan_color: str = "#808080",
    colorbar: bool = False,
) -> None: ...
def sweep_hex(
    mesh: typing.Any,
    source: str = "source",
    target: str = "target",
    wall: str = "",
    copy_target: bool = False,
    untangle: bool = True,
    record_layers: bool = False,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
) -> dict: ...
def sweep_path(
    mesh: typing.Any,
    rail: typing.Any,
    rail_points: collections.abc.Sequence[
        typing.Annotated[
            collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
            "FixedSize(3)",
        ]
    ],
    smooth_rail: bool = False,
    subdivisions: typing.SupportsInt | typing.SupportsIndex = 0,
    scale_start: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    scale_end: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    twist: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    closed: bool = False,
    cap_ends: bool = True,
    up: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 0.0],
    in_place: bool = False,
    allow_folded: bool = False,
    record_layers: bool = False,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
) -> dict: ...
def tecplot_read(
    path: str, time_step: typing.SupportsInt | typing.SupportsIndex = 0
) -> typing.Any: ...
def tecplot_write(arg0: str, arg1: typing.Any) -> None: ...
def tensor_invariants(
    mesh: typing.Any,
    location: str = "point",
    names: collections.abc.Sequence[str] = [],
    outputs: str = "",
    prefix: str = "",
    suffix: str = "",
    overwrite: bool = True,
) -> typing.Any: ...
def tessellate(
    mesh: typing.Any,
    levels: typing.SupportsInt | typing.SupportsIndex = 2,
    curved: bool = True,
    fields: bool = True,
    record_stencil: bool = False,
) -> dict: ...
def tet_to_poly(
    mesh: typing.Any,
    feature_angle: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    point_data_to_cell_data: bool = False,
    record_vertex_ids: bool = False,
    dual: str = "median",
    collapse_edges: typing.SupportsFloat | typing.SupportsIndex = 0.0,
) -> dict: ...
def tetgen_read(arg0: str) -> typing.Any: ...
def tetgen_write(arg0: str, arg1: typing.Any) -> None: ...
def tetra_sphere(
    radius: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    subdivisions: typing.SupportsInt | typing.SupportsIndex = 3,
    center: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 0.0],
    order: typing.SupportsInt | typing.SupportsIndex = 1,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
    complete: bool = False,
) -> typing.Any: ...
def tetrahedralize(
    mesh: typing.Any,
    backend: str = "auto",
    max_size: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    max_volume: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    grading: typing.SupportsFloat | typing.SupportsIndex = 0.3,
    optimize_steps: typing.SupportsInt | typing.SupportsIndex = 3,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 50000000,
    face_array: str = "cad:face",
    post_optimize: bool = False,
    strict_boundary: bool = False,
    resolve_intersections: bool = False,
    split_surface: bool = False,
) -> dict: ...
def tetrahedralize_backends() -> list[str]:
    """
    The backend names tetrahedralize accepts besides auto (roadmap 7.7.2).
    """

def text_frame_size(text: dict = {}) -> tuple[int, int, float]: ...
def thickness(
    mesh: typing.Any,
    other: typing.Any = None,
    direction: str = "auto",
    max_distance: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    threshold: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    region: str = "",
    region_target: str = "",
    attach: bool = True,
    method: str = "ray",
    cone_angle: typing.SupportsFloat | typing.SupportsIndex = 15.0,
    cone_rays: typing.SupportsInt | typing.SupportsIndex = 16,
    two_sided: bool = False,
    max_normal_deviation: typing.SupportsFloat | typing.SupportsIndex = 90.0,
) -> dict: ...
def threemf_read(arg0: str) -> typing.Any: ...
def threemf_write(arg0: str, arg1: typing.Any) -> None: ...
def tikz_read(
    path: str, points_only: bool = False, arrays: typing.Any = None, strict: bool = True
) -> typing.Any: ...
def tikz_write(
    path: str,
    mesh: typing.Any,
    float_fmt: str = ".6f",
    standalone: bool = True,
    line_width: str | None = None,
    fill: str = "gray!30",
    draw: str = "black",
    scale: typing.SupportsFloat | typing.SupportsIndex | None = None,
    azimuth: typing.SupportsFloat | typing.SupportsIndex = 45.0,
    elevation: typing.SupportsFloat | typing.SupportsIndex = 35.264389682754654,
    roll: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    color_by: str = "",
    component: typing.SupportsInt | typing.SupportsIndex | None = None,
    cmap: str = "viridis",
    vmin: typing.SupportsFloat | typing.SupportsIndex | None = None,
    vmax: typing.SupportsFloat | typing.SupportsIndex | None = None,
    nan_color: str = "gray",
    colorbar: bool = False,
) -> None: ...
def tile(
    mesh: typing.Any,
    directory: str,
    max_triangles: typing.SupportsInt | typing.SupportsIndex = 65536,
    max_depth: typing.SupportsInt | typing.SupportsIndex = 20,
    feature_angle: typing.SupportsFloat | typing.SupportsIndex = 30.0,
    scale: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    up_axis: str = "z",
    fields: bool = True,
    normals: bool = True,
    arrays: collections.abc.Sequence[str] = [],
    overwrite: bool = False,
    compression: str = "none",
) -> dict: ...
def topological_dimension() -> dict[str, int]: ...
def torus(
    major_radius: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    minor_radius: typing.SupportsFloat | typing.SupportsIndex = 0.25,
    nu: typing.SupportsInt | typing.SupportsIndex = 32,
    nv: typing.SupportsInt | typing.SupportsIndex = 16,
    center: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 0.0],
    cell_type: str = "quad",
    order: typing.SupportsInt | typing.SupportsIndex = 1,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
    complete: bool = False,
) -> typing.Any: ...
def transfer_operator(
    coarse: typing.Any,
    fine: typing.Any,
    mode: str = "auto",
    transpose: bool = False,
    tolerance: typing.SupportsFloat | typing.SupportsIndex = 1e-12,
    fallback_nearest: bool = False,
) -> dict: ...
def transform(
    mesh: typing.Any,
    matrix: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
    rotate_vector_data: bool = False,
) -> typing.Any: ...
def triangle_read(arg0: str) -> typing.Any: ...
def triangle_write(arg0: str, arg1: typing.Any) -> None: ...
def triangulate_polygon_2d(
    loops: list,
    target_size: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    min_angle: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    max_points: typing.SupportsInt | typing.SupportsIndex = 1000000,
) -> typing.Any: ...
def tube(
    radius: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    height: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    ntheta: typing.SupportsInt | typing.SupportsIndex = 16,
    nz: typing.SupportsInt | typing.SupportsIndex = 4,
    center: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 0.0],
    cell_type: str = "quad",
    order: typing.SupportsInt | typing.SupportsIndex = 1,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
    complete: bool = False,
) -> typing.Any: ...
def tui(
    mesh: typing.Any = None,
    options: dict = {},
    text: dict = {},
    title: str = "",
    replay: typing.Any = None,
    cols: typing.SupportsInt | typing.SupportsIndex = 100,
    rows: typing.SupportsInt | typing.SupportsIndex = 40,
    compare: typing.Any = None,
    compare_title: str = "",
    diff: bool = False,
    shared_range: bool = True,
    paths: collections.abc.Sequence[str] = [],
    pattern: str = "",
    input_format: str = "",
    follow_ms: typing.SupportsInt | typing.SupportsIndex = 0,
    settle_ms: typing.SupportsInt | typing.SupportsIndex = 300,
    fps: typing.SupportsFloat | typing.SupportsIndex = 4.0,
    session: str = "",
    music: dict = {},
) -> dict: ...
def ugrid_nc_read(
    path: str,
    time_step: typing.SupportsInt | typing.SupportsIndex = 0,
    piece: typing.Any = None,
) -> typing.Any: ...
def ugrid_nc_time_values(path: str) -> list[float]: ...
def ugrid_nc_write(arg0: str, arg1: typing.Any) -> None: ...
def ugrid_read(arg0: str) -> typing.Any: ...
def ugrid_write(arg0: str, arg1: typing.Any) -> None: ...
def undo_green(coarse: typing.Any, fine: typing.Any) -> dict: ...
def untangle(
    mesh: typing.Any,
    fix_boundary: bool = True,
    frozen: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex] = [],
    rings: typing.SupportsInt | typing.SupportsIndex = 2,
    smooth: bool = False,
    max_sweeps: typing.SupportsInt | typing.SupportsIndex = 100,
) -> dict: ...
def untangle_curved(
    mesh: typing.Any,
    fix_boundary: bool = True,
    frozen: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex] = [],
    move_corners: bool = True,
    target: typing.SupportsFloat | typing.SupportsIndex = 0.1,
    max_iterations: typing.SupportsInt | typing.SupportsIndex = 100,
    rings: typing.SupportsInt | typing.SupportsIndex = 1,
) -> dict: ...
def unv_read(
    path: str,
    points_only: bool = False,
    arrays: typing.Any = None,
    time_step: typing.SupportsInt | typing.SupportsIndex = 0,
) -> typing.Any: ...
def unv_write(
    path: str,
    mesh: typing.Any,
    point_sets: collections.abc.Mapping[
        str, collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex]
    ] = {},
    cell_sets: collections.abc.Mapping[
        str,
        collections.abc.Sequence[
            collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex]
        ],
    ] = {},
    code_aster: bool = False,
    node_dataset: typing.SupportsInt | typing.SupportsIndex = 2411,
) -> None: ...
def uv_sphere(
    radius: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    nu: typing.SupportsInt | typing.SupportsIndex = 16,
    nv: typing.SupportsInt | typing.SupportsIndex = 8,
    center: typing.Annotated[
        collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex],
        "FixedSize(3)",
    ] = [0.0, 0.0, 0.0],
    cell_type: str = "triangle",
    order: typing.SupportsInt | typing.SupportsIndex = 1,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
    complete: bool = False,
) -> typing.Any: ...
def vector_field_topology(
    mesh: typing.Any,
    array: str,
    tolerance: typing.SupportsFloat | typing.SupportsIndex = 1e-10,
    max_iterations: typing.SupportsInt | typing.SupportsIndex = 50,
    merge_tolerance: typing.SupportsFloat | typing.SupportsIndex = 1e-06,
    center_tolerance: typing.SupportsFloat | typing.SupportsIndex = 0.01,
    offset: typing.SupportsFloat | typing.SupportsIndex = 0.001,
    max_length: typing.SupportsFloat | typing.SupportsIndex = 2.0,
    max_steps: typing.SupportsInt | typing.SupportsIndex = 0,
    separatrices: bool = True,
) -> dict: ...
def vortex_criteria(
    mesh: typing.Any,
    velocity: str,
    criteria: collections.abc.Sequence[str] = [],
    method: str = "green-gauss",
    location: str = "cell",
    viscosity: typing.SupportsFloat | typing.SupportsIndex = 1.0,
    wall_regions: collections.abc.Sequence[str] = [],
    wall_facets: bool = False,
    overwrite: bool = False,
) -> dict: ...
def voxelize(
    mesh: typing.Any,
    resolution: typing.Any = None,
    cell_size: typing.Any = None,
    bounds: typing.Any = None,
    padding: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    padding_relative: typing.SupportsFloat | typing.SupportsIndex = 0.0,
    fill: str = "all",
    attach_occupancy: bool = False,
    max_cells: typing.SupportsInt | typing.SupportsIndex = 20000000,
    sign: str = "pseudonormal",
    watertight_check: str = "warn",
    plane: str = "auto",
) -> dict: ...
def vti_read(
    path: str, points_only: bool = False, arrays: typing.Any = None
) -> typing.Any: ...
def vti_write(arg0: str, arg1: typing.Any, arg2: bool, arg3: bool) -> None: ...
def vti_write_codec(
    path: str, mesh: typing.Any, binary: bool = True, codec: str = "zlib"
) -> None: ...
def vtk_read(arg0: str) -> typing.Any: ...
def vtk_write(arg0: str, arg1: typing.Any, arg2: bool, arg3: bool) -> None: ...
def vtkhdf_read(
    path: str,
    points_only: bool = False,
    arrays: typing.Any = None,
    time_step: typing.SupportsInt | typing.SupportsIndex = 0,
    piece: typing.Any = None,
    lenient: bool = False,
) -> typing.Any: ...
def vtkhdf_write(
    path: str,
    mesh: typing.Any,
    gzip_level: typing.SupportsInt | typing.SupportsIndex = 4,
    dataset_type: str = "UnstructuredGrid",
    version: typing.Any = None,
    share_faces: bool = False,
) -> None: ...
def vtm_read(
    path: str, points_only: bool = False, arrays: typing.Any = None
) -> typing.Any: ...
def vtm_write(arg0: str, arg1: typing.Any, arg2: bool, arg3: bool) -> None: ...
def vtm_write_codec(
    path: str, mesh: typing.Any, binary: bool = True, codec: str = "zlib"
) -> None: ...
def vtp_read(
    path: str, points_only: bool = False, arrays: typing.Any = None
) -> typing.Any: ...
def vtp_write(arg0: str, arg1: typing.Any, arg2: bool, arg3: bool) -> None: ...
def vtp_write_codec(
    path: str, mesh: typing.Any, binary: bool = True, codec: str = "zlib"
) -> None: ...
def vtpc_read(
    path: str,
    points_only: bool = False,
    arrays: typing.Any = None,
    piece: typing.Any = None,
) -> typing.Any: ...
def vtpc_write(arg0: str, arg1: typing.Any, arg2: bool, arg3: bool) -> None: ...
def vtpc_write_codec(
    path: str, mesh: typing.Any, binary: bool = True, codec: str = "zlib"
) -> None: ...
def vtpd_read(
    path: str,
    points_only: bool = False,
    arrays: typing.Any = None,
    piece: typing.Any = None,
) -> typing.Any: ...
def vtpd_write(arg0: str, arg1: typing.Any, arg2: bool, arg3: bool) -> None: ...
def vtpd_write_codec(
    path: str, mesh: typing.Any, binary: bool = True, codec: str = "zlib"
) -> None: ...
def vtr_read(
    path: str, points_only: bool = False, arrays: typing.Any = None
) -> typing.Any: ...
def vtr_write(arg0: str, arg1: typing.Any, arg2: bool, arg3: bool) -> None: ...
def vtr_write_codec(
    path: str, mesh: typing.Any, binary: bool = True, codec: str = "zlib"
) -> None: ...
def vts_read(
    path: str, points_only: bool = False, arrays: typing.Any = None
) -> typing.Any: ...
def vts_write(arg0: str, arg1: typing.Any, arg2: bool, arg3: bool) -> None: ...
def vts_write_codec(
    path: str, mesh: typing.Any, binary: bool = True, codec: str = "zlib"
) -> None: ...
def vtu_read(
    path: str, points_only: bool = False, arrays: typing.Any = None
) -> typing.Any: ...
def vtu_write(arg0: str, arg1: typing.Any, arg2: bool, arg3: bool) -> None: ...
def vtu_write_appended(
    path: str, mesh: typing.Any, codec: str = "zlib", share_faces: bool = False
) -> None: ...
def vtu_write_codec(
    path: str,
    mesh: typing.Any,
    binary: bool = True,
    codec: str = "zlib",
    share_faces: bool = False,
) -> None: ...
def wkt_read(arg0: str) -> typing.Any: ...
def wkt_write(arg0: str, arg1: typing.Any) -> None: ...
def wrap(
    mesh: typing.Any,
    cell_size: typing.SupportsFloat | typing.SupportsIndex,
    offset: typing.SupportsFloat | typing.SupportsIndex,
    relative: bool,
    isovalue: typing.SupportsFloat | typing.SupportsIndex,
    project: bool,
    max_cells: typing.SupportsInt | typing.SupportsIndex,
    sharp_edges: bool,
    feature_angle: typing.SupportsFloat | typing.SupportsIndex,
    close_gaps: typing.SupportsFloat | typing.SupportsIndex,
    transfer_data: bool,
    local: bool,
    rings: typing.SupportsInt | typing.SupportsIndex,
    max_hole_size: typing.SupportsFloat | typing.SupportsIndex,
    keep_boundaries: collections.abc.Sequence[str],
) -> dict: ...
def write_graph(
    path: str,
    indptr: typing.Annotated[numpy.typing.ArrayLike, numpy.int64],
    indices: typing.Annotated[numpy.typing.ArrayLike, numpy.int64],
    format: str = "",
) -> dict: ...
def write_snapshot(
    path: str,
    mesh: typing.Any,
    options: dict = {},
    text: dict = {},
    snapshot: dict = {},
) -> None: ...
def xdmf_read(
    path: str,
    points_only: bool = False,
    arrays: typing.Any = None,
    time_step: typing.SupportsInt | typing.SupportsIndex = 0,
) -> typing.Any: ...
def xdmf_write(
    path: str,
    mesh: typing.Any,
    data_format: str,
    gzip_level: typing.SupportsInt | typing.SupportsIndex = -1,
) -> None: ...
def xplt_read(
    path: str,
    points_only: bool = False,
    arrays: typing.Any = None,
    time_step: typing.SupportsInt | typing.SupportsIndex = 0,
    lenient: bool = False,
) -> typing.Any: ...
def xplt_time_values(arg0: str) -> list[float]: ...
def xplt_write(path: str, mesh: typing.Any, compress: bool = False) -> None: ...
def xyz_read(
    path: str, columns: collections.abc.Sequence[str] = [], delimiter: str = ""
) -> typing.Any: ...
def xyz_write(path: str, mesh: typing.Any, float_fmt: str = "") -> None: ...
def z88_read(path: str, results: bool = True) -> typing.Any: ...
def z88_write(path: str, mesh: typing.Any, stubs: bool = False) -> None: ...
def zarr_read(path: str) -> tuple[typing.Any, list[str], list]: ...
def zarr_write(
    path: str,
    mesh: typing.Any,
    manifold_dim: typing.SupportsInt | typing.SupportsIndex = -1,
    float32: bool = True,
    chunk_rows: typing.SupportsInt | typing.SupportsIndex = 200000,
    zstd_level: typing.SupportsInt | typing.SupportsIndex = 3,
) -> list[str]: ...

__cpp_core__: bool = True
__has_adios2__: bool = False
__has_bzip2__: bool = False
__has_cgnslib__: bool = False
__has_cutcells__: bool = False
__has_draco__: bool = True
__has_e57__: bool = False
__has_gidpost__: bool = True
__has_gidpost_hdf5__: bool = True
__has_hdf5__: bool = True
__has_json__: bool = True
__has_kahip__: bool = False
__has_laz__: bool = False
__has_lz4__: bool = False
__has_lzma__: bool = False
__has_meshopt__: bool = True
__has_netcdf__: bool = True
__has_tecio__: bool = False
__has_zlib__: bool = True
__has_zstd__: bool = False
__mesh_backend__: str = "meshio"
__parallel_backend__: str = "openmp"
__version__: str = "23.1.1"
