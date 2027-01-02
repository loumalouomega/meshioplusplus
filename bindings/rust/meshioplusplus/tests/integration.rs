//! Integration test suite for `meshioplusplus`, ported from the Julia suite's sections:
//! introspection, shape identity, borrow window, file round-trip, regions,
//! operations, errors carrying `mio_last_error()`, XDMF series, and SurfaceQuery.

use std::path::PathBuf;

use meshioplusplus::{
    convert, format_readable, format_writable, ops, read, read_ex, sniff_format, sys, version,
    version_at_least, write, write_ex, BlockWriterBuilder, Mesh, ReadMetadata, ReadOptions,
    Sequence, SequenceDmdOptions, SequencePodOptions, SurfaceQuery, WriteOptions, XdmfSeriesWriter,
};

fn tmp_path(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!("mio_rust_{}_{}", std::process::id(), name))
}

fn make_tet_mesh() -> Mesh {
    let mut m = Mesh::new().unwrap();
    m.set_points_f64(
        &[
            0.0, 0.0, 0.0, //
            1.0, 0.0, 0.0, //
            0.0, 1.0, 0.0, //
            0.0, 0.0, 1.0, //
        ],
        3,
    )
    .unwrap();
    m.add_cell_block_i64("tetra", &[0, 1, 2, 3], 4).unwrap();
    m.add_point_data_f64("temp", &[1.0, 2.0, 3.0, 4.0], &[4])
        .unwrap();
    m.append_cell_data_f64("mat", &[42.0], &[1]).unwrap();
    m
}

#[test]
fn introspection_and_version() {
    assert!(!version().is_empty());
    assert!(version_at_least(21, 0, 0));
    assert!(!version_at_least(999, 0, 0));
    assert!(!meshioplusplus::mesh_backend().is_empty());
    assert!(format_readable("vtu"));
    assert!(format_writable("vtu"));
    assert!(format_readable("gmsh"));
    assert!(!format_readable("nonexistent_format_xyz"));

    let tet = meshioplusplus::cell_type_from_name("tetra").unwrap();
    assert_eq!(meshioplusplus::cell_type_name(tet), "tetra");
    assert_eq!(meshioplusplus::cell_type_num_nodes(tet), 4);
    assert_eq!(meshioplusplus::cell_type_dimension(tet), 3);
}

#[test]
fn mesh_construction_borrow_window_and_shapes() {
    let mut m = make_tet_mesh();
    assert_eq!(m.num_points(), 4);
    assert_eq!(m.point_dim(), 3);
    assert_eq!(m.num_cell_blocks(), 1);

    // Zero-copy borrows live strictly inside this scope, before any `&mut self` call.
    {
        let pts = m.points_f64().unwrap();
        assert_eq!(pts.len(), 12);
        assert_eq!(pts[3], 1.0);
        let conn = m.cell_block_conn_i64(0).unwrap();
        assert_eq!(conn, &[0, 1, 2, 3]);
        let pd = m.point_data("temp").unwrap();
        assert_eq!(pd.shape(), &[4]);
        assert_eq!(pd.as_f64().unwrap(), &[1.0, 2.0, 3.0, 4.0]);
        let cd = m.cell_data("mat", 0).unwrap();
        assert_eq!(cd.as_f64().unwrap(), &[42.0]);
    }

    // Mutate after borrows drop.
    m.set_field_string("note", "rust-binding").unwrap();
    assert_eq!(m.get_field_string("note").unwrap(), "rust-binding");

    #[cfg(feature = "ndarray")]
    {
        let arr = m.points_array().unwrap();
        assert_eq!(arr.shape(), &[4, 3]);
        assert_eq!(arr[[1, 0]], 1.0);
        let carr = m.cell_block_array(0).unwrap();
        assert_eq!(carr.shape(), &[1, 4]);
    }
}

#[test]
fn gltf_options_reach_the_writer() {
    use meshioplusplus::{write_gltf, GltfContainer, GltfOptions, GltfUpAxis};
    let m = make_tet_mesh();
    let path = tmp_path("tet.gltf");
    let bin = path.with_extension("bin");
    let opts = GltfOptions::new()
        .container(GltfContainer::Gltf)
        .up_axis(GltfUpAxis::Y)
        .unlit(true)
        .range(Some(0.0), None)
        .color_by("temp", None)
        .and_then(|o| o.cmap("plasma"))
        .unwrap();
    write_gltf(&path, &m, &opts).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    assert!(text.contains("KHR_materials_unlit"));
    assert!(bin.exists());
    assert!(read(&path, None).unwrap().num_points() > 0);

    let missing = GltfOptions::new().color_by("nope", None).unwrap();
    let error = write_gltf(&path, &m, &missing).unwrap_err();
    assert!(error.to_string().contains("nope"), "{error}");
    std::fs::remove_file(&path).unwrap();
    std::fs::remove_file(&bin).unwrap();
}

#[test]
fn file_io_roundtrip_metadata_and_convert() {
    let m = make_tet_mesh();
    let vtu = tmp_path("tet.vtu");
    let vtk = tmp_path("tet.vtk");

    write_ex(&vtu, &m, Some("vtu"), &WriteOptions::new().binary(true)).unwrap();
    assert_eq!(sniff_format(&vtu).unwrap(), "vtu");

    let meta = ReadMetadata::open(&vtu, Some("vtu")).unwrap();
    assert_eq!(meta.num_points(), 4);
    assert_eq!(meta.num_cells(), 1);

    let back = read_ex(&vtu, Some("vtu"), &ReadOptions::new()).unwrap();
    assert_eq!(back.num_points(), 4);
    assert_eq!(
        back.point_data("temp").unwrap().as_f64().unwrap(),
        &[1.0, 2.0, 3.0, 4.0]
    );

    convert(&vtu, None, &vtk, None).unwrap();
    let from_vtk = read(&vtk, None).unwrap();
    assert_eq!(from_vtk.num_points(), 4);

    let _ = std::fs::remove_file(&vtu);
    let _ = std::fs::remove_file(&vtk);
}

#[test]
fn regions_roundtrip() {
    let mut m = make_tet_mesh();
    m.add_region("solid", sys::mio_region_kind::MIO_REGION_CELL, 3, 7, &[0])
        .unwrap();
    m.add_region(
        "corner_pts",
        sys::mio_region_kind::MIO_REGION_POINT,
        0,
        2,
        &[0, 3],
    )
    .unwrap();
    let regs = m.regions().unwrap();
    assert_eq!(regs.len(), 2);
    let solid = regs.iter().find(|r| r.name == "solid").unwrap();
    assert_eq!(solid.tag, 7);
    assert_eq!(solid.entries, vec![0]);
    let corners = regs.iter().find(|r| r.name == "corner_pts").unwrap();
    assert_eq!(corners.tag, 2);
    assert_eq!(corners.entries, vec![0, 3]);

    m.remove_region(1).unwrap();
    assert_eq!(m.regions().unwrap().len(), 1);
}

#[test]
fn core_operations_and_surface_query() {
    let g = ops::grid([2, 2, 2], [0.0, 0.0, 0.0], [1.0, 1.0, 1.0], 10_000).unwrap();
    assert_eq!(g.num_points(), 27);
    assert_eq!(g.cell_block_info(0).unwrap().num_cells, 8);

    let st = ops::stats(&g).unwrap();
    assert_eq!(st.num_points, 27);
    assert_eq!(st.num_cells, 8);

    let surf = ops::extract_surface(&g, true).unwrap();
    assert!(surf.cell_block_info(0).unwrap().num_cells > 0);

    let q = ops::attach_quality(&g).unwrap();
    assert!(!q.cell_data_names().unwrap().is_empty());

    let (cleaned, _rep) = ops::clean(&g, true, 1e-12, true, true, true).unwrap();
    assert_eq!(cleaned.num_points(), 27);

    let (verdict, max_abs) = ops::diff(&g, &cleaned, 1e-12, 1e-12, false).unwrap();
    assert_eq!(verdict, sys::mio_diff_verdict::MIO_DIFF_IDENTICAL);
    assert!(max_abs <= 1e-12);

    let refined = ops::refine(&make_tet_mesh(), 1, false).unwrap();
    assert_eq!(refined.cell_block_info(0).unwrap().num_cells, 8);

    let reordered = ops::reorder(&g, "rcm").unwrap();
    assert_eq!(reordered.num_points(), 27);

    let pieces = ops::partition(&g, 2, None).unwrap();
    assert_eq!(pieces.len(), 2);

    let (clipped, _crep) = ops::clip(&surf, [0.5, 0.0, 0.0], [1.0, 0.0, 0.0], true, false).unwrap();
    assert!(clipped.num_points() > 0);

    let sliced = ops::slice(&g, [0.5, 0.0, 0.0], [1.0, 0.0, 0.0], false).unwrap();
    assert!(sliced.num_points() > 0);

    // SurfaceQuery on the triangulated boundary of a tetrahedron
    let tet_surf = ops::extract_surface(&make_tet_mesh(), false).unwrap();
    let sq = SurfaceQuery::new(&tet_surf, None).unwrap();
    assert_eq!(sq.num_triangles(), 4);
    let cp = sq.closest_points(&[0.0, 0.0, -1.0]).unwrap();
    assert!((cp.distances[0] - 1.0).abs() < 1e-12);
    let rays = sq
        .cast_rays(&[0.2, 0.2, -1.0], &[0.0, 0.0, 1.0], 10.0)
        .unwrap();
    assert_eq!(rays.num_hits, 1);
    assert!((rays.distance[0] - 1.0).abs() < 1e-12);
}

#[test]
fn intrinsic_delaunay_flips_the_long_edge_of_a_kite() {
    // Two obtuse triangles across their long edge.
    let mut kite = Mesh::new().unwrap();
    kite.set_points_f64(
        &[-1.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.1, 0.0, 0.0, -0.1, 0.0],
        3,
    )
    .unwrap();
    kite.add_cell_block_i64("triangle", &[0, 1, 2, 1, 0, 3], 3)
        .unwrap();
    let (laplacian, mass, report) = ops::intrinsic_delaunay(&kite, 0).unwrap();
    assert_eq!(report.num_flips, 1);
    assert_eq!(report.num_negative_before, 1);
    assert_eq!(report.num_negative_after, 0);
    assert_eq!(report.converged, 1);
    assert_eq!((laplacian.rows, laplacian.cols), (4, 4));
    assert!((mass.values.iter().sum::<f64>() - 0.2).abs() < 1e-12);
    let kind = sys::mio_mesh_operator_kind::MIO_OPERATOR_LAPLACIAN;
    let op = ops::mesh_operator(&kite, kind, true).unwrap();
    assert_eq!(op, laplacian);
    assert_ne!(ops::mesh_operator(&kite, kind, false).unwrap(), laplacian);
    assert!(ops::intrinsic_delaunay(&kite, -1).is_err());
}

/// The square [-1, 1]^2 as 32 triangles.
fn math_square(step: usize) -> Mesh {
    let xy: Vec<(f64, f64)> = (0..25)
        .map(|k| (0.5 * (k % 5) as f64 - 1.0, 0.5 * (k / 5) as f64 - 1.0))
        .collect();
    let mut m = Mesh::new().unwrap();
    let points: Vec<f64> = xy.iter().flat_map(|&(x, y)| [x, y, 0.0]).collect();
    m.set_points_f64(&points, 3).unwrap();
    let mut tris: Vec<i64> = Vec::new();
    for j in 0..4 {
        for i in 0..4 {
            let a = 5 * j + i;
            tris.extend([a, a + 1, a + 6, a, a + 6, a + 5]);
        }
    }
    m.add_cell_block_i64("triangle", &tris, 3).unwrap();
    let turn: Vec<f64> = xy.iter().flat_map(|&(x, y)| [-y, x]).collect();
    let saddle: Vec<f64> = xy.iter().flat_map(|&(x, y)| [x, -y]).collect();
    let bowl: Vec<f64> = xy.iter().map(|&(x, y)| x * x + y * y).collect();
    let (s, c) = (0.4 * step as f64).sin_cos();
    let wave: Vec<f64> = xy.iter().map(|&(x, y)| c * x + s * y).collect();
    m.add_point_data_f64("turn", &turn, &[25, 2]).unwrap();
    m.add_point_data_f64("saddle", &saddle, &[25, 2]).unwrap();
    m.add_point_data_f64("bowl", &bowl, &[25]).unwrap();
    m.add_point_data_f64("wave", &wave, &[25]).unwrap();
    m
}

#[test]
fn math_on_meshes() {
    let m = math_square(0);
    let metric = ops::ErrorMetricOptions {
        array: "bowl",
        target_vertices: 100.0,
        ..Default::default()
    };
    let (_, r) = ops::error_metric(&m, &metric).unwrap();
    assert!((r.complexity - 100.0).abs() < 1e-6);

    let vortex = ops::VortexCriteriaOptions {
        velocity: "turn",
        criteria: &["q", "wall_shear"],
        ..Default::default()
    };
    let (_, r) = ops::vortex_criteria(&m, &vortex).unwrap();
    assert_eq!(r.num_wall_facets, 16);
    assert!((r.wall_area - 8.0).abs() < 1e-12);
    let bad = ops::VortexCriteriaOptions {
        criteria: &["swirl"],
        ..vortex
    };
    assert!(ops::vortex_criteria(&m, &bad).is_err());

    let topology = ops::VectorFieldTopologyOptions {
        array: "saddle",
        ..Default::default()
    };
    let (_, r) = ops::vector_field_topology(&m, &topology).unwrap();
    assert_eq!((r.num_saddles, r.num_separatrices), (1, 4));

    let hodge = ops::HelmholtzHodgeOptions {
        array: "saddle",
        ..Default::default()
    };
    let (_, r) = ops::helmholtz_hodge(&m, &hodge).unwrap();
    assert!((r.energy_exact - r.energy).abs() < 1e-10);

    let dec = ops::dec_operators(&m, "cotan", false).unwrap();
    assert_eq!(dec.dim, 2);
    assert_eq!(25 + dec.faces.len(), 1 + dec.edges.len());
    assert!((dec.stars[0].iter().sum::<f64>() - 4.0).abs() < 1e-12);
    assert_eq!(dec.derivatives[0].values.len(), 2 * dec.edges.len());
    assert!(ops::dec_operators(&m, "round", false).is_err());

    let options = ops::MortarInterfaceOptions {
        return_quadrature: true,
        ..Default::default()
    };
    let mortar = ops::mortar_interface(&m, &m, &options).unwrap();
    assert!((mortar.report.overlap_area - 4.0).abs() < 1e-12);
    assert!(mortar.quadrature.is_some());
}

#[test]
fn sequence_modes() {
    for k in 0..9 {
        let path = tmp_path(&format!("wave_{k}.vtu"));
        write(&path, &math_square(k), None).unwrap();
    }
    let pattern = tmp_path("wave_*.vtu");
    let seq = Sequence::open(pattern.to_str().unwrap()).unwrap();
    let pod = SequencePodOptions {
        field: "wave",
        ..Default::default()
    };
    let (_, r) = seq.pod(&pod).unwrap();
    assert_eq!((r.num_modes, r.randomized), (2, 0));
    let dmd = SequenceDmdOptions {
        field: "wave",
        time_step: 1.0,
        ..Default::default()
    };
    let (_, r) = seq.dmd(&dmd).unwrap();
    assert_eq!(r.rank, 2);
    assert!(r.residual < 1e-10);
}

#[test]
fn errors_carry_last_error_message() {
    let err = read("/nonexistent/path/does_not_exist_12345.vtu", None).unwrap_err();
    assert!(!err.message.is_empty(), "expected mio_last_error() message");
    assert!(err.status != 0);
}

#[test]
fn xdmf_series_writer() {
    let xdmf_path = tmp_path("series.xdmf");
    let mut m = make_tet_mesh();
    let mut writer = XdmfSeriesWriter::create(&xdmf_path, Some("XML"), 0).unwrap();
    writer.write_points_cells(&m).unwrap();
    writer.write_data(0.0, &m).unwrap();
    m.add_point_data_f64("temp", &[10.0, 20.0, 30.0, 40.0], &[4])
        .unwrap();
    writer.write_data(1.0, &m).unwrap();
    writer.finalize().unwrap();
    assert!(writer.is_finalized());
    assert_eq!(writer.num_steps().unwrap(), 2);
    let _ = std::fs::remove_file(&xdmf_path);
}

#[test]
fn block_writer_writes_slices() {
    let path = tmp_path("sliced.vtu");
    let declare = || {
        BlockWriterBuilder::new::<f64>(&path, None, 4, 3)
            .unwrap()
            .cell_block::<i64>("tetra", 1)
            .unwrap()
            .point_data::<f64>("temp", &[])
            .unwrap()
            .cell_data::<f64>("mat", &[])
            .unwrap()
            .open()
            .unwrap()
    };
    let mesh = make_tet_mesh();
    let xyz = mesh.points_f64().unwrap().to_vec();
    let mut w = declare();
    w.write_points(&xyz[..3]).unwrap();
    assert!(w.write_points(&xyz[3..5]).is_err()); // not whole rows
    assert!(w.write_points(&[0f32; 3]).is_err()); // not the declared dtype
    let err = w.write_cells(0, &[0i64, 1, 2, 3]).unwrap_err();
    assert!(err.message.contains("the points come next"), "{err}");
    w.write_points(&xyz[3..]).unwrap();
    w.write_cells(0, &[0i64, 1, 2, 3]).unwrap();
    assert!(w.finish().is_err());
    w.write_point_data("temp", &[1.0, 2.0, 3.0, 4.0]).unwrap();
    w.write_cell_data("mat", 0, &[42.0]).unwrap();
    w.finish().unwrap();
    drop(w);
    let back = read(&path, None).unwrap();
    assert_eq!(back.points_f64().unwrap(), &xyz[..]);
    std::fs::remove_file(&path).unwrap();
    // One that is dropped half way leaves nothing.
    let mut w = declare();
    w.write_points(&xyz).unwrap();
    drop(w);
    assert!(!path.exists());
}

#[test]
fn recognize_holes_finds_three_tubes_in_a_row() {
    // Three tubes 10 apart: a through hole of radius 2 inside a boss of radius 3.
    let (mut points, mut quads) = (Vec::new(), Vec::new());
    for t in 0..3i64 {
        for ring in 0..4 {
            for k in 0..24 {
                let a = 2.0 * std::f64::consts::PI * f64::from(k) / 24.0;
                let r = if ring % 2 == 0 { 2.0 } else { 3.0 };
                let z = if ring < 2 { 0.0 } else { 4.0 };
                points.extend([10.0 * t as f64 + r * a.cos(), r * a.sin(), z]);
            }
        }
        for k in 0..24i64 {
            let (a, a1) = (96 * t + k, 96 * t + (k + 1) % 24);
            let [b, b1, c, c1, d, d1] = [a + 24, a1 + 24, a + 48, a1 + 48, a + 72, a1 + 72];
            quads.extend([b, b1, d1, d, a, c, c1, a1, c, d, d1, c1, a, a1, b1, b]);
        }
    }
    let mut tubes = Mesh::new().unwrap();
    tubes.set_points_f64(&points, 3).unwrap();
    tubes.add_cell_block_i64("quad", &quads, 4).unwrap();
    let skin = ops::fit_primitives(&ops::segment(&tubes, 30.0).unwrap(), 1e-3).unwrap();
    let found = ops::recognize_holes(&skin, None, 0.0, 1.0).unwrap();
    assert_eq!((found.holes.len(), found.report.num_bosses), (3, 3));
    let hole = &found.holes[1];
    assert_eq!(
        hole.info.kind,
        sys::mio_hole_kind::MIO_HOLE_THROUGH.0 as i32
    );
    assert!((hole.info.centre[0] - 10.0).abs() < 1e-6);
    assert!((hole.steps[0].0 - 4.0).abs() < 1e-6 && (hole.steps[0].1 - 4.0).abs() < 1e-6);
    assert_eq!(hole.patches.len(), 1);
    assert_eq!(found.patterns.len(), 1);
    let row = &found.patterns[0];
    assert_eq!(row.info.grid_count, [3, 1]);
    assert!((row.info.grid_pitch[0] - 10.0).abs() < 1e-6);
    assert_eq!(row.members, [0, 1, 2]);
    assert!(row.missing.is_empty() && row.outliers.is_empty());
    assert!(ops::recognize_holes(&tubes, None, 0.0, 1.0).is_err());
}

#[test]
fn diagnose_tells_a_closed_skin_from_an_open_one() {
    // The skin of a tetrahedron facing out, then without its last face.
    let points = [0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0];
    let faces = [0, 2, 1, 0, 1, 3, 1, 2, 3, 0, 3, 2];
    for (count, verdict) in [(4, ops::Verdict::Clean), (3, ops::Verdict::Repairable)] {
        let mut mesh = Mesh::new().unwrap();
        mesh.set_points_f64(&points, 3).unwrap();
        mesh.add_cell_block_i64("triangle", &faces[..3 * count], 3)
            .unwrap();
        let (found, report) = ops::diagnose(&mesh, |_| ()).unwrap();
        assert_eq!(found, verdict);
        assert!(report.contains(&format!("\"num_cells\": {count}")));
        let (_, quick) = ops::diagnose(&mesh, |o| o.quality = 0).unwrap();
        assert!(quick.contains("\"quality\": null"));
        assert!(ops::diagnose(&mesh, |o| o.tolerance = -1.0).is_err());
    }
}

#[test]
fn the_repair_operations_close_an_open_skin() {
    // The skin of a tetrahedron without its last face.
    let points = [0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0];
    let mut mesh = Mesh::new().unwrap();
    mesh.set_points_f64(&points, 3).unwrap();
    mesh.add_cell_block_i64("triangle", &[0, 2, 1, 0, 1, 3, 1, 2, 3], 3)
        .unwrap();
    let (_, r) = ops::split_non_manifold(&mesh, |_| ()).unwrap();
    assert!(r.contains("\"num_edges_cut\": 0"));
    let (_, r) = ops::stitch(&mesh, |_| ()).unwrap();
    assert!(r.contains("\"num_boundary_edges_after\": 3"));
    let (_, r) = ops::remove_degenerate_faces(&mesh, |_| ()).unwrap();
    assert!(r.contains("\"num_caps_after\": 0"));
    let (_, r) = ops::resolve_self_intersections(&mesh, |_| ()).unwrap();
    assert!(r.contains("\"num_pairs_after\": 0"));
    let (_, r) = ops::fill_holes(&mesh, |o| {
        o.max_hole_size = 0.0;
        o.refine = 0;
    })
    .unwrap();
    assert!(r.contains("\"num_faces_added\": 1"));
    assert!(ops::fill_holes(&mesh, |o| o.fill_style = 7).is_err());
    let (_, r) = ops::repair_ladder(&mesh, |o| o.max_hole_size = 0.0).unwrap();
    assert!(r.contains("\"fully_repaired\": true"));
    let (_, r) = ops::wrap(&mesh, |o| {
        o.cell_size = 0.1;
        o.offset = 0.1;
    })
    .unwrap();
    assert!(r.contains("\"num_components\": 1"));
    let (_, r) = ops::wrap(&mesh, |o| {
        o.cell_size = 0.05;
        o.local = 1;
        o.max_hole_size = 0.0;
    })
    .unwrap();
    assert!(r.contains("\"num_defects_after\": 0"));
    let (_, r) = ops::clean_ex(&mesh, |o| {
        o.weld = 1;
        o.rtol = 1e-9;
    })
    .unwrap();
    assert!(r.points_welded == 0 && r.weld_tolerance > 0.0);

    let mut volume = Mesh::new().unwrap();
    volume.set_points_f64(&points, 3).unwrap();
    volume
        .add_cell_block_i64("tetra", &[0, 2, 1, 3], 4)
        .unwrap();
    let (_, r) = ops::fix_cell_orientation(&volume, |_| ()).unwrap();
    assert!(r.contains("\"num_flipped\": 1"));
}

/// Roadmap 16: rails, sections, sheets and curved cells.
#[test]
fn curved_swept_and_hex_dominant_meshes() {
    let points: Vec<f64> = vec![0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0];
    let mut quad = Mesh::new().unwrap();
    quad.set_points_f64(&points, 3).unwrap();
    quad.add_cell_block_i64("quad", &[0, 1, 2, 3], 4).unwrap();
    let rail = [[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 0.0, 2.0]];
    let options = ops::SweepPathOptions {
        rail_points: &rail,
        ..Default::default()
    };
    let (column, r, warnings) = ops::sweep_path(&quad, &options).unwrap();
    assert_eq!((r.num_hexahedra, r.length), (2, 2.0));
    assert!(warnings.is_empty());
    let short = ops::SweepPathOptions {
        rail_points: &rail[..1],
        ..Default::default()
    };
    assert!(ops::sweep_path(&quad, &short).is_err());

    let lifted: Vec<f64> = points
        .chunks(3)
        .flat_map(|p| [p[0], p[1], p[2] + 1.0])
        .collect();
    let mut top = Mesh::new().unwrap();
    top.set_points_f64(&lifted, 3).unwrap();
    top.add_cell_block_i64("quad", &[0, 1, 2, 3], 4).unwrap();
    let (_, r, _) = ops::loft(&[&quad, &top], &Default::default()).unwrap();
    assert_eq!(r.num_layers, 4);
    let cubic = ops::LoftOptions {
        interpolation: "cubic",
        ..Default::default()
    };
    assert!(ops::loft(&[&quad, &top], &cubic).is_err());

    let (_, r, _) = ops::clean_quads(&quad, &Default::default()).unwrap();
    assert_eq!((r.num_doublets, r.min_quality_after), (0, 1.0));
    assert!(ops::sweep_hex(&quad, &Default::default()).is_err());
    let (_, r, _) = ops::pillow_hex(&column, &Default::default()).unwrap();
    assert_eq!((r.num_pillows, r.num_multi_face_after), (10, 0));
    let (_, r, _) = ops::check_curved_jacobian(&column, &Default::default()).unwrap();
    assert_eq!(r.num_valid, 2);
    let frozen = [true; 12];
    let options = ops::UntangleCurvedOptions {
        frozen: &frozen,
        ..Default::default()
    };
    let (_, r, _) = ops::untangle_curved(&column, &options).unwrap();
    assert_eq!((r.num_invalid_after, r.num_moved), (0, 0));
}

#[test]
fn tile_writes_a_tileset() {
    let grid = ops::grid([2, 2, 2], [0.0; 3], [0.5; 3], 100).unwrap();
    let directory = std::env::temp_dir().join(format!("mio_rust_tiles_{}", std::process::id()));
    let path = directory.to_str().unwrap();
    let options = ops::TileOptions {
        max_triangles: 8,
        up_axis: ops::TileUpAxis::Y,
        ..Default::default()
    };
    let (report, warnings) = ops::tile(&grid, path, &options).unwrap();
    assert_eq!(report.num_triangles, 48);
    assert!(report.num_tiles > 1 && warnings.is_empty());
    assert!(directory.join("tileset.json").is_file());
    assert!(ops::tile(&grid, path, &options).is_err());
    let mut again = ops::TileOptions {
        overwrite: true,
        ..Default::default()
    };
    assert_eq!(ops::tile(&grid, path, &again).unwrap().0.num_tiles, 1);
    again.compression = ops::GltfCompression::Meshopt;
    if let Err(error) = ops::tile(&grid, path, &again) {
        // A build without meshoptimizer names the option.
        assert!(error.to_string().contains("MESHOPT"));
    }
    again.compression = ops::GltfCompression::None;
    again.arrays = &["nope"];
    assert!(ops::tile(&grid, path, &again).is_err());
    std::fs::remove_dir_all(&directory).unwrap();
}

#[test]
fn deform_arap_and_cage() {
    // The unit cube's skin, wound outward.
    let points: Vec<f64> = (0..8)
        .flat_map(|i| [(i & 1) as f64, (i >> 1 & 1) as f64, (i >> 2) as f64])
        .collect();
    let triangles = [
        0, 2, 1, 1, 2, 3, 4, 5, 6, 5, 7, 6, 0, 1, 4, 1, 5, 4, 2, 6, 3, 3, 6, 7, 0, 4, 2, 2, 4, 6,
        1, 3, 5, 3, 7, 5,
    ];
    let mut cube = Mesh::new().unwrap();
    cube.set_points_f64(&points, 3).unwrap();
    cube.add_cell_block_i64("triangle", &triangles, 3).unwrap();

    let options = ops::DeformArapOptions {
        handle_points: &[0, 1, 2],
        handle_positions: &[1.0, 0.0, 0.0, 2.0, 0.0, 0.0, 1.0, 1.0, 0.0],
        max_iterations: 200,
        ..Default::default()
    };
    let (moved, r) = ops::deform_arap(&cube, &options).unwrap();
    assert_eq!((r.num_handles, r.num_nodes_moved), (3, 8));
    assert!((r.max_displacement - 1.0).abs() < 1e-6);
    assert!(ops::deform_arap(&cube, &Default::default()).is_err());

    for coordinates in [ops::CageCoordinates::MeanValue, ops::CageCoordinates::Green] {
        let (_, r) = ops::deform_cage(&cube, &cube, &moved, coordinates).unwrap();
        assert_eq!((r.num_nodes_moved, r.num_outside), (8, 0));
    }
}

#[test]
fn step_stored_triangles_need_no_cad_kernel() {
    let path = tmp_path("face.step");
    let lines = [
        "ISO-10303-21;",
        "HEADER;",
        "ENDSEC;",
        "DATA;",
        "#1=COORDINATES_LIST('',3,((0.,0.,0.),(1.,0.,0.),(0.,1.,0.)));",
        "#2=TRIANGULATED_FACE('',#1,3,(),$,(),((1,2,3)));",
        "#3=TESSELLATED_SHAPE_REPRESENTATION('',(#2),$);",
        "ENDSEC;",
        "END-ISO-10303-21;",
    ];
    std::fs::write(&path, lines.join("\n")).unwrap();
    let mut options = meshioplusplus::CadReadOptions::default();
    for geometry in [
        meshioplusplus::CadGeometry::Auto,
        meshioplusplus::CadGeometry::Tessellated,
    ] {
        options.geometry = geometry;
        let (mesh, _) = meshioplusplus::read_cad(&path, None, &options).unwrap();
        assert_eq!(mesh.num_points(), 3);
    }
}

/// `MESHIOPLUSPLUS_TEST_EXODUS_ASSEMBLIES`: tests/python/meshes/exodus_vtk/Assembly-Example.g.
#[test]
fn exodus_side_channel_reads_and_writes_back() {
    if !meshioplusplus::format_writable("exodus") {
        return;
    }
    let path = tmp_path("info.exo");
    meshioplusplus::write(&path, &make_tet_mesh(), Some("exodus")).unwrap();
    let (mesh, info) = meshioplusplus::read_with_info(&path, Some("exodus"), None).unwrap();
    let info = info.unwrap();
    assert_eq!(info.format().unwrap(), "exodus");
    assert!(info.exodus().unwrap().assemblies.is_empty());
    meshioplusplus::write_with_info(&path, &mesh, Some("exodus"), Some(&info)).unwrap();

    if let Ok(source) = std::env::var("MESHIOPLUSPLUS_TEST_EXODUS_ASSEMBLIES") {
        let (mesh, info) = meshioplusplus::read_with_info(&source, Some("exodus"), None).unwrap();
        let info = info.unwrap();
        let exodus = info.exodus().unwrap();
        assert!(!exodus.qa_records.is_empty());
        let top = exodus.assemblies.iter().find(|a| a.name == "Top").unwrap();
        assert_eq!((top.id, top.kind, top.members.len()), (400, 16, 3));
        meshioplusplus::write_with_info(&path, &mesh, Some("exodus"), Some(&info)).unwrap();
        let (_, back) = meshioplusplus::read_with_info(&path, Some("exodus"), None).unwrap();
        assert_eq!(back.unwrap().exodus().unwrap(), exodus);
    }
    let _ = std::fs::remove_file(&path);
}

#[cfg(feature = "arrow")]
#[test]
fn arrow_exports_share_and_outlive_the_mesh() {
    use arrow_array::cast::AsArray;
    use arrow_array::types::{Float64Type, Int64Type};
    use arrow_array::{Array, Int32Array, StringArray};

    let mut m = make_tet_mesh();
    m.add_point_data_f64("T", &[1.0, 2.0, 3.0, 4.0], &[4])
        .unwrap();
    m.add_polygon_block("polygon", &[0, 3, 7], &[0, 1, 2, 0, 1, 2, 3])
        .unwrap();
    m.append_cell_data_arrow("id", &Int32Array::from(vec![7]))
        .unwrap();
    m.append_cell_data_arrow("id", &Int32Array::from(vec![8, 9]))
        .unwrap();

    let points = m.points_arrow().unwrap();
    let xyz = points.as_fixed_size_list();
    assert_eq!((xyz.len(), xyz.value_length()), (4, 3));
    let values = xyz.values().as_primitive::<Float64Type>();
    assert_eq!(
        values.values().as_ptr(),
        m.points_f64().unwrap().as_ptr(),
        "the export points at the mesh's own buffer"
    );
    let polygons = m.cell_block_arrow(1).unwrap();
    let second = polygons.as_list::<i64>().value(1);
    assert_eq!(second.as_primitive::<Int64Type>().values(), &[0, 1, 2, 3]);

    let batch = m.point_data_batch().unwrap();
    assert_eq!(batch.schema().field(0).name(), "T");
    let ids = m.cell_data_arrow("id", 1).unwrap();
    assert_eq!(m.cell_data_batch(0).unwrap().num_rows(), 1);
    assert!(m.cell_data_arrow("id", 2).is_err());
    assert!(m
        .add_point_data_arrow("name", &StringArray::from(vec!["a", "b", "c", "d"]))
        .is_err());
    assert!(m
        .add_point_data_arrow("T", &Int32Array::from(vec![1, 2]))
        .is_err());

    // Replaced, then dropped: the exports stay as they were.
    m.add_point_data_f64("T", &[0.0; 4], &[4]).unwrap();
    let copy = m.point_data_arrow("T").unwrap();
    drop(m);
    let t = batch.column(0).as_primitive::<Float64Type>();
    assert_eq!(t.values(), &[1.0, 2.0, 3.0, 4.0]);
    assert_eq!(copy.as_primitive::<Float64Type>().values(), &[0.0; 4]);
    assert_eq!(values.value(3), 1.0);
    assert_eq!(ids.len(), 2);
}

#[test]
fn multiscale_graph_levels() {
    use meshioplusplus::{multiscale_graph, MultiscaleGraphOptions};

    // A row of six segments: the ends are the odd depths from the middle.
    let mut m = Mesh::new().unwrap();
    let points: Vec<f64> = (0..7).flat_map(|i| [i as f64, 0.0, 0.0]).collect();
    m.set_points_f64(&points, 3).unwrap();
    let cells: Vec<i64> = (0..6).flat_map(|i| [i, i + 1]).collect();
    m.add_cell_block_i64("line", &cells, 2).unwrap();
    let options = MultiscaleGraphOptions {
        num_levels: 1,
        world_radius: 2.0,
        ..Default::default()
    };
    let g = multiscale_graph(&m, &options).unwrap();
    assert_eq!(g.num_levels(), 2);
    let ids = g.ints(0, "ids").unwrap().unwrap();
    assert_eq!(ids.data, &[1, 3, 5]);
    let edges = g.ints(0, "edge_index").unwrap().unwrap();
    assert_eq!((edges.rows, edges.cols), (2, 12));
    let start = g.ints(0, "indptr").unwrap().unwrap();
    let weights = g.reals(0, "weights").unwrap().unwrap();
    assert_eq!(start.data[7] as usize, weights.data.len());
    assert_eq!(&weights.data[..2], &[1.0, 1.0]);
    let world = g.reals(0, "world_edge_features").unwrap().unwrap();
    assert_eq!((world.rows, world.cols), (10, 4));
    assert!(g.ints(1, "ids").unwrap().is_none());
    assert!(g.ints(0, "nothing").is_err());
    assert!(g.reals(2, "points").is_err());
    let unknown = MultiscaleGraphOptions {
        coarsening: "random".into(),
        ..Default::default()
    };
    assert!(multiscale_graph(&m, &unknown).is_err());
}

#[test]
fn test_mcp_server() {
    let root = std::env::temp_dir();
    let mut server = meshioplusplus::McpServer::new(&meshioplusplus::McpOptions {
        root: root.to_str(),
        tools: &["icosa_sphere", "info"],
        ..Default::default()
    })
    .unwrap();
    server
        .add_tool("double", "Twice n.", "", |_| Ok("42".to_string()))
        .unwrap();
    server
        .add_tool("bad", "", "", |_| Err("no licence".to_string()))
        .unwrap();
    server.add_tool("panics", "", "", |_| panic!("x")).unwrap();
    assert!(server.add_tool("info", "", "", |_| Ok("1".into())).is_err());
    let mut call = |name: &str, args: &str| {
        let message = format!(
            r#"{{"jsonrpc":"2.0","id":1,"method":"tools/call","params":{{"name":"{name}","arguments":{args}}}}}"#
        );
        server.handle(&message).unwrap().unwrap()
    };
    assert!(call("double", "{}").contains(r#""text":"42""#));
    assert!(call("bad", "{}").contains("no licence"));
    assert!(call("panics", "{}").contains("the tool panicked"));
    assert!(call("icosa_sphere", r#"{"output_path":"../x.vtu"}"#).contains("outside"));
    assert_eq!(
        server
            .handle(r#"{"jsonrpc":"2.0","method":"notifications/initialized"}"#)
            .unwrap(),
        None
    );
    assert!(meshioplusplus::McpServer::new(&meshioplusplus::McpOptions {
        root: Some("/no/such/directory"),
        ..Default::default()
    })
    .is_err());
}
