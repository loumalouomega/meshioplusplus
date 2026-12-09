//! Minimal end-to-end example for `meshioplusplus`.
//!
//! Run with:
//!   MESHIOPLUSPLUS_DIR=<prefix> LD_LIBRARY_PATH=<prefix>/lib cargo run --example basic

use meshioplusplus::{ops, read, write, Mesh, Result};

fn main() -> Result<()> {
    println!(
        "meshio++ {} (backend: {})",
        meshioplusplus::version(),
        meshioplusplus::mesh_backend()
    );

    let mut mesh = Mesh::new()?;
    mesh.set_points_f64(
        &[
            0.0, 0.0, 0.0, //
            1.0, 0.0, 0.0, //
            0.0, 1.0, 0.0, //
            0.0, 0.0, 1.0, //
        ],
        3,
    )?;
    mesh.add_cell_block_i64("tetra", &[0, 1, 2, 3], 4)?;
    mesh.add_point_data_f64("temperature", &[300.0, 310.0, 320.0, 330.0], &[4])?;

    let path = std::env::temp_dir().join("meshioplusplus_rust_example.vtu");
    write(&path, &mesh, None)?;
    let back = read(&path, None)?;
    let surface = ops::extract_surface(&back, true)?;
    let st = ops::stats(&back)?;
    println!(
        "round-tripped {} points, {} cell blocks; surface has {} triangles (bbox x=[{:.2}, {:.2}])",
        back.num_points(),
        back.num_cell_blocks(),
        surface.cell_block_info(0)?.num_cells,
        st.bbox_min[0],
        st.bbox_max[0],
    );
    let _ = std::fs::remove_file(&path);
    Ok(())
}
