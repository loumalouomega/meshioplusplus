//! Safe, idiomatic Rust bindings to `meshio++` (`libmeshioplusplus`).
//!
//! # Ownership and the borrow window
//!
//! [`Mesh`] owns a `*mut mio_mesh` and frees it automatically in [`Drop`].
//! Zero-copy getters ([`Mesh::points_f64`], [`Mesh::cell_block_conn_i64`],
//! [`Mesh::point_data`], [`Mesh::cell_data`]) tie their returned slice
//! lifetimes to `&self`, while every mutating method takes `&mut self`, so
//! Rust's borrow checker enforces the C API's "borrows expire on mutation"
//! rule at compile time.

#[cfg(feature = "arrow")]
mod arrow;
pub mod block_writer;
pub mod error;
pub mod graph;
pub mod io;
pub mod mcp;
pub mod mesh;
pub mod ops;
pub mod provenance;
pub mod series;
pub mod surface_query;

pub use meshioplusplus_sys as sys;

pub use block_writer::{BlockWriter, BlockWriterBuilder};
pub use error::{last_error, Error, Result};
pub use graph::{multiscale_graph, GraphArray, MultiscaleGraph, MultiscaleGraphOptions};
pub use io::{
    convert, format_readable, format_writable, read, read_cad, read_ex, read_with_info,
    sniff_format, write, write_ex, write_gltf, write_with_info, CadGeometry, CadReadOptions,
    ExodusAssembly, ExodusInfo, FormatInfo, GltfContainer, GltfOptions, GltfUpAxis, ReadMetadata,
    ReadOptions, WriteOptions,
};
pub use mcp::{McpOptions, McpServer};
pub use mesh::{ArrayRef, CellBlockInfo, Mesh, Region};
pub use provenance::ProvenanceScope;
pub use series::{
    ExodusSeriesWriter, Sequence, SequenceDmdOptions, SequencePodOptions, XdmfSeriesWriter,
};
pub use surface_query::{ClosestPointsResult, RayCastResult, SurfaceQuery};

use std::ffi::CStr;

/// Library version string reported by `mio_version()`.
pub fn version() -> String {
    unsafe {
        let p = sys::mio_version();
        if p.is_null() {
            String::new()
        } else {
            CStr::from_ptr(p).to_string_lossy().into_owned()
        }
    }
}

/// Active C++ mesh backend name reported by `mio_mesh_backend()`.
pub fn mesh_backend() -> String {
    unsafe {
        let p = sys::mio_mesh_backend();
        if p.is_null() {
            String::new()
        } else {
            CStr::from_ptr(p).to_string_lossy().into_owned()
        }
    }
}

/// Compile-time version check (`MIO_VERSION_AT_LEAST`).
pub const fn version_at_least(major: u32, minor: u32, patch: u32) -> bool {
    sys::version_at_least(major, minor, patch)
}

/// Load external provider plugins from `paths` (`:`-separated on Unix, `;` on Windows).
pub fn load_plugins(paths: &str) -> Result<i32> {
    let c = error::to_cstring(paths)?;
    Ok(unsafe { sys::mio_load_plugins(c.as_ptr()) })
}

/// Canonical string name of a [`sys::mio_cell_type`].
pub fn cell_type_name(cell_type: sys::mio_cell_type) -> String {
    unsafe {
        let p = sys::mio_cell_type_name(cell_type);
        if p.is_null() {
            String::new()
        } else {
            CStr::from_ptr(p).to_string_lossy().into_owned()
        }
    }
}

/// Parse a cell type name into [`sys::mio_cell_type`].
pub fn cell_type_from_name(name: &str) -> Result<sys::mio_cell_type> {
    let c = error::to_cstring(name)?;
    Ok(unsafe { sys::mio_cell_type_from_name(c.as_ptr()) })
}

/// Number of nodes per cell for a fixed-size [`sys::mio_cell_type`].
pub fn cell_type_num_nodes(cell_type: sys::mio_cell_type) -> i32 {
    unsafe { sys::mio_cell_type_num_nodes(cell_type) }
}

/// Topological dimension of a [`sys::mio_cell_type`].
pub fn cell_type_dimension(cell_type: sys::mio_cell_type) -> i32 {
    unsafe { sys::mio_cell_type_dimension(cell_type) }
}
