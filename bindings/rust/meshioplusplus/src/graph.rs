//! Multiscale graphs (`mio_multiscale_graph_*`).

use std::ptr::NonNull;

use meshioplusplus_sys as sys;

use crate::error::{check_ptr, err_from_status, opt_cstring, opt_ptr, to_cstring};
use crate::{Mesh, Result};

/// The options of [`multiscale_graph`].
#[derive(Clone, Debug, PartialEq)]
pub struct MultiscaleGraphOptions {
    /// How many coarsenings.
    pub num_levels: i64,
    /// `"bistride"`, `"decimate"` or `"agglomerate"`.
    pub coarsening: String,
    /// `"node"` or `"cell"`; `None` for the one the coarsening needs.
    pub kind: Option<String>,
    /// The share of its triangles or cells a level keeps.
    pub ratio: f64,
    /// Compute the edges' displacements and lengths.
    pub edge_features: bool,
    /// Also join the finest level's nodes closer than this that share no edge.
    pub world_radius: f64,
}

impl Default for MultiscaleGraphOptions {
    fn default() -> Self {
        Self {
            num_levels: 3,
            coarsening: "bistride".into(),
            kind: None,
            ratio: 0.25,
            edge_features: true,
            world_radius: 0.0,
        }
    }
}

/// An array of a [`MultiscaleGraph`], borrowed and row-major.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GraphArray<'a, T> {
    pub data: &'a [T],
    pub rows: usize,
    pub cols: usize,
}

/// A mesh's graph and its coarsenings, level 0 the finest; all ids are 0-based.
pub struct MultiscaleGraph {
    ptr: NonNull<sys::mio_multiscale_graph>,
}

unsafe impl Send for MultiscaleGraph {}

impl Drop for MultiscaleGraph {
    fn drop(&mut self) {
        unsafe { sys::mio_multiscale_graph_free(self.ptr.as_ptr()) }
    }
}

type Getter<T> = unsafe extern "C" fn(
    *const sys::mio_multiscale_graph,
    i64,
    *const std::os::raw::c_char,
    *mut i64,
    *mut i64,
) -> *const T;

impl MultiscaleGraph {
    /// The number of levels, the finest included.
    pub fn num_levels(&self) -> usize {
        unsafe { sys::mio_multiscale_graph_num_levels(self.ptr.as_ptr()) as usize }
    }

    /// `"edge_index"` (2, e), `"ids"`, `"indptr"` or `"indices"` of a level, and
    /// `"world_edge_index"` of level 0. `None` when the level has none.
    pub fn ints(&self, level: usize, name: &str) -> Result<Option<GraphArray<'_, i64>>> {
        self.array(sys::mio_multiscale_graph_ints, level, name)
    }

    /// `"points"` (n, d), `"edge_features"` (e, d + 1) or `"weights"` of a level, and
    /// `"world_edge_features"` of level 0. `None` when the level has none.
    pub fn reals(&self, level: usize, name: &str) -> Result<Option<GraphArray<'_, f64>>> {
        self.array(sys::mio_multiscale_graph_reals, level, name)
    }

    fn array<T>(
        &self,
        get: Getter<T>,
        level: usize,
        name: &str,
    ) -> Result<Option<GraphArray<'_, T>>> {
        let cname = to_cstring(name)?;
        let (mut rows, mut cols) = (-2, 0);
        let data = unsafe {
            get(
                self.ptr.as_ptr(),
                level as i64,
                cname.as_ptr(),
                &mut rows,
                &mut cols,
            )
        };
        if rows == -1 {
            return Ok(None);
        }
        if rows < 0 {
            return Err(err_from_status(sys::mio_status::MIO_ERR_INVALID_ARG));
        }
        let (rows, cols) = (rows as usize, cols as usize);
        let data = if data.is_null() || rows * cols == 0 {
            &[]
        } else {
            unsafe { std::slice::from_raw_parts(data, rows * cols) }
        };
        Ok(Some(GraphArray { data, rows, cols }))
    }
}

/// The graph of a mesh and `options.num_levels` coarsenings of it
/// (`mio_multiscale_graph_create`). See `doc/proximity_graphs.md`.
pub fn multiscale_graph(mesh: &Mesh, options: &MultiscaleGraphOptions) -> Result<MultiscaleGraph> {
    let coarsening = to_cstring(&options.coarsening)?;
    let kind = opt_cstring(options.kind.as_deref())?;
    let ptr = unsafe {
        sys::mio_multiscale_graph_create(
            mesh.as_ptr(),
            coarsening.as_ptr(),
            opt_ptr(&kind),
            options.num_levels,
            options.ratio,
            options.edge_features as i32,
            options.world_radius,
        )
    };
    Ok(MultiscaleGraph {
        ptr: check_ptr(ptr)?,
    })
}
