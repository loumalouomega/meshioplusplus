//! Safe wrappers for mesh generators, inspection, and geometry/topology operations.
//!
//! Every C option struct is initialized through its `mio_*_opts_init` helper so
//! reserved tail bytes always remain zero.

use std::ptr::NonNull;

use meshioplusplus_sys as sys;

use crate::error::{check_nonneg, check_ptr, check_status, opt_cstring, opt_ptr, read_c_string, to_cstring, Result};
use crate::mesh::Mesh;

/// Generate a uniform 3D hexahedral lattice mesh (`mio_grid`).
pub fn grid(dims: [i64; 3], origin: [f64; 3], spacing: [f64; 3], max_cells: i64) -> Result<Mesh> {
    unsafe {
        Mesh::from_raw(sys::mio_grid(
            dims.as_ptr(),
            origin.as_ptr(),
            spacing.as_ptr(),
            max_cells,
        ))
    }
}

/// Compute summary statistics (`mio_stats`).
pub fn stats(mesh: &Mesh) -> Result<sys::mio_stats_report> {
    let mut report = sys::mio_stats_report::default();
    check_status(unsafe { sys::mio_stats(mesh.as_ptr(), &mut report) })?;
    Ok(report)
}

/// Extract the boundary surface of a volume mesh (`mio_extract_surface`).
pub fn extract_surface(mesh: &Mesh, record_parent_ids: bool) -> Result<Mesh> {
    unsafe {
        Mesh::from_raw(sys::mio_extract_surface(
            mesh.as_ptr(),
            if record_parent_ids { 1 } else { 0 },
        ))
    }
}

/// Extract the outer skin of a mesh (`mio_extract_skin`).
pub fn extract_skin(mesh: &Mesh, linearize: bool) -> Result<Mesh> {
    unsafe {
        Mesh::from_raw(sys::mio_extract_skin(
            mesh.as_ptr(),
            if linearize { 1 } else { 0 },
        ))
    }
}

/// Attach element quality cell-data arrays (`mio_attach_quality`).
pub fn attach_quality(mesh: &Mesh) -> Result<Mesh> {
    unsafe { Mesh::from_raw(sys::mio_attach_quality(mesh.as_ptr())) }
}

/// Summary counters returned by [`clean`].
#[derive(Debug, Clone, Copy, Default)]
pub struct CleanReport {
    pub points_welded: i64,
    pub points_removed_orphan: i64,
    pub cells_dropped_degenerate: i64,
    pub cells_dropped_duplicate: i64,
}

/// Clean a mesh (`mio_clean`): weld coincident points, drop orphans/degenerates/duplicates.
pub fn clean(
    mesh: &Mesh,
    weld: bool,
    atol: f64,
    remove_orphans: bool,
    drop_degenerate: bool,
    drop_duplicate_cells: bool,
) -> Result<(Mesh, CleanReport)> {
    let mut rep = CleanReport::default();
    let out = unsafe {
        Mesh::from_raw(sys::mio_clean(
            mesh.as_ptr(),
            if weld { 1 } else { 0 },
            atol,
            if remove_orphans { 1 } else { 0 },
            if drop_degenerate { 1 } else { 0 },
            if drop_duplicate_cells { 1 } else { 0 },
            &mut rep.points_welded,
            &mut rep.points_removed_orphan,
            &mut rep.cells_dropped_degenerate,
            &mut rep.cells_dropped_duplicate,
        ))?
    };
    Ok((out, rep))
}

/// Merge multiple meshes (`mio_merge`).
pub fn merge(
    meshes: &[&Mesh],
    weld: bool,
    atol: f64,
    source_tag: bool,
    data_policy: i32,
    drop_duplicate_cells: bool,
) -> Result<Mesh> {
    let ptrs: Vec<*const sys::mio_mesh> = meshes.iter().map(|m| m.as_ptr()).collect();
    unsafe {
        Mesh::from_raw(sys::mio_merge(
            ptrs.as_ptr(),
            ptrs.len() as i64,
            if weld { 1 } else { 0 },
            atol,
            if source_tag { 1 } else { 0 },
            data_policy,
            if drop_duplicate_cells { 1 } else { 0 },
        ))
    }
}

/// Clip a mesh against a plane (`mio_clip`).
pub fn clip(
    mesh: &Mesh,
    origin: [f64; 3],
    normal: [f64; 3],
    keep_below: bool,
    cap: bool,
) -> Result<(Mesh, sys::mio_clip_report)> {
    let mut report = sys::mio_clip_report::default();
    let out = unsafe {
        Mesh::from_raw(sys::mio_clip(
            mesh.as_ptr(),
            origin.as_ptr(),
            normal.as_ptr(),
            if keep_below { 1 } else { 0 },
            if cap { 1 } else { 0 },
            &mut report,
        ))?
    };
    Ok((out, report))
}

/// Slice a mesh with a plane (`mio_slice`).
pub fn slice(
    mesh: &Mesh,
    origin: [f64; 3],
    normal: [f64; 3],
    record_parent_ids: bool,
) -> Result<Mesh> {
    unsafe {
        Mesh::from_raw(sys::mio_slice(
            mesh.as_ptr(),
            origin.as_ptr(),
            normal.as_ptr(),
            if record_parent_ids { 1 } else { 0 },
        ))
    }
}

/// Extract isosurface(s) of a point-data scalar field (`mio_isosurface`).
pub fn isosurface(
    mesh: &Mesh,
    array_name: &str,
    isovalues: &[f64],
    component: i32,
    record_parent_ids: bool,
) -> Result<Mesh> {
    let cname = to_cstring(array_name)?;
    unsafe {
        Mesh::from_raw(sys::mio_isosurface(
            mesh.as_ptr(),
            cname.as_ptr(),
            isovalues.as_ptr(),
            isovalues.len() as i32,
            component,
            if record_parent_ids { 1 } else { 0 },
        ))
    }
}

/// Smooth a mesh (`mio_smooth_ex`, initialized via `mio_smooth_opts_init`).
pub fn smooth(mesh: &Mesh, iterations: i32, lambda: f64) -> Result<(Mesh, i64, f64, i64)> {
    let mut opts = sys::mio_smooth_opts::default();
    unsafe { sys::mio_smooth_opts_init(&mut opts) };
    opts.iterations = iterations;
    opts.lambda = lambda;
    let mut nodes_moved = 0i64;
    let mut max_disp = 0.0f64;
    let mut skipped = 0i64;
    let out = unsafe {
        Mesh::from_raw(sys::mio_smooth_ex(
            mesh.as_ptr(),
            &opts,
            &mut nodes_moved,
            &mut max_disp,
            &mut skipped,
        ))?
    };
    Ok((out, nodes_moved, max_disp, skipped))
}

/// Uniformly refine a mesh (`mio_refine`).
pub fn refine(mesh: &Mesh, levels: i32, record_parent_ids: bool) -> Result<Mesh> {
    let res = check_ptr(unsafe {
        sys::mio_refine(mesh.as_ptr(), levels, if record_parent_ids { 1 } else { 0 })
    })?;
    struct Guard(NonNull<sys::mio_refine_result>);
    impl Drop for Guard {
        fn drop(&mut self) {
            unsafe { sys::mio_refine_result_free(self.0.as_ptr()) };
        }
    }
    let guard = Guard(res);
    unsafe { Mesh::from_raw(sys::mio_refine_result_take_mesh(guard.0.as_ptr())) }
}

/// Reorder nodes/cells of a mesh (`mio_reorder`, e.g. `"rcm"`).
pub fn reorder(mesh: &Mesh, method: &str) -> Result<Mesh> {
    let cm = to_cstring(method)?;
    let res = check_ptr(unsafe { sys::mio_reorder(mesh.as_ptr(), cm.as_ptr()) })?;
    struct Guard(NonNull<sys::mio_reorder_result>);
    impl Drop for Guard {
        fn drop(&mut self) {
            unsafe { sys::mio_reorder_result_free(self.0.as_ptr()) };
        }
    }
    let guard = Guard(res);
    unsafe { Mesh::from_raw(sys::mio_reorder_result_take_mesh(guard.0.as_ptr())) }
}

/// Split a mesh into submeshes (`mio_split`, e.g. `by = "cell_type"` or `"components"`).
pub fn split(mesh: &Mesh, by: &str, tag_name: Option<&str>) -> Result<Vec<(String, Mesh)>> {
    let cby = to_cstring(by)?;
    let ctag = opt_cstring(tag_name)?;
    let res = check_ptr(unsafe { sys::mio_split(mesh.as_ptr(), cby.as_ptr(), opt_ptr(&ctag)) })?;
    struct Guard(NonNull<sys::mio_split_result>);
    impl Drop for Guard {
        fn drop(&mut self) {
            unsafe { sys::mio_split_result_free(self.0.as_ptr()) };
        }
    }
    let guard = Guard(res);
    let n = check_nonneg(unsafe { sys::mio_split_result_count(guard.0.as_ptr()) })?;
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let key = read_c_string(|buf, len| unsafe {
            sys::mio_split_result_key(guard.0.as_ptr(), i as i64, buf, len)
        })?;
        let piece =
            unsafe { Mesh::from_raw(sys::mio_split_result_take_mesh(guard.0.as_ptr(), i as i64))? };
        out.push((key, piece));
    }
    Ok(out)
}

/// Partition a mesh into `nparts` pieces (`mio_partition`).
pub fn partition(mesh: &Mesh, nparts: i32, method: Option<&str>) -> Result<Vec<(i32, Mesh)>> {
    let cm = opt_cstring(method)?;
    let res = check_ptr(unsafe {
        sys::mio_partition(
            mesh.as_ptr(),
            nparts,
            opt_ptr(&cm),
            0.03,
            std::ptr::null(),
            0,
            1,
            0,
            std::ptr::null(),
        )
    })?;
    struct Guard(NonNull<sys::mio_partition_result>);
    impl Drop for Guard {
        fn drop(&mut self) {
            unsafe { sys::mio_partition_result_free(self.0.as_ptr()) };
        }
    }
    let guard = Guard(res);
    let n = check_nonneg(unsafe { sys::mio_partition_result_num_pieces(guard.0.as_ptr()) })?;
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let part_id = unsafe { sys::mio_partition_result_part_id(guard.0.as_ptr(), i as i64) };
        let piece = unsafe {
            Mesh::from_raw(sys::mio_partition_result_take_mesh(
                guard.0.as_ptr(),
                i as i64,
            ))?
        };
        out.push((part_id, piece));
    }
    Ok(out)
}

/// Compare two meshes (`mio_diff`) and return the verdict plus maximum absolute point error.
pub fn diff(
    a: &Mesh,
    b: &Mesh,
    atol: f64,
    rtol: f64,
    unordered: bool,
) -> Result<(sys::mio_diff_verdict, f64)> {
    let mut raw: *mut sys::mio_diff_result = std::ptr::null_mut();
    check_status(unsafe {
        sys::mio_diff(
            a.as_ptr(),
            b.as_ptr(),
            atol,
            rtol,
            if unordered { 1 } else { 0 },
            &mut raw,
        )
    })?;
    let res = check_ptr(raw)?;
    struct Guard(NonNull<sys::mio_diff_result>);
    impl Drop for Guard {
        fn drop(&mut self) {
            unsafe { sys::mio_diff_result_free(self.0.as_ptr()) };
        }
    }
    let guard = Guard(res);
    let verdict = unsafe { sys::mio_diff_result_verdict(guard.0.as_ptr()) };
    let mut max_abs = 0.0f64;
    let mut max_rel = 0.0f64;
    let mut worst = -1i64;
    let mut num_exc = 0i64;
    let _ = unsafe {
        sys::mio_diff_result_point_summary(
            guard.0.as_ptr(),
            &mut max_abs,
            &mut max_rel,
            &mut worst,
            &mut num_exc,
        )
    };
    Ok((verdict, max_abs))
}

/// A compressed-row sparse matrix with 0-based indices.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct SparseOperator {
    pub rows: i64,
    pub cols: i64,
    /// `rows + 1` row starts into `indices` and `values`.
    pub indptr: Vec<i64>,
    pub indices: Vec<i64>,
    pub values: Vec<f64>,
}

/// Owns a `mio_sparse_operator` until it is copied out.
struct RawOperator(NonNull<sys::mio_sparse_operator>);

impl Drop for RawOperator {
    fn drop(&mut self) {
        unsafe { sys::mio_sparse_operator_free(self.0.as_ptr()) }
    }
}

impl RawOperator {
    fn new(ptr: *mut sys::mio_sparse_operator) -> Result<Self> {
        check_ptr(ptr).map(RawOperator)
    }

    fn copy_out(&self) -> SparseOperator {
        unsafe fn array<T: Copy>(ptr: *const T, count: i64) -> Vec<T> {
            if ptr.is_null() || count <= 0 {
                Vec::new()
            } else {
                std::slice::from_raw_parts(ptr, count as usize).to_vec()
            }
        }
        let op = self.0.as_ptr();
        let mut n = 0i64;
        unsafe {
            let p = sys::mio_sparse_operator_indptr(op, &mut n);
            let indptr = array(p, n);
            let p = sys::mio_sparse_operator_indices(op, &mut n);
            let indices = array(p, n);
            let p = sys::mio_sparse_operator_values(op, &mut n);
            let values = array(p, n);
            SparseOperator {
                rows: sys::mio_sparse_operator_rows(op),
                cols: sys::mio_sparse_operator_cols(op),
                indptr,
                indices,
                values,
            }
        }
    }
}

/// A P1 finite-element operator of a triangle surface or tetrahedral mesh
/// (`mio_mesh_operator_ex`). `intrinsic_delaunay` assembles it on the surface's
/// intrinsic Delaunay triangulation; not for the gradient or tetrahedra.
pub fn mesh_operator(
    mesh: &Mesh,
    kind: sys::mio_mesh_operator_kind,
    intrinsic_delaunay: bool,
) -> Result<SparseOperator> {
    unsafe {
        let mut opts = sys::mio_mesh_operator_opts::default();
        sys::mio_mesh_operator_opts_init(&mut opts);
        opts.kind = kind.0 as i32;
        opts.intrinsic_delaunay = i32::from(intrinsic_delaunay);
        Ok(RawOperator::new(sys::mio_mesh_operator_ex(mesh.as_ptr(), &opts))?.copy_out())
    }
}

/// The cotangent Laplacian and lumped mass over a triangle surface's intrinsic
/// Delaunay triangulation, with the report (`mio_intrinsic_delaunay`): every
/// interior edge gets a non-negative weight and no point moves. `max_flips` 0
/// picks a cap.
pub fn intrinsic_delaunay(
    mesh: &Mesh,
    max_flips: i64,
) -> Result<(
    SparseOperator,
    SparseOperator,
    sys::mio_intrinsic_delaunay_report,
)> {
    let mut report = sys::mio_intrinsic_delaunay_report::default();
    let (mut laplacian, mut mass) = (std::ptr::null_mut(), std::ptr::null_mut());
    unsafe {
        let mut opts = sys::mio_intrinsic_delaunay_opts::default();
        sys::mio_intrinsic_delaunay_opts_init(&mut opts);
        opts.max_flips = max_flips;
        check_status(sys::mio_intrinsic_delaunay(
            mesh.as_ptr(),
            &opts,
            &mut laplacian,
            &mut mass,
            &mut report,
        ))?;
    }
    let (laplacian, mass) = (RawOperator::new(laplacian), RawOperator::new(mass));
    Ok((laplacian?.copy_out(), mass?.copy_out(), report))
}
