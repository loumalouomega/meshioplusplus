//! Safe wrappers for mesh generators, inspection, and geometry/topology operations.
//!
//! Every C option struct is initialized through its `mio_*_opts_init` helper so
//! reserved tail bytes always remain zero.

use std::ptr::NonNull;

use meshioplusplus_sys as sys;

use crate::error::{
    check_nonneg, check_ptr, check_status, opt_cstring, opt_ptr, read_c_string, to_cstring, Result,
};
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

/// Options of [`error_metric`]; the fields `array`, `target_vertices` must be set.
#[derive(Debug, Clone)]
pub struct ErrorMetricOptions<'a> {
    /// The one-component point field.
    pub array: &'a str,
    /// The vertex count to aim at.
    pub target_vertices: f64,
    /// The L^p norm of the error (at least 1); 0 is infinity.
    pub norm: f64,
    /// The smallest size asked; 0 open.
    pub hmin: f64,
    /// The largest; 0 is the mesh's diagonal.
    pub hmax: f64,
    /// The largest growth per unit length (> 1); 0 skips.
    pub gradation: f64,
    /// The metric's point-data name.
    pub output: &'a str,
    /// Replace an existing array of that name.
    pub overwrite: bool,
}

impl Default for ErrorMetricOptions<'_> {
    fn default() -> Self {
        Self {
            array: "",
            target_vertices: 0.0,
            norm: 2.0,
            hmin: 0.0,
            hmax: 0.0,
            gradation: 0.0,
            output: "metric",
            overwrite: false,
        }
    }
}

/// Recover the Hessian of a point field patch by patch and turn it into the anisotropic metric
/// that spends `target_vertices` where the interpolation error is, ready for `adapt`.
/// `mio_error_metric`; see `doc/error_metric.md`.
pub fn error_metric(
    mesh: &Mesh,
    options: &ErrorMetricOptions,
) -> Result<(Mesh, sys::mio_error_metric_report)> {
    let array = to_cstring(options.array)?;
    let output = to_cstring(options.output)?;
    let mut report = sys::mio_error_metric_report::default();
    let mut opts = sys::mio_error_metric_opts::default();
    unsafe { sys::mio_error_metric_opts_init(&mut opts) };
    opts.array = array.as_ptr();
    opts.target_vertices = options.target_vertices;
    opts.norm = options.norm;
    opts.hmin = options.hmin;
    opts.hmax = options.hmax;
    opts.gradation = options.gradation;
    opts.output = output.as_ptr();
    opts.overwrite = options.overwrite as i32;
    let out = unsafe { Mesh::from_raw(sys::mio_error_metric(mesh.as_ptr(), &opts, &mut report)) }?;
    Ok((out, report))
}

/// Options of [`check_curved_jacobian`].
#[derive(Clone, Debug)]
pub struct CheckCurvedJacobianOptions {
    /// Attach the four `curved:*` cell data.
    pub attach: bool,
    /// Close the gap between the two bounds of valid cells to a hundredth, instead of
    /// stopping at the proof.
    pub tighten: bool,
    /// Parts a cell may be split into before it is left undecided.
    pub max_parts: i64,
}

impl Default for CheckCurvedJacobianOptions {
    fn default() -> Self {
        Self {
            attach: true,
            tighten: false,
            max_parts: 4096,
        }
    }
}

/// Bound the Jacobian determinant of every cell of orders 1 to 4 by its Bernstein
/// coefficients, splitting the cell until its sign is proved, and attach the cell data
/// `curved:bound`, `curved:sampled`, `curved:scaled` and `curved:status`. Returns the mesh,
/// the report and the warnings. `mio_check_curved_jacobian`; see `doc/untangle_curved.md`.
pub fn check_curved_jacobian(
    mesh: &Mesh,
    options: &CheckCurvedJacobianOptions,
) -> Result<(Mesh, sys::mio_check_curved_jacobian_report, Vec<String>)> {
    let mut report = sys::mio_check_curved_jacobian_report::default();
    let mut opts = sys::mio_check_curved_jacobian_opts::default();
    unsafe { sys::mio_check_curved_jacobian_opts_init(&mut opts) };
    opts.attach = options.attach as i32;
    opts.tighten = options.tighten as i32;
    opts.max_parts = options.max_parts;
    let out = unsafe {
        Mesh::from_raw(sys::mio_check_curved_jacobian(
            mesh.as_ptr(),
            &opts,
            &mut report,
        ))
    }?;
    let text =
        read_c_string(|buf, len| unsafe { sys::mio_check_curved_jacobian_warnings(buf, len) })?;
    Ok((out, report, text.lines().map(String::from).collect()))
}

/// Options of [`untangle_curved`].
#[derive(Clone, Debug)]
pub struct UntangleCurvedOptions<'a> {
    /// Keep the points on the mesh's boundary.
    pub fix_boundary: bool,
    /// More points to keep: one entry per point, `true` keeps it.
    pub frozen: &'a [bool],
    /// Move inner corners too, once the other nodes have settled.
    pub move_corners: bool,
    /// The least Bernstein coefficient to reach, as a part of the straight cell's
    /// determinant; in [0, 1).
    pub target: f64,
    /// Sweeps at most for each of the two rounds.
    pub max_iterations: i64,
    /// Rings of cells around one short of the target whose nodes move.
    pub rings: i64,
}

impl Default for UntangleCurvedOptions<'_> {
    fn default() -> Self {
        Self {
            fix_boundary: true,
            frozen: &[],
            move_corners: true,
            target: 0.1,
            max_iterations: 100,
            rings: 1,
        }
    }
}

/// Move the nodes on the edges and faces and inside curved cells, then the inner corners,
/// by a moving log barrier until every cell's Jacobian determinant is proved positive.
/// Returns the mesh, the report and the warnings. `mio_untangle_curved`; see
/// `doc/untangle_curved.md`.
pub fn untangle_curved(
    mesh: &Mesh,
    options: &UntangleCurvedOptions,
) -> Result<(Mesh, sys::mio_untangle_curved_report, Vec<String>)> {
    let frozen: Vec<u8> = options.frozen.iter().map(|&f| u8::from(f)).collect();
    let mut report = sys::mio_untangle_curved_report::default();
    let mut opts = sys::mio_untangle_curved_opts::default();
    unsafe { sys::mio_untangle_curved_opts_init(&mut opts) };
    opts.fix_boundary = options.fix_boundary as i32;
    if !frozen.is_empty() {
        opts.frozen = frozen.as_ptr();
        opts.num_frozen = frozen.len() as i64;
    }
    opts.move_corners = options.move_corners as i32;
    opts.target = options.target;
    opts.max_iterations = options.max_iterations;
    opts.rings = options.rings;
    let out =
        unsafe { Mesh::from_raw(sys::mio_untangle_curved(mesh.as_ptr(), &opts, &mut report)) }?;
    let text = read_c_string(|buf, len| unsafe { sys::mio_untangle_curved_warnings(buf, len) })?;
    Ok((out, report, text.lines().map(String::from).collect()))
}

/// Options of [`sweep_path`].
#[derive(Clone)]
pub struct SweepPathOptions<'a> {
    /// The rail as a mesh with one chain of line cells.
    pub rail: Option<&'a Mesh>,
    /// The rail's points, when `rail` is `None`.
    pub rail_points: &'a [[f64; 3]],
    /// Run the cubic spline through the rail's points instead of the polyline.
    pub smooth_rail: bool,
    /// Levels added inside every rail segment.
    pub subdivisions: i64,
    /// The profile's scale at the rail's start.
    pub scale_start: f64,
    /// The profile's scale at the rail's end.
    pub scale_end: f64,
    /// The profile's turn about the rail from start to end, in degrees.
    pub twist: f64,
    /// Join the rail's end to its start.
    pub closed: bool,
    /// Close the ends of a swept closed loop of lines with triangles.
    pub cap_ends: bool,
    /// The direction the profile's x axis starts out nearest to; zero picks an axis.
    pub up: [f64; 3],
    /// The profile already stands at the rail's first point.
    pub in_place: bool,
    /// Return folded cells, counted, instead of refusing them.
    pub allow_folded: bool,
    /// Attach `sweep_path:layer` cell data.
    pub record_layers: bool,
    /// Refuse more profile cells times layers; 0 or less has no limit.
    pub max_cells: i64,
}

impl Default for SweepPathOptions<'_> {
    fn default() -> Self {
        Self {
            rail: None,
            rail_points: &[],
            smooth_rail: false,
            subdivisions: 0,
            scale_start: 1.0,
            scale_end: 1.0,
            twist: 0.0,
            closed: false,
            cap_ends: true,
            up: [0.0; 3],
            in_place: false,
            allow_folded: false,
            record_layers: false,
            max_cells: 20000000,
        }
    }
}

/// Carry a profile of triangles and quads (or of lines) along a rail in frames that do not
/// twist, into wedges and hexahedra (or quads). Returns the mesh, the report and the
/// warnings. `mio_sweep_path`; see `doc/sweep_path.md`.
pub fn sweep_path(
    mesh: &Mesh,
    options: &SweepPathOptions,
) -> Result<(Mesh, sys::mio_sweep_path_report, Vec<String>)> {
    let mut report = sys::mio_sweep_path_report::default();
    let mut opts = sys::mio_sweep_path_opts::default();
    unsafe { sys::mio_sweep_path_opts_init(&mut opts) };
    if !options.rail_points.is_empty() {
        opts.rail_points = options.rail_points.as_ptr() as *const f64;
        opts.num_rail_points = options.rail_points.len() as i64;
    }
    opts.smooth_rail = options.smooth_rail as i32;
    opts.subdivisions = options.subdivisions;
    opts.scale_start = options.scale_start;
    opts.scale_end = options.scale_end;
    opts.twist = options.twist;
    opts.closed = options.closed as i32;
    opts.cap_ends = options.cap_ends as i32;
    opts.up = options.up;
    opts.in_place = options.in_place as i32;
    opts.allow_folded = options.allow_folded as i32;
    opts.record_layers = options.record_layers as i32;
    opts.max_cells = options.max_cells;
    let out = unsafe {
        Mesh::from_raw(sys::mio_sweep_path(
            mesh.as_ptr(),
            options.rail.map_or(std::ptr::null(), |r| r.as_ptr()),
            &opts,
            &mut report,
        ))
    }?;
    let text = read_c_string(|buf, len| unsafe { sys::mio_sweep_path_warnings(buf, len) })?;
    Ok((out, report, text.lines().map(String::from).collect()))
}

/// Options of [`loft`].
#[derive(Clone, Debug)]
pub struct LoftOptions<'a> {
    /// Layers between two consecutive sections.
    pub subdivisions_per_span: i64,
    /// The curve through each node's places: "linear", "catmull-rom" or "bspline".
    pub interpolation: &'a str,
    /// Join the last section to the first.
    pub closed: bool,
    /// Close the ends of a swept closed loop of lines with triangles.
    pub cap_ends: bool,
    /// Return folded cells, counted, instead of refusing them.
    pub allow_folded: bool,
    /// Attach `loft:layer` cell data.
    pub record_layers: bool,
    /// Refuse more section cells times layers; 0 or less has no limit.
    pub max_cells: i64,
}

impl Default for LoftOptions<'_> {
    fn default() -> Self {
        Self {
            subdivisions_per_span: 4,
            interpolation: "catmull-rom",
            closed: false,
            cap_ends: true,
            allow_folded: false,
            record_layers: false,
            max_cells: 20000000,
        }
    }
}

/// Join two or more sections of the same connectivity, node by node, into wedges and
/// hexahedra (or quads from curves). Returns the mesh, the report and the warnings.
/// `mio_loft`; see `doc/sweep_path.md`.
pub fn loft(
    sections: &[&Mesh],
    options: &LoftOptions,
) -> Result<(Mesh, sys::mio_loft_report, Vec<String>)> {
    let interpolation = to_cstring(options.interpolation)?;
    let ptrs: Vec<*const sys::mio_mesh> = sections.iter().map(|m| m.as_ptr()).collect();
    let mut report = sys::mio_loft_report::default();
    let mut opts = sys::mio_loft_opts::default();
    unsafe { sys::mio_loft_opts_init(&mut opts) };
    opts.subdivisions_per_span = options.subdivisions_per_span;
    opts.interpolation = interpolation.as_ptr();
    opts.closed = options.closed as i32;
    opts.cap_ends = options.cap_ends as i32;
    opts.allow_folded = options.allow_folded as i32;
    opts.record_layers = options.record_layers as i32;
    opts.max_cells = options.max_cells;
    let out = unsafe {
        Mesh::from_raw(sys::mio_loft(
            ptrs.as_ptr(),
            ptrs.len() as i64,
            &opts,
            &mut report,
        ))
    }?;
    let text = read_c_string(|buf, len| unsafe { sys::mio_loft_warnings(buf, len) })?;
    Ok((out, report, text.lines().map(String::from).collect()))
}

/// Options of [`sweep_hex`].
#[derive(Clone, Debug)]
pub struct SweepHexOptions<'a> {
    /// The cell region of the source cap.
    pub source: &'a str,
    /// The cell region of the target cap; empty when the target is open.
    pub target: &'a str,
    /// The cell region of the wall; empty takes every other surface cell.
    pub wall: &'a str,
    /// Put the source's cells on the target even where its own match.
    pub copy_target: bool,
    /// Move the inner points when a cell comes out with a corner that is not positive.
    pub untangle: bool,
    /// Attach `sweep_hex:layer` cell data.
    pub record_layers: bool,
    /// Refuse more cells than this; 0 or less has no limit.
    pub max_cells: i64,
}

impl Default for SweepHexOptions<'_> {
    fn default() -> Self {
        Self {
            source: "source",
            target: "target",
            wall: "",
            copy_target: false,
            untangle: true,
            record_layers: false,
            max_cells: 20000000,
        }
    }
}

/// Sweep the cells of the source cap to the target cap inside a skin whose wall is layers
/// of quads. Returns the mesh, the report and the warnings. `mio_sweep_hex`; see
/// `doc/sweep_hex.md`.
pub fn sweep_hex(
    mesh: &Mesh,
    options: &SweepHexOptions,
) -> Result<(Mesh, sys::mio_sweep_hex_report, Vec<String>)> {
    let source = to_cstring(options.source)?;
    let target = to_cstring(options.target)?;
    let wall = to_cstring(options.wall)?;
    let mut report = sys::mio_sweep_hex_report::default();
    let mut opts = sys::mio_sweep_hex_opts::default();
    unsafe { sys::mio_sweep_hex_opts_init(&mut opts) };
    opts.source = source.as_ptr();
    opts.target = target.as_ptr();
    opts.wall = wall.as_ptr();
    opts.copy_target = options.copy_target as i32;
    opts.untangle = options.untangle as i32;
    opts.record_layers = options.record_layers as i32;
    opts.max_cells = options.max_cells;
    let out = unsafe { Mesh::from_raw(sys::mio_sweep_hex(mesh.as_ptr(), &opts, &mut report)) }?;
    let text = read_c_string(|buf, len| unsafe { sys::mio_sweep_hex_warnings(buf, len) })?;
    Ok((out, report, text.lines().map(String::from).collect()))
}

/// Options of [`clean_quads`].
#[derive(Clone, Debug)]
pub struct CleanQuadsOptions {
    /// Merge pairs of quads that share two edges.
    pub doublets: bool,
    /// Fold away quads with a flat boundary corner.
    pub flat_corners: bool,
    /// Collapse, open and swap to lower the valence defect.
    pub valence: bool,
    /// The dihedral angle, in degrees, above which an edge is a crease.
    pub feature_angle: f64,
    /// A boundary corner of at least this many degrees is flat.
    pub flat_corner_angle: f64,
    /// The least corner scaled Jacobian a move may leave, or the worst there before; in [0,
    /// 1).
    pub min_quality: f64,
    /// Passes at most.
    pub max_iterations: i64,
}

impl Default for CleanQuadsOptions {
    fn default() -> Self {
        Self {
            doublets: true,
            flat_corners: true,
            valence: true,
            feature_angle: 30.0,
            flat_corner_angle: 165.0,
            min_quality: 0.2,
            max_iterations: 20,
        }
    }
}

/// Remove doublets and flat boundary corners and lower the irregular points of a quad
/// surface by local moves, with creases, borders and regions held. Returns the mesh, the
/// report and the warnings. `mio_clean_quads`; see `doc/clean_quads.md`.
pub fn clean_quads(
    mesh: &Mesh,
    options: &CleanQuadsOptions,
) -> Result<(Mesh, sys::mio_clean_quads_report, Vec<String>)> {
    let mut report = sys::mio_clean_quads_report::default();
    let mut opts = sys::mio_clean_quads_opts::default();
    unsafe { sys::mio_clean_quads_opts_init(&mut opts) };
    opts.doublets = options.doublets as i32;
    opts.flat_corners = options.flat_corners as i32;
    opts.valence = options.valence as i32;
    opts.feature_angle = options.feature_angle;
    opts.flat_corner_angle = options.flat_corner_angle;
    opts.min_quality = options.min_quality;
    opts.max_iterations = options.max_iterations;
    let out = unsafe { Mesh::from_raw(sys::mio_clean_quads(mesh.as_ptr(), &opts, &mut report)) }?;
    let text = read_c_string(|buf, len| unsafe { sys::mio_clean_quads_warnings(buf, len) })?;
    Ok((out, report, text.lines().map(String::from).collect()))
}

/// Options of [`deform_arap`].
#[derive(Clone, Debug)]
pub struct DeformArapOptions<'a> {
    /// The points to move, 0-based, and where to: `x, y, z` of each.
    pub handle_points: &'a [i64],
    /// See `handle_points`.
    pub handle_positions: &'a [f64],
    /// Point data of displacements: every point whose row is finite is moved by it, a row
    /// with a NaN leaves its point free. Empty for none.
    pub handle_array: &'a str,
    /// A point or cell region whose points stay; empty for none.
    pub fixed_region: &'a str,
    /// Points that stay, 0-based.
    pub fixed_points: &'a [i64],
    /// Steps to take at most.
    pub max_iterations: i64,
    /// Stop once no point moves by more than this times the diagonal in one step.
    pub tolerance: f64,
    /// Triangles: the consistent energy; `false` takes the 2007 paper's.
    pub spokes_and_rims: bool,
}

impl Default for DeformArapOptions<'_> {
    fn default() -> Self {
        Self {
            handle_points: &[],
            handle_positions: &[],
            handle_array: "",
            fixed_region: "",
            fixed_points: &[],
            max_iterations: 25,
            tolerance: 1e-5,
            spokes_and_rims: true,
        }
    }
}

/// As-rigid-as-possible deformation: the handles go where asked, the fixed points stay, and
/// the rest follows by turning rather than by shearing. `mio_deform_arap`; see
/// `doc/deform_arap.md`.
///
/// # Panics
/// When `handle_positions` does not hold three numbers per handle point.
pub fn deform_arap(
    mesh: &Mesh,
    options: &DeformArapOptions,
) -> Result<(Mesh, sys::mio_deform_arap_report)> {
    assert_eq!(
        options.handle_positions.len(),
        3 * options.handle_points.len()
    );
    let array = to_cstring(options.handle_array)?;
    let region = to_cstring(options.fixed_region)?;
    let mut report = sys::mio_deform_arap_report::default();
    let mut opts = sys::mio_deform_arap_opts::default();
    unsafe { sys::mio_deform_arap_opts_init(&mut opts) };
    if !options.handle_points.is_empty() {
        opts.handle_points = options.handle_points.as_ptr();
        opts.handle_positions = options.handle_positions.as_ptr();
        opts.num_handles = options.handle_points.len() as i64;
    }
    if !options.fixed_points.is_empty() {
        opts.fixed_points = options.fixed_points.as_ptr();
        opts.num_fixed = options.fixed_points.len() as i64;
    }
    opts.handle_array = array.as_ptr();
    opts.fixed_region = region.as_ptr();
    opts.max_iterations = options.max_iterations;
    opts.tolerance = options.tolerance;
    opts.spokes_and_rims = options.spokes_and_rims as i32;
    let out = unsafe { Mesh::from_raw(sys::mio_deform_arap(mesh.as_ptr(), &opts, &mut report)) }?;
    Ok((out, report))
}

/// The source axis that points up in the world of a tileset.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum TileUpAxis {
    /// As in 3D Tiles itself.
    #[default]
    Z = 0,
    /// As in glTF.
    Y = 1,
    /// See `Z`.
    X = 2,
}

/// How [`tile`] stores the vertex and index data.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum GltfCompression {
    /// As it is.
    #[default]
    None = 0,
    /// The lossless `EXT_meshopt_compression`, in a library built with meshoptimizer.
    Meshopt = 1,
}

/// Options of [`tile`].
#[derive(Clone, Debug)]
pub struct TileOptions<'a> {
    /// No tile holds more triangles, where it can be helped; 4 to 2^24.
    pub max_triangles: i64,
    /// The octree is not split beyond this level; 1 to 21.
    pub max_depth: i64,
    /// Degrees above which an edge is a crease.
    pub feature_angle: f64,
    /// Source unit to metres, carried by the root transform.
    pub scale: f64,
    /// The source axis that points up.
    pub up_axis: TileUpAxis,
    /// Export the point and cell data and the regions.
    pub fields: bool,
    /// Write vertex normals.
    pub normals: bool,
    /// The data arrays to export; empty exports all.
    pub arrays: &'a [&'a str],
    /// Replace an earlier tileset in the directory, and nothing else.
    pub overwrite: bool,
    /// How the vertex and index data is stored.
    pub compression: GltfCompression,
}

impl Default for TileOptions<'_> {
    fn default() -> Self {
        Self {
            max_triangles: 65536,
            max_depth: 20,
            feature_angle: 30.0,
            scale: 1.0,
            up_axis: TileUpAxis::Z,
            fields: true,
            normals: true,
            arrays: &[],
            overwrite: false,
            compression: GltfCompression::None,
        }
    }
}

/// Write the surface of a mesh (a volume's skin) as an OGC 3D Tiles 1.1 tileset in
/// `directory`: `tileset.json` and a level-of-detail pyramid of `.glb` tiles, for viewers
/// that stream. Returns the report and the warnings. `mio_tile`; see `doc/tile.md`.
pub fn tile(
    mesh: &Mesh,
    directory: &str,
    options: &TileOptions,
) -> Result<(sys::mio_tile_report, Vec<String>)> {
    let directory = to_cstring(directory)?;
    let names = options
        .arrays
        .iter()
        .map(|name| to_cstring(name))
        .collect::<Result<Vec<_>>>()?;
    let pointers: Vec<_> = names.iter().map(|name| name.as_ptr()).collect();
    let mut report = sys::mio_tile_report::default();
    let mut opts = sys::mio_tile_opts::default();
    unsafe { sys::mio_tile_opts_init(&mut opts) };
    opts.max_triangles = options.max_triangles;
    opts.max_depth = options.max_depth;
    opts.feature_angle = options.feature_angle;
    opts.scale = options.scale;
    opts.up_axis = options.up_axis as i32;
    opts.fields = options.fields as i32;
    opts.normals = options.normals as i32;
    opts.overwrite = options.overwrite as i32;
    opts.compression = options.compression as i64;
    if !pointers.is_empty() {
        opts.arrays = pointers.as_ptr();
        opts.num_arrays = pointers.len() as i64;
    }
    check_status(unsafe {
        sys::mio_tile(mesh.as_ptr(), directory.as_ptr(), &opts, &mut report)
    })?;
    let text = read_c_string(|buf, len| unsafe { sys::mio_tile_warnings(buf, len) })?;
    Ok((report, text.lines().map(str::to_owned).collect()))
}

/// The coordinates [`deform_cage`] writes the points in.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum CageCoordinates {
    /// Everywhere, exact for an affine map (Ju et al. 2005).
    #[default]
    MeanValue = 0,
    /// Inside the cage, turning shapes instead of shearing them (Lipman et al. 2008).
    Green = 1,
}

/// Carry a mesh of any kind along from a closed triangle cage to its deformed twin.
/// `mio_deform_cage`; see `doc/deform_cage.md`.
pub fn deform_cage(
    mesh: &Mesh,
    cage: &Mesh,
    cage_deformed: &Mesh,
    coordinates: CageCoordinates,
) -> Result<(Mesh, sys::mio_deform_cage_report)> {
    let mut report = sys::mio_deform_cage_report::default();
    let mut opts = sys::mio_deform_cage_opts::default();
    unsafe { sys::mio_deform_cage_opts_init(&mut opts) };
    opts.coordinates = coordinates as i32;
    let out = unsafe {
        Mesh::from_raw(sys::mio_deform_cage(
            mesh.as_ptr(),
            cage.as_ptr(),
            cage_deformed.as_ptr(),
            &opts,
            &mut report,
        ))
    }?;
    Ok((out, report))
}

/// Options of [`pillow_hex`].
#[derive(Clone, Debug)]
pub struct PillowHexOptions<'a> {
    /// A cell or side region to pillow; empty for the whole skin.
    pub region: &'a str,
    /// The sheet's thickness over the shortest edge at a point; in (0, 0.5).
    pub thickness: f64,
    /// Rounds of optimisation; 0 leaves the points where they were put.
    pub iterations: i64,
    /// Edges from the sheet the optimisation reaches.
    pub rings: i64,
    /// Keep the points between cells of different cell regions or blocks.
    pub hold_interfaces: bool,
    /// Attach `pillow:layer` cell data.
    pub record_layer: bool,
}

impl Default for PillowHexOptions<'_> {
    fn default() -> Self {
        Self {
            region: "",
            thickness: 0.3,
            iterations: 3,
            rings: 4,
            hold_interfaces: true,
            record_layer: false,
        }
    }
}

/// Double the points of the skin of a set of hexahedra, shrink the set away from it and
/// fill the gap with one hexahedron per face, then optimise around the sheet. Returns the
/// mesh, the report and the warnings. `mio_pillow_hex`; see `doc/pillow_hex.md`.
pub fn pillow_hex(
    mesh: &Mesh,
    options: &PillowHexOptions,
) -> Result<(Mesh, sys::mio_pillow_hex_report, Vec<String>)> {
    let region = to_cstring(options.region)?;
    let mut report = sys::mio_pillow_hex_report::default();
    let mut opts = sys::mio_pillow_hex_opts::default();
    unsafe { sys::mio_pillow_hex_opts_init(&mut opts) };
    opts.region = region.as_ptr();
    opts.thickness = options.thickness;
    opts.iterations = options.iterations;
    opts.rings = options.rings;
    opts.hold_interfaces = options.hold_interfaces as i32;
    opts.record_layer = options.record_layer as i32;
    let out = unsafe { Mesh::from_raw(sys::mio_pillow_hex(mesh.as_ptr(), &opts, &mut report)) }?;
    let text = read_c_string(|buf, len| unsafe { sys::mio_pillow_hex_warnings(buf, len) })?;
    Ok((out, report, text.lines().map(String::from).collect()))
}

/// Options of [`vortex_criteria`]; the field `velocity` must be set.
#[derive(Debug, Clone)]
pub struct VortexCriteriaOptions<'a> {
    /// The 2- or 3-component point field.
    pub velocity: &'a str,
    /// Of q, lambda2, delta, enstrophy, helicity, wall_shear, all; none is every one but
    /// wall_shear.
    pub criteria: &'a [&'a str],
    /// "green-gauss" or "least-squares".
    pub method: &'a str,
    /// Where the criteria go: "cell" or "point".
    pub location: &'a str,
    /// The dynamic viscosity of the wall shear.
    pub viscosity: f64,
    /// The side regions that are walls; none is every outer facet.
    pub wall_regions: &'a [&'a str],
    /// Also return the walls as cells, with their own stress.
    pub wall_facets: bool,
    /// Replace existing vortex:* arrays.
    pub overwrite: bool,
}

impl Default for VortexCriteriaOptions<'_> {
    fn default() -> Self {
        Self {
            velocity: "",
            criteria: &[],
            method: "green-gauss",
            location: "cell",
            viscosity: 1.0,
            wall_regions: &[],
            wall_facets: false,
            overwrite: false,
        }
    }
}

/// Compute Q, lambda2, Delta, enstrophy, normalized helicity and the wall shear stress of a
/// velocity field from one gradient per cell, into `vortex:*` arrays. `mio_vortex_criteria`;
/// see `doc/vortex_criteria.md`.
pub fn vortex_criteria(
    mesh: &Mesh,
    options: &VortexCriteriaOptions,
) -> Result<(Mesh, sys::mio_vortex_criteria_report)> {
    let velocity = to_cstring(options.velocity)?;
    let criteria = options
        .criteria
        .iter()
        .map(|s| to_cstring(s))
        .collect::<Result<Vec<_>>>()?;
    let criteria_ptrs: Vec<_> = criteria.iter().map(|s| s.as_ptr()).collect();
    let method = to_cstring(options.method)?;
    let location = to_cstring(options.location)?;
    let wall_regions = options
        .wall_regions
        .iter()
        .map(|s| to_cstring(s))
        .collect::<Result<Vec<_>>>()?;
    let wall_regions_ptrs: Vec<_> = wall_regions.iter().map(|s| s.as_ptr()).collect();
    let mut report = sys::mio_vortex_criteria_report::default();
    let mut opts = sys::mio_vortex_criteria_opts::default();
    unsafe { sys::mio_vortex_criteria_opts_init(&mut opts) };
    opts.velocity = velocity.as_ptr();
    if !criteria_ptrs.is_empty() {
        opts.criteria = criteria_ptrs.as_ptr();
        opts.num_criteria = criteria_ptrs.len() as i64;
    }
    opts.method = method.as_ptr();
    opts.location = location.as_ptr();
    opts.viscosity = options.viscosity;
    if !wall_regions_ptrs.is_empty() {
        opts.wall_regions = wall_regions_ptrs.as_ptr();
        opts.num_wall_regions = wall_regions_ptrs.len() as i64;
    }
    opts.wall_facets = options.wall_facets as i32;
    opts.overwrite = options.overwrite as i32;
    let out =
        unsafe { Mesh::from_raw(sys::mio_vortex_criteria(mesh.as_ptr(), &opts, &mut report)) }?;
    Ok((out, report))
}

/// Options of [`vector_field_topology`]; the field `array` must be set.
#[derive(Debug, Clone)]
pub struct VectorFieldTopologyOptions<'a> {
    /// The 2- or 3-component point field.
    pub array: &'a str,
    /// The relative residual Newton stops at.
    pub tolerance: f64,
    /// Newton steps at most.
    pub max_iterations: i64,
    /// Zeroes closer than this share of the diagonal are one.
    pub merge_tolerance: f64,
    /// The growth of a center, as a share of its rotation.
    pub center_tolerance: f64,
    /// Where lines start off a saddle, as a share of the diagonal.
    pub offset: f64,
    /// The longest line, in diagonals.
    pub max_length: f64,
    /// Steps per line; 0 is 20000.
    pub max_steps: i64,
    /// Trace the separatrices of the saddles.
    pub separatrices: bool,
}

impl Default for VectorFieldTopologyOptions<'_> {
    fn default() -> Self {
        Self {
            array: "",
            tolerance: 1e-10,
            max_iterations: 50,
            merge_tolerance: 1e-06,
            center_tolerance: 0.01,
            offset: 0.001,
            max_length: 2.0,
            max_steps: 0,
            separatrices: true,
        }
    }
}

/// Find the zeroes of a vector field, classify each by the eigenvalues of its Jacobian and
/// trace the separatrices of the saddles, as a mesh of vertices and lines.
/// `mio_vector_field_topology`; see `doc/vector_field_topology.md`.
pub fn vector_field_topology(
    mesh: &Mesh,
    options: &VectorFieldTopologyOptions,
) -> Result<(Mesh, sys::mio_vector_field_topology_report)> {
    let array = to_cstring(options.array)?;
    let mut report = sys::mio_vector_field_topology_report::default();
    let mut opts = sys::mio_vector_field_topology_opts::default();
    unsafe { sys::mio_vector_field_topology_opts_init(&mut opts) };
    opts.array = array.as_ptr();
    opts.tolerance = options.tolerance;
    opts.max_iterations = options.max_iterations;
    opts.merge_tolerance = options.merge_tolerance;
    opts.center_tolerance = options.center_tolerance;
    opts.offset = options.offset;
    opts.max_length = options.max_length;
    opts.max_steps = options.max_steps;
    opts.separatrices = options.separatrices as i32;
    let out = unsafe {
        Mesh::from_raw(sys::mio_vector_field_topology(
            mesh.as_ptr(),
            &opts,
            &mut report,
        ))
    }?;
    Ok((out, report))
}

/// Options of [`helmholtz_hodge`]; the field `array` must be set.
#[derive(Debug, Clone)]
pub struct HelmholtzHodgeOptions<'a> {
    /// The vector field, or an edge form.
    pub array: &'a str,
    /// "point", "cell", or "field" for one value per edge.
    pub location: &'a str,
    /// "cotan", "circumcentric" or "barycentric".
    pub star: &'a str,
    /// The relative residual iterative solves stop at.
    pub tolerance: f64,
    /// Replace existing output arrays.
    pub overwrite: bool,
}

impl Default for HelmholtzHodgeOptions<'_> {
    fn default() -> Self {
        Self {
            array: "",
            location: "point",
            star: "cotan",
            tolerance: 1e-13,
            overwrite: false,
        }
    }
}

/// Split a vector field on triangles or tetrahedra into a gradient, a curl and a harmonic part,
/// orthogonal to each other, with the potential and the stream function. `mio_helmholtz_hodge`;
/// see `doc/dec_operators.md`.
pub fn helmholtz_hodge(
    mesh: &Mesh,
    options: &HelmholtzHodgeOptions,
) -> Result<(Mesh, sys::mio_helmholtz_hodge_report)> {
    let array = to_cstring(options.array)?;
    let location = to_cstring(options.location)?;
    let star = to_cstring(options.star)?;
    let mut report = sys::mio_helmholtz_hodge_report::default();
    let mut opts = sys::mio_helmholtz_hodge_opts::default();
    unsafe { sys::mio_helmholtz_hodge_opts_init(&mut opts) };
    opts.array = array.as_ptr();
    opts.location = location.as_ptr();
    opts.star = star.as_ptr();
    opts.tolerance = options.tolerance;
    opts.overwrite = options.overwrite as i32;
    let out =
        unsafe { Mesh::from_raw(sys::mio_helmholtz_hodge(mesh.as_ptr(), &opts, &mut report)) }?;
    Ok((out, report))
}

/// Options of [`mortar_interface`].
#[derive(Debug, Clone)]
pub struct MortarInterfaceOptions<'a> {
    /// The slave surface's side or cell region; empty is all of it.
    pub slave_region: &'a str,
    /// The same for the master.
    pub master_region: &'a str,
    /// "dual" or "standard".
    pub basis: &'a str,
    /// The greatest distance between the surfaces; 0 is a tenth of the mean edge.
    pub max_gap: f64,
    /// The greatest angle between facets, in degrees.
    pub normal_angle: f64,
    /// The degree of the quadrature; 0 picks it.
    pub order: i64,
    /// Also return the quadrature points.
    pub return_quadrature: bool,
}

impl Default for MortarInterfaceOptions<'_> {
    fn default() -> Self {
        Self {
            slave_region: "",
            master_region: "",
            basis: "dual",
            max_gap: 0.0,
            normal_angle: 45.0,
            order: 0,
            return_quadrature: false,
        }
    }
}

/// The mortar matrices of [`mortar_interface`].
pub struct MortarInterface {
    /// Slave x master points.
    pub d: SparseOperator,
    /// Slave x slave points; diagonal for the dual basis.
    pub m: SparseOperator,
    /// The projection `m^-1 d`; without entries for the standard basis.
    pub p: SparseOperator,
    /// The quadrature points, when asked for.
    pub quadrature: Option<Mesh>,
    pub report: sys::mio_mortar_interface_report,
}

/// The matrices that carry a point field from the surface of `master` to the
/// non-matching one of `slave` (`mio_mortar_interface`; see `doc/mortar_interface.md`).
pub fn mortar_interface(
    slave: &Mesh,
    master: &Mesh,
    options: &MortarInterfaceOptions,
) -> Result<MortarInterface> {
    let slave_region = to_cstring(options.slave_region)?;
    let master_region = to_cstring(options.master_region)?;
    let basis = to_cstring(options.basis)?;
    let mut report = sys::mio_mortar_interface_report::default();
    let mut opts = sys::mio_mortar_interface_opts::default();
    unsafe { sys::mio_mortar_interface_opts_init(&mut opts) };
    opts.slave_region = slave_region.as_ptr();
    opts.master_region = master_region.as_ptr();
    opts.basis = basis.as_ptr();
    opts.max_gap = options.max_gap;
    opts.normal_angle = options.normal_angle;
    opts.order = options.order;
    opts.return_quadrature = options.return_quadrature as i32;
    let (mut d, mut m, mut p) = (
        std::ptr::null_mut(),
        std::ptr::null_mut(),
        std::ptr::null_mut(),
    );
    let mut cloud = std::ptr::null_mut();
    check_status(unsafe {
        sys::mio_mortar_interface(
            slave.as_ptr(),
            master.as_ptr(),
            &opts,
            &mut d,
            &mut m,
            &mut p,
            &mut cloud,
            &mut report,
        )
    })?;
    let (d, m, p) = (
        RawOperator::new(d),
        RawOperator::new(m),
        RawOperator::new(p),
    );
    let quadrature = if cloud.is_null() {
        None
    } else {
        Some(unsafe { Mesh::from_raw(cloud) }?)
    };
    Ok(MortarInterface {
        d: d?.copy_out(),
        m: m?.copy_out(),
        p: p?.copy_out(),
        quadrature,
        report,
    })
}

/// The exterior calculus of a mesh ([`dec_operators`]).
pub struct DecOperators {
    /// 2 for triangles, 3 for tetrahedra.
    pub dim: i64,
    /// The points of each edge, lower index first.
    pub edges: Vec<[i64; 2]>,
    /// The points of each face, in its own orientation.
    pub faces: Vec<[i64; 3]>,
    /// The incidence matrices `d0` (edges x points), `d1` (faces x edges) and `d2`
    /// (tetrahedra x faces, without rows on triangles).
    pub derivatives: [SparseOperator; 3],
    /// The diagonals of the Hodge stars of 0- to 3-forms.
    pub stars: [Vec<f64>; 4],
    /// Star entries `positive` raised.
    pub num_clamped: i64,
    /// Cells without a measure.
    pub num_degenerate: i64,
}

/// Owns a `mio_dec` until it is copied out.
struct RawDec(NonNull<sys::mio_dec>);

impl Drop for RawDec {
    fn drop(&mut self) {
        unsafe { sys::mio_dec_free(self.0.as_ptr()) }
    }
}

/// The incidence matrices and Hodge stars of a mesh of triangles or tetrahedra
/// (`mio_dec_operators`; see `doc/dec_operators.md`). `star` is `cotan`,
/// `circumcentric` or `barycentric`; `positive` raises entries that are not.
pub fn dec_operators(mesh: &Mesh, star: &str, positive: bool) -> Result<DecOperators> {
    let star = to_cstring(star)?;
    let mut opts = sys::mio_dec_operators_opts::default();
    unsafe { sys::mio_dec_operators_opts_init(&mut opts) };
    opts.star = star.as_ptr();
    opts.positive = positive as i32;
    let raw = RawDec(check_ptr(unsafe {
        sys::mio_dec_operators(mesh.as_ptr(), &opts)
    })?);
    let dec = raw.0.as_ptr();
    unsafe fn view<'v, T>(ptr: *const T, count: i64) -> &'v [T] {
        if ptr.is_null() || count <= 0 {
            &[]
        } else {
            std::slice::from_raw_parts(ptr, count as usize)
        }
    }
    let derivative = |degree| -> Result<SparseOperator> {
        Ok(RawOperator::new(unsafe { sys::mio_dec_derivative(dec, degree) })?.copy_out())
    };
    let star = |degree| -> Vec<f64> {
        let mut n = 0i64;
        unsafe {
            let ptr = sys::mio_dec_star(dec, degree, &mut n);
            view(ptr, n).to_vec()
        }
    };
    let mut n = 0i64;
    let edges = unsafe {
        let ptr = sys::mio_dec_edges(dec, &mut n);
        view(ptr as *const [i64; 2], n).to_vec()
    };
    let faces = unsafe {
        let ptr = sys::mio_dec_faces(dec, &mut n);
        view(ptr as *const [i64; 3], n).to_vec()
    };
    Ok(DecOperators {
        dim: unsafe { sys::mio_dec_dim(dec) },
        edges,
        faces,
        derivatives: [derivative(0)?, derivative(1)?, derivative(2)?],
        stars: [star(0), star(1), star(2), star(3)],
        num_clamped: unsafe { sys::mio_dec_num_clamped(dec) },
        num_degenerate: unsafe { sys::mio_dec_num_degenerate(dec) },
    })
}

/// Split a surface into smooth patches at its creases (`mio_segment`):
/// `feature_angle` is the largest dihedral angle, in degrees, still crossed.
pub fn segment(mesh: &Mesh, feature_angle: f64) -> Result<Mesh> {
    unsafe {
        let mut opts = sys::mio_segment_opts::default();
        sys::mio_segment_opts_init(&mut opts);
        opts.feature_angle = feature_angle;
        Mesh::from_raw(sys::mio_segment(mesh.as_ptr(), &opts, std::ptr::null_mut()))
    }
}

/// Fit a plane, sphere, cylinder, cone or torus to each patch of a segmented
/// skin (`mio_fit_primitives`); `tolerance` is a fraction of each patch's
/// bounding-box diagonal.
pub fn fit_primitives(mesh: &Mesh, tolerance: f64) -> Result<Mesh> {
    unsafe {
        let mut opts = sys::mio_fit_primitives_opts::default();
        sys::mio_fit_primitives_opts_init(&mut opts);
        opts.tolerance = tolerance;
        Mesh::from_raw(sys::mio_fit_primitives(
            mesh.as_ptr(),
            &opts,
            std::ptr::null_mut(),
        ))
    }
}

/// One hole of [`recognize_holes`].
#[derive(Debug, Clone)]
pub struct RecognizedHole {
    /// Its kind, reason, axis, centre and dimensions; `pattern` is 0-based, -1
    /// for none.
    pub info: sys::mio_hole,
    /// The diameter and depth of each step, from the opening inwards.
    pub steps: Vec<(f64, f64)>,
    /// Its `segment:patch` labels.
    pub patches: Vec<i64>,
    /// Its `fit_cad:face` numbers, with a solid.
    pub faces: Vec<i64>,
}

/// One pattern of [`recognize_holes`].
#[derive(Debug, Clone)]
pub struct HolePattern {
    /// Its model, shared dimensions, grid and circle.
    pub info: sys::mio_hole_pattern,
    /// Indices into the holes, by site.
    pub members: Vec<i64>,
    /// The sites with no hole.
    pub missing: Vec<[f64; 3]>,
    /// The holes beside an empty site, with their distance and that site.
    pub outliers: Vec<(i64, f64, [f64; 3])>,
}

/// What [`recognize_holes`] found.
#[derive(Debug)]
pub struct RecognizedHoles {
    /// The skin with `hole:id`, `hole:kind` and `hole:pattern` cell data.
    pub mesh: Mesh,
    pub holes: Vec<RecognizedHole>,
    pub patterns: Vec<HolePattern>,
    pub report: sys::mio_recognize_holes_report,
}

fn triples(flat: &[f64]) -> Vec<[f64; 3]> {
    flat.chunks_exact(3).map(|p| [p[0], p[1], p[2]]).collect()
}

/// The holes of a fitted skin and the grids and bolt circles they make
/// (`mio_recognize_holes`). `solid` is the `fit_cad` result of `skin`;
/// `tolerance` 0 takes three times the largest patch tolerance.
pub fn recognize_holes(
    skin: &Mesh,
    solid: Option<&Mesh>,
    tolerance: f64,
    angle_tolerance_deg: f64,
) -> Result<RecognizedHoles> {
    let mut report = sys::mio_recognize_holes_report::default();
    let mesh = unsafe {
        let mut opts = sys::mio_recognize_holes_opts::default();
        sys::mio_recognize_holes_opts_init(&mut opts);
        opts.tolerance = tolerance;
        opts.angle_tolerance_deg = angle_tolerance_deg;
        Mesh::from_raw(sys::mio_recognize_holes(
            skin.as_ptr(),
            solid.map_or(std::ptr::null(), Mesh::as_ptr),
            &opts,
            &mut report,
        ))?
    };
    let mut holes = Vec::new();
    for k in 0..report.num_holes {
        let mut info = sys::mio_hole::default();
        check_status(unsafe { sys::mio_recognize_holes_hole(k, &mut info) })?;
        let mut diameters = vec![0.0; info.num_steps as usize];
        let mut depths = vec![0.0; info.num_steps as usize];
        let mut patches = vec![0i64; info.num_patches as usize];
        let mut faces = vec![0i64; info.num_faces as usize];
        check_status(unsafe {
            sys::mio_recognize_holes_hole_lists(
                k,
                diameters.as_mut_ptr(),
                depths.as_mut_ptr(),
                patches.as_mut_ptr(),
                faces.as_mut_ptr(),
            )
        })?;
        holes.push(RecognizedHole {
            info,
            steps: diameters.into_iter().zip(depths).collect(),
            patches,
            faces,
        });
    }
    let mut patterns = Vec::new();
    for k in 0..report.num_patterns {
        let mut info = sys::mio_hole_pattern::default();
        check_status(unsafe { sys::mio_recognize_holes_pattern(k, &mut info) })?;
        let mut members = vec![0i64; info.num_members as usize];
        let mut missing = vec![0.0; 3 * info.num_missing as usize];
        let mut outliers = vec![0i64; info.num_outliers as usize];
        let mut distances = vec![0.0; info.num_outliers as usize];
        let mut sites = vec![0.0; 3 * info.num_outliers as usize];
        check_status(unsafe {
            sys::mio_recognize_holes_pattern_lists(
                k,
                members.as_mut_ptr(),
                missing.as_mut_ptr(),
                outliers.as_mut_ptr(),
                distances.as_mut_ptr(),
                sites.as_mut_ptr(),
            )
        })?;
        patterns.push(HolePattern {
            info,
            members,
            missing: triples(&missing),
            outliers: outliers
                .into_iter()
                .zip(distances)
                .zip(triples(&sites))
                .map(|((hole, distance), site)| (hole, distance, site))
                .collect(),
        });
    }
    Ok(RecognizedHoles {
        mesh,
        holes,
        patterns,
        report,
    })
}

/// The verdict of [`diagnose`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Verdict {
    /// No defect found.
    Clean,
    /// A meshio++ operation fixes each kind of defect found.
    Repairable,
    Defective,
}

/// Every defect of a mesh (`mio_diagnose`), with the default options of
/// `mio_diagnose_opts_init` changed by `set`. Returns the verdict and the full
/// report as JSON text, whose ids are 0-based. The mesh is not changed.
pub fn diagnose(
    mesh: &Mesh,
    set: impl FnOnce(&mut sys::mio_diagnose_opts),
) -> Result<(Verdict, String)> {
    let mut opts = sys::mio_diagnose_opts::default();
    unsafe { sys::mio_diagnose_opts_init(&mut opts) };
    set(&mut opts);
    let mut verdict = 0;
    check_status(unsafe { sys::mio_diagnose(mesh.as_ptr(), &opts, &mut verdict) })?;
    let report = read_c_string(|buf, len| unsafe { sys::mio_diagnose_report_json(buf, len) })?;
    let verdict = match verdict {
        0 => Verdict::Clean,
        1 => Verdict::Repairable,
        _ => Verdict::Defective,
    };
    Ok((verdict, report))
}

/// Cut a surface apart where it is not manifold (`mio_split_non_manifold`). Edges
/// used by more than two faces are cut so that at most two faces share each, and
/// points whose faces form several fans get one copy per fan. No face is added or
/// removed and nothing moves. The default options are changed by `set`. Returns the
/// new mesh and the report as JSON text, whose ids are 0-based.
pub fn split_non_manifold(
    mesh: &Mesh,
    set: impl FnOnce(&mut sys::mio_split_non_manifold_opts),
) -> Result<(Mesh, String)> {
    let mut opts = sys::mio_split_non_manifold_opts::default();
    unsafe { sys::mio_split_non_manifold_opts_init(&mut opts) };
    set(&mut opts);
    let out = unsafe { Mesh::from_raw(sys::mio_split_non_manifold(mesh.as_ptr(), &opts))? };
    Ok((out, repair_report()?))
}

/// Close the holes of a surface with patches (`mio_fill_holes`). Each hole is
/// closed by the triangulation of its rim that bends least, refined to the density
/// of the rim and faired, after Liepa (2003). The default options are changed by
/// `set`; the names it points to must live until the call returns. Returns the new
/// mesh and the report as JSON text, whose ids are 0-based.
pub fn fill_holes(
    mesh: &Mesh,
    set: impl FnOnce(&mut sys::mio_fill_holes_opts),
) -> Result<(Mesh, String)> {
    let mut opts = sys::mio_fill_holes_opts::default();
    unsafe { sys::mio_fill_holes_opts_init(&mut opts) };
    set(&mut opts);
    let out = unsafe { Mesh::from_raw(sys::mio_fill_holes(mesh.as_ptr(), &opts))? };
    Ok((out, repair_report()?))
}

/// Turn the mirrored volume cells of a mesh right side out
/// (`mio_fix_cell_orientation`). A volume cell whose corners are all inside out is
/// renumbered. A cell with corners of both signs is tangled: it is left alone and
/// counted, for untangle. The default options are changed by `set`; the names it
/// points to must live until the call returns. Returns the new mesh and the report
/// as JSON text, whose ids are 0-based.
pub fn fix_cell_orientation(
    mesh: &Mesh,
    set: impl FnOnce(&mut sys::mio_fix_cell_orientation_opts),
) -> Result<(Mesh, String)> {
    let mut opts = sys::mio_fix_cell_orientation_opts::default();
    unsafe { sys::mio_fix_cell_orientation_opts_init(&mut opts) };
    set(&mut opts);
    let out = unsafe { Mesh::from_raw(sys::mio_fix_cell_orientation(mesh.as_ptr(), &opts))? };
    Ok((out, repair_report()?))
}

/// Join the boundary edges of a surface that lie on each other (`mio_stitch`).
/// Boundary edges that run opposite ways between the same places within the
/// tolerance are joined, the lower point staying, and edges are cut where a
/// boundary point lies on them (T-junctions). The default options are changed by
/// `set`. Returns the new mesh and the report as JSON text, whose ids are 0-based.
pub fn stitch(mesh: &Mesh, set: impl FnOnce(&mut sys::mio_stitch_opts)) -> Result<(Mesh, String)> {
    let mut opts = sys::mio_stitch_opts::default();
    unsafe { sys::mio_stitch_opts_init(&mut opts) };
    set(&mut opts);
    let out = unsafe { Mesh::from_raw(sys::mio_stitch(mesh.as_ptr(), &opts))? };
    Ok((out, repair_report()?))
}

/// Remove the needles and caps of a triangle surface
/// (`mio_remove_degenerate_faces`). Needles are collapsed and caps are flipped or
/// cut away, where that keeps the surface manifold and turns no face over. The
/// default options are changed by `set`. Returns the new mesh and the report as
/// JSON text, whose ids are 0-based.
pub fn remove_degenerate_faces(
    mesh: &Mesh,
    set: impl FnOnce(&mut sys::mio_remove_degenerate_faces_opts),
) -> Result<(Mesh, String)> {
    let mut opts = sys::mio_remove_degenerate_faces_opts::default();
    unsafe { sys::mio_remove_degenerate_faces_opts_init(&mut opts) };
    set(&mut opts);
    let out = unsafe { Mesh::from_raw(sys::mio_remove_degenerate_faces(mesh.as_ptr(), &opts))? };
    Ok((out, repair_report()?))
}

/// Cut the self-intersections out of a surface and close the gaps
/// (`mio_resolve_self_intersections`). The faces that pass through each other and
/// the faces round them are removed and patched, in rounds, while that lowers the
/// number of intersecting pairs. This is no union of bodies: a component that would
/// lose more than half of its faces is left alone. The default options are changed
/// by `set`; the names it points to must live until the call returns. Returns the
/// new mesh and the report as JSON text, whose ids are 0-based.
pub fn resolve_self_intersections(
    mesh: &Mesh,
    set: impl FnOnce(&mut sys::mio_resolve_self_intersections_opts),
) -> Result<(Mesh, String)> {
    let mut opts = sys::mio_resolve_self_intersections_opts::default();
    unsafe { sys::mio_resolve_self_intersections_opts_init(&mut opts) };
    set(&mut opts);
    let out = unsafe { Mesh::from_raw(sys::mio_resolve_self_intersections(mesh.as_ptr(), &opts))? };
    Ok((out, repair_report()?))
}

/// A new closed manifold surface round what a surface encloses (`mio_wrap`). For
/// surfaces past mending: soups, overlapping bodies, large holes. The new surface
/// follows the winding number of the input, or a distance to it with an offset. It
/// has no data and no regions of the input unless transfer_data is set. With local,
/// only the places with defects are rebuilt and every other cell stays as it is.
/// The default options are changed by `set`; the names it points to must live until
/// the call returns. Returns the new mesh and the report as JSON text, whose ids
/// are 0-based.
pub fn wrap(mesh: &Mesh, set: impl FnOnce(&mut sys::mio_wrap_opts)) -> Result<(Mesh, String)> {
    let mut opts = sys::mio_wrap_opts::default();
    unsafe { sys::mio_wrap_opts_init(&mut opts) };
    set(&mut opts);
    let out = unsafe { Mesh::from_raw(sys::mio_wrap(mesh.as_ptr(), &opts))? };
    Ok((out, repair_report()?))
}

/// Repair a surface in rounds of steps, with a diagnosis before and after
/// (`mio_repair_ladder`). The steps repeat while diagnose counts fewer defects and
/// at most max_rounds times; a round that makes things worse is taken back. With a
/// fallback, what the rounds leave is wrapped, and that is kept when it has fewer
/// defects. The default options are changed by `set`; the names it points to must
/// live until the call returns. Returns the new mesh and the report as JSON text,
/// whose ids are 0-based.
pub fn repair_ladder(
    mesh: &Mesh,
    set: impl FnOnce(&mut sys::mio_repair_ladder_opts),
) -> Result<(Mesh, String)> {
    let mut opts = sys::mio_repair_ladder_opts::default();
    unsafe { sys::mio_repair_ladder_opts_init(&mut opts) };
    set(&mut opts);
    let out = unsafe { Mesh::from_raw(sys::mio_repair_ladder(mesh.as_ptr(), &opts))? };
    Ok((out, repair_report()?))
}

/// The JSON report of this thread's last repair operation.
fn repair_report() -> Result<String> {
    read_c_string(|buf, len| unsafe { sys::mio_repair_report_json(buf, len) })
}

/// Clean a mesh with every option of `mio_clean_opts` (`mio_clean_ex`), the default ones
/// changed by `set`.
pub fn clean_ex(
    mesh: &Mesh,
    set: impl FnOnce(&mut sys::mio_clean_opts),
) -> Result<(Mesh, sys::mio_clean_report)> {
    let mut opts = sys::mio_clean_opts::default();
    unsafe { sys::mio_clean_opts_init(&mut opts) };
    set(&mut opts);
    let mut report = sys::mio_clean_report::default();
    let out = unsafe { Mesh::from_raw(sys::mio_clean_ex(mesh.as_ptr(), &opts, &mut report))? };
    Ok((out, report))
}
