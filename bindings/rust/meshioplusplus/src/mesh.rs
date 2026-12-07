//! Owned `Mesh` handle, zero-copy borrowed array views, and region accessors.
//!
//! Rust's borrow checker enforces the C API's borrow window at compile time:
//! zero-copy getters borrow `&self` and mutating methods require `&mut self`,
//! so no borrowed slice can outlive a mutation or `Drop`.

use std::ffi::c_void;
use std::marker::PhantomData;
use std::ptr::NonNull;

use meshioplusplus_sys as sys;

use crate::error::{check_nonneg, check_ptr, check_status, read_c_string, to_cstring, Error, Result};

/// Metadata describing one cell block in a [`Mesh`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CellBlockInfo {
    /// Cell type name (e.g. `"triangle"`, `"tetra"`, `"polygon"`).
    pub cell_type: String,
    /// Number of cells in this block.
    pub num_cells: usize,
    /// Nodes per cell (0 for ragged polygon/polyhedron blocks).
    pub nodes_per_cell: usize,
    /// Whether the block has variable-length rows (`polygon`/`polyhedron`).
    pub is_ragged: bool,
}

/// Metadata and owned entry list of one named region on a [`Mesh`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Region {
    /// Region name.
    pub name: String,
    /// Region kind (`MIO_REGION_CELL`, `MIO_REGION_POINT`, `MIO_REGION_SIDE`, ...).
    pub kind: sys::mio_region_kind,
    /// Topological dimension (`-1` if unset).
    pub dim: i32,
    /// Integer tag (`-1` if unset).
    pub tag: i64,
    /// Entry indices (flat: `count` for point/cell regions, `2 * count` for side regions).
    pub entries: Vec<i64>,
}

/// Zero-copy borrowed view of an array owned by a [`Mesh`].
///
/// The lifetime `'a` ties this view to `&'a Mesh`, preventing mutation or drop
/// of the mesh while the view is alive.
#[derive(Debug, Clone, Copy)]
pub struct ArrayRef<'a> {
    data: *const c_void,
    dtype: sys::mio_dtype,
    shape: [usize; 4],
    ndim: usize,
    _marker: PhantomData<&'a [u8]>,
}

impl<'a> ArrayRef<'a> {
    pub(crate) fn from_raw(
        data: *const c_void,
        dtype: sys::mio_dtype,
        ndim: i32,
        shape_raw: [i64; 4],
    ) -> Self {
        let ndim_u = (ndim.max(0) as usize).min(4);
        let mut shape = [0usize; 4];
        for i in 0..ndim_u {
            shape[i] = shape_raw[i].max(0) as usize;
        }
        Self {
            data,
            dtype,
            shape,
            ndim: ndim_u,
            _marker: PhantomData,
        }
    }

    /// Underlying C dtype tag.
    pub fn dtype(&self) -> sys::mio_dtype {
        self.dtype
    }

    /// Array dimensions (row-major).
    pub fn shape(&self) -> &[usize] {
        &self.shape[..self.ndim]
    }

    /// Total number of scalar elements (`shape.iter().product()`, or 1 for a rank-0 non-null scalar).
    pub fn len(&self) -> usize {
        if self.ndim == 0 {
            if self.data.is_null() {
                0
            } else {
                1
            }
        } else {
            self.shape[..self.ndim].iter().product()
        }
    }

    /// Returns `true` if the array has zero elements.
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Borrow as `&'a [f64]` if `dtype == MIO_DTYPE_FLOAT64`.
    pub fn as_f64(&self) -> Option<&'a [f64]> {
        if self.dtype != sys::mio_dtype::MIO_DTYPE_FLOAT64 {
            return None;
        }
        let n = self.len();
        if n == 0 || self.data.is_null() {
            return Some(&[]);
        }
        Some(unsafe { std::slice::from_raw_parts(self.data as *const f64, n) })
    }

    /// Borrow as `&'a [f32]` if `dtype == MIO_DTYPE_FLOAT32`.
    pub fn as_f32(&self) -> Option<&'a [f32]> {
        if self.dtype != sys::mio_dtype::MIO_DTYPE_FLOAT32 {
            return None;
        }
        let n = self.len();
        if n == 0 || self.data.is_null() {
            return Some(&[]);
        }
        Some(unsafe { std::slice::from_raw_parts(self.data as *const f32, n) })
    }

    /// Borrow as `&'a [i64]` if `dtype == MIO_DTYPE_INT64`.
    pub fn as_i64(&self) -> Option<&'a [i64]> {
        if self.dtype != sys::mio_dtype::MIO_DTYPE_INT64 {
            return None;
        }
        let n = self.len();
        if n == 0 || self.data.is_null() {
            return Some(&[]);
        }
        Some(unsafe { std::slice::from_raw_parts(self.data as *const i64, n) })
    }

    /// Borrow as `&'a [i32]` if `dtype == MIO_DTYPE_INT32`.
    pub fn as_i32(&self) -> Option<&'a [i32]> {
        if self.dtype != sys::mio_dtype::MIO_DTYPE_INT32 {
            return None;
        }
        let n = self.len();
        if n == 0 || self.data.is_null() {
            return Some(&[]);
        }
        Some(unsafe { std::slice::from_raw_parts(self.data as *const i32, n) })
    }

    /// Borrow as `&'a [u8]` if `dtype == MIO_DTYPE_UINT8`.
    pub fn as_u8(&self) -> Option<&'a [u8]> {
        if self.dtype != sys::mio_dtype::MIO_DTYPE_UINT8 {
            return None;
        }
        let n = self.len();
        if n == 0 || self.data.is_null() {
            return Some(&[]);
        }
        Some(unsafe { std::slice::from_raw_parts(self.data as *const u8, n) })
    }

    /// Zero-copy `ndarray::ArrayViewD<'a, f64>` when the `ndarray` feature is enabled.
    #[cfg(feature = "ndarray")]
    pub fn as_ndarray_f64(&self) -> Option<ndarray::ArrayViewD<'a, f64>> {
        let slice = self.as_f64()?;
        ndarray::ArrayViewD::from_shape(ndarray::IxDyn(self.shape()), slice).ok()
    }
}

/// Owned handle to a `meshio++` mesh (`*mut mio_mesh`).
///
/// Freed automatically in [`Drop`]. Distinct `Mesh` handles may be sent across
/// threads (`Send`), while a single handle is not `Sync` (matching the C API contract).
pub struct Mesh {
    ptr: NonNull<sys::mio_mesh>,
}

// SAFETY: The C API states that distinct `mio_mesh*` handles may be used
// freely from distinct threads.
unsafe impl Send for Mesh {}

impl Drop for Mesh {
    fn drop(&mut self) {
        unsafe { sys::mio_mesh_free(self.ptr.as_ptr()) };
    }
}

impl std::fmt::Debug for Mesh {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Mesh")
            .field("num_points", &self.num_points())
            .field("point_dim", &self.point_dim())
            .field("num_cell_blocks", &self.num_cell_blocks())
            .finish()
    }
}

impl Mesh {
    /// Create a new, empty mesh.
    pub fn new() -> Result<Self> {
        let ptr = check_ptr(unsafe { sys::mio_mesh_create() })?;
        Ok(Self { ptr })
    }

    pub(crate) unsafe fn from_raw(ptr: *mut sys::mio_mesh) -> Result<Self> {
        Ok(Self {
            ptr: check_ptr(ptr)?,
        })
    }

    /// Raw const pointer for interop with `meshioplusplus-sys`.
    pub fn as_ptr(&self) -> *const sys::mio_mesh {
        self.ptr.as_ptr()
    }

    /// Raw mutable pointer for interop with `meshioplusplus-sys`.
    pub fn as_mut_ptr(&mut self) -> *mut sys::mio_mesh {
        self.ptr.as_ptr()
    }

    /// Number of points in the mesh.
    pub fn num_points(&self) -> usize {
        unsafe { sys::mio_mesh_num_points(self.ptr.as_ptr()).max(0) as usize }
    }

    /// Spatial dimension of the point coordinates (typically 2 or 3).
    pub fn point_dim(&self) -> usize {
        unsafe { sys::mio_mesh_point_dim(self.ptr.as_ptr()).max(0) as usize }
    }

    /// Zero-copy borrowed flat slice of point coordinates (`num_points * point_dim`, row-major).
    pub fn points_f64(&self) -> Result<&[f64]> {
        let mut data: *const c_void = std::ptr::null();
        let mut dtype = sys::mio_dtype::MIO_DTYPE_FLOAT64;
        check_status(unsafe {
            sys::mio_mesh_get_points(self.ptr.as_ptr(), &mut data, &mut dtype)
        })?;
        if dtype != sys::mio_dtype::MIO_DTYPE_FLOAT64 {
            return Err(Error {
                status: sys::mio_status::MIO_ERR_INVALID_ARG.0 as i32,
                message: format!("points are not Float64 (dtype={})", dtype.0),
            });
        }
        let n = self.num_points() * self.point_dim();
        if n == 0 || data.is_null() {
            return Ok(&[]);
        }
        Ok(unsafe { std::slice::from_raw_parts(data as *const f64, n) })
    }

    /// Zero-copy `ndarray::ArrayView2<'_, f64>` of points with shape `(num_points, point_dim)`.
    #[cfg(feature = "ndarray")]
    pub fn points_array(&self) -> Result<ndarray::ArrayView2<'_, f64>> {
        let slice = self.points_f64()?;
        let rows = self.num_points();
        let cols = self.point_dim();
        ndarray::ArrayView2::from_shape((rows, cols), slice).map_err(|e| Error {
            status: sys::mio_status::MIO_ERR_INVALID_ARG.0 as i32,
            message: e.to_string(),
        })
    }

    /// Set point coordinates from a row-major `f64` slice of length `num_points * dim` (copied).
    pub fn set_points_f64(&mut self, xyz: &[f64], dim: usize) -> Result<()> {
        if dim == 0 || xyz.len() % dim != 0 {
            return Err(Error {
                status: sys::mio_status::MIO_ERR_INVALID_ARG.0 as i32,
                message: format!("xyz length {} is not divisible by dim {}", xyz.len(), dim),
            });
        }
        let num_points = (xyz.len() / dim) as i64;
        check_status(unsafe {
            sys::mio_mesh_set_points(
                self.ptr.as_ptr(),
                sys::mio_dtype::MIO_DTYPE_FLOAT64,
                num_points,
                dim as i64,
                xyz.as_ptr() as *const c_void,
            )
        })
    }

    /// Number of cell blocks in the mesh.
    pub fn num_cell_blocks(&self) -> usize {
        unsafe { sys::mio_mesh_num_cell_blocks(self.ptr.as_ptr()).max(0) as usize }
    }

    /// Metadata of cell block `block` (0-based).
    pub fn cell_block_info(&self, block: usize) -> Result<CellBlockInfo> {
        let mut num_cells = 0i64;
        let mut nodes_per_cell = 0i64;
        let mut is_ragged = 0i32;
        check_status(unsafe {
            sys::mio_mesh_cell_block_info(
                self.ptr.as_ptr(),
                block as i64,
                &mut num_cells,
                &mut nodes_per_cell,
                &mut is_ragged,
            )
        })?;
        let cell_type = read_c_string(|buf, len| unsafe {
            sys::mio_mesh_cell_block_type(self.ptr.as_ptr(), block as i64, buf, len)
        })?;
        Ok(CellBlockInfo {
            cell_type,
            num_cells: num_cells.max(0) as usize,
            nodes_per_cell: nodes_per_cell.max(0) as usize,
            is_ragged: is_ragged != 0,
        })
    }

    /// Zero-copy borrowed connectivity slice (`num_cells * nodes_per_cell`, 0-based `i64`).
    pub fn cell_block_conn_i64(&self, block: usize) -> Result<&[i64]> {
        let info = self.cell_block_info(block)?;
        let mut conn: *const c_void = std::ptr::null();
        let mut dtype = sys::mio_dtype::MIO_DTYPE_INT64;
        check_status(unsafe {
            sys::mio_mesh_cell_block_conn(self.ptr.as_ptr(), block as i64, &mut conn, &mut dtype)
        })?;
        if dtype != sys::mio_dtype::MIO_DTYPE_INT64 {
            return Err(Error {
                status: sys::mio_status::MIO_ERR_INVALID_ARG.0 as i32,
                message: format!("connectivity is not Int64 (dtype={})", dtype.0),
            });
        }
        let n = info.num_cells * info.nodes_per_cell;
        if n == 0 || conn.is_null() {
            return Ok(&[]);
        }
        Ok(unsafe { std::slice::from_raw_parts(conn as *const i64, n) })
    }

    /// Zero-copy `ndarray::ArrayView2<'_, i64>` of cell connectivity for block `block`.
    #[cfg(feature = "ndarray")]
    pub fn cell_block_array(&self, block: usize) -> Result<ndarray::ArrayView2<'_, i64>> {
        let info = self.cell_block_info(block)?;
        let slice = self.cell_block_conn_i64(block)?;
        ndarray::ArrayView2::from_shape((info.num_cells, info.nodes_per_cell), slice).map_err(
            |e| Error {
                status: sys::mio_status::MIO_ERR_INVALID_ARG.0 as i32,
                message: e.to_string(),
            },
        )
    }

    /// Append a rectangular cell block from a flat row-major `i64` connectivity slice (copied).
    pub fn add_cell_block_i64(
        &mut self,
        cell_type: &str,
        connectivity: &[i64],
        nodes_per_cell: usize,
    ) -> Result<()> {
        if nodes_per_cell == 0 || connectivity.len() % nodes_per_cell != 0 {
            return Err(Error {
                status: sys::mio_status::MIO_ERR_INVALID_ARG.0 as i32,
                message: format!(
                    "connectivity length {} is not divisible by nodes_per_cell {}",
                    connectivity.len(),
                    nodes_per_cell
                ),
            });
        }
        let ctype = to_cstring(cell_type)?;
        let num_cells = (connectivity.len() / nodes_per_cell) as i64;
        check_status(unsafe {
            sys::mio_mesh_add_cell_block(
                self.ptr.as_ptr(),
                ctype.as_ptr(),
                num_cells,
                nodes_per_cell as i64,
                sys::mio_dtype::MIO_DTYPE_INT64,
                connectivity.as_ptr() as *const c_void,
            )
        })
    }

    /// Append a ragged polygon cell block (CSR `row_offsets` of length `num_cells + 1`).
    pub fn add_polygon_block(
        &mut self,
        cell_type: &str,
        row_offsets: &[i64],
        nodes: &[i64],
    ) -> Result<()> {
        if row_offsets.is_empty() {
            return Err(Error {
                status: sys::mio_status::MIO_ERR_INVALID_ARG.0 as i32,
                message: "row_offsets must have length num_cells + 1".into(),
            });
        }
        let ctype = to_cstring(cell_type)?;
        check_status(unsafe {
            sys::mio_mesh_add_polygon_block(
                self.ptr.as_ptr(),
                ctype.as_ptr(),
                (row_offsets.len() - 1) as i64,
                row_offsets.as_ptr(),
                nodes.as_ptr(),
                nodes.len() as i64,
            )
        })
    }

    /// Append a ragged polyhedron cell block (`cell_offsets`, `face_offsets`, `nodes`).
    pub fn add_polyhedron_block(
        &mut self,
        cell_type: &str,
        cell_offsets: &[i64],
        face_offsets: &[i64],
        nodes: &[i64],
    ) -> Result<()> {
        if cell_offsets.is_empty() || face_offsets.is_empty() {
            return Err(Error {
                status: sys::mio_status::MIO_ERR_INVALID_ARG.0 as i32,
                message: "cell_offsets and face_offsets must be non-empty".into(),
            });
        }
        let ctype = to_cstring(cell_type)?;
        check_status(unsafe {
            sys::mio_mesh_add_polyhedron_block(
                self.ptr.as_ptr(),
                ctype.as_ptr(),
                (cell_offsets.len() - 1) as i64,
                cell_offsets.as_ptr(),
                (face_offsets.len() - 1) as i64,
                face_offsets.as_ptr(),
                nodes.as_ptr(),
                nodes.len() as i64,
            )
        })
    }

    /// Names of all point-data arrays on the mesh.
    pub fn point_data_names(&self) -> Result<Vec<String>> {
        let n = check_nonneg(unsafe { sys::mio_mesh_num_point_data(self.ptr.as_ptr()) })?;
        let mut names = Vec::with_capacity(n);
        for i in 0..n {
            names.push(read_c_string(|buf, len| unsafe {
                sys::mio_mesh_point_data_name(self.ptr.as_ptr(), i as i64, buf, len)
            })?);
        }
        Ok(names)
    }

    /// Zero-copy borrowed view of point-data array `name`.
    pub fn point_data(&self, name: &str) -> Result<ArrayRef<'_>> {
        let cname = to_cstring(name)?;
        let mut data: *const c_void = std::ptr::null();
        let mut dtype = sys::mio_dtype::MIO_DTYPE_FLOAT64;
        let mut ndim = 0i32;
        let mut shape = [0i64; 4];
        check_status(unsafe {
            sys::mio_mesh_get_point_data(
                self.ptr.as_ptr(),
                cname.as_ptr(),
                &mut data,
                &mut dtype,
                &mut ndim,
                shape.as_mut_ptr(),
            )
        })?;
        Ok(ArrayRef::from_raw(data, dtype, ndim, shape))
    }

    /// Attach a `f64` point-data array with the given `shape` (copied).
    pub fn add_point_data_f64(&mut self, name: &str, data: &[f64], shape: &[i64]) -> Result<()> {
        let cname = to_cstring(name)?;
        check_status(unsafe {
            sys::mio_mesh_add_point_data(
                self.ptr.as_ptr(),
                cname.as_ptr(),
                sys::mio_dtype::MIO_DTYPE_FLOAT64,
                shape.len() as i32,
                shape.as_ptr(),
                data.as_ptr() as *const c_void,
            )
        })
    }

    /// Attach an `i64` point-data array with the given `shape` (copied).
    pub fn add_point_data_i64(&mut self, name: &str, data: &[i64], shape: &[i64]) -> Result<()> {
        let cname = to_cstring(name)?;
        check_status(unsafe {
            sys::mio_mesh_add_point_data(
                self.ptr.as_ptr(),
                cname.as_ptr(),
                sys::mio_dtype::MIO_DTYPE_INT64,
                shape.len() as i32,
                shape.as_ptr(),
                data.as_ptr() as *const c_void,
            )
        })
    }

    /// Names of all cell-data arrays on the mesh.
    pub fn cell_data_names(&self) -> Result<Vec<String>> {
        let n = check_nonneg(unsafe { sys::mio_mesh_num_cell_data(self.ptr.as_ptr()) })?;
        let mut names = Vec::with_capacity(n);
        for i in 0..n {
            names.push(read_c_string(|buf, len| unsafe {
                sys::mio_mesh_cell_data_name(self.ptr.as_ptr(), i as i64, buf, len)
            })?);
        }
        Ok(names)
    }

    /// Zero-copy borrowed view of cell-data array `name` for cell block `block`.
    pub fn cell_data(&self, name: &str, block: usize) -> Result<ArrayRef<'_>> {
        let cname = to_cstring(name)?;
        let mut data: *const c_void = std::ptr::null();
        let mut dtype = sys::mio_dtype::MIO_DTYPE_FLOAT64;
        let mut ndim = 0i32;
        let mut shape = [0i64; 4];
        check_status(unsafe {
            sys::mio_mesh_get_cell_data(
                self.ptr.as_ptr(),
                cname.as_ptr(),
                block as i64,
                &mut data,
                &mut dtype,
                &mut ndim,
                shape.as_mut_ptr(),
            )
        })?;
        Ok(ArrayRef::from_raw(data, dtype, ndim, shape))
    }

    /// Append a `f64` cell-data block for array `name` (copied).
    pub fn append_cell_data_f64(&mut self, name: &str, data: &[f64], shape: &[i64]) -> Result<()> {
        let cname = to_cstring(name)?;
        check_status(unsafe {
            sys::mio_mesh_append_cell_data(
                self.ptr.as_ptr(),
                cname.as_ptr(),
                sys::mio_dtype::MIO_DTYPE_FLOAT64,
                shape.len() as i32,
                shape.as_ptr(),
                data.as_ptr() as *const c_void,
            )
        })
    }

    /// Append an `i64` cell-data block for array `name` (copied).
    pub fn append_cell_data_i64(&mut self, name: &str, data: &[i64], shape: &[i64]) -> Result<()> {
        let cname = to_cstring(name)?;
        check_status(unsafe {
            sys::mio_mesh_append_cell_data(
                self.ptr.as_ptr(),
                cname.as_ptr(),
                sys::mio_dtype::MIO_DTYPE_INT64,
                shape.len() as i32,
                shape.as_ptr(),
                data.as_ptr() as *const c_void,
            )
        })
    }

    /// Names of all field-data arrays on the mesh.
    pub fn field_data_names(&self) -> Result<Vec<String>> {
        let n = check_nonneg(unsafe { sys::mio_mesh_num_field_data(self.ptr.as_ptr()) })?;
        let mut names = Vec::with_capacity(n);
        for i in 0..n {
            names.push(read_c_string(|buf, len| unsafe {
                sys::mio_mesh_field_data_name(self.ptr.as_ptr(), i as i64, buf, len)
            })?);
        }
        Ok(names)
    }

    /// Zero-copy borrowed view of field-data array `name`.
    pub fn field_data(&self, name: &str) -> Result<ArrayRef<'_>> {
        let cname = to_cstring(name)?;
        let mut data: *const c_void = std::ptr::null();
        let mut dtype = sys::mio_dtype::MIO_DTYPE_FLOAT64;
        let mut ndim = 0i32;
        let mut shape = [0i64; 4];
        check_status(unsafe {
            sys::mio_mesh_get_field_data(
                self.ptr.as_ptr(),
                cname.as_ptr(),
                &mut data,
                &mut dtype,
                &mut ndim,
                shape.as_mut_ptr(),
            )
        })?;
        Ok(ArrayRef::from_raw(data, dtype, ndim, shape))
    }

    /// Attach a `f64` field-data array (copied).
    pub fn add_field_data_f64(&mut self, name: &str, data: &[f64], shape: &[i64]) -> Result<()> {
        let cname = to_cstring(name)?;
        check_status(unsafe {
            sys::mio_mesh_add_field_data(
                self.ptr.as_ptr(),
                cname.as_ptr(),
                sys::mio_dtype::MIO_DTYPE_FLOAT64,
                shape.len() as i32,
                shape.as_ptr(),
                data.as_ptr() as *const c_void,
            )
        })
    }

    /// Store a UTF-8 string in field data (`mio_mesh_set_field_string`).
    pub fn set_field_string(&mut self, name: &str, value: &str) -> Result<()> {
        let cname = to_cstring(name)?;
        let cval = to_cstring(value)?;
        check_status(unsafe {
            sys::mio_mesh_set_field_string(self.ptr.as_ptr(), cname.as_ptr(), cval.as_ptr())
        })
    }

    /// Read a UTF-8 string from field data (`mio_mesh_get_field_string`).
    pub fn get_field_string(&self, name: &str) -> Result<String> {
        let cname = to_cstring(name)?;
        read_c_string(|buf, len| unsafe {
            sys::mio_mesh_get_field_string(self.ptr.as_ptr(), cname.as_ptr(), buf, len)
        })
    }

    /// Coordinate reference system string attached to the mesh, if any.
    pub fn crs(&self) -> Result<String> {
        read_c_string(|buf, len| unsafe { sys::mio_mesh_crs(self.ptr.as_ptr(), buf, len) })
    }

    /// Add a named region (`MIO_REGION_CELL`, `MIO_REGION_POINT`, `MIO_REGION_SIDE`, ...).
    pub fn add_region(
        &mut self,
        name: &str,
        kind: sys::mio_region_kind,
        dim: i32,
        tag: i64,
        entries: &[i64],
    ) -> Result<()> {
        let cname = to_cstring(name)?;
        let count = if kind == sys::mio_region_kind::MIO_REGION_SIDE {
            (entries.len() / 2) as i64
        } else {
            entries.len() as i64
        };
        check_status(unsafe {
            sys::mio_mesh_add_region(
                self.ptr.as_ptr(),
                cname.as_ptr(),
                kind,
                dim,
                tag,
                entries.as_ptr(),
                count,
            )
        })
    }

    /// Remove the region at `index` (0-based).
    pub fn remove_region(&mut self, index: usize) -> Result<()> {
        check_status(unsafe { sys::mio_mesh_remove_region(self.ptr.as_ptr(), index as i64) })
    }

    /// Snapshot all named regions on the mesh.
    pub fn regions(&self) -> Result<Vec<Region>> {
        let reg = check_ptr(unsafe { sys::mio_regions_create(self.ptr.as_ptr()) })?;
        struct Guard(NonNull<sys::mio_regions>);
        impl Drop for Guard {
            fn drop(&mut self) {
                unsafe { sys::mio_regions_free(self.0.as_ptr()) };
            }
        }
        let guard = Guard(reg);
        let n = check_nonneg(unsafe { sys::mio_regions_count(guard.0.as_ptr()) })?;
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            let name = read_c_string(|buf, len| unsafe {
                sys::mio_regions_name(guard.0.as_ptr(), i as i64, buf, len)
            })?;
            let mut info = sys::mio_region_info::default();
            check_status(unsafe {
                sys::mio_regions_info(guard.0.as_ptr(), i as i64, &mut info)
            })?;
            let mut count = 0i64;
            let ptr =
                unsafe { sys::mio_regions_entries(guard.0.as_ptr(), i as i64, &mut count) };
            let nvals = if info.kind == sys::mio_region_kind::MIO_REGION_SIDE {
                (count.max(0) as usize) * 2
            } else {
                count.max(0) as usize
            };
            let entries = if nvals == 0 || ptr.is_null() {
                Vec::new()
            } else {
                unsafe { std::slice::from_raw_parts(ptr, nvals) }.to_vec()
            };
            out.push(Region {
                name,
                kind: info.kind,
                dim: info.dim,
                tag: info.tag,
                entries,
            });
        }
        Ok(out)
    }
}
