//! Zero-copy exchange with [`arrow_array`] through the Arrow C Data Interface
//! (feature `arrow`).
//!
//! The arrays a [`Mesh`] exports point at its own buffers and keep them alive:
//! they may outlive the mesh, and replacing one of its arrays leaves them as
//! they were.

use std::ffi::c_char;

use arrow_array::ffi::{from_ffi, to_ffi, FFI_ArrowArray, FFI_ArrowSchema};
use arrow_array::{make_array, Array, ArrayRef, RecordBatch, StructArray};
use meshioplusplus_sys as sys;

use crate::error::{check_status, to_cstring, Error, Result};
use crate::mesh::Mesh;

fn arrow_error(error: impl std::fmt::Display) -> Error {
    Error {
        status: sys::mio_status::MIO_ERR_INVALID_ARG.0 as i32,
        message: format!("meshio++: Arrow: {error}"),
    }
}

/// Runs an export and imports what it wrote.
fn export(
    f: impl FnOnce(*mut sys::ArrowSchema, *mut sys::ArrowArray) -> sys::mio_status,
) -> Result<ArrayRef> {
    // Both libraries declare the structures of the Arrow specification, whose
    // layout is fixed: these are casts between two names of one type.
    let mut schema = FFI_ArrowSchema::empty();
    let mut array = FFI_ArrowArray::empty();
    check_status(f(
        std::ptr::from_mut(&mut schema).cast(),
        std::ptr::from_mut(&mut array).cast(),
    ))?;
    // SAFETY: a successful export fills both structures, for buffers that stay
    // valid and unchanged until `array` is released.
    let data = unsafe { from_ffi(array, &schema) }.map_err(arrow_error)?;
    Ok(make_array(data))
}

/// The C string of an optional name: NULL for all arrays.
fn name_ptr(name: &Option<std::ffi::CString>) -> *const c_char {
    name.as_ref().map_or(std::ptr::null(), |n| n.as_ptr())
}

impl Mesh {
    fn export_data(
        &self,
        location: sys::mio_data_location,
        name: Option<&str>,
        block: usize,
    ) -> Result<ArrayRef> {
        let name = name.map(to_cstring).transpose()?;
        export(|schema, array| unsafe {
            sys::mio_mesh_export_data_arrow(
                self.as_ptr(),
                location,
                name_ptr(&name),
                block as i64,
                schema,
                array,
            )
        })
    }

    fn import_data(
        &mut self,
        location: sys::mio_data_location,
        name: &str,
        values: &dyn Array,
    ) -> Result<()> {
        let name = to_cstring(name)?;
        let (mut array, mut schema) = to_ffi(&values.to_data()).map_err(arrow_error)?;
        // On success meshio++ has released both, which their `Drop` sees.
        check_status(unsafe {
            sys::mio_mesh_import_data_arrow(
                self.as_mut_ptr(),
                location,
                name.as_ptr(),
                std::ptr::from_mut(&mut schema).cast(),
                std::ptr::from_mut(&mut array).cast(),
            )
        })
    }

    /// The coordinates, a `FixedSizeListArray` of `num_points` rows, not copied.
    pub fn points_arrow(&self) -> Result<ArrayRef> {
        export(|schema, array| unsafe {
            sys::mio_mesh_export_points_arrow(self.as_ptr(), schema, array)
        })
    }

    /// Cell block `block`'s 0-based connectivity, not copied: a
    /// `FixedSizeListArray`, or for polygons a `LargeListArray` of node ids and
    /// for polyhedra one of faces, each a list of node ids.
    pub fn cell_block_arrow(&self, block: usize) -> Result<ArrayRef> {
        export(|schema, array| unsafe {
            sys::mio_mesh_export_cells_arrow(self.as_ptr(), block as i64, schema, array)
        })
    }

    /// Point-data array `name`, not copied.
    pub fn point_data_arrow(&self, name: &str) -> Result<ArrayRef> {
        self.export_data(sys::mio_data_location::MIO_DATA_POINT, Some(name), 0)
    }

    /// Cell-data array `name` of cell block `block`, not copied.
    pub fn cell_data_arrow(&self, name: &str, block: usize) -> Result<ArrayRef> {
        self.export_data(sys::mio_data_location::MIO_DATA_CELL, Some(name), block)
    }

    /// Every point-data array as one `RecordBatch`, not copied.
    pub fn point_data_batch(&self) -> Result<RecordBatch> {
        self.data_batch(sys::mio_data_location::MIO_DATA_POINT, 0)
    }

    /// Every cell-data array of cell block `block` as one `RecordBatch`, not copied.
    pub fn cell_data_batch(&self, block: usize) -> Result<RecordBatch> {
        self.data_batch(sys::mio_data_location::MIO_DATA_CELL, block)
    }

    fn data_batch(&self, location: sys::mio_data_location, block: usize) -> Result<RecordBatch> {
        let array = self.export_data(location, None, block)?;
        Ok(RecordBatch::from(StructArray::from(array.to_data())))
    }

    /// Attach an Arrow array (numbers, booleans, or fixed-size lists of them,
    /// without nulls) as point data `name`. The values are copied.
    pub fn add_point_data_arrow(&mut self, name: &str, values: &dyn Array) -> Result<()> {
        self.import_data(sys::mio_data_location::MIO_DATA_POINT, name, values)
    }

    /// Append an Arrow array as cell data `name` of the next cell block, as
    /// [`Mesh::append_cell_data_f64`] does. The values are copied.
    pub fn append_cell_data_arrow(&mut self, name: &str, values: &dyn Array) -> Result<()> {
        self.import_data(sys::mio_data_location::MIO_DATA_CELL, name, values)
    }
}
